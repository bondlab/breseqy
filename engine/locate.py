"""Find the bundled breseq engine (breseq + bowtie2 + R).

Search order:
  1. $BRESEQY_ENGINE (a directory containing bin/breseq)
  2. The engine archive shipped inside the app (engine.tar.gz + engine.json), or
     $BRESEQY_ENGINE_ARCHIVE. It is unpacked once to ~/Library/breseqy/engines/<id>/
     because conda environments contain absolute paths that `conda-unpack` must
     rewrite for one fixed location (and the app itself may be moved). The path
     has no spaces: R's launcher script doesn't quote its own location.
  3. Development checkout: <repo>/.engine

The user's own PATH is never searched, so the app always runs the exact
versions it was built with.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
from dataclasses import dataclass, field
from pathlib import Path

REQUIRED_TOOLS = ("breseq", "gdtools", "bowtie2", "Rscript")

# Minimal system PATH entries breseq may need (sh, cat, etc.).
_SYSTEM_PATH = ["/usr/bin", "/bin", "/usr/sbin", "/sbin"]

# Variables from the user's shell that could make the bundled R or
# Python pick up foreign libraries.
_SCRUB_VARS = (
    "R_HOME", "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE", "R_PROFILE", "R_ENVIRON",
    "PYTHONPATH", "PYTHONHOME", "CONDA_PREFIX", "CONDA_DEFAULT_ENV",
    "DYLD_LIBRARY_PATH", "DYLD_FALLBACK_LIBRARY_PATH",
)


ENGINES_HOME = Path.home() / "Library" / "breseqy" / "engines"


class EngineNotFound(RuntimeError):
    pass


class EngineNeedsSetup(RuntimeError):
    """The app ships an engine archive that hasn't been unpacked for this user yet."""

    def __init__(self, archive: Path, target: Path, manifest: dict):
        super().__init__(f"breseq needs a one-time setup ({target})")
        self.archive, self.target, self.manifest = archive, target, manifest


@dataclass
class Engine:
    root: Path
    versions: dict[str, str] = field(default_factory=dict)

    @property
    def bin_dir(self) -> Path:
        return self.root / "bin"

    def tool(self, name: str) -> Path:
        return self.bin_dir / name

    def missing_tools(self) -> list[str]:
        return [t for t in REQUIRED_TOOLS if not os.access(self.tool(t), os.X_OK)]

    def environment(self, base: dict[str, str] | None = None) -> dict[str, str]:
        """Process environment for running engine tools."""
        env = dict(os.environ if base is None else base)
        for var in _SCRUB_VARS:
            env.pop(var, None)
        env["PATH"] = os.pathsep.join([str(self.bin_dir), *_SYSTEM_PATH])
        env.setdefault("LANG", "en_US.UTF-8")
        env.setdefault("LC_ALL", "en_US.UTF-8")
        return env

    def probe_versions(self, timeout: float = 30) -> dict[str, str]:
        """Ask each tool for its version (slow-ish: run off the UI thread)."""
        probes = {
            "breseq": ([str(self.tool("breseq")), "--version"], r"breseq\s+(\S+)"),
            "bowtie2": ([str(self.tool("bowtie2")), "--version"], r"version\s+(\S+)"),
            "R": ([str(self.tool("Rscript")), "--version"], r"version\s+(\S+)"),
        }
        out: dict[str, str] = {}
        for name, (argv, pattern) in probes.items():
            try:
                res = subprocess.run(
                    argv, capture_output=True, text=True, timeout=timeout,
                    env=self.environment(),
                )
                m = re.search(pattern, res.stdout + res.stderr)
                out[name] = m.group(1) if m else "unknown"
            except (OSError, subprocess.SubprocessError):
                out[name] = "not working"
        self.versions = out
        return out


def bundled_archive() -> tuple[Path, dict] | None:
    """(engine.tar.gz, manifest) shipped with the app, if any."""
    cands = []
    env = os.environ.get("BRESEQY_ENGINE_ARCHIVE")
    if env:
        cands.append(Path(env).expanduser())
    if getattr(sys, "frozen", False):
        meipass = getattr(sys, "_MEIPASS", None)
        if meipass:
            cands.append(Path(meipass) / "engine.tar.gz")
        exe = Path(sys.executable).resolve()
        cands.append(exe.parent.parent / "Resources" / "engine.tar.gz")
    for c in cands:
        if c.is_file():
            man = c.with_name("engine.json")
            manifest = json.loads(man.read_text()) if man.exists() else {}
            manifest.setdefault("id", str(int(c.stat().st_size)))
            return c, manifest
    return None


def install_engine(archive: Path, target: Path, progress=None) -> Engine:
    """Unpack the archive at its final location and fix up absolute paths.

    progress(message, done, total) is called from this (worker) thread.
    """
    def say(msg, i=0, n=0):
        if progress:
            progress(msg, i, n)

    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True)
    try:
        with tarfile.open(archive) as tf:
            members = tf.getmembers()
            for i, m in enumerate(members, 1):
                tf.extract(m, target, filter="tar")
                if i % 500 == 0 or i == len(members):
                    say("Unpacking breseq, bowtie2 and R", i, len(members))
        say("Finishing setup", 0, 0)
        res = subprocess.run([str(target / "bin" / "python"), str(target / "bin" / "conda-unpack")],
                             capture_output=True, text=True, env={"PATH": "/usr/bin:/bin", "HOME": str(Path.home())})
        if res.returncode != 0:
            raise RuntimeError("conda-unpack failed:\n" + res.stdout[-2000:] + res.stderr[-2000:])
        eng = Engine(root=target)
        missing = eng.missing_tools()
        if missing:
            raise RuntimeError("setup finished but these tools are missing: " + ", ".join(missing))
        (target / ".ready").write_text(archive.name)
    except BaseException:
        shutil.rmtree(target, ignore_errors=True)
        raise
    # remove engines left over from older app versions
    for old in ENGINES_HOME.glob("*"):
        if old != target and old.is_dir():
            shutil.rmtree(old, ignore_errors=True)
    return eng


def _candidate_roots() -> list[Path]:
    roots: list[Path] = []
    env = os.environ.get("BRESEQY_ENGINE")
    if env:
        roots.append(Path(env).expanduser())
    repo = Path(__file__).resolve().parents[2]
    roots.append(repo / ".engine")
    return roots


def find_engine() -> Engine:
    """Raises EngineNeedsSetup when the bundled archive must be unpacked first."""
    env = os.environ.get("BRESEQY_ENGINE")
    if not env:
        bundled = bundled_archive()
        if bundled:
            archive, manifest = bundled
            target = ENGINES_HOME / str(manifest["id"])
            if (target / ".ready").exists() and (target / "bin" / "breseq").exists():
                return Engine(root=target)
            raise EngineNeedsSetup(archive, target, manifest)
    tried = []
    for root in _candidate_roots():
        tried.append(str(root))
        if (root / "bin" / "breseq").exists():
            return Engine(root=root)
    raise EngineNotFound(
        "breseqy could not find its built-in copy of breseq.\n"
        "Looked in:\n  " + "\n  ".join(tried)
    )
