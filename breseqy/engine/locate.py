"""Find the bundled breseq engine (breseq + bowtie2 + R).

Search order:
  1. $BRESEQY_ENGINE (a directory containing bin/breseq)
  2. Inside a frozen PyInstaller app: <bundle>/engine
     (breseqy.app/Contents/Resources/engine or sys._MEIPASS/engine)
  3. Development checkout: <repo>/.engine

The user's own PATH is never searched, so the app always runs the exact
versions it was built with.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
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


class EngineNotFound(RuntimeError):
    pass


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


def _candidate_roots() -> list[Path]:
    roots: list[Path] = []
    env = os.environ.get("BRESEQY_ENGINE")
    if env:
        roots.append(Path(env).expanduser())
    if getattr(sys, "frozen", False):
        meipass = getattr(sys, "_MEIPASS", None)
        if meipass:
            roots.append(Path(meipass) / "engine")
        exe = Path(sys.executable).resolve()
        # breseqy.app/Contents/MacOS/breseqy -> Contents/Resources/engine
        roots.append(exe.parent.parent / "Resources" / "engine")
    repo = Path(__file__).resolve().parents[2]
    roots.append(repo / ".engine")
    return roots


def find_engine() -> Engine:
    tried = []
    for root in _candidate_roots():
        tried.append(str(root))
        if (root / "bin" / "breseq").exists():
            return Engine(root=root)
    raise EngineNotFound(
        "breseqy could not find its built-in copy of breseq.\n"
        "Looked in:\n  " + "\n  ".join(tried)
    )
