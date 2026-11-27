"""Help › Save Diagnostics: one zip with what someone helping needs to see why a run failed.

Contents: versions (breseqy, breseq, bowtie2, R, macOS), memory and free disk space, the run's
breseqy_run.json and breseqy_run.log, breseq's output/summary.json and output/output.gd, the
report notes, breseqy's preferences and the plain-English explanation of the failure.

Never included: read files, the reference sequence, or any email address (preference keys
about email are dropped, and anything that looks like an address is blanked in every file).
"""
from __future__ import annotations

import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path
from typing import Any

from breseqy import __version__
from breseqy.engine.errors import explain_failure, read_tail

EMAIL_RE = re.compile(r"[\w.+-]+@[\w-]+(?:\.[\w-]+)+")
RUN_FILES = ["breseqy_run.json", "breseqy_run.log", "output/summary.json", "output/output.gd",
             "breseqy_report/notes.txt"]
MAX_TEXT = 3_000_000          # bytes kept from a long file (its end, where the errors are)


def scrub(text: str) -> str:
    return EMAIL_RE.sub("[email removed]", text)


def clean_prefs(prefs: dict[str, Any]) -> dict[str, Any]:
    out = {}
    for k, v in sorted(prefs.items()):
        if "email" in k.lower() or "password" in k.lower() or "token" in k.lower():
            continue
        if not isinstance(v, (str, int, float, bool, type(None))):
            v = str(v)
        out[k] = scrub(v) if isinstance(v, str) else v
    return out


def _memory_gb() -> str:
    try:
        out = subprocess.run(["/usr/sbin/sysctl", "-n", "hw.memsize"], capture_output=True, text=True, timeout=5)
        return f"{int(out.stdout.strip()) / 2**30:.0f} GB"
    except (OSError, ValueError, subprocess.SubprocessError):
        return "unknown"


def _free(path: Path) -> str:
    try:
        return f"{shutil.disk_usage(path).free / 2**30:.1f} GB free"
    except OSError:
        return "unknown"


def about_text(run_dir: Path | None, engine_versions: dict | None, engine_root: str = "") -> str:
    lines = [f"breseqy {__version__}",
             "engine: " + (", ".join(f"{k} {v}" for k, v in (engine_versions or {}).items()) or "unknown"),
             f"engine folder: {engine_root or 'unknown'}",
             f"macOS {platform.mac_ver()[0] or platform.platform()} ({platform.machine()})",
             f"Python {sys.version.split()[0]}",
             f"processors: {os.cpu_count()}, memory: {_memory_gb()}",
             f"made: {time.strftime('%Y-%m-%d %H:%M:%S')}"]
    if run_dir:
        lines += [f"results folder: {run_dir}", f"disk with the results: {_free(run_dir)}"]
    return "\n".join(lines) + "\n"


def _read(p: Path) -> str:
    with open(p, "rb") as fh:
        size = p.stat().st_size
        if size > MAX_TEXT:
            fh.seek(size - MAX_TEXT)
        data = fh.read().decode("utf-8", "replace")
    return data if size <= MAX_TEXT else "[…start of file left out…]\n" + data.split("\n", 1)[-1]


def make_diagnostics(dest_dir: str | Path, run_dir: str | Path | None, prefs: dict[str, Any],
                     engine_versions: dict | None = None, engine_root: str = "") -> Path:
    """Write breseqy-diagnostics-NAME-DATE.zip into dest_dir and return its path."""
    run = Path(run_dir) if run_dir else None
    name = f"breseqy-diagnostics-{(run.name if run else 'app')}-{time.strftime('%Y%m%d-%H%M%S')}.zip"
    dest = Path(dest_dir) / re.sub(r"[^\w.\-]+", "_", name)
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("about.txt", scrub(about_text(run, engine_versions, engine_root)))
        z.writestr("preferences.json", json.dumps(clean_prefs(prefs), indent=2))
        if run:
            for rel in RUN_FILES:
                p = run / rel
                if p.is_file():
                    z.writestr(f"run/{rel}", scrub(_read(p)))
            log = read_tail(run / "breseqy_run.log")
            if log:
                why = explain_failure(log)
                z.writestr("why_it_stopped.txt", scrub(why.text() + "\n"))
    return dest


def reveal(path: Path) -> None:
    """Show the file in Finder."""
    if sys.platform == "darwin":
        subprocess.Popen(["/usr/bin/open", "-R", str(path)])
