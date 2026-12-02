"""When the queue may start another sample while others are still running.

breseq uses many processors only while bowtie2 aligns the reads to the reference
(step 2, and briefly step 4). Most of a run is single-threaded, so in "overlap" mode
the queue starts the next sample as soon as no sample is aligning, giving it the
processors the others aren't using. Pure functions here; the Queue tab drives them.

Works the same on macOS and Linux (incl. WSL): the alignment step is detected from a
file breseq writes itself (02_reference_alignment/alignment.done), and cores and
memory are read with the standard library or sysctl / /proc/meminfo.
"""
from __future__ import annotations

import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ALIGNMENT_DONE = Path("02_reference_alignment") / "alignment.done"
# The line breseq prints right after the reference alignment (a backup to the file check).
AFTER_ALIGNMENT_STAGE = "Preprocessing alignments for candidate junction identification"

RESERVE = 2            # processors kept free for another sample's BAM compression (uses ~3) and the app
MIN_THREADS = 2        # don't start a sample with fewer processors than this
GB_PER_RUN = 3.0       # memory to allow for each bacterial breseq run
GB_FOR_SYSTEM = 4.0


@dataclass
class Machine:
    cores: int
    memory_gb: float

    def describe(self) -> str:
        mem = f", {self.memory_gb:.0f} GB memory" if self.memory_gb else ""
        return f"{self.cores} processors{mem}"


def machine() -> Machine:
    if hasattr(os, "sched_getaffinity"):            # Linux/WSL: the cores this process may use
        cores = len(os.sched_getaffinity(0))
    else:
        cores = os.cpu_count() or 1
    return Machine(max(1, cores), memory_gb())


def memory_gb() -> float:
    try:
        if sys.platform == "darwin":
            out = subprocess.run(["/usr/sbin/sysctl", "-n", "hw.memsize"], capture_output=True, text=True,
                                 timeout=5).stdout
            return int(out.strip()) / 1024 ** 3
        meminfo = Path("/proc/meminfo")
        if meminfo.exists():
            for line in meminfo.read_text().splitlines():
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) / 1024 ** 2
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024 ** 3
    except (OSError, ValueError, subprocess.SubprocessError, AttributeError):
        return 0.0


def suggested_max(m: Machine) -> int:
    """How many samples to run at once by default: limited by processors and by memory."""
    by_cores = max(1, m.cores // 3)
    by_memory = int((m.memory_gb - GB_FOR_SYSTEM) // GB_PER_RUN) if m.memory_gb else by_cores
    return max(1, min(by_cores, by_memory))


def alignment_finished(output_dir: str | Path) -> bool:
    return (Path(output_dir) / ALIGNMENT_DONE).exists()


def threads_for_next(running: list[bool], cores: int, wanted: int, max_jobs: int) -> int | None:
    """Processors to give the next sample, or None to wait.

    running: one entry per sample already running, True while it is still aligning.
    wanted:  the processors the sample was set up with (New run tab).
    """
    if not running:
        return max(1, wanted)
    if any(running) or len(running) >= max_jobs:
        return None
    free = cores - len(running) - RESERVE          # each running sample keeps one processor busy
    threads = min(wanted, free)
    return threads if threads >= MIN_THREADS else None
