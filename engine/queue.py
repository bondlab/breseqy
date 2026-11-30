"""A persistent queue of breseq runs (survives quitting the app).

Stored as JSON in ~/Library/breseqy/queue.json. Jobs that were running when the
app quit are put back in the queue on the next launch; breseq resumes from its
own checkpoints in the output folder, so no work is repeated.
"""
from __future__ import annotations

import json
import os
import re
import time
import uuid
from dataclasses import asdict, dataclass, field
from pathlib import Path

from breseqy.engine.runner import RunConfig

QUEUE_FILE = Path.home() / "Library" / "breseqy" / "queue.json"


def default_queue_file() -> Path:
    """The user's queue, or a separate one when BRESEQY_SETTINGS names test preferences, so test
    scripts never read or change the real queue."""
    name = os.environ.get("BRESEQY_SETTINGS", "breseqy")
    return QUEUE_FILE if name == "breseqy" else QUEUE_FILE.with_name(f"queue-{name}.json")
STATUSES = ("queued", "running", "reporting", "done", "failed", "cancelled")


@dataclass
class Job:
    name: str
    config: dict                         # RunConfig.to_dict()
    id: str = field(default_factory=lambda: uuid.uuid4().hex[:10])
    status: str = "queued"
    added: str = field(default_factory=lambda: time.strftime("%Y-%m-%d %H:%M"))
    started: str = ""
    finished: str = ""
    exit_code: int | None = None
    report_html: str = ""
    message: str = ""
    batch: str = ""                      # batch label, for comparing samples afterwards
    compare: bool = False                # compare the batch when all of its samples finish

    @property
    def run_config(self) -> RunConfig:
        return RunConfig.from_dict(self.config)

    @property
    def output_dir(self) -> str:
        return self.config.get("output_dir", "")


class JobQueue:
    def __init__(self, path: Path | None = None):
        self.path = Path(path) if path else default_queue_file()
        self.jobs: list[Job] = []
        self.load()

    def load(self) -> None:
        self.jobs = []
        if self.path.exists():
            try:
                for d in json.loads(self.path.read_text()).get("jobs", []):
                    self.jobs.append(Job(**d))
            except (OSError, ValueError, TypeError):
                self.jobs = []
        for j in self.jobs:  # interrupted by quitting: run again (breseq resumes)
            if j.status in ("running", "reporting"):
                j.status, j.message = "queued", "interrupted when breseqy quit; will resume"
        self.save()

    def save(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps({"version": 1, "jobs": [asdict(j) for j in self.jobs]}, indent=1))
        tmp.replace(self.path)  # atomic: a crash never leaves a half-written queue

    def add(self, cfg: RunConfig, name: str = "", batch: str = "", compare: bool = False) -> Job:
        j = Job(name or cfg.name or Path(cfg.output_dir).name, cfg.to_dict(), batch=batch, compare=compare)
        self.jobs.append(j)
        self.save()
        return j

    def get(self, job_id: str) -> Job | None:
        return next((j for j in self.jobs if j.id == job_id), None)

    def remove(self, job_id: str) -> None:
        self.jobs = [j for j in self.jobs if j.id != job_id or j.status in ("running", "reporting")]
        self.save()

    def move(self, job_id: str, delta: int) -> None:
        i = next((k for k, j in enumerate(self.jobs) if j.id == job_id), None)
        if i is None:
            return
        k = max(0, min(len(self.jobs) - 1, i + delta))
        self.jobs.insert(k, self.jobs.pop(i))
        self.save()

    def next_queued(self) -> Job | None:
        return next((j for j in self.jobs if j.status == "queued"), None)

    def update(self, job: Job, **kw) -> None:
        for k, v in kw.items():
            setattr(job, k, v)
        self.save()

    def requeue(self, job_id: str) -> None:
        j = self.get(job_id)
        if j and j.status in ("failed", "cancelled", "done"):
            self.update(j, status="queued", message="", exit_code=None)

    def clear_finished(self) -> None:
        self.jobs = [j for j in self.jobs if j.status not in ("done",)]
        self.save()


# ------------------------------------------------------------ batch setup
_READS_RE = re.compile(r"\.(fastq|fq)(\.gz)?$", re.I)


def sample_name(path: str) -> str:
    stem = _READS_RE.sub("", Path(path).name)
    return re.sub(r"(_S\d+)?(_L\d{3})?[._]R?[12](_001)?$", "", stem) or stem


def group_reads(paths: list[str]) -> list[tuple[str, list[str]]]:
    """Group read files into samples: mates (R1/R2) and lane files share a sample.

    Returns [(sample name, [files...])] in name order. Names are made unique.
    """
    groups: dict[str, list[str]] = {}
    for p in sorted(paths):
        if not _READS_RE.search(Path(p).name):
            continue
        groups.setdefault(sample_name(p), []).append(p)
    out = []
    for name in sorted(groups):
        out.append((name, sorted(groups[name])))
    return out
