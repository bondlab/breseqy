"""Build breseq command lines and run them with QProcess."""
from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time
from collections import deque
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from PySide6.QtCore import QObject, QProcess, QProcessEnvironment, QTimer, Signal

from breseqy import __version__
from breseqy.engine.errors import Explanation, explain_failure
from breseqy.engine.locate import Engine
from breseqy.engine.schema import load_schema

CAFFEINATE = "/usr/bin/caffeinate"

# breseq announces each pipeline stage with "+++   NOW PROCESSING <stage>".
STAGE_PREFIX = "+++   NOW PROCESSING"
KNOWN_STAGES = [
    "Read and reference sequence file input",
    "Read alignment to reference genome",
    "Preprocessing alignments for candidate junction identification",
    "Preliminary analysis of coverage distribution",
    "Identifying junction candidates",
    "Re-alignment to junction candidates",
    "Resolving best read alignments",
    "Creating BAM files",
    "Tabulating error counts",
    "Re-calibrating base error rates",
    "Examining read alignment evidence",
    "Polymorphism statistics",
    "Output",
    "Output :: Mutation Prediction",
    "Output :: Mutation Annotation",
]


SETTINGS_FORMAT = "breseqy-run-settings"
SETTINGS_VERSION = 1


@dataclass
class RunConfig:
    references: list[str]
    reads: list[str]
    output_dir: str
    name: str = ""
    threads: int = 1
    options: dict[str, Any] = field(default_factory=dict)  # keyed by schema option key

    def __post_init__(self) -> None:
        # breseq runs with the output folder as its working directory, so
        # every path handed to it must be absolute.
        def absolute(p: str) -> str:
            return str(Path(p).expanduser().absolute()) if p else p

        self.references = [absolute(p) for p in self.references]
        self.reads = [absolute(p) for p in self.reads]
        self.output_dir = absolute(self.output_dir)
        self.options = load_schema().clean(self.options)

    @property
    def polymorphism(self) -> bool:
        return bool(self.options.get("polymorphism"))

    def validate(self) -> list[str]:
        """Return plain-English problems; empty list means OK to run."""
        problems = []
        if not self.references:
            problems.append("Add at least one reference genome file (GenBank .gbk is best).")
        if not self.reads:
            problems.append("Add at least one sequencing read file (.fastq or .fastq.gz).")
        for p in [*self.references, *self.reads]:
            if not Path(p).is_file():
                problems.append(f"This file can't be found: {p}")
        if not self.output_dir:
            problems.append("Choose a folder to save the results in.")
        if self.threads < 1:
            problems.append("Number of processors must be at least 1.")
        problems += load_schema().check(self.options)
        return problems

    def argv(self, engine: Engine) -> list[str]:
        args = [str(engine.tool("breseq"))]
        for ref in self.references:
            args += ["-r", ref]
        args += ["-o", self.output_dir, "-j", str(self.threads)]
        if self.name:
            args += ["-n", self.name]
        args += load_schema().to_args(self.options)
        args += self.reads
        return args

    # -- saved settings ------------------------------------------------
    def to_dict(self) -> dict:
        return {"format": SETTINGS_FORMAT, "version": SETTINGS_VERSION, **asdict(self)}

    @classmethod
    def from_dict(cls, d: dict) -> "RunConfig":
        """Accepts saved settings files and breseqy_run.json run records."""
        if "config" in d and "argv" in d:  # a breseqy_run.json record
            d = d["config"]
        opts = dict(d.get("options") or {})
        # milestone-1 records stored a few options at top level
        for old, key in (("polymorphism", "polymorphism"), ("nanopore", "nanopore"),
                         ("limit_fold_coverage", "limit_fold_coverage")):
            if d.get(old) and key not in opts:
                opts[key] = d[old]
        return cls(
            references=list(d.get("references") or []),
            reads=list(d.get("reads") or []),
            output_dir=d.get("output_dir") or "",
            name=d.get("name") or "",
            threads=int(d.get("threads") or 1),
            options=opts,
        )


def _descendants(pid: int) -> list[int]:
    """All descendant PIDs of pid (bowtie2, samtools, R spawned by breseq)."""
    try:
        out = subprocess.run(["/bin/ps", "-A", "-o", "pid=,ppid="],
                             capture_output=True, text=True, timeout=5).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    children: dict[int, list[int]] = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 2:
            c, p = int(parts[0]), int(parts[1])
            children.setdefault(p, []).append(c)
    result, stack = [], [pid]
    while stack:
        for c in children.get(stack.pop(), []):
            result.append(c)
            stack.append(c)
    return result


class BreseqRun(QObject):
    """One breseq invocation. Emits output lines and stage progress."""

    output = Signal(str)               # one line of stdout/stderr
    stage_changed = Signal(str, int, int)  # stage name, index (1-based), total
    finished = Signal(int, str)        # exit code, status: ok | failed | cancelled

    def __init__(self, engine: Engine, config: RunConfig, parent=None):
        super().__init__(parent)
        self.engine = engine
        self.config = config
        self.proc = QProcess(self)
        self.proc.setProcessChannelMode(QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.finished.connect(self._done)
        self.proc.errorOccurred.connect(self._error)
        self._buf = ""
        self._cancelled = False
        self._stages_seen: list[str] = []
        self._started = 0.0
        self._log_fh = None
        self.keep_awake = False      # stop the Mac sleeping while breseq runs
        self._caffeinate = None
        self._lines: deque[str] = deque(maxlen=2000)   # this run's log (the file also holds earlier attempts)
        self.explanation: Explanation | None = None   # why it failed, in plain English
        self.proc.started.connect(self._on_started)

    # -- control -------------------------------------------------------
    def start(self) -> None:
        out = Path(self.config.output_dir)
        out.mkdir(parents=True, exist_ok=True)
        argv = self.config.argv(self.engine)
        self._write_run_record(argv, status="running")
        self._log_fh = open(out / "breseqy_run.log", "a", encoding="utf-8")
        env = QProcessEnvironment()
        for k, v in self.engine.environment().items():
            env.insert(k, v)
        self.proc.setProcessEnvironment(env)
        self.proc.setWorkingDirectory(str(out))
        self._started = time.time()
        self._emit("$ " + " ".join(_quote(a) for a in argv))
        self.proc.start(argv[0], argv[1:])

    def cancel(self) -> None:
        if self.proc.state() == QProcess.NotRunning:
            return
        self._cancelled = True
        self._emit("Stopping breseq…")
        pid = self.proc.processId()
        for child in reversed(_descendants(pid)):
            _kill(child, signal.SIGTERM)
        self.proc.terminate()
        QTimer.singleShot(5000, self._force_kill)

    def is_running(self) -> bool:
        return self.proc.state() != QProcess.NotRunning

    # -- internals -----------------------------------------------------
    def _on_started(self) -> None:
        if not self.keep_awake or sys.platform != "darwin" or not Path(CAFFEINATE).exists():
            return
        try:
            # -i: no idle sleep; -s: no system sleep on mains power; -w: stop when breseq's process ends,
            # so the Mac can sleep again even if breseqy itself crashes
            self._caffeinate = subprocess.Popen([CAFFEINATE, "-i", "-s", "-w", str(self.proc.processId())],
                                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                                stderr=subprocess.DEVNULL)
            self._emit("Keeping this Mac awake until breseq finishes.")
        except OSError as exc:
            self._emit(f"Couldn't keep the Mac awake ({exc}); turn off sleep in System Settings for long runs.")

    def _stop_caffeinate(self) -> None:
        if self._caffeinate and self._caffeinate.poll() is None:
            self._caffeinate.terminate()
        self._caffeinate = None

    def _force_kill(self) -> None:
        if self.proc.state() != QProcess.NotRunning:
            for child in _descendants(self.proc.processId()):
                _kill(child, signal.SIGKILL)
            self.proc.kill()

    def _read(self) -> None:
        self._buf += bytes(self.proc.readAllStandardOutput()).decode("utf-8", "replace")
        *lines, self._buf = self._buf.split("\n")
        for line in lines:
            self._handle_line(line.rstrip("\r"))

    def _handle_line(self, line: str) -> None:
        self._emit(line)
        if line.startswith(STAGE_PREFIX):
            stage = line[len(STAGE_PREFIX):].strip()
            if stage not in self._stages_seen:
                self._stages_seen.append(stage)
            idx = KNOWN_STAGES.index(stage) + 1 if stage in KNOWN_STAGES else len(self._stages_seen)
            self.stage_changed.emit(stage, idx, max(len(KNOWN_STAGES), idx))

    def _emit(self, line: str) -> None:
        self._lines.append(line)
        if self._log_fh:
            self._log_fh.write(line + "\n")
            self._log_fh.flush()
        self.output.emit(line)

    def _error(self, err) -> None:
        if err == QProcess.FailedToStart:
            self._emit(f"breseq could not be started: {self.proc.errorString()}")
            self._finish(-1, "failed")

    def _done(self, code: int, _status) -> None:
        if self._buf:
            self._handle_line(self._buf)
            self._buf = ""
        if self._cancelled:
            status = "cancelled"
        else:
            if _status == QProcess.CrashExit:
                self._emit("breseq was stopped by macOS (it crashed or was killed).")
            status = "ok" if code == 0 and _status != QProcess.CrashExit else "failed"
        self._finish(code, status)

    def _finish(self, code: int, status: str) -> None:
        self._stop_caffeinate()
        mins = (time.time() - self._started) / 60 if self._started else 0
        self._emit(f"breseq {status} (exit code {code}) after {mins:.1f} min")
        if status == "failed":
            self.explanation = explain_failure(self._lines)
            for line in self.explanation.log_lines():
                self._emit(line)
        self._write_run_record(self.config.argv(self.engine), status=status, exit_code=code,
                               failure=self.explanation)
        if self._log_fh:
            self._log_fh.close()
            self._log_fh = None
        self.finished.emit(code, status)

    def _write_run_record(self, argv, status, exit_code=None, failure: Explanation | None = None) -> None:
        rec = {
            "breseqy_version": __version__,
            "engine": str(self.engine.root),
            "engine_versions": self.engine.versions,
            "config": asdict(self.config),
            "argv": argv,
            "status": status,
            "exit_code": exit_code,
            "failure": {"kind": failure.key, "cause": failure.cause, "what_to_do": failure.fix} if failure else None,
            "updated": time.strftime("%Y-%m-%d %H:%M:%S"),
        }
        path = Path(self.config.output_dir) / "breseqy_run.json"
        path.write_text(json.dumps(rec, indent=2))


def _kill(pid: int, sig: int) -> None:
    try:
        os.kill(pid, sig)
    except (ProcessLookupError, PermissionError):
        pass


def _quote(arg: str) -> str:
    return f"'{arg}'" if (" " in arg or not arg) else arg
