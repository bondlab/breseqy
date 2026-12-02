"""Build the breseqy report off the UI thread."""
from __future__ import annotations

import os
import uuid
from pathlib import Path

import traceback

from PySide6.QtCore import QObject, Qt, QThread, Signal

from breseqy.report.report import ReportError, build_report


class ReportWorker(QObject):
    progress = Signal(object)    # (message, done, total)
    done = Signal(object)        # ReportResult
    failed = Signal(str)

    def __init__(self, run_dir: str, reference: str | None = None, interpro=None, save_unmapped: bool = True,
                 genetic_code: int | None = None, figures: bool = True):
        super().__init__()
        self.figures = figures
        self.genetic_code = genetic_code
        self.run_dir = run_dir
        self.reference = reference
        self.interpro = interpro
        self.save_unmapped = save_unmapped

    def run(self) -> None:
        try:
            res = build_report(self.run_dir, self.reference, interpro=self.interpro, png=self.figures, pdf=self.figures,
                               save_unmapped=self.save_unmapped, genetic_code=self.genetic_code,
                               progress=lambda m, i, n: self.progress.emit((m, i, n)))
            self.done.emit(res)
        except ReportError as exc:
            self.failed.emit(str(exc))
        except Exception:  # keep the app alive; show details in the log
            self.failed.emit("The report couldn't be made:\n" + traceback.format_exc())


class _Relay(QObject):
    """Lives on the main thread; worker signals are queued to it, so callbacks
    (including plain lambdas) always run on the main thread."""
    progress = Signal(object)
    done = Signal(object)
    failed = Signal(str)


def _wire(parent, worker, on_progress, on_done, on_failed, spread_progress: bool):
    relay = _Relay(parent)
    worker.progress.connect(relay.progress, Qt.QueuedConnection)
    worker.done.connect(relay.done, Qt.QueuedConnection)
    worker.failed.connect(relay.failed, Qt.QueuedConnection)
    if on_progress:
        relay.progress.connect((lambda a: on_progress(*a)) if spread_progress else on_progress)
    relay.done.connect(on_done)
    relay.failed.connect(on_failed)
    return relay


def marker_dir() -> Path:
    """Holds one file per report being made. A file still there when breseqy starts means it crashed while
    making that report (test settings get their own folder)."""
    name = os.environ.get("BRESEQY_SETTINGS", "breseqy")
    return Path.home() / "Library" / "breseqy" / ("reports_in_progress" + ("" if name == "breseqy" else f"-{name}"))


def crashed_reports() -> list[str]:
    """Results folders whose report was being made when breseqy last stopped unexpectedly (and clears them)."""
    d = marker_dir()
    out = []
    for f in sorted(d.glob("*.txt")) if d.is_dir() else []:
        try:
            out.append(f.read_text().strip())
            f.unlink()
        except OSError:
            pass
    return out


def start_report(parent, run_dir: str, reference: str | None, on_progress, on_done, on_failed,
                 interpro=None, save_unmapped: bool = True, genetic_code: int | None = None,
                 figures: bool = True) -> QThread:
    thread = QThread(parent)
    worker = ReportWorker(run_dir, reference, interpro, save_unmapped, genetic_code, figures)
    marker = None
    try:
        marker_dir().mkdir(parents=True, exist_ok=True)
        marker = marker_dir() / f"{uuid.uuid4().hex}.txt"
        marker.write_text(str(run_dir))
    except OSError:
        pass
    if marker:                                  # removed when the report finishes, whether it worked or not
        thread.finished.connect(lambda: marker.unlink(missing_ok=True))
    worker.moveToThread(thread)
    thread.started.connect(worker.run)
    thread._relay = _wire(parent, worker, lambda a: on_progress(*a), on_done, on_failed, False)
    worker.done.connect(thread.quit)
    worker.failed.connect(thread.quit)
    thread.finished.connect(worker.deleteLater)
    thread._worker = worker  # keep a reference
    thread.start()
    return thread


class FnWorker(QObject):
    """Run fn(progress) in a thread; progress(*args) is forwarded as a signal."""
    progress = Signal(object)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn):
        super().__init__()
        self.fn = fn

    def run(self) -> None:
        try:
            self.done.emit(self.fn(lambda *a: self.progress.emit(a)))
        except Exception:
            self.failed.emit(traceback.format_exc())


def run_in_thread(parent, fn, on_done, on_failed, on_progress=None) -> QThread:
    thread = QThread(parent)
    worker = FnWorker(fn)
    worker.moveToThread(thread)
    thread.started.connect(worker.run)
    thread._relay = _wire(parent, worker, on_progress, on_done, on_failed, True)
    worker.done.connect(thread.quit)
    worker.failed.connect(thread.quit)
    thread.finished.connect(worker.deleteLater)
    thread._worker = worker
    thread.start()
    return thread
