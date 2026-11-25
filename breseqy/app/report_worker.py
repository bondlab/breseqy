"""Build the breseqy report off the UI thread."""
from __future__ import annotations

import traceback

from PySide6.QtCore import QObject, QThread, Signal

from breseqy.report.report import ReportError, build_report


class ReportWorker(QObject):
    progress = Signal(str, int, int)
    done = Signal(object)        # ReportResult
    failed = Signal(str)

    def __init__(self, run_dir: str, reference: str | None = None):
        super().__init__()
        self.run_dir = run_dir
        self.reference = reference

    def run(self) -> None:
        try:
            res = build_report(self.run_dir, self.reference,
                               progress=lambda m, i, n: self.progress.emit(m, i, n))
            self.done.emit(res)
        except ReportError as exc:
            self.failed.emit(str(exc))
        except Exception:  # keep the app alive; show details in the log
            self.failed.emit("The report couldn't be made:\n" + traceback.format_exc())


def start_report(parent, run_dir: str, reference: str | None, on_progress, on_done, on_failed) -> QThread:
    thread = QThread(parent)
    worker = ReportWorker(run_dir, reference)
    worker.moveToThread(thread)
    thread.started.connect(worker.run)
    worker.progress.connect(on_progress)
    worker.done.connect(on_done)
    worker.failed.connect(on_failed)
    worker.done.connect(thread.quit)
    worker.failed.connect(thread.quit)
    thread.finished.connect(worker.deleteLater)
    thread._worker = worker  # keep a reference
    thread.start()
    return thread
