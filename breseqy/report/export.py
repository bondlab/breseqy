"""Render report SVGs to PNG and PDF with Qt (no extra dependencies)."""
from __future__ import annotations

import os
import re

from PySide6.QtCore import QByteArray, QCoreApplication, QMarginsF, QObject, QRectF, QSizeF, Qt, QThread, Signal
from PySide6.QtGui import QGuiApplication, QImage, QPageSize, QPainter, QPdfWriter
from PySide6.QtSvg import QSvgRenderer

_app = None


def ensure_gui() -> None:
    """Qt needs a QGuiApplication for fonts; create an offscreen one for CLI use."""
    global _app
    if QGuiApplication.instance() is None:
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        _app = QGuiApplication([])


class _MainThreadRunner(QObject):
    """Runs drawing calls on the main (GUI) thread. Qt's fonts and PDF writer are only safe there; drawing
    from the report's background thread crashed breseqy on some Macs."""
    call = Signal(object)

    def __init__(self):
        super().__init__()
        self.call.connect(self._run, Qt.BlockingQueuedConnection)

    def _run(self, job: dict) -> None:
        try:
            job["result"] = job["fn"](*job["args"])
        except BaseException as exc:        # handed back to the calling thread
            job["error"] = exc


_runner: _MainThreadRunner | None = None


def install_main_thread_drawing() -> None:
    """Call once from the GUI thread when the app starts."""
    global _runner
    _runner = _MainThreadRunner()


def _on_main(fn, *args):
    app = QCoreApplication.instance()
    if _runner is None or app is None or QThread.currentThread() == app.thread():
        return fn(*args)                   # already on the main thread, or no app (command line)
    job = {"fn": fn, "args": args}
    _runner.call.emit(job)                 # waits until the main thread has drawn it
    if "error" in job:
        raise job["error"]
    return job.get("result")


def _size(svg: str) -> tuple[float, float]:
    m = re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', svg)
    return (float(m.group(1)), float(m.group(2))) if m else (960.0, 400.0)


def svg_to_png(svg: str, path: str, scale: float = 2.0) -> None:
    _on_main(_svg_to_png, svg, path, scale)


def svgs_to_pdf(svgs: list[str], path: str, title: str = "breseqy report") -> None:
    _on_main(_svgs_to_pdf, svgs, path, title)


def _svg_to_png(svg: str, path: str, scale: float = 2.0) -> None:
    ensure_gui()
    w, h = _size(svg)
    img = QImage(int(w * scale), int(h * scale), QImage.Format_ARGB32)
    img.fill(Qt.white)
    r = QSvgRenderer(QByteArray(svg.encode("utf-8")))
    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing)
    p.setRenderHint(QPainter.TextAntialiasing)
    r.render(p, QRectF(0, 0, w * scale, h * scale))
    p.end()
    if not img.save(path):
        raise OSError(f"couldn't save {path}")


def _svgs_to_pdf(svgs: list[str], path: str, title: str = "breseqy report") -> None:
    """One figure per page; each page sized to its figure (landscape-ish)."""
    ensure_gui()
    if not svgs:
        return
    writer = QPdfWriter(path)
    writer.setTitle(title)
    writer.setCreator("breseqy")
    writer.setResolution(144)
    writer.setPageMargins(QMarginsF(0, 0, 0, 0))
    painter = None
    for i, svg in enumerate(svgs):
        w, h = _size(svg)
        # 960 px wide figure -> 10 in page at 96 px/in
        writer.setPageSize(QPageSize(QSizeF(w / 96 * 25.4, h / 96 * 25.4), QPageSize.Millimeter))
        if painter is None:
            painter = QPainter(writer)
        elif not writer.newPage():
            break
        painter.setRenderHint(QPainter.Antialiasing)
        target = QRectF(0, 0, writer.width(), writer.height())
        QSvgRenderer(QByteArray(svg.encode("utf-8"))).render(painter, target)
    if painter:
        painter.end()
