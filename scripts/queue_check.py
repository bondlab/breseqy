"""Drive the real Queue tab offscreen: 3 synthetic samples -> queue -> auto comparison.

    python scripts/queue_check.py WORKDIR
Uses a temporary HOME so the user's real queue and caches are untouched."""
import os
import sys
import time
from pathlib import Path

work = Path(sys.argv[1]).absolute()
os.environ["HOME"] = str(work / "home")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["BRESEQY_SETTINGS"] = "breseqy-test"   # never touch the user's real preferences
(work / "home").mkdir(parents=True, exist_ok=True)

from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication, QMessageBox

from breseqy.selftest import make_test_data
import breseqy.app.main_window as mw
from breseqy.engine.locate import find_engine
from breseqy.engine.runner import RunConfig
from breseqy.report.proteins import InterProSettings

samples = {"A": [("SNP", 2420), ("DEL", 6910)], "B": [("SNP", 2420), ("SNP", 3800)],
           "C": [("SNP", 2420), ("DEL", 6910)]}
data = {k: make_test_data(work / "input" / k, mutations=m, prefix=k) for k, m in samples.items()}
ref = str(data["A"]["reference"])

app = QApplication(sys.argv)
QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)
mw.ask_interpro_once = lambda *a, **k: None
mw.MainWindow.interpro_settings = lambda self: InterProSettings(online=False)
w = mw.MainWindow(find_engine())
w.auto_open.setChecked(False)
from PySide6.QtGui import QDesktopServices
opened = []
QDesktopServices.openUrl = staticmethod(lambda u: opened.append(u.toLocalFile()) or True)
q = w.queue_tab
for k, d in data.items():
    cfg = RunConfig([ref], [str(p) for p in d["reads"]], str(work / "results" / k), k, 4)
    q.queue.add(cfg, k, batch="check batch", compare=True)
q.refresh()
t0 = time.time()
q._start()


def poll():
    statuses = [j.status for j in q.queue.jobs]
    if (all(s in ("done", "failed") for s in statuses) and opened) or time.time() - t0 > 600:
        print("statuses:", statuses, f"in {time.time() - t0:.0f}s")
        print("opened:", opened)
        print("summary:", q.summary.text())
        app.quit()
        return
    QTimer.singleShot(500, poll)


QTimer.singleShot(500, poll)
app.exec()
