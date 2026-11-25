"""Headless check of BreseqRun: python scripts/smoke_run.py OUT REF READS... [--cancel-after N]

Runs breseq through the same QProcess runner the GUI uses. With --cancel-after,
cancels once the Nth stage starts and then checks no child processes survive.
"""
import argparse
import sys
import time

from PySide6.QtCore import QCoreApplication, QTimer

from breseqy.engine.locate import find_engine
from breseqy.engine.runner import BreseqRun, RunConfig, _descendants

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("ref")
ap.add_argument("reads", nargs="+")
ap.add_argument("-l", type=int, default=10)
ap.add_argument("-j", type=int, default=4)
ap.add_argument("--cancel-after", type=int, default=0)
a = ap.parse_args()

app = QCoreApplication(sys.argv)
eng = find_engine()
print("engine", eng.root, eng.probe_versions(), flush=True)
run = BreseqRun(eng, RunConfig([a.ref], a.reads, a.out, name="smoke", threads=a.j,
                               options={"limit_fold_coverage": a.l}))
result = {}
pid_box = {}


def on_stage(name, idx, total):
    print(f"STAGE {idx}/{total}: {name}", flush=True)
    if a.cancel_after and idx >= a.cancel_after and "pid" not in pid_box:
        pid_box["pid"] = run.proc.processId()
        QTimer.singleShot(1500, run.cancel)


def on_done(code, status):
    result.update(code=code, status=status)
    QTimer.singleShot(500, app.quit)


run.stage_changed.connect(on_stage)
run.finished.connect(on_done)
run.output.connect(lambda line: None)
run.start()
app.exec()
print("RESULT", result, flush=True)
if a.cancel_after:
    time.sleep(1)
    left = _descendants(pid_box.get("pid", -1))
    print("orphans:", left)
    sys.exit(0 if result.get("status") == "cancelled" and not left else 1)
sys.exit(0 if result.get("status") == "ok" else 1)
