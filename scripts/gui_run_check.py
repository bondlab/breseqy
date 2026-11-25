"""Drive the real MainWindow offscreen: fill the form, press Run, wait, then
save settings and load them into a fresh window. Usage: gui_run_check.py OUTDIR"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["BRESEQY_SETTINGS"] = "breseqy-test"   # never touch the user's real preferences
from PySide6.QtCore import QSettings, QTimer
from PySide6.QtWidgets import QApplication, QMessageBox

from breseqy.app.main_window import MainWindow
from breseqy.engine.locate import find_engine

out = Path(sys.argv[1]).absolute()
D = "/Users/daniel/Projects/Emily_mutants"
_t = QSettings("breseqy", "breseqy-test")
_t.clear()
_t.setValue("interpro_asked", True)    # answer the one-time InterPro question (offline)
_t.setValue("interpro_online", False)
app = QApplication(sys.argv)
QMessageBox.question = staticmethod(lambda *a, **k: print("DIALOG:", a[2][:200]) or QMessageBox.Yes)
QMessageBox.warning = staticmethod(lambda *a, **k: print("WARNING DIALOG:", a[2][:300]))
eng = find_engine()
w = MainWindow(eng)
w.auto_open.setChecked(False)
w.refs.add_paths([f"{D}/NZ_CP026606.gbk"])
w.reads.add_paths([f"{D}/EHH_25_S72_R1_001.fastq.gz", f"{D}/EHH_25_S72_R2_001.fastq.gz"])
w.output.set_path(str(out))
w.threads.setValue(8)
w.basic.fields["polymorphism"].set_value(True)
w.basic.fields["limit_fold_coverage"].set_value(10)
form = dict((g.id, f) for g, f in w.advanced.forms)
form["polymorphism"].fields["polymorphism_minimum_variant_coverage"].set_value(4)
form["output"].fields["brief_html_output"].set_value(True)
print("CMD:", w.command.toPlainText())
stages = []
result = {}


def started():
    w.run.stage_changed.connect(lambda n, i, t: stages.append(f"{i}/{t}"))
    w.run.finished.connect(lambda c, s: (result.update(code=c, status=s), QTimer.singleShot(300, after)))


def after():
    print("RESULT:", result, "stages:", stages[0], "...", stages[-1], "| label:", w.stage.text())
    print("open button enabled:", w.open_btn.isEnabled())
    print("log head:", w.log.toPlainText().splitlines()[:3])
    settings = out.parent / "check.breseqy.json"
    settings.write_text(json.dumps(w._config().to_dict(), indent=2))
    w2 = MainWindow(eng)  # fresh window: restores last options (no files)
    print("restored options (no files):", w2._options(), "| refs:", w2.refs.paths())
    w2.load_settings(str(settings))
    print("loaded == original:", w2._config() == w._config())
    w3 = MainWindow(eng)
    w3.load_settings(str(out / "breseqy_run.json"))
    print("from run record == original:", w3._config() == w._config())
    app.quit()


w.run_btn.clicked.connect(lambda: QTimer.singleShot(0, started))
w.run_btn.click()
app.exec()
sys.exit(0 if result.get("status") == "ok" else 1)
