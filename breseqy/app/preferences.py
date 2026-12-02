"""Preferences window and the InterPro opt-in."""
from __future__ import annotations

import re
import shutil

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import (
    QCheckBox, QDialog, QDialogButtonBox, QFormLayout, QGroupBox, QLabel, QLineEdit,
    QMessageBox, QPushButton, QSpinBox, QVBoxLayout, QWidget,
)

from breseqy.app.widgets import help_style
from breseqy.report.interpro import CACHE_DIR
from breseqy.report.proteins import InterProSettings

EXPLAIN_LOOKUP = (
    "breseqy can look up domains, signal peptides and transmembrane helices for the proteins "
    "your mutations affect, using InterPro at EMBL-EBI. Only a checksum (MD5) of each affected "
    "protein is sent, not your data. Results are saved on this Mac, so each protein is looked up once."
)
EXPLAIN_EMAIL = (
    "Proteins InterPro hasn't seen yet can be analysed with InterProScan, which sends the protein "
    "sequence to EBI and takes 1–5 minutes per protein. EBI requires a valid email address for this "
    "(it is only used by EBI to contact you about problems). Leave empty to skip these proteins."
)
EMAIL_RE = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")


def load_interpro(prefs: QSettings) -> InterProSettings:
    return InterProSettings(
        online=prefs.value("interpro_online", False, type=bool),
        email=prefs.value("interpro_email", "", type=str),
        max_wait=60 * prefs.value("interpro_max_wait_min", 10, type=int),
    )


def ask_interpro_once(parent: QWidget, prefs: QSettings) -> None:
    """First report: ask whether to use InterPro online (asked only once)."""
    if prefs.value("interpro_asked", False, type=bool):
        return
    box = QMessageBox(parent)
    box.setWindowTitle("Look up protein domains online?")
    box.setText("Show protein domains in the report?")
    box.setInformativeText(EXPLAIN_LOOKUP + "\n\nYou can change this later in Preferences.")
    yes = box.addButton("Look up online", QMessageBox.AcceptRole)
    box.addButton("Not now", QMessageBox.RejectRole)
    box.exec()
    prefs.setValue("interpro_online", box.clickedButton() is yes)
    prefs.setValue("interpro_asked", True)


class PreferencesDialog(QDialog):
    def __init__(self, prefs: QSettings, parent=None):
        super().__init__(parent)
        self.prefs = prefs
        self.setWindowTitle("breseqy Preferences")
        self.setMinimumWidth(560)
        s = load_interpro(prefs)

        self.online = QCheckBox("Look up protein domains online (InterPro, EMBL-EBI)")
        self.online.setChecked(s.online)
        self.online.setToolTip("When on, reports show protein domains, signal peptides and transmembrane "
                               "helices from InterPro. Only checksums of affected proteins are sent")
        lookup_help = QLabel(EXPLAIN_LOOKUP)
        lookup_help.setWordWrap(True)
        lookup_help.setStyleSheet(help_style())

        self.email = QLineEdit(s.email)
        self.email.setPlaceholderText("you@university.edu (optional)")
        email_help = QLabel(EXPLAIN_EMAIL)
        email_help.setWordWrap(True)
        email_help.setStyleSheet(help_style())
        self.wait = QSpinBox()
        self.wait.setRange(1, 120)
        self.wait.setValue(int(s.max_wait // 60))
        self.wait.setSuffix(" minutes")

        clear = QPushButton("Clear saved protein lookups")
        clear.setToolTip("Forget the protein domains saved on this Mac, so the next report looks them "
                         "up again (use this if InterPro has been updated)")
        clear.clicked.connect(self._clear_cache)
        n = len(list(CACHE_DIR.glob("*.json"))) if CACHE_DIR.exists() else 0
        self.cache_label = QLabel(f"{n} protein(s) saved in {CACHE_DIR}")
        self.cache_label.setStyleSheet(help_style())

        box = QGroupBox("Protein domains")
        form = QFormLayout(box)
        form.addRow(self.online)
        form.addRow(lookup_help)
        form.addRow("Email for InterProScan:", self.email)
        form.addRow(email_help)
        form.addRow("Wait for InterProScan up to:", self.wait)
        form.addRow(clear)
        form.addRow(self.cache_label)
        self.online.toggled.connect(self._sync)
        self._sync(s.online)

        self.figures = QCheckBox("Save PNG and PDF copies of the report's figures")
        self.figures.setChecked(prefs.value("report_figures", True, type=bool))
        self.figures.setToolTip("Turn off if breseqy crashes while making reports on this computer: figures are "
                                "then SVG only (they look the same in the browser).")
        rbox = QGroupBox("Reports")
        QVBoxLayout(rbox).addWidget(self.figures)

        buttons = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self._save)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(box)
        lay.addWidget(rbox)
        lay.addWidget(buttons)

    def _sync(self, on: bool) -> None:
        for w in (self.email, self.wait):
            w.setEnabled(on)

    def _clear_cache(self) -> None:
        if CACHE_DIR.exists():
            shutil.rmtree(CACHE_DIR)
        self.cache_label.setText("Saved protein lookups cleared.")

    def _save(self) -> None:
        email = self.email.text().strip()
        if email and not EMAIL_RE.match(email):
            QMessageBox.warning(self, "Check the email address", f"“{email}” doesn't look like an email address.")
            return
        self.prefs.setValue("report_figures", self.figures.isChecked())
        self.prefs.setValue("interpro_online", self.online.isChecked())
        self.prefs.setValue("interpro_email", email)
        self.prefs.setValue("interpro_max_wait_min", self.wait.value())
        self.prefs.setValue("interpro_asked", True)
        self.accept()
