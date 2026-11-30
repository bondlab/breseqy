"""Widgets generated from options_schema.yaml."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QScrollArea, QTabWidget, QVBoxLayout, QWidget,
)

from breseqy.app.widgets import FileList, help_style
from breseqy.engine.schema import EMPTY_TOKEN, Group, Option, Schema


class OptionField(QWidget):
    """One editable option. value() returns None when left at breseq's default."""

    changed = Signal()

    def __init__(self, opt: Option, parent=None):
        super().__init__(parent)
        self.opt = opt
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        tip = f"{opt.help}\n\n" + (f"breseq flag: {opt.flag}" if opt.flag else "breseqy setting (not passed to breseq)")
        self.setToolTip(tip)
        t = opt.type
        if t == "bool":
            self.w = QCheckBox(opt.label)
            self.w.toggled.connect(self.changed)
        elif t == "choice":
            self.w = QComboBox()
            self.w.addItem(f"{str(opt.default or 'automatic').capitalize()} (default)", None)
            for c in opt.choices:
                self.w.addItem(c, c)
            self.w.currentIndexChanged.connect(self.changed)
        elif t == "files":
            self.w = FileList(opt.label, opt.filter, "Drag files here (optional)", rows=2)
            self.w.changed.connect(self.changed)
        elif t == "file":
            self.w = QLineEdit()
            self.w.setPlaceholderText("none (optional)")
            self.w.textChanged.connect(self.changed)
            browse = QPushButton("Choose…")
            browse.clicked.connect(self._browse)
            lay.addWidget(self.w, 1)
            lay.addWidget(browse)
            return
        else:  # int, float, text
            self.w = QLineEdit()
            self.w.textChanged.connect(self.changed)
            if t == "text":
                self.w.setMinimumWidth(360)
            else:
                self.w.setMaximumWidth(160)
            self.set_mode(False)
        self.w.setToolTip(tip)
        lay.addWidget(self.w, 1 if t in ("text", "files") else 0)
        if t not in ("text", "files", "bool"):
            lay.addStretch()

    def set_mode(self, polymorphism: bool) -> None:
        if self.opt.type in ("int", "float", "text"):
            d = self.opt.default_text(polymorphism)
            self.w.setPlaceholderText(f"default: {d}" if d else "default")

    def _browse(self) -> None:
        f, _ = QFileDialog.getOpenFileName(self, self.opt.label, str(Path.home()), self.opt.filter)
        if f:
            self.w.setText(f)

    def value(self) -> Any:
        t = self.opt.type
        if t == "bool":
            return True if self.w.isChecked() else None
        if t == "choice":
            return self.w.currentData()
        if t == "files":
            return self.w.paths() or None
        text = self.w.text().strip()
        if not text:
            return None
        if t == "int":
            try:
                return int(text)
            except ValueError:
                return text  # schema.check reports it
        if t == "float":
            try:
                return float(text)
            except ValueError:
                return text
        return text

    def set_value(self, v: Any) -> None:
        t = self.opt.type
        if t == "bool":
            self.w.setChecked(bool(v))
        elif t == "choice":
            i = self.w.findData(v)
            self.w.setCurrentIndex(max(i, 0))
        elif t == "files":
            self.w.list.clear()
            self.w._refresh_placeholder()
            if v:
                self.w.add_paths(v)
        else:
            self.w.setText("" if v is None else (EMPTY_TOKEN if v == "" else f"{v:g}" if isinstance(v, float) else str(v)))

    def is_set(self) -> bool:
        return self.value() is not None


class OptionsForm(QWidget):
    """A form of OptionFields (checkboxes spanning the label column)."""

    changed = Signal()

    def __init__(self, options: list[Option], note: str = "", parent=None):
        super().__init__(parent)
        self.fields: dict[str, OptionField] = {}
        outer = QVBoxLayout(self)
        if note:
            lbl = QLabel(note)
            lbl.setWordWrap(True)
            lbl.setStyleSheet(help_style())
            outer.addWidget(lbl)
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.ExpandingFieldsGrow)
        form.setLabelAlignment(Qt.AlignRight)
        for opt in options:
            f = OptionField(opt)
            f.changed.connect(self.changed)
            self.fields[opt.key] = f
            if opt.type == "bool":
                form.addRow("", f)
            else:
                label = QLabel(opt.label + ":")
                label.setToolTip(f.toolTip())
                label.setWordWrap(True)
                label.setMinimumWidth(250)
                label.setMaximumWidth(330)
                form.addRow(label, f)
        outer.addLayout(form)
        outer.addStretch()

    def values(self) -> dict[str, Any]:
        return {k: f.value() for k, f in self.fields.items() if f.is_set()}

    def set_values(self, values: dict[str, Any]) -> None:
        for k, f in self.fields.items():
            f.set_value(values.get(k))

    def set_mode(self, polymorphism: bool) -> None:
        for f in self.fields.values():
            f.set_mode(polymorphism)

    def any_set(self) -> bool:
        return any(f.is_set() for f in self.fields.values())


class AdvancedOptions(QTabWidget):
    """One tab per schema group; tab titles get a dot when something is changed."""

    changed = Signal()

    def __init__(self, groups: list[Group], parent=None):
        super().__init__(parent)
        self.setDocumentMode(True)
        self.setUsesScrollButtons(True)
        self.forms: list[tuple[Group, OptionsForm]] = []
        for g in groups:
            form = OptionsForm(g.options, g.note)
            form.changed.connect(self._refresh_titles)
            form.changed.connect(self.changed)
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setWidget(form)
            scroll.setFrameShape(QScrollArea.NoFrame)
            self.addTab(scroll, g.title)
            self.forms.append((g, form))

    def _refresh_titles(self) -> None:
        for i, (g, form) in enumerate(self.forms):
            self.setTabText(i, f"{g.title} •" if form.any_set() else g.title)

    def values(self) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for _, form in self.forms:
            out.update(form.values())
        return out

    def set_values(self, values: dict[str, Any]) -> None:
        for _, form in self.forms:
            form.set_values(values)
        self._refresh_titles()

    def set_mode(self, polymorphism: bool) -> None:
        for _, form in self.forms:
            form.set_mode(polymorphism)

    def changed_count(self) -> int:
        return len(self.values())


def build_forms(schema: Schema) -> tuple[OptionsForm, AdvancedOptions]:
    return OptionsForm(schema.basic_options()), AdvancedOptions(schema.advanced_groups())
