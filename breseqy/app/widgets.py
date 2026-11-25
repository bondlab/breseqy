"""Small reusable widgets."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QFileDialog, QHBoxLayout, QLineEdit, QListWidget, QListWidgetItem,
    QPushButton, QVBoxLayout, QWidget,
)


class FileList(QWidget):
    """A list of files that accepts drag-and-drop plus Add/Remove buttons."""

    changed = Signal()

    def __init__(self, title: str, name_filter: str, placeholder: str, parent=None):
        super().__init__(parent)
        self._title = title
        self._filter = name_filter
        self.list = QListWidget()
        self.list.setSelectionMode(QListWidget.ExtendedSelection)
        self.list.setAcceptDrops(False)  # drops handled by this widget
        self.list.setMinimumHeight(60)
        self.list.setMaximumHeight(96)
        self.list.setToolTip(placeholder)
        self.setAcceptDrops(True)

        add = QPushButton("Add…")
        add.clicked.connect(self._browse)
        remove = QPushButton("Remove")
        remove.clicked.connect(self._remove_selected)

        buttons = QVBoxLayout()
        buttons.addWidget(add)
        buttons.addWidget(remove)
        buttons.addStretch()

        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.list, 1)
        row.addLayout(buttons)
        self._placeholder(placeholder)

    def _placeholder(self, text: str) -> None:
        self._ph_text = text
        self._refresh_placeholder()

    def _refresh_placeholder(self) -> None:
        if self.list.count() == 0:
            item = QListWidgetItem(self._ph_text)
            item.setFlags(Qt.NoItemFlags)
            item.setData(Qt.UserRole, None)
            self.list.addItem(item)

    def paths(self) -> list[str]:
        out = []
        for i in range(self.list.count()):
            p = self.list.item(i).data(Qt.UserRole)
            if p:
                out.append(p)
        return out

    def add_paths(self, paths) -> None:
        existing = set(self.paths())
        if not existing:
            self.list.clear()  # drop the placeholder
        for p in paths:
            p = str(Path(p).expanduser().resolve())
            if p in existing or not Path(p).is_file():
                continue
            item = QListWidgetItem(Path(p).name)
            item.setToolTip(p)
            item.setData(Qt.UserRole, p)
            self.list.addItem(item)
            existing.add(p)
        self._refresh_placeholder()
        self.changed.emit()

    def _browse(self) -> None:
        files, _ = QFileDialog.getOpenFileNames(self, self._title, str(Path.home()), self._filter)
        if files:
            self.add_paths(files)

    def _remove_selected(self) -> None:
        for item in self.list.selectedItems():
            if item.data(Qt.UserRole):
                self.list.takeItem(self.list.row(item))
        self._refresh_placeholder()
        self.changed.emit()

    # drag and drop
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        self.add_paths(u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile())


class FolderPicker(QWidget):
    changed = Signal()

    def __init__(self, title: str, parent=None):
        super().__init__(parent)
        self._title = title
        self.edit = QLineEdit()
        self.edit.textChanged.connect(self.changed)
        browse = QPushButton("Choose…")
        browse.clicked.connect(self._browse)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.edit, 1)
        row.addWidget(browse)

    def path(self) -> str:
        return self.edit.text().strip()

    def set_path(self, p: str) -> None:
        self.edit.setText(p)

    def _browse(self) -> None:
        start = self.path() or str(Path.home())
        d = QFileDialog.getExistingDirectory(self, self._title, start)
        if d:
            self.edit.setText(d)
