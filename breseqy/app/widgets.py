"""Small reusable widgets."""
from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPalette
from PySide6.QtWidgets import (
    QApplication, QFileDialog, QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem,
    QPushButton, QVBoxLayout, QWidget,
)


def is_dark() -> bool:
    app = QApplication.instance()
    return bool(app) and app.palette().color(QPalette.Window).lightness() < 128


def help_style() -> str:
    """Style for explanatory text. palette(mid) is nearly invisible on macOS's dark grey windows,
    so dark mode uses white."""
    return "color: #ffffff;" if is_dark() else "color: #555555;"


class StatusDot(QLabel):
    """A coloured dot with a tooltip: ok (green), fail (red), checking (amber), off (grey)."""

    COLORS = {"ok": "#2e9e44", "fail": "#d0312d", "checking": "#e0a100", "off": "#8a8f98"}

    def __init__(self, parent=None):
        super().__init__("●", parent)
        self.state = "off"
        self.set_state("off", "Not checked yet.")

    def set_state(self, state: str, tip: str) -> None:
        self.state = state
        self.setStyleSheet(f"color: {self.COLORS[state]}; font-size: 16px;")
        self.setToolTip(tip)


class FileList(QWidget):
    """A list of files that accepts drag-and-drop plus Add/Remove buttons."""

    changed = Signal()

    def __init__(self, title: str, name_filter: str, placeholder: str, rows: int = 3, parent=None):
        super().__init__(parent)
        self._title = title
        self._filter = name_filter
        self.list = QListWidget()
        self.list.setSelectionMode(QListWidget.ExtendedSelection)
        self.list.setAcceptDrops(False)  # drops handled by this widget
        self.list.setFixedHeight(10 + 19 * rows)
        self.list.setToolTip(placeholder)
        self.setAcceptDrops(True)

        add = QPushButton("Add…")
        add.clicked.connect(self._browse)
        remove = QPushButton("Remove")
        remove.setToolTip("Take the selected files off this list (the files themselves aren't deleted)")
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

    def replace_path(self, old: str, new: str) -> None:
        """Swap one file for another in place (keeps the order)."""
        for i in range(self.list.count()):
            item = self.list.item(i)
            if item.data(Qt.UserRole) == old:
                item.setData(Qt.UserRole, new)
                item.setText(Path(new).name)
                item.setToolTip(new)
        self.changed.emit()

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


def open_path(path) -> bool:
    """Open a file or folder the way Finder would. macOS's own `open` runs in its own process, so a problem with
    the browser can't take breseqy down (Qt's openUrl crashed on some Macs); Qt is the fallback."""
    import subprocess
    import sys
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices
    path = str(path)
    if sys.platform == "darwin":
        try:
            subprocess.Popen(["/usr/bin/open", path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return True
        except OSError:
            pass
    return QDesktopServices.openUrl(QUrl.fromLocalFile(path))
