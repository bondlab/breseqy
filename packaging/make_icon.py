"""Draw the breseqy app icon and build build/breseqy.icns.

    python packaging/make_icon.py [--png path]

Gene arrows on a blue tile with one red mutation lollipop, matching the
report's visual language. Rendered with Qt at 1024 px, then iconutil.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import (QBrush, QColor, QGuiApplication, QImage, QLinearGradient, QPainter, QPainterPath,
                           QPen, QPolygonF)

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"


def arrow(x1, x2, y, h, head, forward=True) -> QPolygonF:
    if forward:
        pts = [(x1, y), (x2 - head, y), (x2, y + h / 2), (x2 - head, y + h), (x1, y + h)]
    else:
        pts = [(x1 + head, y), (x2, y), (x2, y + h), (x1 + head, y + h), (x1, y + h / 2)]
    return QPolygonF([QPointF(a, b) for a, b in pts])


def draw(size: int = 1024) -> QImage:
    img = QImage(size, size, QImage.Format_ARGB32)
    img.fill(Qt.transparent)
    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing)
    s = size / 1024
    p.scale(s, s)
    # macOS-style rounded tile (824 px body inside the 1024 canvas)
    tile = QRectF(100, 100, 824, 824)
    g = QLinearGradient(0, 100, 0, 924)
    g.setColorAt(0, QColor("#2f5d9a"))
    g.setColorAt(1, QColor("#16335c"))
    path = QPainterPath()
    path.addRoundedRect(tile, 185, 185)
    p.fillPath(path, QBrush(g))
    # genome line
    p.setPen(QPen(QColor(255, 255, 255, 90), 10, Qt.SolidLine, Qt.RoundCap))
    p.drawLine(QPointF(175, 610), QPointF(849, 610))
    # genes: two neighbours and the hit gene (brighter)
    p.setPen(Qt.NoPen)
    p.setBrush(QColor("#9fc0e8"))
    p.drawPolygon(arrow(180, 380, 560, 100, 50, True))
    p.drawPolygon(arrow(650, 845, 560, 100, 50, False))
    p.setBrush(QColor("#ffffff"))
    p.drawPolygon(arrow(400, 630, 560, 100, 55, True))
    # mutation lollipop on the hit gene
    p.setPen(QPen(QColor("#e8473e"), 22, Qt.SolidLine, Qt.RoundCap))
    p.drawLine(QPointF(500, 540), QPointF(500, 330))
    p.setPen(QPen(QColor("#ffffff"), 14))
    p.setBrush(QColor("#e8473e"))
    p.drawEllipse(QPointF(500, 290), 78, 78)
    # protein bar underneath, truncated after the mutation
    p.setPen(Qt.NoPen)
    p.setBrush(QColor("#ffffff"))
    p.drawRoundedRect(QRectF(260, 740, 240, 44), 18, 18)
    p.setPen(QPen(QColor(255, 255, 255, 140), 8, Qt.DashLine))
    p.setBrush(Qt.NoBrush)
    p.drawRoundedRect(QRectF(500, 740, 270, 44), 18, 18)
    p.end()
    return img


def main() -> int:
    app = QGuiApplication.instance() or QGuiApplication(sys.argv)  # noqa: F841 (fonts/painting)
    BUILD.mkdir(exist_ok=True)
    base = draw(1024)
    if "--png" in sys.argv:
        base.save(sys.argv[sys.argv.index("--png") + 1])
    iconset = BUILD / "breseqy.iconset"
    if iconset.exists():
        shutil.rmtree(iconset)
    iconset.mkdir()
    for pt in (16, 32, 128, 256, 512):
        for scale in (1, 2):
            px = pt * scale
            name = f"icon_{pt}x{pt}{'@2x' if scale == 2 else ''}.png"
            draw(px).save(str(iconset / name))
    subprocess.run(["iconutil", "-c", "icns", str(iconset), "-o", str(BUILD / "breseqy.icns")], check=True)
    shutil.rmtree(iconset)
    print("wrote", BUILD / "breseqy.icns")
    return 0


if __name__ == "__main__":
    sys.exit(main())
