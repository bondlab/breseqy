# PyInstaller spec for breseqy.app (run via packaging/make_app.sh)
# -*- mode: python -*-
import json
from pathlib import Path

ROOT = Path(SPECPATH).parent
BUILD = ROOT / "build"
version = {}
exec((ROOT / "breseqy" / "__init__.py").read_text(), version)
engine = json.loads((BUILD / "engine.json").read_text())

a = Analysis(
    [str(ROOT / "packaging" / "launcher.py")],
    pathex=[str(ROOT)],
    datas=[
        (str(ROOT / "breseqy" / "options_schema.yaml"), "breseqy"),
        (str(ROOT / "breseqy" / "report" / "templates"), "breseqy/report/templates"),
        (str(BUILD / "engine.tar.gz"), "."),
        (str(BUILD / "engine.json"), "."),
        (str(ROOT / "breseqy" / "docs"), "breseqy/docs"),
        (str(BUILD / "licenses"), "licenses"),
    ],
    hiddenimports=["PySide6.QtSvg", "Bio.SeqIO.InsdcIO", "Bio.GenBank"],
    excludes=["tkinter", "matplotlib", "IPython", "pytest", "PyInstaller",
              "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.Qt3DCore",
              "PySide6.QtQuick", "PySide6.QtQml", "PySide6.QtMultimedia", "PySide6.QtCharts",
              "PySide6.QtDataVisualization", "PySide6.QtBluetooth", "PySide6.QtPositioning"],
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="breseqy", console=False,
          argv_emulation=False, target_arch="arm64", codesign_identity=None)
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name="breseqy")
app = BUNDLE(
    coll,
    name="breseqy.app",
    icon=str(BUILD / "breseqy.icns") if (BUILD / "breseqy.icns").exists() else None,
    bundle_identifier="org.breseqy.app",
    version=version["__version__"],
    info_plist={
        "CFBundleName": "breseqy",
        "CFBundleDisplayName": "breseqy",
        "CFBundleShortVersionString": version["__version__"],
        "CFBundleVersion": version["__version__"],
        "LSMinimumSystemVersion": "13.0",
        "NSHighResolutionCapable": True,
        "NSHumanReadableCopyright": "breseqy is GPL-3.0-or-later. Bundles breseq "
                                    f"{engine['versions'].get('breseq', '')} (Barrick lab, GPL).",
        "LSApplicationCategoryType": "public.app-category.education",
    },
)
