"""Gather license texts for everything bundled in breseqy.app.

    python packaging/collect_licenses.py

Reads conda-meta of the engine (./.engine) and of the app's Python environment,
copies each package's license files from the conda package cache into
build/licenses/<package>/, and writes build/licenses/THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build" / "licenses"
ENVS = {"breseq engine (breseq, bowtie2, R and their libraries)": ROOT / ".engine",
        "breseqy app (Python, Qt and libraries)": Path(sys.prefix)}
SKIP_APP = {"pytest", "pyinstaller", "pyinstaller-hooks-contrib", "conda-pack", "matplotlib-base", "matplotlib",
            "pip", "setuptools", "wheel", "pluggy", "iniconfig", "packaging", "altgraph", "macholib"}
HOMEPAGES = {"breseq": "https://github.com/barricklab/breseq", "bowtie2": "https://github.com/BenLangmead/bowtie2",
             "r-base": "https://www.r-project.org", "python": "https://www.python.org",
             "pyside6": "https://code.qt.io/cgit/pyside/pyside-setup.git", "qt6-main": "https://code.qt.io",
             "biopython": "https://github.com/biopython/biopython", "perl": "https://www.perl.org"}


def main() -> int:
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    lines = ["# Third-party software in breseqy.app", "",
             "breseqy is free software under the GNU General Public License v3.0 or later (see LICENSE).",
             "It bundles the programs and libraries below, each under its own license. breseq, bowtie2",
             "and R are run as separate programs. Full license texts are in the folders next to this file;",
             "source code for each package is available from its project page or from conda-forge /",
             "bioconda (https://github.com/conda-forge, https://github.com/bioconda/bioconda-recipes).", ""]
    seen = set()
    for title, prefix in ENVS.items():
        meta = sorted((prefix / "conda-meta").glob("*.json"))
        if not meta:
            print(f"no conda-meta in {prefix}", file=sys.stderr)
            return 1
        lines += [f"## {title}", "", "| Package | Version | License | Source |", "|---|---|---|---|"]
        for m in meta:
            d = json.loads(m.read_text())
            name, ver = d["name"], d["version"]
            if "app" in title and name in SKIP_APP:
                continue
            if (name, ver) in seen:
                continue
            seen.add((name, ver))
            pkg_dir = Path(d.get("extracted_package_dir") or "")
            lic_dir = pkg_dir / "info" / "licenses"
            copied = 0
            if lic_dir.is_dir():
                dest = OUT / f"{name}-{ver}"
                shutil.copytree(lic_dir, dest, dirs_exist_ok=True)
                copied = sum(1 for _ in dest.rglob("*") if _.is_file())
            src = HOMEPAGES.get(name) or d.get("url", "").rsplit("/", 1)[0] or ""
            lines.append(f"| {name} | {ver} | {d.get('license', 'see folder')} | {src} |"
                         + ("" if copied else " <!-- no license file in package -->"))
        lines.append("")
    (OUT / "THIRD_PARTY_NOTICES.md").write_text("\n".join(lines) + "\n")
    shutil.copy(ROOT / "LICENSE", OUT / "breseqy-LICENSE.txt")
    n = sum(1 for _ in OUT.iterdir())
    print(f"collected licenses for {len(seen)} packages into {OUT} ({n} entries)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
