"""Make build/engine.tar.gz: a relocatable, trimmed copy of ./.engine.

    python packaging/build_engine_archive.py

conda-pack records every hard-coded prefix so that `conda-unpack` can rewrite
them once the archive is extracted at its final location (the app does this on
first launch). We then drop what breseq never uses: the compiler toolchain
that r-base depends on (LLVM/clang/gcc, ~400 MB), headers, docs and locales.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENGINE = ROOT / ".engine"
BUILD = ROOT / "build"
STAGE = BUILD / "engine_stage"
ARCHIVE = BUILD / "engine.tar.gz"

# relative to the engine root; globs allowed
TRIM = [
    "include", "libexec/gcc", "share/doc", "share/man", "share/info", "share/gtk-doc", "share/gir-1.0",
    "share/locale", "lib/clang", "lib/gcc", "lib/libLLVM*.dylib", "lib/libclang*.dylib", "lib/libLTO*.dylib",
    "lib/*.a", "lib/cmake", "lib/pkgconfig", "lib/R/library/*/doc", "lib/R/library/*/html",
    "lib/R/library/*/tests", "lib/R/library/translations", "lib/R/library/tcltk", "lib/R/doc",
    "lib/python3*/test", "lib/python3*/idlelib", "lib/python3*/tkinter", "lib/python3*/ensurepip",
    "lib/python3*/site-packages/pip", "bin/*-clang*", "bin/*-gcc*", "bin/*-g++*", "bin/*-gfortran*",
    "bin/clang*", "bin/llvm-*", "bin/lld*", "bin/ld64*", "bin/*-ld", "bin/*-ar", "bin/*-nm", "bin/*-strip",
    "bin/*-ranlib", "bin/*-otool", "bin/*-install_name_tool", "bin/*-lipo", "bin/*-libtool",
]
# never delete these, whatever the globs say
KEEP = {"bin/breseq", "bin/gdtools", "bin/bowtie2", "bin/bowtie2-build", "bin/bowtie2-align-s",
        "bin/bowtie2-build-s", "bin/R", "bin/Rscript", "bin/perl", "bin/python", "bin/python3",
        "lib/libomp.dylib", "bin/conda-unpack"}


def run(cmd, **kw):
    print("+", " ".join(map(str, cmd)), flush=True)
    subprocess.run(cmd, check=True, **kw)


def du(p: Path) -> int:
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file() and not f.is_symlink())


def main() -> int:
    if not (ENGINE / "bin" / "breseq").exists():
        print("No ./.engine; run packaging/build_engine.sh first", file=sys.stderr)
        return 1
    BUILD.mkdir(exist_ok=True)
    raw = BUILD / "engine-raw.tar"
    if raw.exists():
        raw.unlink()
    conda_pack = Path(sys.executable).parent / "conda-pack"
    t0 = time.time()
    run([str(conda_pack), "-p", str(ENGINE), "-o", str(raw), "--format", "tar", "--n-threads", "-1",
         "--ignore-missing-files"])
    if STAGE.exists():
        shutil.rmtree(STAGE)
    STAGE.mkdir(parents=True)
    with tarfile.open(raw) as tf:
        tf.extractall(STAGE, filter="tar")
    raw.unlink()
    before = du(STAGE)
    removed = 0
    for pattern in TRIM:
        for p in sorted(STAGE.glob(pattern)):
            rel = p.relative_to(STAGE).as_posix()
            if rel in KEEP:
                continue
            removed += 1
            if p.is_dir() and not p.is_symlink():
                shutil.rmtree(p)
            else:
                p.unlink()
    # conda-unpack's prefix table may list files we just removed; drop those entries
    _prune_unpack_table(STAGE)
    after = du(STAGE)
    print(f"trimmed {removed} paths: {before / 1e6:,.0f} MB -> {after / 1e6:,.0f} MB")
    for k in sorted(KEEP):
        if not (STAGE / k).exists():
            print(f"MISSING after trim: {k}", file=sys.stderr)
            return 1
    if ARCHIVE.exists():
        ARCHIVE.unlink()
    with tarfile.open(ARCHIVE, "w:gz", compresslevel=6) as tf:
        for p in sorted(STAGE.iterdir()):
            tf.add(p, arcname=p.name)
    sha = hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()
    versions = {}
    for line in (ROOT / "packaging" / "engine-lock.txt").read_text().splitlines():
        for name in ("breseq", "bowtie2", "r-base"):
            if f"/{name}-" in line:
                versions[name] = line.rsplit("/", 1)[-1].split("-")[-2]
    manifest = {"sha256": sha, "id": sha[:12], "archive_bytes": ARCHIVE.stat().st_size,
                "unpacked_bytes": after, "versions": versions, "built": time.strftime("%Y-%m-%d %H:%M")}
    (BUILD / "engine.json").write_text(json.dumps(manifest, indent=2))
    print(f"wrote {ARCHIVE} ({ARCHIVE.stat().st_size / 1e6:,.0f} MB) in {time.time() - t0:.0f}s; id {sha[:12]}")
    return 0


def _prune_unpack_table(stage: Path) -> None:
    """conda-pack stores the files needing prefix rewrites inside bin/conda-unpack."""
    script = stage / "bin" / "conda-unpack"
    if not script.exists():
        return
    text = script.read_text()
    marker = "_prefix_records = ["
    if marker not in text:
        return
    head, _, rest = text.partition(marker)
    body, _, tail = rest.partition("\n]\n")
    kept = []
    for line in body.splitlines():
        s = line.strip()
        if not s:
            continue
        path = s.split("'")[1] if "'" in s else ""
        if not path or (stage / path).exists():
            kept.append(line)
    script.write_text(head + marker + "\n" + "\n".join(kept) + "\n]\n" + tail)


if __name__ == "__main__":
    sys.exit(main())
