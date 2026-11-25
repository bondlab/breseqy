"""Compare several breseq runs: which mutations are shared, which genes are hit
in more than one sample (parallel evolution), plus breseq's own gdtools COMPARE.

    python -m breseqy.report.compare OUT_DIR RUN1 RUN2 ... [-r ref.gbk] [--names a,b,c] [--interpro]
"""
from __future__ import annotations

import csv
import datetime as dt
import os
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from jinja2 import Environment, FileSystemLoader, select_autoescape

from breseqy import __version__
from breseqy.report.draw import CATEGORY_COLORS, SEVERITY_COLORS
from breseqy.report.effects import CATEGORY_LABELS, Event, build_events
from breseqy.report.gd import parse_gd
from breseqy.report.proteins import InterProSettings, annotate_events
from breseqy.report.reference import load_reference
from breseqy.report.report import (TEMPLATES, ReportError, _expected_lengths, _relpath, build_report,
                                   locate_run, rank_events, TIERS)

INFERRED_KINDS = ("mobile", "deletion")   # unassigned-evidence events worth comparing


@dataclass
class Sample:
    name: str
    root: Path
    report_html: Path | None
    events: list[Event] = field(default_factory=list)
    gd_path: Path | None = None
    notes: list[str] = field(default_factory=list)


@dataclass
class Row:
    key: tuple
    rep: Event                                   # representative event (first sample that has it)
    cells: dict[str, Event] = field(default_factory=dict)   # sample -> event

    @property
    def n(self) -> int:
        return len(self.cells)


@dataclass
class GeneRow:
    label: str
    product: str
    hits: dict[str, list[Event]] = field(default_factory=dict)  # sample -> events

    @property
    def n(self) -> int:
        return len(self.hits)


@dataclass
class CompareResult:
    out_dir: Path
    html: Path
    samples: list[Sample]
    rows: list[Row]
    genes: list[GeneRow]
    notes: list[str]


def event_key(e: Event, resolve: Callable[[str], str]) -> tuple:
    if e.assigned:
        it = e.items[0]
        return ("M", e.type, resolve(e.seq_id), e.start, e.end, str(it.get("new_seq", "")),
                str(it.get("repeat_name", "")), str(it.get("new_copy_number", "")))
    return ("E", e.category, resolve(e.seq_id), e.start, e.end, str(e.extra.get("element", "")))


def _genes_of(e: Event) -> list[tuple[str, str]]:
    out = []
    for h in e.genes:
        if h.relation in ("coding", "whole", "partial", "promoter", "inside"):
            out.append((h.feature.locus_tag or h.feature.label, h.feature.label, h.feature.product, h.relation))
    # big deletions: whole genes are listed but are rarely the "target"; keep them, they're informative
    return [(k, lbl + (" (promoter)" if rel == "promoter" else ""), prod) for k, lbl, prod, rel in out]


def load_sample(run: str | Path, name: str | None, reference: str | Path | None,
                interpro: InterProSettings, progress=None) -> Sample:
    files = locate_run(run)
    rep = files.root / "breseqy_report" / "report.html"
    if not rep.exists() or rep.stat().st_mtime < files.gd.stat().st_mtime:
        rep = build_report(files.root, reference, interpro=interpro, progress=progress).html
    ref_path = Path(reference) if reference else files.reference
    if ref_path is None:
        raise ReportError(f"{files.root}: no data/reference.gff3; choose the GenBank reference.")
    ref = load_reference(ref_path)
    s = Sample(name or files.root.name, files.root, rep, gd_path=files.gd)
    s.notes = ref.match_ids(_expected_lengths(files.summary) or {})
    gd = parse_gd(files.gd)
    muts, other = build_events(gd, ref)
    muts = rank_events(muts)
    other = [e for e in other if e.category in INFERRED_KINDS]
    annotate_events(muts + other, ref, InterProSettings(online=interpro.online, email=""), progress=None)
    for e in muts + other:
        e.extra["resolve"] = ref.resolve
    s.events = muts + other
    return s


def _unique_names(names: list[str]) -> list[str]:
    seen: dict[str, int] = {}
    out = []
    for n in names:
        n = re.sub(r"[^\w.-]+", "_", n).strip("_") or "sample"
        seen[n] = seen.get(n, 0) + 1
        out.append(n if seen[n] == 1 else f"{n}_{seen[n]}")
    return out


def build_comparison(runs: list[str | Path], out_dir: str | Path, names: list[str] | None = None,
                     reference: str | Path | None = None, interpro: InterProSettings | None = None,
                     engine=None, progress: Callable | None = None) -> CompareResult:
    def say(m, i=0, n=0):
        if progress:
            progress(m, i, n)

    if len(runs) < 2:
        raise ReportError("Choose at least two breseq results folders to compare.")
    interpro = interpro or InterProSettings()
    out = Path(out_dir).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    roots = [locate_run(r).root for r in runs]
    names = _unique_names(names or [r.name for r in roots])
    samples = []
    for i, (r, n) in enumerate(zip(roots, names), 1):
        say(f"Reading {n}", i, len(roots))
        samples.append(load_sample(r, n, reference, interpro))
    notes = list(dict.fromkeys(x for s in samples for x in s.notes))

    # identical mutations across samples
    rows: dict[tuple, Row] = {}
    for s in samples:
        for e in s.events:
            k = event_key(e, e.extra["resolve"])
            row = rows.setdefault(k, Row(k, e))
            row.cells.setdefault(s.name, e)
    ordered = sorted(rows.values(), key=lambda r: (r.rep.extra.get("tier", 3) if r.rep.assigned else 2,
                                                   -r.n, r.rep.seq_id, r.rep.start))
    # genes hit in more than one sample
    genes: dict[str, GeneRow] = {}
    for s in samples:
        for e in s.events:
            for key, label, product in _genes_of(e):
                g = genes.setdefault(key, GeneRow(label, product))
                g.hits.setdefault(s.name, [])
                if e not in g.hits[s.name]:
                    g.hits[s.name].append(e)
    parallel = sorted([g for g in genes.values() if g.n >= 2],
                      key=lambda g: (-g.n, min(e.extra.get("tier", 3) for es in g.hits.values() for e in es), g.label))
    # drop genes that are only "shared" because one big deletion covers them in every sample
    parallel = [g for g in parallel if not all(
        all(e.category == "deletion" and e.size > 20000 for e in es) for es in g.hits.values())]

    say("Running gdtools COMPARE", 0, 0)
    gdtools_html = _gdtools_compare(samples, out, reference, engine, notes)
    _write_matrix(out / "comparison.tsv", ordered, samples)
    links = {s.name: (_relpath(s.report_html, out) if s.report_html else None) for s in samples}
    env = Environment(loader=FileSystemLoader(str(TEMPLATES)), autoescape=select_autoescape(["html", "j2"]))
    env.filters["commas"] = lambda v: f"{v:,}"
    html = env.get_template("compare.html.j2").render(
        samples=samples, rows=ordered, parallel=parallel, links=links, notes=notes, tiers=TIERS,
        category_colors=CATEGORY_COLORS, category_labels=CATEGORY_LABELS, severity_colors=SEVERITY_COLORS,
        gdtools_html=gdtools_html, version=__version__, created=dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        n_all=sum(1 for r in ordered if r.n == len(samples)),
    )
    path = out / "comparison.html"
    path.write_text(html, encoding="utf-8")
    say("Done", 1, 1)
    return CompareResult(out, path, samples, ordered, parallel, notes)


def _gdtools_compare(samples: list[Sample], out: Path, reference, engine, notes: list[str]) -> str | None:
    """breseq's own comparison table, from GenomeDiffs retitled with sample names."""
    if engine is None:
        return None
    ref = Path(reference) if reference else locate_run(samples[0].root).reference
    if ref is None:
        return None
    gd_dir = out / "genome_diffs"
    gd_dir.mkdir(exist_ok=True)
    paths = []
    for s in samples:
        text = s.gd_path.read_text(encoding="utf-8", errors="replace").splitlines()
        text = [l for l in text if not l.startswith("#=TITLE")]
        text.insert(1, f"#=TITLE\t{s.name}")
        p = gd_dir / f"{s.name}.gd"
        p.write_text("\n".join(text) + "\n", encoding="utf-8")
        paths.append(str(p))
    html = out / "gdtools_compare.html"
    try:
        res = subprocess.run([str(engine.tool("gdtools")), "COMPARE", "-r", str(ref), "-f", "HTML",
                              "-o", str(html), *paths], capture_output=True, text=True,
                             env=engine.environment(), timeout=600)
    except (OSError, subprocess.SubprocessError) as exc:
        notes.append(f"gdtools COMPARE could not run: {exc}")
        return None
    if res.returncode != 0 or not html.exists():
        notes.append("gdtools COMPARE failed: " + (res.stderr or res.stdout)[-300:])
        return None
    return html.name


def _write_matrix(path: Path, rows: list[Row], samples: list[Sample]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["seq_id", "position", "type", "change", "genes", "effect", "group", "in_samples",
                    *[s.name for s in samples]])
        for r in rows:
            e = r.rep
            w.writerow([e.seq_id, e.start, e.category_label, e.change, e.gene_names(), e.title,
                        e.extra.get("tier", ""), r.n,
                        *[(f"{r.cells[s.name].frequency:.3f}" if s.name in r.cells else "") for s in samples]])


def main(argv=None) -> int:
    import argparse
    import sys

    from breseqy.engine.locate import find_engine

    ap = argparse.ArgumentParser(prog="python -m breseqy.report.compare")
    ap.add_argument("out")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("-r", "--reference")
    ap.add_argument("--names", help="comma-separated sample names (same order as runs)")
    ap.add_argument("--interpro", action="store_true")
    a = ap.parse_args(argv)
    try:
        eng = find_engine()
    except Exception:
        eng = None
    try:
        res = build_comparison(a.runs, a.out, a.names.split(",") if a.names else None, a.reference,
                               InterProSettings(online=a.interpro), eng)
    except ReportError as exc:
        print("error:", exc, file=sys.stderr)
        return 2
    for n in res.notes:
        print("note:", n, file=sys.stderr)
    print(f"{len(res.samples)} samples, {len(res.rows)} distinct changes, {len(res.genes)} genes hit in 2+ samples "
          f"-> {res.html}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
