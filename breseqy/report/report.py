"""Build the breseqy report for a breseq output folder.

    python -m breseqy.report RUN_DIR [--reference ref.gbk] [--out DIR] [--no-png] [--no-pdf]
"""
from __future__ import annotations

import csv
import datetime as dt
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from jinja2 import Environment, FileSystemLoader, select_autoescape

from breseqy import __version__
from breseqy.report.draw import CATEGORY_COLORS, SEVERITY_COLORS, event_svg, overview_svg
from breseqy.report.effects import CATEGORY_LABELS, SEVERITY_ORDER, Event, build_events
from breseqy.report.gd import parse_gd
from breseqy.report.proteins import InterProSettings, annotate_events
from breseqy.report.reference import Reference, find_run_reference, load_reference

TEMPLATES = Path(__file__).resolve().parent / "templates"


class ReportError(RuntimeError):
    pass


@dataclass
class RunFiles:
    root: Path          # folder containing output/ (and usually data/)
    gd: Path
    summary: Path | None
    reference: Path | None
    evidence_dir: Path | None


@dataclass
class ReportResult:
    out_dir: Path
    html: Path
    pdf: Path | None
    n_mutations: int
    n_other: int
    notes: list[str] = field(default_factory=list)


def locate_run(path: str | Path) -> RunFiles:
    p = Path(path).expanduser().resolve()
    if p.is_file() and p.suffix == ".gd":
        root = p.parent.parent if p.parent.name in ("data", "evidence") else p.parent
        if root.name == "output":
            root = root.parent
        gd = p
    else:
        root = p.parent if p.name == "output" else p
        gd = next((c for c in (root / "data" / "annotated.gd", root / "output" / "evidence" / "annotated.gd",
                               root / "output" / "output.gd", root / "data" / "output.gd") if c.exists()), None)
        if gd is None:
            raise ReportError(
                f"{p} doesn't look like a breseq results folder (no data/annotated.gd or output/evidence/annotated.gd).")
    summary = next((c for c in (root / "output" / "summary.json", root / "data" / "summary.json") if c.exists()), None)
    ev = root / "output" / "evidence"
    return RunFiles(root, gd, summary, find_run_reference(root), ev if ev.is_dir() else None)


def _expected_lengths(summary: Path | None) -> dict[str, int]:
    if not summary:
        return {}
    try:
        refs = json.loads(summary.read_text())["references"]["reference"]
        return {k: int(v["length"]) for k, v in refs.items()}
    except (OSError, ValueError, KeyError, TypeError):
        return {}


def _evidence_link(files: RunFiles, out_dir: Path, ev: Event) -> str | None:
    if not files.evidence_dir:
        return None
    for item in ev.items:
        page = files.evidence_dir / f"{item.type}_{item.id}.html"
        if page.exists():
            return _relpath(page, out_dir)
    return None


def _relpath(target: Path, start: Path) -> str:
    import os
    return os.path.relpath(target, start).replace("\\", "/")


def build_report(run: str | Path, reference: str | Path | None = None, out_dir: str | Path | None = None,
                 png: bool = True, pdf: bool = True, include_rejected: bool = False,
                 freq_cutoff: float = 0.30, interpro: InterProSettings | None = None,
                 progress: Callable[[str, int, int], None] | None = None) -> ReportResult:
    def step(msg, i, n):
        if progress:
            progress(msg, i, n)

    files = locate_run(run)
    ref_path = Path(reference).expanduser() if reference else files.reference
    if ref_path is None:
        raise ReportError("This breseq folder has no data/reference.gff3. Choose the GenBank file that was "
                          "used as the reference.")
    step("Reading results", 0, 4)
    gd = parse_gd(files.gd)
    try:
        ref = load_reference(ref_path)
    except (OSError, ValueError) as exc:
        raise ReportError(str(exc)) from exc
    notes = ref.match_ids(_expected_lengths(files.summary) or {s: 0 for s in gd.seq_ids()})
    notes = [n for n in notes if "(0 bp)" not in n]
    step("Working out effects on genes and proteins", 1, 4)
    muts, other = build_events(gd, ref, include_rejected=include_rejected)
    muts = rank_events(muts)
    interpro = interpro or InterProSettings()
    step("Protein domains" + (" (InterPro)" if interpro.online else ""), 2, 4)
    psum = annotate_events(muts + other, ref, interpro,
                           progress=lambda m, i, n: step(m, i, n) if progress else None)
    st = psum["statuses"]
    if interpro.online and psum["proteins"]:
        got = st.get("found", 0) + st.get("computed", 0)
        msg = f"Protein features from InterPro for {got} of {sum(st.values())} affected proteins."
        if st.get("not_found"):
            msg += (f" {st['not_found']} protein(s) aren't in InterPro yet; add an email address in "
                    "Preferences to analyse them with InterProScan." if not interpro.email else "")
        if st.get("pending"):
            msg += f" {st['pending']} InterProScan job(s) still running; rebuild the report later to include them."
        if st.get("error"):
            msg += f" Lookup failed for {st['error']} (no internet?)."
        notes.append(msg)
    elif psum["proteins"]:
        notes.append("Protein domains from InterPro are off (Preferences › Look up protein domains online). "
                     "Only annotations in the reference file are shown.")
    poly = _polymorphism_mode(files.summary) or any(e.frequency < 0.999 for e in muts)

    out = Path(out_dir).expanduser() if out_dir else files.root / "breseqy_report"
    figs = out / "figures"
    figs.mkdir(parents=True, exist_ok=True)

    all_events = muts + other
    exported_svgs = []
    n = len(all_events)
    for i, ev in enumerate(all_events, 1):
        step(f"Drawing {ev.key}", i, n)
        ev.extra["svg_inline"] = event_svg(ev, ref, header=False)
        full = event_svg(ev, ref, header=True)
        (figs / f"{ev.key}.svg").write_text(full, encoding="utf-8")
        exported_svgs.append(full)
        if png:
            from breseqy.report.export import svg_to_png
            svg_to_png(full, str(figs / f"{ev.key}.png"))
        ev.extra["evidence_link"] = _evidence_link(files, out, ev)

    pdf_path = None
    if pdf and exported_svgs:
        from breseqy.report.export import svgs_to_pdf
        step("Writing PDF", 3, 4)
        pdf_path = out / "breseqy_figures.pdf"
        svgs_to_pdf(exported_svgs, str(pdf_path), title=f"breseqy figures: {files.root.name}")

    _write_tsv(out / "mutations.tsv", all_events)
    seq_ids = [s for s in gd.seq_ids()] or list(ref.lengths)
    sample = gd.name() or files.root.name
    program = (gd.meta.get("PROGRAM") or [""])[0]
    breseq_index = files.root / "output" / "index.html"
    env = Environment(loader=FileSystemLoader(str(TEMPLATES)), autoescape=select_autoescape(["html", "j2"]))
    env.filters["commas"] = lambda v: f"{v:,}"
    html = env.get_template("report.html.j2").render(
        sample=sample, run_dir=str(files.root), reference=str(ref_path), program=program,
        created=dt.datetime.now().strftime("%Y-%m-%d %H:%M"), version=__version__,
        mutations=muts, other=other, notes=notes, tiers=TIERS, headline_max=HEADLINE_MAX,
        poly=poly, freq_cutoff=freq_cutoff,
        overview=overview_svg(muts, ref, seq_ids),
        overview_other=overview_svg(other, ref, seq_ids) if other else "",
        counts=_counts(muts), category_colors=CATEGORY_COLORS, category_labels=CATEGORY_LABELS,
        severity_colors=SEVERITY_COLORS, severity_order=SEVERITY_ORDER,
        breseq_index=_relpath(breseq_index, out) if breseq_index.exists() else None,
        pdf_name=pdf_path.name if pdf_path else None, png=png,
        lengths={s: ref.length(s) for s in seq_ids},
    )
    html_path = out / "report.html"
    html_path.write_text(html, encoding="utf-8")
    step("Done", 4, 4)
    return ReportResult(out, html_path, pdf_path, len(muts), len(other), notes)


TIERS = {
    1: "Changes a protein",
    2: "Likely promoter region",
    3: "Silent and other intergenic changes",
    4: "Possible sequencing errors (repeat or homopolymer runs)",
}
STOP_KINDS = {"nonsense", "frameshift", "start_lost", "deleted", "interrupted", "partial_deletion"}
AA_KINDS = {"missense", "inframe_deletion", "inframe_insertion", "stop_lost", "inverted"}
HEADLINE_TIERS = (1, 2)
HEADLINE_MAX = 15


def rank_event(e: Event) -> tuple[int, int, str]:
    """(tier, order within tier, short reason). Lower sorts first.

    1 protein-changing: stop-creating changes first, then amino-acid changes
    2 intergenic in a likely promoter region (or inside an RNA gene)
    3 silent codon changes and other intergenic changes
    4 likely sequencing errors: copy-number changes in homopolymer/repeat runs
    """
    if e.items and e.items[0].get("repeat_seq"):
        run = e.items[0]
        return 4, 0, (f"{run.get('repeat_seq')} run {run.get('repeat_ref_copies')}→"
                      f"{run.get('repeat_new_copies')} copies")
    prots = [h for h in e.genes if h.protein]
    kinds = {h.protein.kind for h in prots}
    if kinds & STOP_KINDS:
        h = next(h for h in prots if h.protein.kind in STOP_KINDS)
        word = {"nonsense": "new stop codon", "frameshift": "frameshift", "start_lost": "start codon lost",
                "deleted": "gene deleted", "interrupted": "insertion in gene",
                "partial_deletion": "gene partly deleted"}[h.protein.kind]
        return 1, 0, f"{word} in {h.feature.label}"
    whole = [h for h in e.genes if h.relation == "whole" and h.feature.is_coding]
    if whole:
        return 1, 0, f"{len(whole)} gene{'s' if len(whole) != 1 else ''} deleted or changed"
    if kinds & AA_KINDS:
        h = next(h for h in prots if h.protein.kind in AA_KINDS)
        return 1, 1, f"{h.protein.label} in {h.feature.label}"
    if any(h.relation in ("coding", "partial") and h.feature.category == "rna" for h in e.genes):
        h = next(h for h in e.genes if h.feature.category == "rna")
        return 2, 1, f"in RNA gene {h.feature.label}"
    c = e.extra.get("construct")
    ups = [f for f in c.findings if f.effect == "up"] if c else []
    if ups:
        return 2, 0, f"may increase {ups[0].gene} expression"
    prom = [h for h in e.genes if h.relation == "promoter"]
    if prom:
        h = min(prom, key=lambda h: h.distance or 0)
        return 2, 0, f"{h.distance} bp upstream of {h.feature.label}"
    if kinds & {"synonymous"}:
        return 3, 0, "silent"
    return 3, 1, "intergenic" if not any(h.relation in ("coding", "partial", "whole") for h in e.genes) else "other"


def rank_events(events: list[Event]) -> list[Event]:
    """Annotate each event with its tier and return them in report order."""
    for i, e in enumerate(events):
        tier, sub, reason = rank_event(e)
        e.extra.update(tier=tier, tier_label=TIERS[tier], tier_reason=reason, rank=(tier, sub, i))
    ranked = sorted(events, key=lambda e: e.extra["rank"])
    for e in ranked[:]:
        if e.extra["tier"] in HEADLINE_TIERS:
            e.extra["headline"] = True
    return ranked


def _polymorphism_mode(summary: Path | None) -> bool:
    if not summary:
        return False
    try:
        opts = json.loads(summary.read_text()).get("options", {})
        return bool(opts.get("polymorphism_prediction") or
                    opts.get("mutation_identification", {}).get("polymorphism_prediction"))
    except (OSError, ValueError, AttributeError):
        return False


def _counts(events: list[Event]) -> list[tuple[str, int]]:
    c: dict[str, int] = {}
    for e in events:
        c[e.category] = c.get(e.category, 0) + 1
    return sorted(c.items(), key=lambda kv: list(CATEGORY_LABELS).index(kv[0]) if kv[0] in CATEGORY_LABELS else 99)


def _write_tsv(path: Path, events: list[Event]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["key", "group", "group_label", "group_reason", "assigned", "category", "seq_id", "start", "end", "change", "genes", "effect",
                    "severity", "frequency", "title", "description"])
        for e in events:
            eff = "; ".join(f"{h.feature.label}: {h.protein.detail}" for h in e.genes if h.protein)
            w.writerow([e.key, e.extra.get("tier", ""), e.extra.get("tier_label", ""), e.extra.get("tier_reason", ""),
                        "yes" if e.assigned else "no", e.category_label, e.seq_id, e.start, e.end,
                        e.change, e.gene_names(), eff, e.severity, f"{e.frequency:.3f}", e.title, e.sentence])


def main(argv: list[str] | None = None) -> int:
    import argparse
    import sys

    ap = argparse.ArgumentParser(prog="python -m breseqy.report", description=__doc__.splitlines()[1])
    ap.add_argument("run", help="breseq output folder (the one containing output/ and data/)")
    ap.add_argument("-r", "--reference", help="GenBank file (needed if the folder has no data/reference.gff3)")
    ap.add_argument("-o", "--out", help="where to write the report (default RUN/breseqy_report)")
    ap.add_argument("--no-png", action="store_true")
    ap.add_argument("--no-pdf", action="store_true")
    ap.add_argument("--include-rejected", action="store_true", help="also draw rejected (marginal) evidence")
    ap.add_argument("--interpro", action="store_true",
                    help="look up protein domains online at EBI InterPro (sends MD5 checksums of affected proteins)")
    ap.add_argument("--email", default="",
                    help="with --interpro: also run InterProScan jobs for unknown proteins (sends their sequences)")
    ap.add_argument("--min-frequency", type=float, default=30,
                    help="polymorphism mode: initially hide mutations below this %% of reads (default 30)")
    a = ap.parse_args(argv)
    try:
        res = build_report(a.run, a.reference, a.out, png=not a.no_png, pdf=not a.no_pdf,
                           include_rejected=a.include_rejected, freq_cutoff=a.min_frequency / 100,
                           interpro=InterProSettings(online=a.interpro, email=a.email),
                           progress=lambda m, i, n: print(f"  {m}", file=sys.stderr) if i in (0, 1) or m == "Done" else None)
    except ReportError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    for n in res.notes:
        print("note:", n, file=sys.stderr)
    print(f"{res.n_mutations} mutations, {res.n_other} other evidence items -> {res.html}")
    return 0
