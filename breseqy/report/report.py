"""Build the breseqy report for a breseq output folder.

    python -m breseqy.report RUN_DIR [--reference ref.gbk] [--out DIR] [--no-png] [--no-pdf]
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import time
from html import escape
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from jinja2 import Environment, FileSystemLoader, select_autoescape

from breseqy import __version__
from breseqy.report.draw import CATEGORY_COLORS, SEVERITY_COLORS, event_svg, overview_svg
from breseqy.report.effects import CATEGORY_LABELS, SEVERITY_ORDER, Event, build_events
from breseqy.report.gd import parse_gd
from breseqy.report.proteins import InterProSettings, annotate_events
from breseqy.report.qc import run_qc
from breseqy.report.unmapped import analyse as analyse_unmapped, save as save_unmapped_reads, unmatched_files
from breseqy.report.reference import (DEFAULT_TABLE, Reference, code_name, find_run_reference, load_reference,
                                      run_genetic_code, table_number)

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


def coverage_lookup(root: Path, summary: Path | None) -> Callable[[str, int, int], float | None] | None:
    """(seq_id, a, b) -> read depth over a..b relative to that sequence's average, from breseq's
    08_mutation_identification/SEQ.coverage.tab (one line per position, in order). None when the
    table or the average isn't there (e.g. only output/ was kept)."""
    folder = root / "08_mutation_identification"
    try:
        refs = json.loads(summary.read_text())["references"]["reference"] if summary else {}
        avg = {k: float(v.get("coverage_average") or 0) for k, v in refs.items()}
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        avg = {}
    if not folder.is_dir() or not avg:
        return None

    def ratio(seq_id: str, a: int, b: int) -> float | None:
        table, mean = folder / f"{seq_id}.coverage.tab", avg.get(seq_id)
        if not mean or not table.exists():
            return None
        from itertools import islice
        with open(table, encoding="utf-8", errors="replace") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            top, bot, where = head.index("unique_top_cov"), head.index("unique_bot_cov"), head.index("position")
            total = n = 0
            for line in islice(fh, max(a - 1, 0), None):     # line k holds position k
                f = line.split("\t")
                pos = int(f[where])
                if pos > b:
                    break
                if pos >= a:
                    total += float(f[top]) + float(f[bot])
                    n += 1
        return total / n / mean if n else None
    return ratio


def junction_only_ids(root: Path) -> frozenset[str]:
    """Sequence names in the junction-only reference files a breseqy run was started with."""
    try:
        files = json.loads((root / "breseqy_run.json").read_text())["config"]["options"].get(
            "junction_only_reference") or []
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return frozenset()
    names = set()
    for f in files:
        try:
            with open(f, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith(">") and line[1:].split():
                        names.add(line[1:].split()[0])
                    elif line.startswith("LOCUS") and len(line.split()) > 1:
                        names.add(line.split()[1])
        except OSError:
            continue
    return frozenset(names)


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
                 link_breseq_index: bool = True, save_unmapped: bool = True,
                 genetic_code: int | None = None,
                 progress: Callable[[str, int, int], None] | None = None) -> ReportResult:
    """genetic_code: code for genes with no /transl_table, used only when breseqy didn't start
    this run; a breseqy run always uses the code it was started with, so the report matches breseq."""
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
    code = run_genetic_code(files.root) or table_number(genetic_code)
    try:
        ref = load_reference(ref_path, code)
    except (OSError, ValueError) as exc:
        raise ReportError(str(exc)) from exc
    notes = ref.match_ids(_expected_lengths(files.summary) or {s: 0 for s in gd.seq_ids()})
    notes = [n for n in notes if "(0 bp)" not in n]
    if code != DEFAULT_TABLE:
        name = code_name(code)
        notes.append(f"Genes that don't name their own genetic code were translated with code {code} ({name})."
                     if name else f"Genetic code {code} doesn't exist, so code 11 was used for genes that "
                                  "don't name their own.")
    qc = run_qc(files.summary)
    notes = qc.warnings + notes
    # reads that matched nothing: is DNA missing from the reference (a plasmid, an insertion)?
    foreign = None
    um = unmatched_files(files.root)
    if um:
        step("Checking reads that didn't match the reference", 0, 4)
        ref_fa = files.root / "data" / "reference.fasta"
        foreign = analyse_unmapped(um, ref_fa if ref_fa.exists() else None)
        verdict = foreign.verdict(qc.main_coverage)
        if verdict and qc.low_coverage:
            verdict += (" (Coverage is low, so treat this as a rough estimate.)")
        if verdict:
            notes.insert(len(qc.warnings), verdict if save_unmapped else
                         verdict.split(" The ")[0] + " Turn on “Save reads that don't match the reference” to keep "
                         "them and the pieced-together sequence.")
        if save_unmapped:
            try:
                save_unmapped_reads(files.root, foreign, qc.main_coverage)
            except OSError as exc:
                notes.append(f"Couldn't save the unmatched reads ({exc}).")
    step("Working out effects on genes and proteins", 1, 4)
    muts, other = build_events(gd, ref, include_rejected=include_rejected,
                               coverage=coverage_lookup(files.root, files.summary),
                               junction_only=junction_only_ids(files.root))
    hidden: list[Event] = []
    n_missing = sum(1 for e in other if e.category == "missing")
    if qc.low_coverage and n_missing:
        hide = n_missing > MC_DRAW_MAX_LOW_COVERAGE
        if hide:
            hidden = [e for e in other if e.category == "missing"]
            other = [e for e in other if e.category != "missing"]
        notes.insert(len(qc.warnings), qc.missing_coverage_note(n_missing, hide))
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
    # Every event gets an SVG file (fast). Only the most important are drawn into report.html and
    # exported as PNG/PDF (slow, and big when there are thousands); the rest are drawn when clicked.
    featured = choose_figures(all_events, freq_cutoff)
    keys = {e.key for e in featured}
    n = len(all_events)
    full_svgs: dict[str, str] = {}
    for old in figs.glob("*.png"):          # PNGs from an earlier build may no longer be made
        old.unlink()
    for i, ev in enumerate(all_events, 1):
        if i == 1 or i % 250 == 0:
            step(f"Writing figure files ({i:,} of {n:,})", i, n)
        full = event_svg(ev, ref, header=True)
        (figs / f"{ev.key}.svg").write_text(full, encoding="utf-8")
        ev.extra["evidence_link"] = _evidence_link(files, out, ev)
        if ev.key in keys:
            ev.extra["svg_inline"] = event_svg(ev, ref, header=False)
            full_svgs[ev.key] = full
    if png:
        from breseqy.report.export import svg_to_png
        t0 = time.monotonic()
        for i, ev in enumerate(featured, 1):
            try:
                svg_to_png(full_svgs[ev.key], str(figs / f"{ev.key}.png"))
            except Exception as exc:        # figures stay as SVG; the report still gets made
                for e in featured:
                    e.extra.pop("png", None)
                notes.append(f"PNG copies of the figures couldn't be made on this computer ({exc}), so figures are "
                             "SVG only (they look the same in the browser and can be opened in most programs).")
                break
            ev.extra["png"] = True
            step(f"Drawing figures ({i:,} of {len(featured):,}{_time_left(time.monotonic() - t0, i, len(featured))})",
                 i, len(featured))
    exported_svgs = [full_svgs[e.key] for e in all_events if e.key in keys]   # report order
    if len(featured) < n:
        notes.append(f"Figures for the {len(featured):,} most important of the {n:,} changes are shown and "
                     f"saved as PNG and PDF{' (those in at least ' + format(freq_cutoff, '.0%') + ' of reads come first)' if poly else ''}. "
                     "The others are drawn when you click “Draw this”, which keeps the report fast.")

    pdf_path = None
    if pdf and exported_svgs:
        from breseqy.report.export import svgs_to_pdf
        step("Writing PDF", 3, 4)
        pdf_path = out / "breseqy_figures.pdf"
        try:
            svgs_to_pdf(exported_svgs, str(pdf_path), title=f"breseqy figures: {files.root.name}")
        except Exception as exc:
            pdf_path.unlink(missing_ok=True)
            pdf_path = None
            notes.append(f"The PDF of figures couldn't be made on this computer ({exc}); each figure is still "
                         "saved as an SVG file.")

    _write_tsv(out / "mutations.tsv", all_events + hidden)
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
        figure_pages=figure_pages(muts, other),
        lengths={s: ref.length(s) for s in seq_ids},
    )
    html_path = out / "report.html"
    html_path.write_text(html, encoding="utf-8")

    pages = figure_pages(muts, other)
    fig_env = dict(
        sample=sample, run_dir=str(files.root), version=__version__,
        created=dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        pages=pages, poly=poly, freq_cutoff=freq_cutoff, png=png,
        category_colors=CATEGORY_COLORS, severity_colors=SEVERITY_COLORS,
        breseq_index=_relpath(breseq_index, out) if breseq_index.exists() else None,
        pdf_name=pdf_path.name if pdf_path else None,
    )
    tpl = env.get_template("figures.html.j2")
    for old in out.glob("figures_*.html"):
        old.unlink()
    (out / "mutation_figures.html").unlink(missing_ok=True)   # single page from an earlier breseqy build
    for page in pages:
        (out / page.filename).write_text(tpl.render(page=page, **fig_env), encoding="utf-8")
    if link_breseq_index and breseq_index.exists():
        try:
            link_into_breseq_index(breseq_index, out, pages, html_path)
        except OSError as exc:   # read-only folder etc.: the report itself is still fine
            notes.append(f"Couldn't add links to breseq's index.html ({exc}).")
    try:
        (out / "notes.txt").write_text("\n".join(notes) + "\n", encoding="utf-8")   # for Help › Save Diagnostics
    except OSError:
        pass
    step("Done", 4, 4)
    return ReportResult(out, html_path, pdf_path, len(muts), len(other), notes)


# at low coverage, more missing-coverage regions than this are listed in the table, not drawn
MC_DRAW_MAX_LOW_COVERAGE = 30
# figures drawn into report.html and exported as PNG/PDF; the rest are drawn on request
MAX_FIGURES = 300


def figure_priority(e: Event, cutoff: float) -> tuple | None:
    """Sort key for drawing an event's figure in advance (lower first), or None to draw it only
    when the reader clicks “Draw this”."""
    above = e.frequency >= cutoff - 1e-9
    tier = e.extra.get("tier", 2)        # unassigned evidence (junctions, missing coverage) ranks with tier 2
    if not above and tier > 2:
        return None                       # rare silent/intergenic changes and likely sequencing errors
    return (0 if above else 1, tier)


def choose_figures(events: list[Event], cutoff: float, limit: int | None = None) -> list[Event]:
    """The events to draw in advance, most important first (at most `limit`, default MAX_FIGURES)."""
    limit = MAX_FIGURES if limit is None else limit
    keyed = [(k, i, e) for i, e in enumerate(events) if (k := figure_priority(e, cutoff)) is not None]
    return [e for _, _, e in sorted(keyed, key=lambda t: t[:2])[:limit]]


def _time_left(elapsed: float, done: int, total: int) -> str:
    """', about 40 s left' once there's enough to go on."""
    if done < 5 or done >= total:
        return ""
    left = elapsed / done * (total - done)
    if left < 5:
        return ""
    return f", about {left:.0f} s left" if left < 90 else f", about {left / 60:.0f} min left"
LINK_START, LINK_END = "<!--breseqy-link-->", "<!--/breseqy-link-->"


@dataclass
class FigureSection:
    title: str
    events: list[Event]
    blurb: str = ""


@dataclass
class FigurePage:
    slug: str            # file is figures_<slug>.html
    title: str           # short name used in links
    heading: str
    blurb: str
    sections: list[FigureSection]

    @property
    def filename(self) -> str:
        return f"figures_{self.slug}.html"

    @property
    def count(self) -> int:
        return sum(len(sec.events) for sec in self.sections)


def _is_intergenic(e: Event) -> bool:
    return not any(h.relation in ("coding", "partial", "whole", "inside") for h in e.genes)


def figure_pages(muts: list[Event], other: list[Event]) -> list[FigurePage]:
    """Split the report into four pages so none of them gets too long.

    Mutations go by their ranking tier (see rank_event); evidence breseq never turned into a mutation
    goes to Junctions (new-junction evidence, including IS-like pairs and junction-inferred deletions)
    or, for missing-coverage regions, to Other. Empty sections are dropped; pages are always made so
    the links never break.
    """
    tier = lambda e: e.extra.get("tier")
    sub = lambda e: e.extra.get("rank", (0, 0))[1]
    protein = [e for e in muts if tier(e) == 1]
    promoter = [e for e in muts if tier(e) == 2 and _is_intergenic(e)]
    intergenic = [e for e in muts if tier(e) == 3 and _is_intergenic(e)]
    claimed = {id(e) for e in protein + promoter + intergenic}
    rest = [e for e in muts if id(e) not in claimed]
    junctions = [e for e in other if e.category != "missing"]
    missing = [e for e in other if e.category == "missing"]

    def secs(*pairs):
        return [FigureSection(t, ev, b) for t, ev, b in pairs if ev]

    return [
        FigurePage("protein", "Protein changes", "Mutations that change a protein",
                   "Ordered with stop codons, frameshifts and lost genes first, then amino-acid changes.",
                   secs(("Stop, frameshift, or gene lost or interrupted", [e for e in protein if sub(e) == 0], ""),
                        ("Amino-acid changes", [e for e in protein if sub(e) != 0], ""))),
        FigurePage("intergenic", "Intergenic", "Mutations between genes",
                   "Changes upstream of a gene may alter how much of it is made.",
                   secs(("Likely promoter region", promoter, ""),
                        ("Other intergenic changes", intergenic, ""))),
        FigurePage("junctions", "Junctions", "New junctions breseq didn't assign to a mutation",
                   "Reads that join two distant parts of the genome. breseqy groups pairs that look like an "
                   "insertion sequence (IS) jumping into a new site, and junctions that look like deletions. "
                   "Treat these as leads to check, not confirmed mutations.",
                   secs(*((CATEGORY_LABELS.get(c, c), [e for e in junctions if e.category == c], "")
                          for c in dict.fromkeys(e.category for e in junctions)))),
        FigurePage("other", "Other", "Silent changes, possible sequencing errors and other evidence",
                   "Usually the least likely to matter.",
                   secs(("Silent codon changes", [e for e in rest if tier(e) == 3 and sub(e) == 0], ""),
                        ("Other changes", [e for e in rest if tier(e) in (2, 3) and not (tier(e) == 3 and sub(e) == 0)], ""),
                        ("Possible sequencing errors (repeat or homopolymer runs)", [e for e in rest if tier(e) == 4], ""),
                        ("Missing coverage breseq didn't assign to a mutation", missing,
                         "Regions with few or no reads. Often repeats or real deletions breseq couldn't resolve."))),
    ]


def link_into_breseq_index(index: Path, out: Path, pages: list[FigurePage], report_page: Path) -> bool:
    """Put a row of breseqy links (one per figure page, plus the full report) at the top of
    breseq's output/index.html, just under its navigation bar.

    The links sit between marker comments, so building the report again replaces them instead of
    adding a second copy. breseq writes this page as ISO-8859-1, so it is read and written as latin-1
    to leave every other byte unchanged. Returns False if the page has no recognisable nav bar.
    """
    text = index.read_text(encoding="latin-1")
    while (a := text.find(LINK_START)) >= 0:
        b = text.find(LINK_END, a)
        if b < 0:
            break
        text = text[:a] + text[b + len(LINK_END):]
    anchor = text.find("</td></tr></table>", max(0, text.find("command line log</a>")))
    if "command line log</a>" not in text or anchor < 0:
        return False
    anchor += len("</td></tr></table>")
    start = index.parent
    links = " | ".join(f'<a href="{_relpath(out / pg.filename, start)}"><b>{escape(pg.title)}</b> ({pg.count})</a>'
                       for pg in pages)
    snippet = (f"{LINK_START}\n<div style=\"margin:6px 0;padding:6px 10px;background:#eef3fb;"
               f"border:1px solid #c9d6ea;border-radius:6px\"><b>breseqy figures:</b> {links} | "
               f"<a href=\"{_relpath(report_page, start)}\">full breseqy report</a></div>\n{LINK_END}")
    index.write_text(text[:anchor] + snippet + text[anchor:], encoding="latin-1")
    return True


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
    ap.add_argument("--no-unmapped", action="store_true",
                    help="don't copy unmatched reads to RUN/unmapped_reads (they're still checked for missing DNA)")
    ap.add_argument("--genetic-code", type=int, default=None,
                    help="NCBI genetic code for genes without /transl_table (default 11, or what the "
                         "breseqy run used)")
    ap.add_argument("--min-frequency", type=float, default=30,
                    help="polymorphism mode: initially hide mutations below this %% of reads (default 30)")
    a = ap.parse_args(argv)
    try:
        res = build_report(a.run, a.reference, a.out, png=not a.no_png, pdf=not a.no_pdf,
                           save_unmapped=not a.no_unmapped, genetic_code=a.genetic_code,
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
