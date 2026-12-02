"""Turn GenomeDiff mutations/evidence into drawable events with gene and
protein consequences and a plain-English sentence."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Callable

from breseqy.report.gd import GDItem, GenomeDiff
from breseqy.report.reference import Feature, Reference, revcomp, translate

DOWNSTREAM_READ = 6000      # bp read past a gene end when a frameshift loses its stop
PROMOTER_WINDOW = 400       # bp upstream of a start that counts as "promoter region"
IS_RE = re.compile(r"\b(IS[A-Za-z]{0,6}\d+[A-Za-z]?|Tn\d+)\b")

CATEGORY_LABELS = {
    "snp": "Point mutation", "indel": "Small indel", "substitution": "Substitution",
    "deletion": "Deletion", "insertion": "Insertion", "mobile": "Mobile element insertion",
    "amplification": "Amplification", "inversion": "Inversion", "conversion": "Gene conversion",
    "missing": "Missing coverage", "junction": "New junction",
}
SEVERITY_ORDER = {"high": 0, "moderate": 1, "low": 2, "noncoding": 3, "unknown": 4}


@dataclass
class ProteinChange:
    kind: str              # synonymous | missense | nonsense | frameshift | inframe_deletion |
                           # inframe_insertion | stop_lost | start_lost | deleted | interrupted |
                           # amplified | inverted | partial_deletion
    ref_len: int           # aa, without stop
    new_len: int | None = None
    aa_start: int | None = None   # first affected residue (1-based)
    aa_end: int | None = None
    label: str = ""        # e.g. I615T, fs*12, Δ12-20
    detail: str = ""


@dataclass
class GeneHit:
    feature: Feature
    relation: str          # coding | whole | partial | promoter | upstream | downstream | inside
    nt_start: int | None = None   # position(s) within the gene, 1-based along its strand
    nt_end: int | None = None
    distance: int | None = None   # for promoter/upstream/downstream
    protein: ProteinChange | None = None
    fraction: float | None = None  # fraction of gene affected (spans)
    domains: list = field(default_factory=list)       # ProteinFeature list (milestone 5)
    families: list = field(default_factory=list)
    domain_status: str = ""
    domain_note: str = ""
    hemes: object = None      # hemes.HemeScan for the reference protein


@dataclass
class Event:
    key: str                       # stable id, e.g. "SNP_1"
    type: str                      # GD type
    category: str
    seq_id: str
    start: int
    end: int
    items: list[GDItem]
    title: str = ""
    change: str = ""               # e.g. "C→T", "Δ1,209 bp", "+IS1 (1,330 bp)"
    sentence: str = ""
    severity: str = "unknown"
    frequency: float = 1.0
    genes: list[GeneHit] = field(default_factory=list)
    extra: dict = field(default_factory=dict)   # type-specific drawing info
    assigned: bool = True          # False for unassigned evidence
    notes: list[str] = field(default_factory=list)

    @property
    def size(self) -> int:
        return self.end - self.start + 1

    @property
    def category_label(self) -> str:
        return CATEGORY_LABELS.get(self.category, self.category)

    def gene_names(self) -> str:
        names = []
        for h in self.genes:
            if h.relation in ("coding", "whole", "partial", "inside"):
                names.append(h.feature.label)
        if not names:
            names = [f"{h.feature.label} ({h.relation})" for h in self.genes if h.relation == "promoter"]
        return ", ".join(dict.fromkeys(names))


# ------------------------------------------------------------- helpers
def fmt_bp(n: int) -> str:
    if abs(n) >= 1_000_000:
        return f"{n / 1e6:.2f} Mb"
    if abs(n) >= 10_000:
        return f"{n / 1e3:.1f} kb"
    return f"{n:,} bp"


def gene_offset(f: Feature, pos: int) -> int:
    """1-based position of genome coordinate pos within gene f (along its strand)."""
    L = f.seq_len or 10 ** 12
    if f.strand > 0:
        return (pos - f.start) % L + 1
    return (f.end - pos) % L + 1


def _apply(ref: Reference, f: Feature, m: GDItem, new_seq: str, a: int, b: int, insert_after: bool):
    """Gene DNA (oriented) after replacing genome [a,b] with new_seq (or inserting after a).

    Returns (mutated_cds_plus_downstream, ref_cds_plus_downstream) or None if the
    change removes the start codon."""
    L = ref.length(f.seq_id)
    if f.wraps or not L:
        return None
    ext = DOWNSTREAM_READ
    if f.strand > 0:
        lo, hi = f.start, min(f.end + ext, L)
    else:
        lo, hi = max(f.start - ext, 1), f.end
    genome = ref.subseq(f.seq_id, lo, hi)
    if not genome:
        return None
    # start codon must survive
    sc_lo, sc_hi = (f.start, f.start + 2) if f.strand > 0 else (f.end - 2, f.end)
    if not insert_after and a <= sc_hi and b >= sc_lo:
        return "START_LOST"
    if insert_after and f.strand > 0 and sc_lo <= a < sc_hi:
        return "START_LOST"
    if insert_after and f.strand < 0 and sc_lo <= a < sc_hi:
        return "START_LOST"
    ia, ib = a - lo, b - lo + 1  # 0-based slice in genome window
    if insert_after:
        ia = ib = a - lo + 1
    ia, ib = max(ia, 0), min(max(ib, 0), len(genome))
    mut = genome[:ia] + new_seq + genome[ib:]
    if f.strand > 0:
        return mut, genome
    return revcomp(mut), revcomp(genome)


def _protein_change(ref: Reference, f: Feature, mutated: str, wt: str) -> ProteinChange:
    code = f.transl_table
    ref_full = translate(wt[: f.length], to_stop=False, table=code)
    ref_p = translate(wt, to_stop=True, table=code).rstrip("*")
    ref_len = len(ref_full.rstrip("*"))
    new_p = translate(mutated, to_stop=True, table=code)
    has_stop = new_p.endswith("*")
    new_p = new_p.rstrip("*")
    if ref_p:
        ref_p = "M" + ref_p[1:]
    if new_p:
        new_p = "M" + new_p[1:]
    if new_p == ref_p:
        return ProteinChange("synonymous", ref_len, len(new_p), detail="no change to the protein")
    i = next((k for k in range(min(len(ref_p), len(new_p))) if ref_p[k] != new_p[k]), min(len(ref_p), len(new_p)))
    dna_delta = len(mutated) - len(wt)
    aa1 = i + 1
    if dna_delta % 3 != 0:
        tail = len(new_p) - i
        lbl = f"{ref_p[i] if i < len(ref_p) else ''}{aa1}fs"
        detail = (f"frameshift at amino acid {aa1}; the protein ends after {len(new_p)} of "
                  f"{ref_len} amino acids" + ("" if has_stop else " (no new stop found nearby)"))
        return ProteinChange("frameshift", ref_len, len(new_p), aa1, ref_len, lbl, detail) if tail >= 0 else \
            ProteinChange("frameshift", ref_len, len(new_p), aa1, ref_len, lbl, detail)
    if len(new_p) < len(ref_p) and new_p == ref_p[: len(new_p)] and dna_delta == 0:
        lbl = f"{ref_p[i]}{aa1}*"
        return ProteinChange("nonsense", ref_len, len(new_p), aa1, ref_len, lbl,
                             f"premature stop codon at amino acid {aa1}; the protein is cut to "
                             f"{len(new_p)} of {ref_len} amino acids ({100 * len(new_p) / max(ref_len, 1):.0f}%)")
    if len(new_p) > len(ref_p) and new_p[: len(ref_p)] == ref_p and dna_delta == 0:
        return ProteinChange("stop_lost", ref_len, len(new_p), ref_len, len(new_p), f"*{ref_len + 1}ext",
                             f"stop codon lost; the protein is extended by {len(new_p) - len(ref_p)} amino acids")
    if dna_delta == 0:
        diffs = [(k, ref_p[k], new_p[k]) for k in range(min(len(ref_p), len(new_p))) if ref_p[k] != new_p[k]]
        if len(new_p) < len(ref_p):
            k = len(new_p)
            return ProteinChange("nonsense", ref_len, len(new_p), diffs[0][0] + 1 if diffs else k + 1, ref_len,
                                 f"{ref_p[k]}{k + 1}*", f"premature stop codon; protein cut to {len(new_p)} of {ref_len} aa")
        lbl = ",".join(f"{r}{k + 1}{n}" for k, r, n in diffs[:3]) + ("…" if len(diffs) > 3 else "")
        names = _aa_names(diffs)
        return ProteinChange("missense", ref_len, len(new_p), diffs[0][0] + 1, diffs[-1][0] + 1, lbl,
                             f"amino acid change {names}")
    # in-frame indel
    n_aa = abs(dna_delta) // 3
    if dna_delta < 0:
        return ProteinChange("inframe_deletion", ref_len, len(new_p), aa1, aa1 + n_aa - 1,
                             f"Δ{aa1}–{aa1 + n_aa - 1}" if n_aa > 1 else f"Δ{ref_p[i] if i < len(ref_p) else ''}{aa1}",
                             f"in-frame deletion of {n_aa} amino acid{'s' if n_aa != 1 else ''} at position {aa1}"
                             + (f"; protein now {len(new_p)} aa" if abs(len(new_p) - (ref_len - n_aa)) > 1 else ""))
    return ProteinChange("inframe_insertion", ref_len, len(new_p), aa1, aa1,
                         f"ins{n_aa}aa@{aa1}",
                         f"in-frame insertion of {n_aa} amino acid{'s' if n_aa != 1 else ''} after position {aa1 - 1}"
                         + (f"; protein now {len(new_p)} aa" if abs(len(new_p) - (ref_len + n_aa)) > 1 else ""))


_AA3 = dict(A="Ala", R="Arg", N="Asn", D="Asp", C="Cys", Q="Gln", E="Glu", G="Gly", H="His", I="Ile",
            L="Leu", K="Lys", M="Met", F="Phe", P="Pro", S="Ser", T="Thr", W="Trp", Y="Tyr", V="Val",
            X="Xaa")


def _aa_names(diffs) -> str:
    return ", ".join(f"{_AA3.get(r, r)}{k + 1}→{_AA3.get(n, n)}" for k, r, n in diffs[:3])


def _gene_hits_span(ref: Reference, seq_id: str, a: int, b: int, types=None) -> list[GeneHit]:
    hits = []
    for f in ref.features_in(seq_id, a, b, types):
        if f.type == "repeat_region" and f.category != "mobile":
            continue
        inside = (f.start >= a and f.end <= b) if not f.wraps else False
        lo, hi = max(a, f.start) if not f.wraps else a, min(b, f.end) if not f.wraps else b
        g1, g2 = sorted((gene_offset(f, lo), gene_offset(f, hi)))
        frac = min(1.0, (g2 - g1 + 1) / max(f.length, 1))
        hits.append(GeneHit(f, "whole" if inside else "partial", g1, g2, fraction=1.0 if inside else frac))
    return hits


def _flanking(ref: Reference, seq_id: str, a: int, b: int) -> list[GeneHit]:
    """Genes on either side of an intergenic change, with distance to their start/end."""
    feats = [f for f in ref.features.get(ref.resolve(seq_id), [])
             if f.type in ("CDS", "rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA") and not f.wraps]
    left = [f for f in feats if f.end < a]
    right = [f for f in feats if f.start > b]
    hits = []
    if left:
        L = max(left, key=lambda f: f.end)
        d = a - L.end
        rel = "promoter" if (L.strand < 0 and d <= PROMOTER_WINDOW) else ("upstream" if L.strand < 0 else "downstream")
        hits.append(GeneHit(L, rel, distance=d))
    if right:
        R = min(right, key=lambda f: f.start)
        d = R.start - b
        rel = "promoter" if (R.strand > 0 and d <= PROMOTER_WINDOW) else ("upstream" if R.strand > 0 else "downstream")
        hits.append(GeneHit(R, rel, distance=d))
    return hits


def _gene_phrase(f: Feature) -> str:
    prod = f.product.strip()
    base = f"{f.name} ({f.locus_tag})" if f.name and f.locus_tag else f.label
    if prod and prod.lower() not in ("hypothetical protein",):
        return f"{base}, {prod}"
    if prod:
        return f"{base} (hypothetical protein)"
    return base


def _intergenic_sentence(hits: list[GeneHit]) -> str:
    if not hits:
        return "no annotated genes nearby"
    parts = []
    for h in hits:
        if h.relation == "promoter":
            parts.append(f"{h.distance} bp upstream of the start of {_gene_phrase(h.feature)} "
                         "(possible promoter/regulatory effect)")
        elif h.relation == "upstream":
            parts.append(f"{h.distance:,} bp upstream of {h.feature.label}")
        else:
            parts.append(f"{h.distance:,} bp past the end of {h.feature.label}")
    return "; ".join(parts)


def _severity_from(hits: list[GeneHit]) -> str:
    kinds = {h.protein.kind for h in hits if h.protein}
    if kinds & {"frameshift", "nonsense", "start_lost", "deleted", "interrupted", "partial_deletion"}:
        return "high"
    if any(h.relation in ("whole", "partial") and h.feature.category != "mobile" for h in hits) and not kinds:
        return "high"
    if kinds & {"missense", "inframe_deletion", "inframe_insertion", "stop_lost", "amplified", "inverted"}:
        return "moderate"
    if kinds & {"synonymous"}:
        return "low"
    if any(h.relation in ("coding", "whole", "partial") for h in hits):
        return "moderate"
    return "noncoding"


# ------------------------------------------------- sequence-changing mutations
def _point_like(ev: Event, ref: Reference, m: GDItem, new_seq: str, a: int, b: int, insert_after: bool):
    feats = ref.features_in(ev.seq_id, a, b if not insert_after else a)
    coding = [f for f in feats if f.type in ("CDS", "rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA")
              or f.category == "mobile"]
    for f in coding:
        h = GeneHit(f, "coding", gene_offset(f, a), gene_offset(f, b))
        if h.nt_start > h.nt_end:
            h.nt_start, h.nt_end = h.nt_end, h.nt_start
        if f.is_coding and ref.has_sequence:
            res = _apply(ref, f, m, new_seq, a, b, insert_after)
            if res == "START_LOST":
                h.protein = ProteinChange("start_lost", len(ref.protein(f)), 0, 1, len(ref.protein(f)),
                                          "M1?", "the start codon is changed or removed, so the normal protein "
                                                 "is probably not made")
            elif res:
                h.protein = _protein_change(ref, f, *res)
        elif f.is_coding and m.get("aa_position"):
            ap = m.int("aa_position")
            kind = {"nonsynonymous": "missense", "synonymous": "synonymous",
                    "nonsense": "nonsense"}.get(m.get("snp_type", ""), "missense")
            h.protein = ProteinChange(kind, 0, None, ap, ap,
                                      f"{m.get('aa_ref_seq', '')}{ap}{m.get('aa_new_seq', '')}",
                                      f"amino acid {ap} {m.get('aa_ref_seq', '')}→{m.get('aa_new_seq', '')}")
        ev.genes.append(h)
    if not coding:
        ev.genes = _flanking(ref, ev.seq_id, a, b)


def build_mutation_event(m: GDItem, ref: Reference, run_has_poly: bool = False) -> Event:
    t = m.type
    sid = ref.resolve(m.seq_id)
    ev = Event(key=f"{t}_{m.id}", type=t, category="snp", seq_id=m.seq_id, start=m.start, end=m.end,
               items=[m], frequency=m.frequency)
    pos = m.start
    if t == "SNP":
        refb = ref.subseq(sid, pos, pos) or m.get("ref_seq", "?")
        ev.change = f"{refb}→{m.get('new_seq')}"
        _point_like(ev, ref, m, str(m.get("new_seq")), pos, pos, False)
    elif t == "SUB":
        size = m.int("size")
        ev.category = "substitution"
        refs = ref.subseq(sid, pos, pos + size - 1) or m.get("ref_seq", "")
        ev.change = f"{_short(refs)}→{_short(str(m.get('new_seq')))}"
        _point_like(ev, ref, m, str(m.get("new_seq")), pos, pos + size - 1, False)
    elif t == "INS":
        ins = str(m.get("new_seq"))
        ev.category = "indel" if len(ins) <= 50 else "insertion"
        ev.change = f"+{_short(ins)}" + (f" ({len(ins)} bp)" if len(ins) > 6 else "")
        ev.extra["inserted"] = len(ins)
        _point_like(ev, ref, m, ins, pos, pos, True)
        if len(ins) > 50:
            _attach_construct(ev, ref, pos, pos + 1, insert_seq=ins, name=f"{len(ins):,}-bp insertion")
    elif t == "DEL":
        size = m.int("size")
        ev.category = "indel" if size <= 50 else "deletion"
        ev.change = f"Δ{fmt_bp(size)}" if size > 6 else f"Δ{ref.subseq(sid, pos, pos + size - 1) or m.get('ref_seq', '')}"
        if size <= 50:
            _point_like(ev, ref, m, "", pos, pos + size - 1, False)
        else:
            _span_deletion(ev, ref, m, pos, pos + size - 1)
    elif t == "MOB":
        _mob(ev, ref, m)
    elif t == "AMP":
        size, n = m.int("size"), m.int("new_copy_number", 2)
        ev.category = "amplification"
        ev.change = f"×{n} copies of {fmt_bp(size)}"
        ev.extra["copies"] = n
        ev.genes = _amplified_hits(ref, sid, pos, pos + size - 1, n)
    elif t == "INV":
        size = m.int("size")
        ev.category = "inversion"
        ev.change = f"inversion of {fmt_bp(size)}"
        ev.genes = _inverted_hits(ref, sid, pos, pos + size - 1)
    elif t in ("CON", "INT"):
        size = m.int("size")
        ev.category = "conversion"
        ev.change = f"{fmt_bp(size)} replaced by copy of {m.get('region')}"
        ev.genes = _gene_hits_span(ref, sid, pos, pos + size - 1)
    ev.severity = _severity_from(ev.genes)
    ev.title, ev.sentence = describe(ev, ref)
    return ev


def _short(s: str, n: int = 12) -> str:
    return s if len(s) <= n else f"{s[:5]}…{s[-4:]}"


def _amplified_hits(ref: Reference, sid: str, a: int, b: int, copies: int) -> list[GeneHit]:
    hits = _gene_hits_span(ref, sid, a, b)
    for h in hits:
        if h.relation == "whole" and h.feature.is_coding:
            h.protein = ProteinChange("amplified", len(ref.protein(h.feature)), detail=f"{copies} copies")
    return hits


def _inverted_hits(ref: Reference, sid: str, a: int, b: int) -> list[GeneHit]:
    hits = _gene_hits_span(ref, sid, a, b)
    for h in hits:
        if h.relation == "partial" and h.feature.is_coding:
            h.protein = ProteinChange("interrupted", len(ref.protein(h.feature)),
                                      detail="disrupted by the inversion breakpoint")
    return hits


def _span_deletion(ev: Event, ref: Reference, m: GDItem | None, a: int, b: int) -> None:
    ev.genes = _gene_hits_span(ref, ev.seq_id, a, b)
    for h in ev.genes:
        f = h.feature
        if not f.is_coding:
            continue
        plen = len(ref.protein(f))
        if h.relation == "whole":
            h.protein = ProteinChange("deleted", plen, 0, 1, plen, "deleted", "the whole gene is deleted")
            continue
        res = _apply(ref, f, m, "", a, b, False) if ref.has_sequence else None
        if res == "START_LOST":
            h.protein = ProteinChange("start_lost", plen, 0, 1, plen, "5′ deleted",
                                      f"the start of the gene is deleted ({100 * (h.fraction or 0):.0f}% of the gene), "
                                      "so the protein is probably not made")
        elif res:
            pc = _protein_change(ref, f, *res)
            pc.kind = "partial_deletion" if pc.kind in ("inframe_deletion", "frameshift", "nonsense") else pc.kind
            pc.detail = f"{100 * (h.fraction or 0):.0f}% of the gene is deleted; " + pc.detail
            h.protein = pc
    if not ev.genes:
        ev.genes = _flanking(ref, ev.seq_id, a, b)


def _mob(ev: Event, ref: Reference, m: GDItem) -> None:
    ev.category = "mobile"
    name = str(m.get("repeat_name", "element"))
    dup = m.int("duplication_size")
    strand = m.int("strand", 1)
    ev.extra.update(element=name, element_strand=strand, duplication=dup)
    elen = _element_length(ref, name)
    ev.extra["element_length"] = elen
    ev.change = f"+{name}" + (f" ({fmt_bp(elen)})" if elen else "")
    site = m.start
    ev.end = site + max(dup, 1) - 1
    feats = [f for f in ref.features_in(ev.seq_id, site, site) if f.category != "mobile"]
    for f in feats:
        h = GeneHit(f, "coding", gene_offset(f, site), gene_offset(f, site))
        if f.is_coding:
            plen = len(ref.protein(f))
            aa = max(1, (h.nt_start - 1) // 3)
            orient = "same" if strand == f.strand else "opposite"
            h.protein = ProteinChange("interrupted", plen, aa, aa + 1, plen, f"::{name}@{aa}",
                                      f"interrupted after amino acid {aa} of {plen} "
                                      f"({100 * aa / max(plen, 1):.0f}% of the protein kept); element in the "
                                      f"{orient} orientation as the gene")
        ev.genes.append(h)
    if not feats:
        ev.genes = _flanking(ref, ev.seq_id, site, site)
    from breseqy.report.insertion import find_element_copy
    copy = find_element_copy(ref, name)
    if copy:
        orient = 1 if strand == copy.strand else -1
        ev.extra["element_length"] = copy.length
        _attach_construct(ev, ref, site + max(dup, 1) - 1 if dup else site - 1, site,
                          (copy.seq_id, copy.start, copy.end, orient), name=name)
    else:
        ev.notes.append(f"No annotated copy of {name} was found in the reference, so the genes inside it "
                        "can't be shown.")


def _attach_construct(ev: Event, ref: Reference, left_end: int, right_start: int,
                      insert=None, insert_seq=None, name="inserted DNA") -> None:
    from breseqy.report.insertion import build_construct, summarize
    try:
        c = build_construct(ref, ev.seq_id, left_end, right_start, insert, insert_seq, name)
    except Exception as exc:  # analysis is advisory; never break the report
        ev.notes.append(f"Expression analysis of the inserted DNA failed: {exc}")
        return
    if c is None:
        return
    ev.extra["construct"] = c
    ev.extra["expression_summary"] = summarize(c)
    # draw the element arrow the way its main gene points in the new location
    genes = [f for f in c.features if f.role == "insert" and not f.truncated]
    if genes:
        ev.extra["element_strand"] = max(genes, key=lambda f: f.b - f.a).strand


def _element_length(ref: Reference, name: str) -> int:
    lens = []
    for feats in ref.features.values():
        for f in feats:
            if f.category == "mobile" and name and (name in f.product or name in f.label or name in f.name):
                lens.append(f.length)
    if not lens:
        return 0
    return max(set(lens), key=lens.count)


# ------------------------------------------------------- unassigned evidence
def _clean_gene_name(name: str) -> str:
    """breseq writes '–/–' for no genes and 'A/B' for intergenic between A and B."""
    parts = [x.strip() for x in name.replace("–", "-").split("/")]
    parts = [x for x in parts if x and x != "-"]
    if not parts:
        return ""
    if len(parts) == 2:
        return f"between {parts[0]} and {parts[1]}"
    return parts[0]


def _jc_side(jc: GDItem, n: int) -> dict:
    p = f"side_{n}_"
    return {
        "seq_id": str(jc.fields.get(p + "seq_id")), "pos": jc.int(p + "position"),
        "strand": jc.int(p + "strand"), "redundant": jc.attrs.get(p + "redundant", "0") == "1",
        "gene_name": _clean_gene_name(jc.attrs.get(p + "gene_name", "")), "gene_product": jc.attrs.get(p + "gene_product", ""),
        "gene_position": jc.attrs.get(p + "gene_position", ""),
    }


def _element_name(*products: str) -> str:
    for p in products:
        m = IS_RE.search(p or "")
        if m:
            return m.group(1)
    return "repeat element"


ORIGIN_SLOP = 10   # a junction from a replicon's last base back to its first is just the circle closing


def interpret_junctions(jcs: list[GDItem], ref: Reference, pair_window: int = 40,
                        coverage: Callable[[str, int, int], float | None] | None = None,
                        junction_only: frozenset[str] = frozenset()) -> list[Event]:
    """Group unassigned JC items into the events they most likely are. All of these are inferred.

    Pairs: IS-like insertions (one side in a repeat; ported from viewvariants/breseq_junction_view.py),
    inversions (a (−,−) and a (+,+) junction at the two ends of a segment), and insertions of DNA
    from another replicon or from a junction-only reference such as a contig of unmatched reads.
    Single junctions: deletions, tandem duplications (checked against read coverage when
    `coverage(seq_id, a, b)` can give the depth relative to the replicon's average), and anything
    else as a plain new junction, described by what it connects.

    breseq's strand convention: a side with strand −1 contributes reference DNA ending at its
    position, +1 DNA starting at it."""
    events: list[Event] = []
    used: set[str] = set()
    cands = []
    for jc in jcs:
        s1, s2 = _jc_side(jc, 1), _jc_side(jc, 2)
        if s1["redundant"] != s2["redundant"]:
            rep, uni = (s1, s2) if s1["redundant"] else (s2, s1)
            cands.append((jc, rep, uni))
    for i, (jA, rA, uA) in enumerate(cands):
        if jA.id in used:
            continue
        best = None
        for jB, rB, uB in cands[i + 1:]:
            if jB.id in used or uB["seq_id"] != uA["seq_id"] or uB["strand"] == uA["strand"]:
                continue
            d = abs(uB["pos"] - uA["pos"])
            if (d <= pair_window and rA["seq_id"] == rB["seq_id"]
                    and 50 <= abs(rA["pos"] - rB["pos"]) <= 20000 and rA["strand"] != rB["strand"]):
                if best is None or d < best[0]:
                    best = (d, jB, rB, uB)
        if best:
            _, jB, rB, uB = best
            used.update([jA.id, jB.id])
            events.append(_jc_insertion(jA, rA, uA, jB, rB, uB, ref))
    events += _pair_inversions([jc for jc in jcs if jc.id not in used], ref, used, pair_window)
    events += _pair_foreign_insertions([jc for jc in jcs if jc.id not in used], ref, used, pair_window,
                                       junction_only)
    for jc in jcs:
        if jc.id in used:
            continue
        s1, s2 = _jc_side(jc, 1), _jc_side(jc, 2)
        a, b = (s1, s2) if s1["pos"] <= s2["pos"] else (s2, s1)
        freq = jc.float("frequency", 1.0) or 1.0
        same = s1["seq_id"] == s2["seq_id"]
        unique = not a["redundant"] and not b["redundant"]
        if same and unique and a["strand"] == -1 and b["strand"] == 1 and b["pos"] - a["pos"] > 1:
            ev = Event(key=f"JC_{jc.id}", type="JC", category="deletion", seq_id=a["seq_id"],
                       start=a["pos"] + 1, end=b["pos"] - 1, items=[jc], assigned=False, frequency=freq)
            ev.change = f"Δ{fmt_bp(ev.size)} (from junction)"
            _span_deletion(ev, ref, None, ev.start, ev.end)
        elif (same and unique and a["strand"] == 1 and b["strand"] == -1 and b["pos"] > a["pos"]
              and not _closes_circle(ref, a, b)):
            ev = _jc_duplication(jc, a, b, ref, coverage, freq)
        else:
            ev = Event(key=f"JC_{jc.id}", type="JC", category="junction", seq_id=s1["seq_id"],
                       start=s1["pos"], end=s1["pos"], items=[jc], assigned=False, frequency=freq)
            ev.extra.update(side1=s1, side2=s2)
            if not same:
                foreign = [x["seq_id"] for x in (s1, s2) if _is_foreign(ref, x["seq_id"], junction_only)]
                ev.extra.update(link="contig" if foreign else "replicon", foreign=foreign[0] if foreign else "")
            elif a["strand"] == b["strand"]:
                ev.extra["link"] = "flipped"
            ev.change = f"{s1['seq_id']}:{s1['pos']:,} ↔ {s2['seq_id']}:{s2['pos']:,}"
            for s in (s1, s2):
                for f in ref.features_in(s["seq_id"], s["pos"], s["pos"]):
                    ev.genes.append(GeneHit(f, "coding", gene_offset(f, s["pos"]), gene_offset(f, s["pos"])))
        ev.severity = _severity_from(ev.genes)
        ev.title, ev.sentence = describe(ev, ref)
        events.append(ev)
    return events


def _jc_insertion(jA, rA, uA, jB, rB, uB, ref: Reference) -> Event:
    if uA["strand"] == 1:
        jr, rr, ur, jl, rl, ul = jA, rA, uA, jB, rB, uB
    else:
        jr, rr, ur, jl, rl, ul = jB, rB, uB, jA, rA, uA
    left_end, right_start = ul["pos"], ur["pos"]
    dup = left_end - right_start + 1
    e1, e2 = sorted([rA["pos"], rB["pos"]])
    forward = rr["strand"] == -1
    name = _element_name(rA["gene_product"], rB["gene_product"])
    site = min(left_end, right_start)
    freq = min(jA.float("frequency", 1.0) or 1.0, jB.float("frequency", 1.0) or 1.0)
    ev = Event(key=f"JC_{jl.id}_{jr.id}", type="JC", category="mobile", seq_id=ul["seq_id"],
               start=site, end=max(left_end, right_start), items=[jl, jr], assigned=False, frequency=freq)
    ev.extra.update(element=name, element_strand=1 if forward else -1, duplication=max(dup, 0),
                    element_length=e2 - e1 + 1, element_copy=(rA["seq_id"], e1, e2),
                    left_end=left_end, right_start=right_start,
                    insert_strand=1 if forward else -1)    # element_strand may be redrawn by the gene direction
    _attach_construct(ev, ref, left_end, right_start, (rA["seq_id"], e1, e2, 1 if forward else -1), name=name)
    ev.change = f"+{name} ({fmt_bp(e2 - e1 + 1)})"
    ev.genes = _site_hits(ref, ev.seq_id, site, name)
    ev.severity = _severity_from(ev.genes)
    ev.title, ev.sentence = describe(ev, ref)
    return ev


def _site_hits(ref: Reference, seq_id: str, site: int, name: str) -> list[GeneHit]:
    """Genes interrupted by DNA inserted at `site`, or the genes on either side."""
    hits = []
    for f in [f for f in ref.features_in(seq_id, site, site) if f.category != "mobile"]:
        h = GeneHit(f, "coding", gene_offset(f, site), gene_offset(f, site))
        if f.is_coding:
            plen = len(ref.protein(f))
            aa = max(1, (h.nt_start - 1) // 3)
            h.protein = ProteinChange("interrupted", plen, aa, aa + 1, plen, f"::{name}@{aa}",
                                      f"interrupted after amino acid {aa} of {plen} "
                                      f"({100 * aa / max(plen, 1):.0f}% of the protein kept)")
        hits.append(h)
    return hits or _flanking(ref, seq_id, site, site)


def _is_foreign(ref: Reference, seq_id: str, junction_only: frozenset[str]) -> bool:
    """A junction-only reference (e.g. a contig of unmatched reads) rather than a reference replicon."""
    return seq_id in junction_only or not ref.length(seq_id)


def _closes_circle(ref: Reference, a: dict, b: dict) -> bool:
    L = ref.length(a["seq_id"])
    return bool(L) and a["pos"] <= ORIGIN_SLOP and b["pos"] >= L - ORIGIN_SLOP


def _jc_freq(*jcs: GDItem) -> float:
    return min(jc.float("frequency", 1.0) or 1.0 for jc in jcs)


def _jc_duplication(jc: GDItem, a: dict, b: dict, ref: Reference, coverage, freq: float) -> Event:
    """[..b][a..]: the end of segment a..b joined back to its start, i.e. two copies in a row."""
    ev = Event(key=f"JC_{jc.id}", type="JC", category="amplification", seq_id=a["seq_id"],
               start=a["pos"], end=b["pos"], items=[jc], assigned=False, frequency=freq)
    ratio = None
    if coverage:
        try:
            ratio = coverage(ev.seq_id, ev.start, ev.end)
        except Exception:      # coverage is a cross-check; never break the report over it
            ratio = None
    ev.extra.update(copies=2, coverage_ratio=ratio)
    ev.change = f"×2 copies of {fmt_bp(ev.size)} (from junction)"
    ev.genes = _amplified_hits(ref, ev.seq_id, ev.start, ev.end, 2)
    return ev


def _pair_inversions(jcs: list[GDItem], ref: Reference, used: set[str], window: int) -> list[Event]:
    """An inversion of a..b leaves two junctions: (a-1, −)↔(b, −) and (a, +)↔(b+1, +)."""
    minus, plus = [], []
    for jc in jcs:
        s1, s2 = _jc_side(jc, 1), _jc_side(jc, 2)
        if s1["seq_id"] != s2["seq_id"] or s1["redundant"] or s2["redundant"] or s1["strand"] != s2["strand"]:
            continue
        lo, hi = sorted((s1["pos"], s2["pos"]))
        if hi - lo >= 2:
            (minus if s1["strand"] < 0 else plus).append((jc, s1["seq_id"], lo, hi))
    out = []
    for jA, sid, x1, y1 in minus:
        best = None
        for jB, sid_b, x2, y2 in plus:
            if jB.id in used or sid_b != sid:
                continue
            dx, dy = abs(x2 - (x1 + 1)), abs(y2 - (y1 + 1))
            if dx <= window and dy <= window and (best is None or dx + dy < best[0]):
                best = (dx + dy, jB)
        if best:
            jB = best[1]
            used.update([jA.id, jB.id])
            ev = Event(key=f"JC_{jA.id}_{jB.id}", type="JC", category="inversion", seq_id=sid, start=x1 + 1,
                       end=y1, items=[jA, jB], assigned=False, frequency=_jc_freq(jA, jB))
            ev.change = f"inversion of {fmt_bp(ev.size)} (from junctions)"
            ev.genes = _inverted_hits(ref, sid, ev.start, ev.end)
            ev.severity = _severity_from(ev.genes)
            ev.title, ev.sentence = describe(ev, ref)
            out.append(ev)
    return out


def _pair_foreign_insertions(jcs: list[GDItem], ref: Reference, used: set[str], window: int,
                             junction_only: frozenset[str]) -> list[Event]:
    """Two junctions from the same spot on one replicon (the target) into another sequence (a
    plasmid, another chromosome or a junction-only contig): that DNA was inserted there."""
    cross = [(jc, _jc_side(jc, 1), _jc_side(jc, 2)) for jc in jcs]
    cross = [c for c in cross if ref.resolve(c[1]["seq_id"]) != ref.resolve(c[2]["seq_id"])]
    cands = []
    for i, (jA, a1, a2) in enumerate(cross):
        for jB, b1, b2 in cross[i + 1:]:
            for tA, oA in ((a1, a2), (a2, a1)):
                for tB, oB in ((b1, b2), (b2, b1)):
                    if (tA["seq_id"] != tB["seq_id"] or oA["seq_id"] != oB["seq_id"]
                            or tA["redundant"] or tB["redundant"] or tA["strand"] == tB["strand"]
                            or oA["strand"] == oB["strand"] or abs(tA["pos"] - tB["pos"]) > window
                            or _is_foreign(ref, tA["seq_id"], junction_only)):
                        continue
                    # when both sides would fit (a plasmid joined to a chromosome), the bigger one is the target
                    score = (-ref.length(tA["seq_id"]), abs(tA["pos"] - tB["pos"]))
                    cands.append((score, (jA, tA, oA, jB, tB, oB)))
    out = []
    for _, (jA, tA, oA, jB, tB, oB) in sorted(cands, key=lambda c: c[0]):
        if jA.id in used or jB.id in used:
            continue
        used.update([jA.id, jB.id])
        out.append(_jc_foreign_insertion(jA, tA, oA, jB, tB, oB, ref, window, junction_only))
    return out


def _jc_foreign_insertion(jA, tA, oA, jB, tB, oB, ref: Reference, window: int,
                          junction_only: frozenset[str]) -> Event:
    # left junction: target DNA ends at left_end (−); right junction: target DNA starts at right_start (+)
    (jl, tl, ol), (jr, tr, or_) = ((jA, tA, oA), (jB, tB, oB)) if tA["strand"] < 0 else ((jB, tB, oB), (jA, tA, oA))
    left_end, right_start = tl["pos"], tr["pos"]
    src, Ls = ol["seq_id"], ref.length(ol["seq_id"])
    forward = ol["strand"] > 0                 # the inserted DNA reads upward from the left junction
    start, end = (ol["pos"], or_["pos"]) if forward else (or_["pos"], ol["pos"])
    wraps = end < start
    length = (Ls - start + 1 + end if Ls else 0) if wraps else end - start + 1
    whole = bool(Ls) and length >= Ls - 2 * window
    site = min(left_end, right_start)
    ev = Event(key=f"JC_{jl.id}_{jr.id}", type="JC", category="insertion", seq_id=tl["seq_id"], start=site,
               end=max(left_end, right_start), items=[jl, jr], assigned=False, frequency=_jc_freq(jl, jr))
    ev.extra.update(element=src, element_strand=1 if forward else -1, element_length=length,
                    duplication=max(left_end - right_start + 1, 0), insert_source=src,
                    insert_kind="contig" if _is_foreign(ref, src, junction_only) else "replicon",
                    insert_whole=whole, insert_range=(start, end), left_end=left_end, right_start=right_start,
                    insert_strand=1 if forward else -1)
    ev.change = f"+{src}" + (f" ({fmt_bp(length)})" if length else "")
    ev.genes = _site_hits(ref, ev.seq_id, site, src)
    ev.severity = _severity_from(ev.genes)
    ev.title, ev.sentence = describe(ev, ref)
    return ev


def build_mc_event(mc: GDItem, ref: Reference) -> Event:
    ev = Event(key=f"MC_{mc.id}", type="MC", category="missing", seq_id=mc.seq_id,
               start=mc.int("start"), end=mc.int("end"), items=[mc], assigned=False)
    ev.change = f"no reads over {fmt_bp(ev.size)}"
    ev.genes = _gene_hits_span(ref, ev.seq_id, ev.start, ev.end) or _flanking(ref, ev.seq_id, ev.start, ev.end)
    ev.severity = "unknown"
    ev.title, ev.sentence = describe(ev, ref)
    return ev


# ------------------------------------------------------------ sentences
def describe(ev: Event, ref: Reference) -> tuple[str, str]:
    title, sentence = _describe(ev, ref)
    notes = [h.domain_note for h in ev.genes if h.domain_note]
    if notes:
        sentence += " " + " ".join(dict.fromkeys(notes[:2]))
    summ = ev.extra.get("expression_summary")
    if summ:
        sentence += f" Possible effects on nearby genes: it {summ} (see the inserted-DNA diagram)."
    return title, sentence


def _describe(ev: Event, ref: Reference) -> tuple[str, str]:
    where = f"{ev.seq_id}:{ev.start:,}" + (f"–{ev.end:,}" if ev.end > ev.start and ev.category not in ("mobile",) else "")
    inside = [h for h in ev.genes if h.relation in ("coding", "whole", "partial", "inside")]
    prot = [h for h in inside if h.protein]
    freq = "" if ev.frequency >= 0.999 else f" Present in {100 * ev.frequency:.0f}% of reads."
    if ev.category == "missing":
        genes = ", ".join(h.feature.label for h in inside[:6]) + ("…" if len(inside) > 6 else "")
        s = (f"No reads mapped to {fmt_bp(ev.size)} at {where}"
             + (f", covering {genes}" if genes else "") +
             ". This often means a deletion whose exact ends breseq couldn't resolve, or a region "
             "too repetitive to map; check the junction evidence nearby.")
        return f"Missing coverage {fmt_bp(ev.size)}" + (f" ({genes})" if genes else ""), s
    if ev.category == "junction":
        s1, s2 = ev.extra["side1"], ev.extra["side2"]
        g1 = s1["gene_name"] or "intergenic"
        g2 = s2["gene_name"] or "intergenic"
        joined = f"Reads join {s1['seq_id']}:{s1['pos']:,} ({g1}) to {s2['seq_id']}:{s2['pos']:,} ({g2})"
        link = ev.extra.get("link")
        if link == "replicon":
            return (f"New junction {s1['seq_id']} ↔ {s2['seq_id']}",
                    f"{joined}, two different DNA molecules in the reference. A plasmid joining the chromosome "
                    "(integration, or a co-integrate) leaves a pair of junctions like this; only one end was "
                    "found here." + freq)
        if link == "contig":
            return (f"New junction {s1['seq_id']} ↔ {s2['seq_id']}",
                    f"{joined}. {ev.extra['foreign']} is one of the extra sequences given as junction-only references (for "
                    "example a contig pieced together from reads that didn't match the reference), so this may "
                    "be one end of an insertion of that DNA; the other end wasn't found." + freq)
        if link == "flipped":
            span = fmt_bp(abs(s2["pos"] - s1["pos"]))
            return (f"New junction {g1} ↔ {g2}",
                    f"{joined}, with the two sides in opposite orientations, as at one end of an inversion of the "
                    f"{span} between them; the matching other end wasn't found." + freq)
        s = (f"{joined}, a connection not present in the reference. It may be a rearrangement, an insertion, "
             "or part of a larger event breseq couldn't fully resolve." + freq)
        return f"New junction {g1} ↔ {g2}", s
    if ev.category == "insertion" and ev.type == "JC":
        x = ev.extra
        src, a, b, n = x["insert_source"], *x["insert_range"], x["element_length"]
        at = f"{ev.seq_id}:{ev.start:,}"
        if x["insert_whole"]:
            what = f"All of {src} ({fmt_bp(n)}) appears to be joined into {ev.seq_id} at {at}"
        else:
            what = (f"Part of {src} ({a:,}–{b:,}" + (f", {fmt_bp(n)}" if n else "") + f") appears to be "
                    f"inserted at {at}")
        if prot:
            s = f"{what}, inside {_gene_phrase(prot[0].feature)}: {prot[0].protein.detail}."
        elif inside:
            s = f"{what}, inside {_gene_phrase(inside[0].feature)}."
        else:
            s = f"{what}, between genes: {_intergenic_sentence(ev.genes)}."
        if x["insert_kind"] == "contig":
            s += (f" {src} is one of the extra sequences given as junction-only references (for example a contig "
                  "pieced together from reads that didn't match the reference).")
        elif x["insert_whole"]:
            s += " This is what a plasmid integrating into the chromosome (a co-integrate) looks like."
        s += " (Inferred from two new-junction items.)"
        return (f"{src} inserted in {inside[0].feature.label}" if inside else f"{src} inserted (intergenic)",
                s + freq)
    if ev.category == "mobile":
        name = ev.extra.get("element", "element")
        elen = ev.extra.get("element_length") or 0
        dup = ev.extra.get("duplication") or 0
        what = f"A copy of {name}" + (f" ({fmt_bp(elen)})" if elen else "") + f" inserted at {where}"
        if prot:
            h = prot[0]
            s = f"{what}, inside {_gene_phrase(h.feature)}: {h.protein.detail}."
        elif inside:
            s = f"{what}, inside {_gene_phrase(inside[0].feature)}."
        else:
            s = f"{what}, between genes: {_intergenic_sentence(ev.genes)}."
        if dup:
            s += f" The target site ({dup} bp) is duplicated on both sides, as is typical for IS elements."
        if not ev.assigned:
            s += " (Inferred from two new-junction items.)"
        return f"{name} insertion in {inside[0].feature.label}" if inside else f"{name} insertion (intergenic)", s + freq
    if ev.category in ("deletion",) or (ev.type == "DEL" and ev.size > 50):
        whole = [h for h in inside if h.relation == "whole"]
        part = [h for h in inside if h.relation == "partial"]
        bits = []
        if whole:
            names = ", ".join(h.feature.label for h in whole[:8]) + ("…" if len(whole) > 8 else "")
            bits.append(f"removes {len(whole)} whole gene{'s' if len(whole) != 1 else ''} ({names})")
        for h in part[:2]:
            d = h.protein.detail if h.protein else f"{100 * (h.fraction or 0):.0f}% of the gene deleted"
            bits.append(f"cuts into {_gene_phrase(h.feature)} ({d})")
        if not bits:
            bits.append(f"lies between genes: {_intergenic_sentence(ev.genes)}")
        s = f"A {fmt_bp(ev.size)} deletion at {where} " + "; ".join(bits) + "." + freq
        if not ev.assigned:
            s += " (Inferred from a new-junction item.)"
        label = whole[0].feature.label if len(whole) == 1 and not part else (
            part[0].feature.label if part and not whole else f"{len(whole) + len(part)} genes" if inside else "intergenic")
        return f"Δ{fmt_bp(ev.size)} ({label})", s
    if ev.category == "amplification":
        names = ", ".join(h.feature.label for h in inside[:8])
        if not ev.assigned:
            s = (f"Reads join {ev.seq_id}:{ev.end:,} back to {ev.start:,}, so the {fmt_bp(ev.size)} between them "
                 f"appears to be duplicated head-to-tail (two copies in a row)"
                 + (f", including {names}" if names else "") + "." + _coverage_clause(ev.extra.get("coverage_ratio"))
                 + " (Inferred from a new-junction item.)" + freq)
            return f"Tandem duplication {fmt_bp(ev.size)}" + (f" ({len(inside)} genes)" if inside else ""), s
        return (f"Amplification ×{ev.extra.get('copies')} ({len(inside)} genes)",
                f"A {fmt_bp(ev.size)} region at {where} is present in {ev.extra.get('copies')} copies"
                + (f", including {names}" if names else "") + "." + freq)
    if ev.category == "inversion":
        return (f"Inversion {fmt_bp(ev.size)}",
                f"A {fmt_bp(ev.size)} segment at {where} is inverted"
                + (f", disrupting {', '.join(h.feature.label for h in inside if h.relation == 'partial')}" if any(
                    h.relation == "partial" for h in inside) else "") + "."
                + ("" if ev.assigned else " (Inferred from two new-junction items, one at each end.)") + freq)
    if ev.category == "conversion":
        return (f"Gene conversion {fmt_bp(ev.size)}",
                f"{fmt_bp(ev.size)} at {where} was replaced by a copy of {ev.items[0].get('region')}." + freq)
    # point-like: SNP, small indel, SUB, INS
    what = {"snp": f"Base change {ev.change}", "substitution": f"Substitution {ev.change}",
            "indel": f"{'Insertion' if ev.type == 'INS' else 'Deletion'} {ev.change}",
            "insertion": f"Insertion {ev.change}", "deletion": f"Deletion {ev.change}"}.get(ev.category, ev.change)
    repeat = ""
    it = ev.items[0]
    if it.get("repeat_seq"):
        repeat = (f" It changes a run of {it.get('repeat_seq')} from {it.get('repeat_ref_copies')} to "
                  f"{it.get('repeat_new_copies')} copies (a common slippage hotspot).")
    if prot:
        h = prot[0]
        title_gene = h.feature.label
        lbl = h.protein.label if h.protein.kind != "synonymous" else "silent"
        s = (f"{what} at {where} in {_gene_phrase(h.feature)} (nt {h.nt_start:,} of {h.feature.length:,}): "
             f"{h.protein.detail}.")
        return f"{lbl} in {title_gene}", s + repeat + freq
    if inside:
        h = inside[0]
        kind = {"rna": "an RNA gene", "mobile": "a mobile element", "pseudo": "a pseudogene"}.get(
            h.feature.category, "a gene")
        return (f"{ev.change} in {h.feature.label}",
                f"{what} at {where} in {kind}, {_gene_phrase(h.feature)}." + repeat + freq)
    return (f"{ev.change} (intergenic)",
            (f"{what} at {where}, between genes: {_intergenic_sentence(ev.genes)}." if ev.genes else
             f"{what} at {where}, in a region with no annotated genes.") + repeat + freq)


def _coverage_clause(ratio: float | None) -> str:
    if ratio is None:
        return " Read coverage wasn't checked (breseq's coverage table isn't in this folder)."
    if ratio >= 1.5:
        return f" Read coverage across it is {ratio:.1f}× the average, which supports a duplication."
    if ratio >= 1.15:
        return (f" Read coverage across it is {ratio:.1f}× the average: a duplication in part of the "
                "population, or a weak signal.")
    return (f" Read coverage across it isn't raised ({ratio:.1f}× the average), so treat this with caution: "
            "it may be a different rearrangement.")


# ---------------------------------------------------------------- top level
def build_events(gd: GenomeDiff, ref: Reference, include_rejected: bool = False,
                 coverage: Callable[[str, int, int], float | None] | None = None,
                 junction_only: frozenset[str] = frozenset()) -> tuple[list[Event], list[Event]]:
    """(mutation events, unassigned-evidence events), each sorted by position.
    coverage / junction_only: see interpret_junctions."""
    order = {s: i for i, s in enumerate(gd.seq_ids())}
    muts = [build_mutation_event(m, ref) for m in gd.mutations()]
    un = gd.unassigned_evidence()
    jcs = [e for e in un if e.type == "JC" and "ignore" not in e.attrs
           and (include_rejected or not e.rejected)]
    mcs = [e for e in un if e.type == "MC" and (include_rejected or not e.rejected)]
    other = interpret_junctions(jcs, ref, coverage=coverage, junction_only=junction_only)
    # missing-coverage regions inside a junction-inferred deletion support it
    for mc in mcs:
        host = next((e for e in other if e.category == "deletion" and ref.resolve(e.seq_id) == ref.resolve(mc.seq_id)
                     and mc.int("start") >= e.start - 50 and mc.int("end") <= e.end + 50), None)
        if host:
            host.items.append(mc)
            host.notes.append(f"Supported by missing coverage {mc.int('start'):,}–{mc.int('end'):,} (MC {mc.id}).")
        else:
            other.append(build_mc_event(mc, ref))
    key = lambda e: (order.get(e.seq_id, 99), e.start)
    return sorted(muts, key=key), sorted(other, key=key)
