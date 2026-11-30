"""What does inserted DNA (an IS element, transposon, or other fragment) do to
expression of the genes around it?

The insertion is rebuilt as one linear construct in the target's + orientation:

    left flank (target) | inserted DNA | right flank (target)

Genes from all three parts are projected onto the construct, then each
direction is scanned for read-through from element genes or outward promoters,
terminators that would stop it, polar effects on co-transcribed genes, antisense
transcription, and re-initiation in the 3' part of an interrupted gene.

Signal finders (sigma-70 promoter, intrinsic terminator, Shine-Dalgarno) are
ported from viewvariants/breseq_junction_view.py. They are deliberately simple
sequence scans: the report presents results as possibilities to test.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from breseqy.report.reference import DEFAULT_TABLE, Feature, Reference, revcomp, stop_codons, translate

FLANK = 3000            # bp of target shown/analysed on each side
READ_REACH = 1500       # max distance from insert end to a gene start for read-through
END_WINDOW = 400        # outward promoters must lie this close to the insert end they face
OPERON_GAP = 150        # genes this close and co-directional are treated as co-transcribed
MIN_ORF_AA = 100        # ORFs predicted in unannotated inserted sequence

SD_CORE = "AGGAGG"
STARTS = ("ATG", "GTG", "TTG")
PAIR = {("A", "T"): 2, ("T", "A"): 2, ("G", "C"): 3, ("C", "G"): 3, ("G", "T"): 1, ("T", "G"): 1}


@dataclass
class Part:
    seq_id: str
    start: int           # reference coords, 1-based inclusive
    end: int
    strand: int          # +1: as in the reference; -1: reverse-complemented
    role: str            # left | insert | right
    a: int = 0           # construct coords (0-based, inclusive)
    b: int = 0


@dataclass
class CFeature:
    label: str
    product: str
    category: str
    a: int               # construct coords (0-based inclusive)
    b: int
    strand: int          # +1 = left->right in the construct
    role: str
    truncated: bool = False
    feature: Feature | None = None

    @property
    def start5(self) -> int:
        """Construct coordinate of the gene's 5' end."""
        return self.a if self.strand > 0 else self.b


@dataclass
class Signal:
    kind: str            # promoter | terminator
    pos: int             # construct coord (promoter: TSS; terminator: stem start)
    strand: int
    role: str
    score: float
    text: str


@dataclass
class Finding:
    effect: str          # up | down | possible | info
    gene: str
    text: str
    source: int | None = None    # construct coords for drawing an arrow
    target: int | None = None
    strand: int = 1


@dataclass
class Construct:
    parts: list[Part]
    seq: str
    features: list[CFeature] = field(default_factory=list)
    signals: list[Signal] = field(default_factory=list)
    findings: list[Finding] = field(default_factory=list)
    name: str = "inserted DNA"

    @property
    def the(self) -> str:
        """'ISGsu4' for named elements, 'the 1,200-bp insertion' otherwise."""
        return self.name if self.name[:2] in ("IS", "Tn") else f"the {self.name}"

    def part(self, role: str) -> Part:
        return next(p for p in self.parts if p.role == role)


# ------------------------------------------------------------ sequence scans
def find_promoters(seq: str, min_match: int = 9) -> list[dict]:
    """sigma-70-like -35 TTGACA / -10 TATAAT boxes, spacer 15-19 (top strand)."""
    hits = []
    for i in range(len(seq) - 35):
        m35 = sum(a == b for a, b in zip(seq[i:i + 6], "TTGACA"))
        if m35 < 3:
            continue
        for sp in range(15, 20):
            k = i + 6 + sp
            box10 = seq[k:k + 6]
            if len(box10) < 6:
                break
            if box10[0] != "T" or box10[1] != "A" or box10[5] != "T":
                continue
            m10 = sum(a == b for a, b in zip(box10, "TATAAT"))
            if m35 + m10 >= min_match:
                hits.append({"start": i, "m35": seq[i:i + 6], "m10": box10, "spacer": sp,
                             "score": m35 + m10, "tss": k + 6 + 7})
    hits.sort(key=lambda h: -h["score"])
    kept = []
    for h in hits:
        if all(abs(h["start"] - k["start"]) > 20 for k in kept):
            kept.append(h)
    return sorted(kept, key=lambda h: h["start"])


def find_terminators(seq: str, min_score: int = 20) -> list[dict]:
    """Intrinsic terminators on the top strand: GC-rich stem, 3-8 nt loop, U-tract."""
    hits = []
    n = len(seq)
    for i in range(n - 20):
        found = False
        for stem in range(12, 4, -1):
            for loop in range(3, 9):
                j = i + stem + loop
                if j + stem + 11 > n:
                    continue
                score, gc, mm = 0, 0, 0
                for k in range(stem):
                    p = PAIR.get((seq[i + k], seq[j + stem - 1 - k]))
                    if p is None:
                        mm += 1
                        if mm > 1 or k == 0 or k == stem - 1:
                            score = -1
                            break
                        continue
                    score += p
                    gc += p == 3
                if score < min_score or gc < stem * 0.5:
                    continue
                tail = seq[j + stem: j + stem + 11]
                best_t = max(tail[o:o + 8].count("T") for o in range(0, 4))
                if best_t >= 4 and tail[:3].count("T") + tail[3:6].count("T") >= 2:
                    hits.append({"start": i, "end": j + stem - 1, "score": score})
                    found = True
                    break
            if found:
                break
    hits.sort(key=lambda h: -h["score"])
    kept = []
    for h in hits:
        if all(h["end"] < k["start"] or h["start"] > k["end"] for k in kept):
            kept.append(h)
    return sorted(kept, key=lambda h: h["start"])


def sd_score(win: str) -> tuple[float, int | None, str]:
    best = (0.0, None, "")
    for i in range(len(win) - 5):
        w = win[i:i + 6]
        m = sum(1 for a, b in zip(w, SD_CORE) if a == b)
        if "GGAG" in w or "GAGG" in w:
            m += 0.5
        if m > best[0]:
            best = (m, i, w)
    return best


def _orfs(seq: str, min_aa: int = MIN_ORF_AA, table: int = DEFAULT_TABLE) -> list[tuple[int, int, int]]:
    """(a, b, strand) ORFs >= min_aa codons on both strands, construct-local coords,
    ended by the stop codons of genetic code `table`."""
    stops = stop_codons(table)
    out = []
    n = len(seq)
    for strand, s in ((1, seq), (-1, revcomp(seq))):
        for frame in range(3):
            start = None
            for i in range(frame, n - 2, 3):
                c = s[i:i + 3]
                if start is None and c == "ATG":
                    start = i
                elif start is not None and c in stops:
                    if (i - start) // 3 >= min_aa:
                        a, b = (start, i + 2) if strand > 0 else (n - 1 - (i + 2), n - 1 - start)
                        out.append((a, b, strand))
                    start = None
    return out


# ------------------------------------------------------------ construction
def build_construct(ref: Reference, seq_id: str, left_end: int, right_start: int,
                    insert: tuple[str, int, int, int] | None = None, insert_seq: str | None = None,
                    name: str = "inserted DNA") -> Construct | None:
    """insert = (source seq_id, start, end, orientation) taken from the reference, or
    insert_seq = the literal inserted sequence (target + orientation)."""
    L = ref.length(seq_id)
    if not L or not ref.has_sequence:
        return None
    parts = [Part(seq_id, max(1, left_end - FLANK + 1), left_end, 1, "left")]
    if insert:
        sid, s, e, o = insert
        parts.append(Part(sid, s, e, 1 if o >= 0 else -1, "insert"))
    else:
        parts.append(Part("(inserted sequence)", 1, len(insert_seq or ""), 1, "insert"))
    parts.append(Part(seq_id, right_start, min(L, right_start + FLANK - 1), 1, "right"))
    chunks, off = [], 0
    for p in parts:
        if p.role == "insert" and not insert:
            s = (insert_seq or "").upper()
        else:
            s = ref.subseq(p.seq_id, p.start, p.end)
            s = s if p.strand > 0 else revcomp(s)
        p.a, p.b = off, off + len(s) - 1
        chunks.append(s)
        off += len(s)
    c = Construct(parts, "".join(chunks), name=name)
    for p in parts:
        if p.role == "insert" and not insert:
            for i, (a, b, st) in enumerate(_orfs(c.seq[p.a:p.b + 1], table=ref.genetic_code(seq_id)), 1):
                c.features.append(CFeature(f"ORF{i}", f"predicted ORF, {(b - a + 1) // 3 - 1} aa", "orf",
                                           p.a + a, p.a + b, st, "insert"))
            continue
        for f in ref.features_in(p.seq_id, p.start, p.end):
            if f.wraps or (f.type == "repeat_region" and p.role == "insert"):
                continue
            fs, fe = max(f.start, p.start), min(f.end, p.end)
            if p.strand > 0:
                a, b, st = p.a + fs - p.start, p.a + fe - p.start, f.strand
            else:
                a, b, st = p.a + p.end - fe, p.a + p.end - fs, -f.strand
            c.features.append(CFeature(f.label, f.product, f.category, a, b, st, p.role,
                                       truncated=f.start < p.start or f.end > p.end, feature=f))
    _scan_signals(c)
    _assess(c)
    return c


def _scan_signals(c: Construct) -> None:
    ins = c.part("insert")
    seq = c.seq
    # outward-facing promoters near each end of the insert (+ faces right, - faces left)
    lo = ins.a
    region = seq[ins.a:ins.b + 1]
    for h in find_promoters(region):
        tss = lo + h["tss"]
        if ins.b - tss <= END_WINDOW:
            c.signals.append(Signal("promoter", tss, 1, "insert", h["score"],
                                    f"{h['m35']}-({h['spacer']})-{h['m10']}, {h['score']}/12"))
    rc = revcomp(region)
    for h in find_promoters(rc):
        tss = ins.b - h["tss"]
        if tss - ins.a <= END_WINDOW:
            c.signals.append(Signal("promoter", tss, -1, "insert", h["score"],
                                    f"{h['m35']}-({h['spacer']})-{h['m10']}, {h['score']}/12"))
    # terminators anywhere in insert +/- 600 bp of flank, both strands
    w0, w1 = max(0, ins.a - 600), min(len(seq) - 1, ins.b + 600)
    win = seq[w0:w1 + 1]
    for t in find_terminators(win):
        c.signals.append(Signal("terminator", w0 + t["start"], 1, _role_at(c, w0 + t["start"]), t["score"],
                                f"stem score {t['score']}"))
    for t in find_terminators(revcomp(win)):
        pos = w1 - t["end"]
        c.signals.append(Signal("terminator", pos, -1, _role_at(c, pos), t["score"], f"stem score {t['score']}"))


def _role_at(c: Construct, pos: int) -> str:
    return next((p.role for p in c.parts if p.a <= pos <= p.b), "left")


def _terminators_between(c: Construct, x0: int, x1: int, strand: int) -> list[Signal]:
    lo, hi = min(x0, x1), max(x0, x1)
    return [s for s in c.signals if s.kind == "terminator" and s.strand == strand and lo <= s.pos <= hi]


# --------------------------------------------------------------- assessment
def _assess(c: Construct) -> None:
    ins = c.part("insert")
    for d in (1, -1):
        end = ins.b if d > 0 else ins.a                 # insert end facing direction d
        flank = "right" if d > 0 else "left"
        other = "left" if d > 0 else "right"
        # target genes in the flank, co-directional with d, ordered by distance from the insert
        targets = sorted([f for f in c.features if f.role == flank and f.strand == d],
                         key=lambda f: abs(f.start5 - end))
        antisense = sorted([f for f in c.features if f.role == flank and f.strand == -d],
                           key=lambda f: min(abs(f.a - end), abs(f.b - end)))
        # sources of outward transcription: element genes pointing out, outward promoters
        src_genes = [f for f in c.features if f.role == "insert" and f.strand == d and not f.truncated]
        src_gene = max(src_genes, key=lambda f: f.b * d) if src_genes else None
        proms = [s for s in c.signals if s.kind == "promoter" and s.strand == d]
        src_prom = max(proms, key=lambda s: s.pos * d) if proms else None
        sources = []
        if src_gene:
            sources.append((src_gene.b if d > 0 else src_gene.a, f"{c.the} gene {src_gene.label}"
                            + (f" ({src_gene.product})" if src_gene.product else "")))
        if src_prom:
            sources.append((src_prom.pos, f"a predicted outward-facing promoter in {c.the} ({src_prom.text})"))
        # 1) read-through into co-directional flank genes
        for t in targets[:2]:
            gap = (t.start5 - end) * d
            if t.start5 * d < end * d - 0 and not t.truncated:
                continue
            if gap > READ_REACH:
                break
            for spos, sdesc in sources:
                terms = _terminators_between(c, spos, t.start5, d)
                part_of = ("the 3′ part of " if t.truncated and t.feature and _cut(t, ins) else "")
                gene = f"{part_of}{t.label}"
                if terms:
                    c.findings.append(Finding(
                        "possible", t.label,
                        f"Transcription from {sdesc} heads toward {gene} ({max(gap, 0):,} bp beyond the insertion), "
                        f"but {len(terms)} predicted terminator{'s' if len(terms) > 1 else ''} lie in between, "
                        f"so read-through is less likely.", spos, t.start5, d))
                else:
                    effect = "up"
                    txt = (f"Transcription from {sdesc} points into {gene} ({max(gap, 0):,} bp beyond the "
                           f"insertion) with no terminator predicted in between: this could increase or switch on "
                           f"{t.label} expression.")
                    if part_of:
                        txt += " " + _reinitiation(c, t)
                    c.findings.append(Finding(effect, t.label, txt, spos, t.start5, d))
                break  # strongest source per target is enough
        # 2) polar effect: genes split by the insertion that were likely co-transcribed
        upstream = [f for f in c.features if f.role == other and f.strand == d]
        up_near = min(upstream, key=lambda f: abs((f.b if d > 0 else f.a) - (ins.a if d > 0 else ins.b)),
                      default=None)
        down_near = targets[0] if targets else None
        if up_near and down_near:
            gap_up = abs((up_near.b if d > 0 else up_near.a) - (ins.a if d > 0 else ins.b))
            gap_dn = abs(down_near.start5 - end)
            interrupted = up_near.truncated and down_near.truncated and up_near.label == down_near.label
            if interrupted or (gap_up <= OPERON_GAP and gap_dn <= OPERON_GAP):
                terms = _terminators_between(c, ins.a, ins.b, d)
                driven = any(f.effect == "up" and f.gene == down_near.label for f in c.findings)
                if interrupted:
                    after = [f for f in targets[1:] if (f.start5 - end) * d < 600]
                    if after:
                        nxt = after[0]
                        c.findings.append(Finding(
                            "down" if not driven else "possible", nxt.label,
                            f"{nxt.label} probably shares a transcript with {up_near.label}; the insertion "
                            + ("may cut it off from its promoter (polar effect)" if not driven else
                               "separates them, but element-driven transcription may replace the native promoter")
                            + (f" and {len(terms)} terminator(s) in the element would stop read-through." if terms and not driven else "."),
                            None, nxt.start5, d))
                else:
                    c.findings.append(Finding(
                        "down" if not driven else "possible", down_near.label,
                        f"{down_near.label} sits just downstream of {up_near.label} in the same direction (likely one "
                        f"operon); the insertion between them "
                        + ("may reduce its expression (polar effect)." if not driven else
                           "separates them, but element-driven transcription may replace the native promoter."),
                        None, down_near.start5, d))
        # 3) antisense: element transcription (outward promoter or element gene) runs into a
        #    gene on the opposite strand
        if antisense and sources:
            g = antisense[0]
            if min(abs(g.a - end), abs(g.b - end)) <= 500:
                spos, sdesc = sources[0]
                which = ("the 5′ part of " if _cut(g, ins) else "")
                c.findings.append(Finding(
                    "possible", g.label,
                    f"Transcription from {sdesc} runs into {which}{g.label} from the opposite direction; "
                    f"antisense transcription can lower expression.", spos, (g.a + g.b) // 2, d))
        # 4) the 3' part of a gene split by the insertion: say what happens to it
        for t in [f for f in c.features if f.role == flank and f.strand == d and _cut(f, ins)]:
            if not any(x.gene == t.label and x.effect == "up" for x in c.findings):
                if sources:
                    msg = (f"Transcription from {c.the} toward the 3′ part of {t.label} is likely stopped by a "
                           "predicted terminator, so that part is probably not expressed.")
                else:
                    msg = (f"Nothing in {c.the} (no element gene or predicted promoter) points toward the 3′ "
                           f"part of {t.label}, so that part is probably not expressed: {t.label} is most likely "
                           "simply knocked out.")
                c.findings.append(Finding("down", t.label, msg, None, t.start5, d))
    if not [f for f in c.features if f.role == "insert"]:
        c.findings.append(Finding("info", "", f"No annotated genes inside {c.the}; only predicted promoters and "
                                              "terminators were considered."))
    if not any(f.effect == "up" for f in c.findings):
        c.findings.append(Finding("info", "", f"No transcription from {c.the} was found pointing into a nearby "
                                              "gene in the same direction, so increased expression of neighbours "
                                              "is unlikely."))


def _cut(t: CFeature, ins: Part) -> bool:
    """True when t is a gene split by the insertion (cut at the insert-facing edge)."""
    if t.feature is None or not t.truncated:
        return False
    return (t.role == "right" and t.a == ins.b + 1) or (t.role == "left" and t.b == ins.a - 1)


def _reinitiation(c: Construct, t: CFeature) -> str:
    """Can the 3' fragment of an interrupted gene be translated from an in-frame start?"""
    f = t.feature
    if f is None:
        return ""
    lost = f.length - (t.b - t.a + 1)          # nt of the gene not in this fragment (5' part)
    # walk the fragment in gene orientation
    frag = c.seq[t.a:t.b + 1] if t.strand > 0 else revcomp(c.seq[t.a:t.b + 1])
    ctx_up = c.seq[max(0, t.a - 20):t.a] if t.strand > 0 else revcomp(c.seq[t.b + 1:t.b + 21])
    frame = (-lost) % 3
    total_codons = f.length // 3
    for k in range(frame, min(len(frag) - 2, int(len(frag) * 0.5)), 3):
        cod = frag[k:k + 3]
        if cod in STARTS:
            ctx = (ctx_up + frag)[max(0, len(ctx_up) + k - 20): len(ctx_up) + k - 4]
            sc, _, word = sd_score(ctx)
            codon_no = (lost + k) // 3 + 1
            if sc >= 4.5:
                prot = translate(frag[k:], to_stop=True, table=f.transl_table)
                return (f"An in-frame {cod} at codon {codon_no} with a Shine–Dalgarno-like {word} could restart "
                        f"translation, making residues {codon_no}–{codon_no + len(prot.rstrip('*')) - 1} "
                        f"of {total_codons} (the C-terminal part only).")
    return "No in-frame start with a good Shine–Dalgarno site was found early in the 3′ part, so a protein is unlikely."


# ------------------------------------------------------------ event glue
def find_element_copy(ref: Reference, name: str) -> Feature | None:
    """Reference copy of a named IS/transposon (most common length wins)."""
    cands = []
    for feats in ref.features.values():
        for f in feats:
            if f.category != "mobile" or f.wraps:
                continue
            if name and (name == f.name or name == f.locus_tag or name in f.product or name in f.label):
                cands.append(f)
    if not cands:
        return None
    lens = [f.length for f in cands]
    common = max(set(lens), key=lens.count)
    reps = [f for f in cands if f.length == common]
    return next((f for f in reps if f.type in ("repeat_region", "mobile_element")), reps[0])


def summarize(c: Construct) -> str:
    ups = [f for f in c.findings if f.effect == "up"]
    downs = [f for f in c.findings if f.effect == "down"]
    bits = []
    if ups:
        bits.append("may increase expression of " + ", ".join(dict.fromkeys(f.gene for f in ups)))
    if downs:
        bits.append("may reduce expression of " + ", ".join(dict.fromkeys(f.gene for f in downs)))
    return "; ".join(bits)
