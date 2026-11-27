"""New genome: a GenBank file of the sequenced strain, built from a finished breseq run.

1. collect() lists every change: the mutations breseq called, plus the events breseqy reads from
   new junctions (IS insertions, deletions, tandem duplications, inversions, plasmid or contig
   insertions). Polymorphisms (<100% of reads) and evidence breseqy can't interpret are listed but
   never applied; changes in homopolymer runs (possible sequencing errors) start unticked.
2. build() writes a GenomeDiff of the ticked changes and applies it with breseq's own
   `gdtools APPLY`, so a check run reads every coordinate exactly as breseq wrote it. APPLY's
   GenBank output is then repaired: it re-wraps long qualifier text (inserting spaces mid-word),
   copies notes into /product, adds /accession /name /phase /type, loses partial ends (< >), marks
   some untouched features /pseudo, keeps stale /translation, and gives copies made by MOB or AMP
   the same locus tag. Every qualifier is restored from the reference; disrupted genes keep their
   coordinates and get /pseudo with a /note; inserted DNA, junction events and other major changes
   get a misc_feature with a /note starting "breseqy:"; sequence names stay the same (so Compare
   still works) and the COMMENT says how the file was made.
3. placement_config() / placed_changes(): run breseq again with the unmatched-read contigs (and any
   DNA the user adds) as junction-only references to find where they join the genome.
4. check_config() / check_result(): run breseq on the new genome with the same reads; a perfect
   genome gives no mutations and no unexplained junctions.
"""
from __future__ import annotations

import copy
import datetime as dt
import json
import os
import re
import subprocess
import warnings
from dataclasses import dataclass, field
from pathlib import Path

from breseqy import __version__
from breseqy.engine.genbank_check import check_reference
from breseqy.engine.runner import RunConfig
from breseqy.report.effects import Event, build_events
from breseqy.report.gd import POSITIONAL, GDItem, parse_gd
from breseqy.report.reference import load_reference, revcomp, run_genetic_code, table_number
from breseqy.report.unmapped import FOLDER as UNMAPPED_FOLDER

GENE_TYPES = {"gene", "CDS", "mRNA", "rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA"}
WORK = "new_genome"                 # folder inside the run for builds, placement and check runs
MAJOR_BP = 50                       # deletions/insertions at least this long get a /note
CHECK_COVERAGE = 60                 # default coverage limit for placement and check runs
APPLY_ADDED = {"accession", "name", "phase", "type"}
_NOT_COMPARED = {"product", "translation", "pseudo"}
# GenomeDiff attributes that change how a mutation is applied (annotation attributes are left out)
_KEEP_ATTRS = {"within", "before", "insert_position", "ins_start", "ins_end", "del_start", "del_end",
               "mob_region", "mediated", "mediated_strand", "between"}


# ----------------------------------------------------------------------------- data
@dataclass
class Record:
    """One GenomeDiff mutation line."""
    type: str
    values: list                    # positional fields after id and parents
    attrs: dict = field(default_factory=dict)
    id: str = ""                    # breseq's id (kept so 'within'/'before' still point at it)

    @property
    def seq_id(self) -> str:
        return str(self.values[0])

    @property
    def position(self) -> int:
        return int(self.values[1])

    def line(self, rid: str) -> str:
        attrs = "".join(f"\t{k}={v}" for k, v in self.attrs.items())
        return "\t".join([self.type, rid, "."] + [str(v) for v in self.values]) + attrs


@dataclass
class Inserted:
    """DNA a change puts into the genome, and where its annotation can be copied from."""
    name: str
    length: int
    features_from: tuple | None = None      # (seq_id, start, end, strand) in the original reference


@dataclass
class Change:
    key: str
    source: str                     # breseq | inferred | contig
    label: str                      # plain English, e.g. "Δ609 bp (omcE)"
    seq_id: str
    start: int
    end: int
    records: list[Record] = field(default_factory=list)
    frequency: float = 1.0
    homopolymer: bool = False
    applicable: bool = True
    why_not: str = ""
    enabled: bool = True
    major: bool = False
    inserted: Inserted | None = None
    removes: int = 0                # bp removed (deletions, substitutions)

    @property
    def where(self) -> str:
        return f"{self.seq_id}:{self.start:,}" + (f"–{self.end:,}" if self.end > self.start else "")


@dataclass
class ExtraSeq:
    """A sequence added as its own record: an unplaced contig or DNA the user added."""
    name: str
    seq: str
    source: str                     # contig | added
    note: str
    features: list = field(default_factory=list)     # Biopython SeqFeatures (from a user GenBank file)
    circular: bool = False
    enabled: bool = True
    place: bool = True              # include when looking for where it joins the genome


@dataclass
class Plan:
    run_dir: Path
    sample: str
    references: list[Path]
    changes: list[Change]
    extras: list[ExtraSeq]
    reads: list[str]
    options: dict
    genetic_code: int = 11
    notes: list[str] = field(default_factory=list)
    reference_problems: list[str] = field(default_factory=list)
    threads: int = 4

    @property
    def work(self) -> Path:
        return self.run_dir / WORK

    def to_apply(self) -> list[Change]:
        return [c for c in self.changes if c.applicable and c.enabled]


@dataclass
class BuildResult:
    path: Path
    applied: list[Change]
    lengths: dict                   # seq_id -> (old, new)
    disrupted: list[str]            # genes now /pseudo because of a change
    added_features: int
    removed_features: int
    notes: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------- collect
def _run_record(root: Path) -> dict:
    try:
        return json.loads((root / "breseqy_run.json").read_text())
    except (OSError, ValueError):
        return {}


def _read_fasta(path: Path) -> dict[str, str]:
    seqs, name, cur = {}, None, []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    if name:
                        seqs[name] = "".join(cur)
                    name, cur = line[1:].split()[0] if line[1:].split() else f"seq{len(seqs) + 1}", []
                else:
                    cur.append(line.strip().upper())
    except OSError:
        return {}
    if name:
        seqs[name] = "".join(cur)
    return seqs


def _references(root: Path, record: dict) -> list[Path]:
    cfg = record.get("config") or {}
    refs = [Path(p) for p in (cfg.get("references") or []) + ((cfg.get("options") or {}).get("contig_reference") or [])]
    if refs and all(p.is_file() for p in refs):
        return refs
    gff = root / "data" / "reference.gff3"
    return [gff] if gff.exists() else []


def _record_of(item: GDItem) -> Record:
    vals = [item.fields.get(k) for k in POSITIONAL[item.type]]
    while vals and vals[-1] is None:
        vals.pop()
    return Record(item.type, vals, {k: v for k, v in item.attrs.items() if k in _KEEP_ATTRS}, item.id)


def _size(rec: Record) -> int:
    t = rec.type
    if t in ("DEL", "SUB", "AMP", "INV", "CON", "INT"):
        size = int(rec.values[2])
        return max(size, len(str(rec.values[3]))) if t == "SUB" else size
    if t == "INS":
        return len(str(rec.values[2]))
    return 1


def is_major(c: Change) -> bool:
    """Gets a misc_feature with a /note: inserted DNA, junction events and big changes, not SNPs."""
    if c.source != "breseq":
        return True
    r = c.records[0]
    return r.type in ("MOB", "AMP", "INV", "CON", "INT") or _size(r) >= MAJOR_BP


def _from_mutation(e: Event) -> Change:
    item = e.items[0]
    rec = _record_of(item)
    c = Change(e.key, "breseq", e.title, e.seq_id, e.start, e.end, [rec], frequency=item.frequency,
               homopolymer=e.extra.get("tier") == 4)
    if item.frequency < 0.999:
        c.applicable, c.enabled = False, False
        c.why_not = f"polymorphism ({item.frequency:.0%} of reads): not applied"
    elif c.homopolymer:
        c.enabled = False
        c.why_not = "in a homopolymer run (possible sequencing error)"
    if rec.type in ("DEL", "SUB", "CON", "INT"):
        c.removes = int(rec.values[2])
    c.major = is_major(c)
    return c


def _insert_records(ref, seq_id: str, left_end: int, right_start: int, dna: str) -> list[Record]:
    """DNA joined between left_end and right_start. right_start <= left_end means a target-site
    duplication (copied to both sides, as IS elements do); a gap means the bases between were lost."""
    if right_start <= left_end:
        return [Record("INS", [seq_id, left_end, dna + ref.subseq(seq_id, right_start, left_end)])]
    if right_start == left_end + 1:
        return [Record("INS", [seq_id, left_end, dna])]
    return [Record("SUB", [seq_id, left_end + 1, right_start - left_end - 1, dna])]


def _segment(seqs: dict[str, str], ref, sid: str, start: int, end: int, strand: int) -> str:
    """Bases start..end of a reference replicon or a junction-only contig (wrapping on a circle)."""
    full = ref.sequences.get(ref.resolve(sid)) or seqs.get(sid, "")
    if not full:
        return ""
    s = full[start - 1:end] if start <= end else full[start - 1:] + full[:end]
    return s if strand > 0 else revcomp(s)


def _from_evidence(e: Event, ref, extra_seqs: dict[str, str]) -> Change:
    c = Change(e.key, "inferred", e.title, e.seq_id, e.start, e.end, frequency=e.frequency)
    x = e.extra
    if e.frequency < 0.999:
        c.applicable, c.enabled = False, False
        c.why_not = f"in {e.frequency:.0%} of reads only: not applied"
    if e.category == "mobile" and x.get("element_copy"):
        sid, a, b = x["element_copy"]
        dna = _segment(extra_seqs, ref, sid, a, b, x["insert_strand"])
        c.records = _insert_records(ref, e.seq_id, x["left_end"], x["right_start"], dna)
        c.inserted = Inserted(x["element"], len(dna), (sid, a, b, x["insert_strand"]))
    elif e.category == "insertion" and e.type == "JC":
        a, b = x["insert_range"]
        dna = _segment(extra_seqs, ref, x["insert_source"], a, b, x["insert_strand"])
        if not dna:
            c.applicable, c.enabled, c.why_not = False, False, f"the sequence of {x['insert_source']} isn't available"
        else:
            c.records = _insert_records(ref, e.seq_id, x["left_end"], x["right_start"], dna)
            src_in_ref = bool(ref.length(x["insert_source"]))
            c.inserted = Inserted(x["insert_source"], len(dna),
                                  (x["insert_source"], a, b, x["insert_strand"]) if src_in_ref and a <= b else None)
        if x.get("insert_kind") == "contig":
            c.source = "contig"
    elif e.category == "deletion":
        c.records = [Record("DEL", [e.seq_id, e.start, e.size])]
        c.removes = e.size
    elif e.category == "amplification":
        c.records = [Record("AMP", [e.seq_id, e.start, e.size, 2])]
    elif e.category == "inversion":
        c.records = [Record("INV", [e.seq_id, e.start, e.size])]
    else:
        c.applicable, c.enabled = False, False
        c.why_not = ("no reads here; a deletion or a repeat reads can't be placed in, so it isn't applied"
                     if e.category == "missing" else "breseqy can't tell what this junction means, so it isn't applied")
    c.major = True
    return c


def _contigs(root: Path, sample: str) -> list[ExtraSeq]:
    path = root / UNMAPPED_FOLDER / "nonreference_contigs.fasta"
    return [ExtraSeq(name, seq, "contig",
                     f"assembled by breseqy from reads of {sample} that didn't match the reference")
            for name, seq in _read_fasta(path).items()]


def collect(run_dir: str | Path, references: list[Path] | None = None) -> Plan:
    """Everything a new genome could include, from a finished breseq run."""
    from breseqy.report.report import coverage_lookup, junction_only_ids, locate_run, rank_events
    files = locate_run(run_dir)
    root = files.root
    record = _run_record(root)
    refs = [Path(r) for r in references] if references else _references(root, record)
    if not refs:
        raise ValueError("The reference used for this run wasn't found. Choose it with File › Make Report first.")
    code = run_genetic_code(root) or 11
    ref = load_reference(refs[0], code)
    for extra in refs[1:]:
        more = load_reference(extra, code)
        ref.sequences.update(more.sequences)
        ref.lengths.update(more.lengths)
        ref.features.update(more.features)
    out_gd = root / "output" / "output.gd"
    gd = parse_gd(out_gd if out_gd.exists() else files.gd)
    jo = junction_only_ids(root)
    jo_seqs: dict[str, str] = {}
    for f in ((record.get("config") or {}).get("options") or {}).get("junction_only_reference") or []:
        jo_seqs.update(_read_fasta(Path(f)))
    muts, other = build_events(gd, ref, coverage=coverage_lookup(root, files.summary), junction_only=jo)
    muts = rank_events(muts)
    sample = gd.name() or root.name
    plan = Plan(root, sample, refs, [_from_mutation(e) for e in muts] + [_from_evidence(e, ref, jo_seqs) for e in other],
                _contigs(root, sample), [r for r in (record.get("config") or {}).get("reads") or []],
                dict((record.get("config") or {}).get("options") or {}), code)
    for r in refs:
        try:
            chk = check_reference(r, set(), code)
        except OSError:
            continue
        if chk and not chk.ok:
            plan.reference_problems += [p.message for p in chk.problems]
    plan.threads = int((record.get("config") or {}).get("threads") or max(1, (os.cpu_count() or 2) // 2))
    missing = [r for r in plan.reads if not Path(r).exists()]
    if missing:
        plan.notes.append(f"{len(missing)} read file(s) from this run weren't found; choose them to place contigs "
                          "or check the new genome.")
    return plan


# ----------------------------------------------------------------------------- build
def _gd_text(changes: list[Change]) -> tuple[str, dict[str, Change]]:
    """GenomeDiff of the changes. breseq's own records keep their ids; others get new ones."""
    used = {r.id for c in changes for r in c.records if r.id}
    nxt = max([int(i) for i in used if str(i).isdigit()] + [0]) + 1
    lines, owner = ["#=GENOME_DIFF\t1.0"], {}
    for c in changes:
        for r in c.records:
            rid = r.id or str(nxt)
            if not r.id:
                nxt += 1
            lines.append(r.line(rid))
            owner[rid] = c
    return "\n".join(lines) + "\n", owner


def _gdtools(engine) -> list[str]:
    return [str(engine.tool("gdtools"))]


def run_apply(engine, references: list[Path], gd_path: Path, out: Path, applied: Path) -> None:
    cmd = _gdtools(engine) + ["APPLY", "-f", "GENBANK", "-o", str(out), "-a", str(applied)]
    for r in references:
        cmd += ["-r", str(r)]
    cmd.append(str(gd_path))
    p = subprocess.run(cmd, capture_output=True, text=True, env=engine.environment())
    if p.returncode != 0 or not out.exists():
        tail = "\n".join((p.stdout + p.stderr).strip().splitlines()[-12:])
        raise RuntimeError(f"breseq couldn't apply the changes (gdtools APPLY):\n{tail}")


def _applied_ranges(applied_gd: Path, owner: dict[str, Change]) -> list[tuple[Change, Record, str, int, int]]:
    """(change, record, new seq_id, first changed base, last changed base) in the new genome."""
    out = []
    for item in parse_gd(applied_gd).mutations():
        c = owner.get(item.id)
        if c is None or "applied_start" not in item.attrs:
            continue
        a, b = item.int("applied_start"), item.int("applied_end")
        t = item.type
        if t in ("INS", "SUB", "MOB", "CON", "INT"):
            a += 1                                  # applied_start is the base before the new DNA
        elif t == "DEL":
            b = a + 1                               # the two bases either side of the gap
        elif t == "AMP":
            b = a + int(item.int("size")) * (item.int("new_copy_number", 2)) - 1
        a, b = sorted((a, b))
        rec = next((r for r in c.records if (r.id or "") == item.id), c.records[0])
        out.append((c, rec, item.attrs.get("applied_seq_id", item.seq_id), a, b))
    return out


def _shift_fn(changes: list[Change]):
    """Old position -> roughly where it is now (to tell an original feature from its copies)."""
    steps: dict[str, list[tuple[int, int]]] = {}
    for c in changes:
        for r in c.records:
            t = r.type
            if t == "DEL":
                delta = -int(r.values[2])
            elif t == "INS":
                delta = len(str(r.values[2]))
            elif t == "SUB":
                delta = len(str(r.values[3])) - int(r.values[2])
            elif t == "AMP":
                delta = int(r.values[2]) * (int(r.values[3]) - 1)
            elif t == "MOB":
                delta = (c.inserted.length if c.inserted else 0) + int(r.values[4] or 0)
            else:
                delta = 0
            steps.setdefault(r.seq_id, []).append((r.position, delta))

    def shift(seq_id: str, pos: int) -> int:
        return pos + sum(d for p, d in steps.get(seq_id, []) if p < pos)
    return shift


def _squash(v) -> str:
    return "".join("".join(v).split())


def _signature(f, apply_side: bool) -> tuple:
    return (f.type, tuple(sorted((k, _squash(v)) for k, v in f.qualifiers.items()
                                 if k not in _NOT_COMPARED and not (apply_side and k in APPLY_ADDED))))


_POS_RE = re.compile(r"(pos:(?:complement\()?)(\d+)\.\.(\d+)")


def _shift_positions(quals: dict, offset: int) -> None:
    """/transl_except and /anticodon hold genome positions: move them with their gene."""
    if not offset:
        return
    for k in ("transl_except", "anticodon"):
        if k in quals:
            quals[k] = [_POS_RE.sub(lambda m: f"{m.group(1)}{int(m.group(2)) + offset}..{int(m.group(3)) + offset}", v)
                        for v in quals[k]]


def _match_features(new_feats, old_feats, shift) -> list[tuple]:
    """(APPLY feature, original feature or None, is_copy). One-to-one where possible: the reference can
    hold identical twin features (a palindrome on both strands), so nearest-first assignment; APPLY
    features left over are copies (MOB, AMP); originals left over were deleted. Matched by identical
    qualifiers, else (APPLY mangles a few values, e.g. /transl_except) by type and locus tag."""
    def dist(f, o):
        return (abs(int(f.location.start) - (shift(int(o.location.start) + 1) - 1))
                + abs(int(f.location.end) - shift(int(o.location.end)))
                + (10**9 if f.location.strand != o.location.strand else 0))
    by_sig: dict[tuple, list] = {}
    by_tag: dict[tuple, list] = {}
    for o in old_feats:
        by_sig.setdefault(_signature(o, False), []).append(o)
        if o.qualifiers.get("locus_tag"):
            by_tag.setdefault((o.type, o.qualifiers["locus_tag"][0]), []).append(o)
    groups: dict[tuple, tuple[list, list]] = {}
    result: dict[int, tuple] = {}
    for i, f in enumerate(new_feats):
        k = _signature(f, True)
        if k in by_sig:
            groups.setdefault(("sig", k), ([], by_sig[k]))[0].append(i)
            continue
        t = (f.type, (f.qualifiers.get("locus_tag") or [""])[0])
        if t[1] and t in by_tag:
            groups.setdefault(("tag", t), ([], by_tag[t]))[0].append(i)
        else:
            result[i] = (f, None, False)
    used: set[int] = set()
    for kind in ("sig", "tag"):                    # exact matches first, so the fallback can't steal them
        for (k_kind, _), (idxs, olds) in groups.items():
            if k_kind != kind:
                continue
            pairs = sorted((dist(new_feats[i], o), i, j) for i in idxs for j, o in enumerate(olds))
            done = set()
            for _, i, j in pairs:
                if i in done or id(olds[j]) in used:
                    continue
                result[i] = (new_feats[i], olds[j], False)
                done.add(i)
                used.add(id(olds[j]))
            for i in idxs:
                if i not in done:                  # more APPLY features than originals: a copy
                    o = min(olds, key=lambda o: dist(new_feats[i], o))
                    result[i] = (new_feats[i], o, True)
    return [result[i] for i in range(len(new_feats))]


def _restore_fuzzy(new_loc, old_loc):
    from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, SimpleLocation
    lo_fuzzy = isinstance(old_loc.start, BeforePosition)
    hi_fuzzy = isinstance(old_loc.end, AfterPosition)
    if not (lo_fuzzy or hi_fuzzy):
        return new_loc
    parts = list(new_loc.parts)
    i_lo = min(range(len(parts)), key=lambda i: int(parts[i].start))
    i_hi = max(range(len(parts)), key=lambda i: int(parts[i].end))
    for i in {i_lo, i_hi}:
        p = parts[i]
        s = BeforePosition(int(p.start)) if (i == i_lo and lo_fuzzy) else p.start
        e = AfterPosition(int(p.end)) if (i == i_hi and hi_fuzzy) else p.end
        parts[i] = SimpleLocation(s, e, p.strand)
    return parts[0] if len(parts) == 1 else CompoundLocation(parts, new_loc.operator)


def _translate(f, seq, code: int) -> str:
    dna = f.extract(seq)
    off = int((f.qualifiers.get("codon_start") or ["1"])[0]) - 1
    dna = dna[off:]
    dna = dna[: len(dna) // 3 * 3]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return str(dna.translate(table=code))


def _note(f, text: str) -> None:
    f.qualifiers.setdefault("note", []).append("breseqy: " + text)


def _misc(start: int, end: int, note: str):
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    f = SeqFeature(SimpleLocation(start - 1, end, 1), type="misc_feature")
    f.qualifiers["note"] = ["breseqy: " + note]
    return f


def _overlaps(f, a: int, b: int) -> bool:
    return any(int(p.start) < b and int(p.end) >= a for p in f.location.parts)


def build(plan: Plan, out: str | Path, engine, fix_reference: bool = True) -> BuildResult:
    """Apply the plan's ticked changes and write the new GenBank file to `out`."""
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    out = Path(out)
    work = plan.work
    try:
        work.mkdir(parents=True, exist_ok=True)
        (work / ".write_test").write_text("")
        (work / ".write_test").unlink()
    except OSError:                              # results folder is read-only: work next to the new file
        work = out.parent / f"{out.stem}_work"
        work.mkdir(parents=True, exist_ok=True)
    changes = plan.to_apply()
    refs = []
    for r in plan.references:
        chk = check_reference(r, set(), plan.genetic_code) if fix_reference else None
        refs.append(chk.write_fixed(work / chk.fixed_path().name) if chk and not chk.ok and chk.kind == "genbank" else r)
    text, owner = _gd_text(changes)
    gd_path, applied_path, raw = work / "changes.gd", work / "applied.gd", work / "apply_output.gbk"
    gd_path.write_text(text)
    run_apply(engine, refs, gd_path, raw, applied_path)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        originals = {r.name: r for ref in refs for r in SeqIO.parse(str(ref), "genbank")} \
            if all(Path(r).suffix.lower() not in (".gff", ".gff3") for r in refs) else {}
        records = list(SeqIO.parse(str(raw), "genbank"))
    ranges = _applied_ranges(applied_path, owner)
    shift = _shift_fn(changes)
    run = plan.sample
    notes = list(plan.notes)
    disrupted, added, removed_total = [], 0, 0
    lengths = {}
    for rec in records:
        orig = originals.get(rec.name)
        lengths[rec.name] = (len(orig.seq) if orig else None, len(rec.seq))
        here = [(c, r, a, b) for c, r, sid, a, b in ranges if sid == rec.name]
        matched = _match_features(rec.features, orig.features if orig else [], lambda p: shift(rec.name, p))
        new_tags: dict[tuple, str] = {}
        feats = []
        for f, o, is_copy in matched:
            if o is None:                            # nothing to restore from: just drop APPLY's additions
                for k in APPLY_ADDED:
                    f.qualifiers.pop(k, None)
                if f.qualifiers.get("product") == ["0"]:
                    f.qualifiers.pop("product")
                feats.append(f)
                continue
            nf = SeqFeature(_restore_fuzzy(f.location, o.location), type=o.type,
                            qualifiers=copy.deepcopy(o.qualifiers))
            _shift_positions(nf.qualifiers, int(f.location.start) - int(o.location.start))
            hits = [(c, r) for c, r, a, b in here if _overlaps(nf, a, b)]
            labels = "; ".join(dict.fromkeys(c.label for c, _ in hits))
            if is_copy:                              # an extra copy made by MOB, AMP or an insertion
                maker = next((c for c, r in hits if r.type in ("MOB", "AMP", "INS", "SUB")), hits[0][0] if hits else None)
                tag = (o.qualifiers.get("locus_tag") or [""])[0]
                if tag:
                    kind = "dup" if maker and maker.records[0].type == "AMP" else "ins"
                    k = (tag, maker.key if maker else "")
                    if k not in new_tags:
                        n = 1 + sum(1 for t, _ in new_tags if t == tag)
                        new_tags[k] = f"{tag}_{kind}{n}"
                    nf.qualifiers["locus_tag"] = [new_tags[k]]
                _note(nf, f"extra copy made by {maker.label if maker else 'a change'} (run {run})")
                added += 1
            was_pseudo = "pseudo" in o.qualifiers
            apply_pseudo = "pseudo" in f.qualifiers
            mixed = len({p.strand for p in nf.location.parts}) > 1
            if nf.type not in GENE_TYPES:             # /pseudo only means something for genes
                big = [c for c, _ in hits if c.major]
                if big and not is_copy:
                    _note(nf, f"changed by {'; '.join(dict.fromkeys(c.label for c in big))} (run {run})")
            elif hits and not was_pseudo and (apply_pseudo or mixed):
                nf.qualifiers["pseudo"] = [""]
                nf.qualifiers.pop("translation", None)
                _note(nf, f"disrupted by {labels} (run {run}); original coordinates kept")
                if nf.type == "CDS":
                    disrupted.append((o.qualifiers.get("locus_tag") or ["?"])[0])
            elif nf.type == "CDS" and hits and not was_pseudo and "translation" in o.qualifiers:
                code = table_number((o.qualifiers.get("transl_table") or [""])[0], plan.genetic_code)
                prot = _translate(nf, rec.seq, code).rstrip("*")
                if "*" in prot:
                    nf.qualifiers["pseudo"] = [""]
                    nf.qualifiers.pop("translation", None)
                    _note(nf, f"{labels} makes an early stop (run {run}); original coordinates kept")
                    disrupted.append((o.qualifiers.get("locus_tag") or ["?"])[0])
                elif prot:
                    nf.qualifiers["translation"] = ["M" + prot[1:]]
            feats.append(nf)
        # features removed with deleted DNA: listed on the change that removed them
        kept = {id(o) for _, o, _ in matched if o is not None}
        gone: dict[str, list[str]] = {}
        for of in (orig.features if orig else []):
            if id(of) in kept or of.type == "source":
                continue
            p = int(of.location.start) + 1
            c = next((c for c in changes for r in c.records if r.seq_id == rec.name and r.type in ("DEL", "SUB", "CON", "INT")
                      and r.position <= p <= r.position + c.removes), None)
            name = (of.qualifiers.get("locus_tag") or of.qualifiers.get("note") or [of.type])[0][:40]
            gone.setdefault(c.key if c else "", []).append(f"{name} ({of.type})")
            removed_total += 1
        # notes on inserted DNA, junction events and major changes
        for c, r, a, b in here:
            if not c.major:
                continue
            what = c.label + ("" if c.source == "breseq" else (" (inferred from new junctions" if c.source == "inferred"
                                                                 else " (contig placed from new junctions") + "; check)")
            if r.type == "DEL":
                note = f"{c.removes:,} bp deleted between these two bases: {what}"
            elif c.inserted:
                note = f"{c.inserted.name} ({c.inserted.length:,} bp) inserted here: {what}"
            else:
                note = what
            lost = gone.pop(c.key, [])
            if lost:
                note += ". Removed with it: " + ", ".join(dict.fromkeys(lost))[:900]
            feats.append(_misc(a, b, f"{note} (breseq run {run})"))
            added += 1
            # annotation of inserted DNA copied from where it came from (IS copies, plasmid pieces)
            if c.inserted and c.inserted.features_from and r.type in ("INS", "SUB") and orig is not None:
                sid, s, e, strand = c.inserted.features_from
                src = originals.get(sid)
                for of in (src.features if src else []):
                    if of.type == "source" or int(of.location.start) + 1 < s or int(of.location.end) > e:
                        continue
                    lo = (int(of.location.start) + 1 - s) if strand > 0 else (e - int(of.location.end))
                    length = int(of.location.end) - int(of.location.start)
                    nf = SeqFeature(SimpleLocation(a - 1 + lo, a - 1 + lo + length,
                                                   (of.location.strand or 1) * strand), type=of.type,
                                    qualifiers=copy.deepcopy(of.qualifiers))
                    tag = (of.qualifiers.get("locus_tag") or [""])[0]
                    if tag:
                        k = (tag, c.key)
                        if k not in new_tags:
                            n = 1 + sum(1 for t, _ in new_tags if t == tag)
                            new_tags[k] = f"{tag}_ins{n}"
                        nf.qualifiers["locus_tag"] = [new_tags[k]]
                    _note(nf, f"copy in {c.inserted.name} inserted by breseqy ({c.label}, run {run}); check")
                    feats.append(nf)
                    added += 1
        for key, lost in gone.items():           # removed by a change that gets no marker of its own
            notes.append(f"Removed with deleted DNA{' (' + key + ')' if key else ''}: "
                         + ", ".join(lost[:12]) + (" …" if len(lost) > 12 else ""))
        rec.features = sorted(feats, key=lambda f: (f.type != "source", int(f.location.start)))
        if orig is not None:
            rec.annotations = copy.deepcopy(orig.annotations)
            rec.description = orig.description
            rec.id = orig.id
        rec.annotations["comment"] = _comment(plan, changes, orig.annotations.get("comment", "") if orig else "")
        rec.annotations["date"] = dt.date.today().strftime("%d-%b-%Y").upper()
        rec.annotations.setdefault("molecule_type", "DNA")
    taken = {r.name for r in records}
    for x in plan.extras:
        if not x.enabled:
            continue
        name = _record_name(x.name, taken)
        r = SeqRecord(Seq(x.seq), id=name, name=name, description=f"{x.name} (added by breseqy)",
                      annotations={"molecule_type": "DNA", "topology": "circular" if x.circular else "linear",
                                   "data_file_division": "BCT",
                                   "date": dt.date.today().strftime("%d-%b-%Y").upper()})
        r.features = [SeqFeature(SimpleLocation(0, len(x.seq), 1), type="source"), _misc(1, len(x.seq), x.note)]
        for f in x.features:
            if f.type != "source":
                g = copy.deepcopy(f)
                _note(g, f"added by breseqy with {x.name}")
                r.features.append(g)
        records.append(r)
        lengths[name] = (None, len(x.seq))
        added += 1
    out.parent.mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        SeqIO.write(records, str(out), "genbank")
    _write_map(out.with_suffix(".changes.tsv"), ranges)
    res = BuildResult(out, changes, lengths, sorted(set(disrupted)), added, removed_total, notes)
    chk = check_reference(out, set(), plan.genetic_code)
    if chk and not chk.ok:
        res.notes += ["The new file still has: " + p.message for p in chk.problems]
    return res


def _record_name(name: str, taken: set[str]) -> str:
    """A LOCUS name of at most 16 characters, unique in the file (contig names are long)."""
    m = re.search(r"nonref_(\d+)", name)
    base = f"nonref_{m.group(1)}" if m else re.sub(r"[^A-Za-z0-9_.\-]", "_", name)[:16]
    out, i = base, 2
    while out in taken:
        out = f"{base[:13]}_{i}"
        i += 1
    taken.add(out)
    return out


def _comment(plan: Plan, changes: list[Change], old: str) -> str:
    by = {}
    for c in changes:
        by[c.source] = by.get(c.source, 0) + 1
    parts = ", ".join(f"{n} {'from breseq' if s == 'breseq' else s}" for s, n in by.items())
    note = (f"Made with breseqy {__version__} on {dt.date.today():%Y-%m-%d} from "
            f"{', '.join(p.name for p in plan.references)} and the breseq run {plan.sample} ({plan.run_dir}): "
            f"{len(changes)} change(s) applied ({parts}). Polymorphisms were not applied. Features breseqy added "
            "or changed carry a /note starting 'breseqy:'. Sequence names are kept from the reference.")
    return (old.strip() + "\n" if old and old.strip() else "") + note


def _write_map(path: Path, ranges) -> None:
    rows = ["change\tsource\tdescription\treference_position\tnew_seq_id\tnew_start\tnew_end"]
    for c, r, sid, a, b in ranges:
        rows.append(f"{c.key}\t{c.source}\t{c.label}\t{c.where}\t{sid}\t{a}\t{b}")
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


# ------------------------------------------------------------- placement and check runs
def _run_options(plan: Plan, all_reads: bool) -> dict:
    opts = {k: v for k, v in plan.options.items()
            if k not in ("junction_only_reference", "contig_reference", "user_evidence_gd")}
    if not all_reads:
        limit = opts.get("limit_fold_coverage")
        opts["limit_fold_coverage"] = min(int(limit), CHECK_COVERAGE) if limit else CHECK_COVERAGE
    return opts


def placement_config(plan: Plan, all_reads: bool = False) -> RunConfig:
    """breseq run with the contigs (and added DNA marked 'place') as junction-only references."""
    plan.work.mkdir(parents=True, exist_ok=True)
    fasta = plan.work / "dna_to_place.fasta"
    fasta.write_text("".join(f">{re.sub(r'[^A-Za-z0-9_.-]', '_', x.name)}\n{x.seq}\n"
                             for x in plan.extras if x.place and x.enabled))
    opts = _run_options(plan, all_reads)
    opts["junction_only_reference"] = [str(fasta)]
    return RunConfig(references=[str(r) for r in plan.references], reads=list(plan.reads),
                     output_dir=str(plan.work / "placement"), name=f"{plan.sample}_placement",
                     threads=plan.threads, options=opts)


def placed_changes(plan: Plan, placement_dir: str | Path) -> list[Change]:
    """Insertions of contigs/added DNA found by the placement run; their extras stop being separate records."""
    found = collect(placement_dir, plan.references)
    out = [c for c in found.changes if c.source == "contig" and c.applicable]
    clean = lambda n: re.sub(r"[^A-Za-z0-9_.-]", "_", n)
    names = {c.inserted.name for c in out if c.inserted}
    for x in plan.extras:
        if clean(x.name) in names:
            x.enabled = False                 # placed in the genome instead
    for c in out:
        c.key = "placed:" + c.key
    # sequences that weren't placed: say which of their ends were found, so the user can judge
    hints = placement_hints(placement_dir)
    for x in plan.extras:
        h = hints.get(clean(x.name))
        if x.enabled and h:
            x.note = x.note.split(". Junctions found:")[0] + ". Junctions found: " + "; ".join(h) + \
                " (not enough to place it)"
    return out


def placement_hints(placement_dir: str | Path) -> dict[str, list[str]]:
    """For each junction-only sequence, the junctions breseq found joining it to the genome."""
    gd = parse_gd(Path(placement_dir) / "output" / "output.gd")
    record = _run_record(Path(placement_dir))
    names = set()
    for f in ((record.get("config") or {}).get("options") or {}).get("junction_only_reference") or []:
        names.update(_read_fasta(Path(f)))
    out: dict[str, list[str]] = {}
    for jc in gd.evidence("JC"):
        if jc.rejected or "ignore" in jc.attrs:
            continue
        sides = [(jc.get(f"side_{n}_seq_id"), jc.int(f"side_{n}_position"), jc.attrs.get(f"side_{n}_redundant") == "1")
                 for n in (1, 2)]
        for (sid, pos, _), (other, opos, rep) in (sides, sides[::-1]):
            if sid in names and other not in names:
                gene = jc.attrs.get(f"side_{1 if other == sides[0][0] else 2}_gene_name", "")
                out.setdefault(sid, []).append(f"its base {pos:,} joins {other}:{opos:,}"
                                               + (" (inside a repeat such as an IS copy, so the exact copy is unknown)"
                                                  if rep else "") + (f" [{gene}]" if gene and gene != "–/–" else ""))
    return out


def check_config(plan: Plan, genome: str | Path, all_reads: bool = False) -> RunConfig:
    return RunConfig(references=[str(genome)], reads=list(plan.reads), output_dir=str(plan.work / "check"),
                     name=f"{plan.sample}_check", threads=plan.threads, options=_run_options(plan, all_reads))


@dataclass
class CheckResult:
    mutations: list[str]
    junctions: list[str]
    missing: list[str]
    polymorphisms: int
    unplaced: list[str] = field(default_factory=list)   # junctions into sequences added as separate records

    @property
    def clean(self) -> bool:
        return not self.mutations and not self.junctions

    def summary(self) -> str:
        if self.clean:
            s = "Clean: breseq finds no mutations and no new junctions against the new genome."
            if self.unplaced:
                s += (f" The only junctions left ({len(self.unplaced)}) join the separately added sequences to the "
                      "genome; breseq can't place them exactly, so they stay as separate sequences.")
        else:
            s = (f"Not clean yet: {len(self.mutations)} mutation(s) and {len(self.junctions)} new junction(s) remain "
                 "(use Apply What's Left to add them).")
        if self.missing:
            s += f" {len(self.missing)} region(s) have no reads (often repeats; not changed)."
        if self.polymorphisms:
            s += f" {self.polymorphisms} polymorphism(s) are left out by design."
        return s


def _added_records(check_dir: Path) -> set[str]:
    """Names of records breseqy added as separate sequences, from the check run's reference."""
    refs = ((_run_record(check_dir).get("config") or {}).get("references") or [])
    names = set()
    for r in refs:
        try:
            with open(r, encoding="utf-8", errors="replace") as fh:
                name = None
                for line in fh:
                    if line.startswith("LOCUS") and len(line.split()) > 1:
                        name = line.split()[1]
                    elif line.startswith("DEFINITION") and "(added by breseqy)" in line and name:
                        names.add(name)
        except OSError:
            continue
    return names


def check_result(check_dir: str | Path) -> CheckResult:
    check_dir = Path(check_dir)
    gd = parse_gd(check_dir / "output" / "output.gd")
    added = _added_records(check_dir)
    muts = [m for m in gd.mutations() if m.frequency >= 0.999]
    poly = sum(1 for m in gd.mutations() if m.frequency < 0.999)
    un = gd.unassigned_evidence()
    jcs = [e for e in un if e.type == "JC" and "ignore" not in e.attrs and not e.rejected]
    mcs = [e for e in un if e.type == "MC" and not e.rejected]
    text = lambda j: (f"{j.get('side_1_seq_id')}:{j.int('side_1_position'):,} ↔ "
                      f"{j.get('side_2_seq_id')}:{j.int('side_2_position'):,}")
    into_added = [j for j in jcs if {str(j.get("side_1_seq_id")), str(j.get("side_2_seq_id"))} & added]
    return CheckResult([f"{m.type} {m.seq_id}:{m.start:,}" for m in muts],
                       [text(j) for j in jcs if j not in into_added],
                       [f"{m.seq_id}:{m.int('start'):,}–{m.int('end'):,}" for m in mcs
                        if m.seq_id not in added], poly, [text(j) for j in into_added])


def default_output(plan: Plan) -> Path:
    stem = plan.references[0].stem.removesuffix("_breseqy") if plan.references else "genome"
    return plan.work / f"{stem}_{re.sub(r'[^A-Za-z0-9_.-]', '_', plan.sample)}.gbk"


def main(argv=None) -> int:
    import argparse
    from breseqy.engine.locate import find_engine
    ap = argparse.ArgumentParser(prog="python -m breseqy.engine.newgenome",
                                 description="Build a GenBank file of the sequenced strain from a breseq run.")
    ap.add_argument("run", help="breseq results folder")
    ap.add_argument("-o", "--out", help="new GenBank file (default RUN/new_genome/REF_SAMPLE.gbk)")
    ap.add_argument("--homopolymer", action="store_true", help="also apply changes in homopolymer runs")
    ap.add_argument("--no-contigs", action="store_true", help="don't add unplaced contigs as extra records")
    a = ap.parse_args(argv)
    plan = collect(a.run)
    for c in plan.changes:
        if c.homopolymer and c.applicable and a.homopolymer:
            c.enabled = True
    for x in plan.extras:
        x.enabled = not a.no_contigs
    res = build(plan, a.out or default_output(plan), find_engine())
    print(f"Wrote {res.path}: {len(res.applied)} change(s); " +
          ", ".join(f"{k} {o:,}→{n:,} bp" if o else f"{k} {n:,} bp (added)" for k, (o, n) in res.lengths.items()))
    for n in res.notes:
        print("  " + n)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
