"""Reference genome: sequences and features, from breseq's data/reference.gff3
or a GenBank file."""
from __future__ import annotations

import bisect
import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from urllib.parse import unquote

FEATURE_TYPES = {"CDS", "fCDS", "rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA",
                 "repeat_region", "mobile_element", "gene"}
PROTEIN_NOTE_TYPES = {"misc_feature", "misc_binding", "sig_peptide", "mat_peptide", "transit_peptide",
                      "Region", "Site", "region", "binding_site", "transmembrane"}
COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")
DEFAULT_TABLE = 11      # NCBI genetic code for bacteria, archaea and plastids


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


@lru_cache(maxsize=None)
def _ncbi_table(table: int):
    from Bio.Data import CodonTable
    known = CodonTable.unambiguous_dna_by_id
    return known.get(table) or known[DEFAULT_TABLE]


@lru_cache(maxsize=None)
def codon_table(table: int = DEFAULT_TABLE) -> dict[str, str]:
    """Codon -> one-letter amino acid ('*' = stop) for an NCBI genetic code number.

    An unknown number falls back to table 11 instead of failing the whole report.
    In the few codes where a stop codon can also be read as an amino acid (27, 28,
    31) the amino acid wins, as it does inside a gene."""
    t = _ncbi_table(table)
    out = {c: "*" for c in t.stop_codons}
    out.update(t.forward_table)
    return out


def code_name(table: int) -> str | None:
    """NCBI's name for a genetic code ('Mold Mitochondrial; ...; Mycoplasma; Spiroplasma'), None if unknown."""
    from Bio.Data import CodonTable
    t = CodonTable.unambiguous_dna_by_id.get(table)
    if t is None:
        return None
    return "; ".join(n for n in t.names if n and not n.startswith("SGC"))


def stop_codons(table: int = DEFAULT_TABLE) -> frozenset[str]:
    return frozenset(c for c, aa in codon_table(table).items() if aa == "*")


def translate(dna: str, to_stop: bool = False, table: int = DEFAULT_TABLE) -> str:
    """Translate codon by codon with genetic code `table` (no start-codon handling:
    callers that translate a whole gene turn its first residue into M)."""
    code = codon_table(table)
    out = []
    for i in range(0, len(dna) - 2, 3):
        aa = code.get(dna[i:i + 3].upper(), "X")
        if to_stop and aa == "*":
            out.append("*")
            break
        out.append(aa)
    return "".join(out)


def table_number(value, default: int = DEFAULT_TABLE) -> int:
    """/transl_table value -> code number; missing or unreadable values mean `default`."""
    try:
        return int(str(value).strip()) or default
    except (TypeError, ValueError):
        return default


@dataclass
class Feature:
    seq_id: str
    type: str
    start: int            # 1-based inclusive; for origin-spanning features start > end
    end: int
    strand: int           # +1 / -1
    locus_tag: str = ""
    name: str = ""
    product: str = ""
    pseudo: bool = False
    translation: str = ""
    transl_table: int = 11
    seq_len: int = 0      # replicon length (for origin-spanning features)

    @property
    def label(self) -> str:
        return self.name or self.locus_tag or self.type

    @property
    def wraps(self) -> bool:
        return self.start > self.end

    @property
    def length(self) -> int:
        if self.wraps:
            return self.seq_len - self.start + 1 + self.end
        return self.end - self.start + 1

    @property
    def is_coding(self) -> bool:
        return self.type == "CDS" and not self.pseudo

    @property
    def is_mobile(self) -> bool:
        if self.type in ("repeat_region", "mobile_element"):
            return True
        return bool(re.search(r"\b(IS\w*\d|transposase|insertion sequence|Tn\d+)", self.product, re.I))

    @property
    def category(self) -> str:
        if self.is_mobile:
            return "mobile"
        if self.type in ("rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA"):
            return "rna"
        if self.pseudo or self.type == "fCDS":
            return "pseudo"
        return "cds" if self.type == "CDS" else "other"

    def overlaps(self, a: int, b: int) -> bool:
        if self.wraps:
            return b >= self.start or a <= self.end
        return a <= self.end and b >= self.start


@dataclass
class Reference:
    source: str
    sequences: dict[str, str] = field(default_factory=dict)
    features: dict[str, list[Feature]] = field(default_factory=dict)
    lengths: dict[str, int] = field(default_factory=dict)
    aliases: dict[str, str] = field(default_factory=dict)  # alt ids -> seq_id
    # protein-level annotations from the reference file: (seq_id, locus_tag) -> [(start, end, note, type)]
    protein_notes: dict[tuple[str, str], list[tuple[int, int, str, str]]] = field(default_factory=dict)
    # genetic code for genes without /transl_table (Advanced › Reference › genetic code; usually 11)
    default_table: int = DEFAULT_TABLE

    def resolve(self, seq_id: str) -> str:
        return seq_id if seq_id in self.lengths else self.aliases.get(seq_id, seq_id)

    def length(self, seq_id: str) -> int:
        return self.lengths.get(self.resolve(seq_id), 0)

    def seq(self, seq_id: str) -> str:
        return self.sequences.get(self.resolve(seq_id), "")

    def subseq(self, seq_id: str, start: int, end: int) -> str:
        """1-based inclusive; handles wrapping on circular replicons."""
        s = self.seq(seq_id)
        if not s:
            return ""
        if start <= end:
            return s[start - 1:end]
        return s[start - 1:] + s[:end]

    def features_in(self, seq_id: str, a: int, b: int, types=None) -> list[Feature]:
        feats = self.features.get(self.resolve(seq_id), [])
        out = [f for f in feats if f.overlaps(a, b) and (types is None or f.type in types)]
        return out

    def find(self, seq_id: str, key: str) -> Feature | None:
        for f in self.features.get(self.resolve(seq_id), []):
            if key in (f.locus_tag, f.name):
                return f
        return None

    def protein_notes_for(self, f: Feature) -> list[tuple[int, int, str, str]]:
        """Reference-file annotations of f, converted to residue numbers."""
        out = []
        for a, b, note, typ in self.protein_notes.get((f.seq_id, f.locus_tag), []):
            if f.wraps:
                continue
            if f.strand > 0:
                r1, r2 = (a - f.start) // 3 + 1, (b - f.start) // 3 + 1
            else:
                r1, r2 = (f.end - b) // 3 + 1, (f.end - a) // 3 + 1
            out.append((max(1, r1), r2, note, typ))
        return out

    def cds_sequence(self, f: Feature) -> str:
        dna = self.subseq(f.seq_id, f.start, f.end)
        return dna if f.strand > 0 else revcomp(dna)

    def protein(self, f: Feature) -> str:
        if f.translation:
            return f.translation
        if not self.sequences:
            return ""
        p = translate(self.cds_sequence(f), table=f.transl_table)
        p = p[:-1] if p.endswith("*") else p
        return ("M" + p[1:]) if p else p  # alternative starts (GTG/TTG) encode Met

    def genetic_code(self, seq_id: str) -> int:
        """Genetic code for DNA on seq_id that has no gene of its own to take a code
        from, e.g. ORFs predicted in inserted sequence breseq found at a junction."""
        return self.default_table

    def match_ids(self, expected: dict[str, int]) -> list[str]:
        """Alias breseq's sequence ids to ours, by exact length when names differ.

        Returns plain-English notes about any ids matched by length or missing."""
        notes = []
        taken = {self.resolve(s) for s in expected if self.resolve(s) in self.lengths}
        for sid, length in expected.items():
            if self.resolve(sid) in self.lengths:
                continue
            same = [k for k, L in self.lengths.items() if L == length and k not in taken]
            if len(same) == 1:
                self.aliases[sid] = same[0]
                taken.add(same[0])
                notes.append(f"breseq's sequence “{sid}” was matched to “{same[0]}” in "
                             f"{Path(self.source).name} because both are {length:,} bp.")
            else:
                notes.append(f"breseq's sequence “{sid}” ({length:,} bp) isn't in "
                             f"{Path(self.source).name}; its genes can't be drawn.")
        return notes

    @property
    def has_sequence(self) -> bool:
        return bool(self.sequences)

    def _finish(self) -> None:
        for sid, feats in self.features.items():
            # drop 'gene' features that duplicate a more specific feature
            specific = {(f.locus_tag or f.name) for f in feats if f.type != "gene"}
            feats[:] = [f for f in feats if f.type != "gene" or (f.locus_tag or f.name) not in specific]
            for f in feats:
                f.seq_len = self.lengths.get(sid, 0)
            feats.sort(key=lambda f: (f.start, f.end))


# ------------------------------------------------------------------ GFF3
def _gff_attrs(s: str) -> dict[str, str]:
    out = {}
    for part in s.strip().split(";"):
        if "=" in part:
            k, _, v = part.partition("=")
            out[k.strip()] = unquote(v.strip())
    return out


def load_gff3(path: str | Path, default_table: int = DEFAULT_TABLE) -> Reference:
    ref = Reference(source=str(path), default_table=default_table)
    pieces: dict[tuple[str, str, str], list[tuple]] = {}
    order: list[tuple[str, str, str]] = []
    seq_chunks: dict[str, list[str]] = {}
    current = None
    in_fasta = False
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if in_fasta:
                if line.startswith(">"):
                    current = line[1:].split()[0]
                    seq_chunks[current] = []
                elif current:
                    seq_chunks[current].append(line.strip())
                continue
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) >= 4:
                    ref.lengths[parts[1]] = int(parts[3])
                continue
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] not in FEATURE_TYPES:
                continue
            a = _gff_attrs(cols[8])
            key = (cols[0], cols[2], a.get("ID") or f"{cols[3]}-{cols[4]}")
            if key not in pieces:
                pieces[key] = []
                order.append(key)
            pieces[key].append((int(cols[3]), int(cols[4]), -1 if cols[6] == "-" else 1, a))
    for sid, chunks in seq_chunks.items():
        ref.sequences[sid] = "".join(chunks).upper()
        ref.lengths.setdefault(sid, len(ref.sequences[sid]))
    for key in order:
        sid, ftype, _ = key
        L = ref.lengths.get(sid, 0)
        for start, end, strand, a in _join_parts(pieces[key], L):
            _add_gff_feature(ref, sid, ftype, start, end, strand, a)
    ref._finish()
    return ref


# Rows sharing a GFF ID are pieces of one feature (a gene split by a frameshift or ribosomal slippage,
# or one that spans the origin) only when they sit next to each other. Some GenBank files give every
# copy of an IS element the same locus_tag, and breseq writes those copies with the same ID; joining
# them made one "gene" covering most of the chromosome.
MAX_PIECE_GAP = 5_000


def _join_parts(parts: list[tuple], L: int) -> list[tuple[int, int, int, dict]]:
    if len(parts) == 2 and L and {p[0] for p in parts} & {1} and {p[1] for p in parts} & {L}:
        # origin-spanning: one piece ends at L, the other starts at 1
        tail = next(p for p in parts if p[1] == L)
        head = next(p for p in parts if p[0] == 1)
        return [(tail[0], head[1], tail[2], tail[3])]
    out: list[list] = []
    for s, e, strand, a in sorted(parts, key=lambda p: p[0]):
        if out and strand == out[-1][2] and s - out[-1][1] <= MAX_PIECE_GAP:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e, strand, a])
    return [tuple(x) for x in out]


def _add_gff_feature(ref: Reference, sid: str, ftype: str, start: int, end: int, strand: int, a: dict) -> None:
    alias = a.get("Alias", "")
    name = a.get("Name", "")
    locus = alias or a.get("locus_tag", "") or a.get("ID", "")
    ref.features.setdefault(sid, []).append(Feature(
        seq_id=sid, type="CDS" if ftype == "fCDS" else ftype, start=start, end=end,
        strand=strand, locus_tag=locus,
        name=name if name and name != locus else "",
        product=a.get("Note", "") or a.get("product", ""),
        pseudo=ftype == "fCDS" or a.get("pseudo") in ("true", "1"),
        transl_table=table_number(a.get("transl_table"), ref.default_table),
    ))


# --------------------------------------------------------------- GenBank
def _recover_swallowed(q: dict, valueless: set[str], split) -> None:
    """Put back qualifiers an editor pasted inside a valueless one, e.g. prfB's
    /ribosomal_slippage="/transl_table=11 /product=""peptide chain release factor 2", so a
    report made from the original file still shows the product and genetic code."""
    for key in valueless & q.keys():
        inner = split(q[key][0]) if q[key] and q[key][0] else None
        if inner:
            q[key] = [""]
            for name, value in inner:
                q.setdefault(name, [value[1:-1] if value.startswith('"') else value])


def load_genbank(path: str | Path, default_table: int = DEFAULT_TABLE) -> Reference:
    from Bio import SeqIO
    from Bio.SeqFeature import CompoundLocation

    from breseqy.engine.genbank_check import VALUELESS_QUALS, split_swallowed

    ref = Reference(source=str(path), default_table=default_table)
    for rec in SeqIO.parse(str(path), "genbank"):
        sid = rec.name  # LOCUS name: breseq's first choice
        seq = str(rec.seq).upper()
        ref.sequences[sid] = seq
        ref.lengths[sid] = len(seq)
        for alt in {rec.id, rec.id.split(".")[0], *rec.annotations.get("accessions", [])}:
            if alt and alt != sid:
                ref.aliases[alt] = sid
        feats = ref.features.setdefault(sid, [])
        for f in rec.features:
            _recover_swallowed(f.qualifiers, VALUELESS_QUALS, split_swallowed)
            if f.type in PROTEIN_NOTE_TYPES:
                q = f.qualifiers
                note = (q.get("note") or q.get("bound_moiety") or q.get("product") or q.get("standard_name")
                        or [f.type])[0]
                tag = q.get("locus_tag", [""])[0]
                if tag:
                    ref.protein_notes.setdefault((sid, tag), []).append(
                        (int(f.location.start) + 1, int(f.location.end), note, f.type))
                continue
            if f.type not in FEATURE_TYPES:
                continue
            q = f.qualifiers
            loc = f.location
            strand = -1 if loc.strand == -1 else 1
            start, end = int(loc.start) + 1, int(loc.end)
            if isinstance(loc, CompoundLocation) and len(seq):
                ends = [(int(p.start) + 1, int(p.end)) for p in loc.parts]
                if any(e == len(seq) for _, e in ends) and any(s == 1 for s, _ in ends):
                    start = next(s for s, e in ends if e == len(seq))
                    end = next(e for s, e in ends if s == 1)
            feats.append(Feature(
                seq_id=sid, type=f.type, start=start, end=end, strand=strand,
                locus_tag=q.get("locus_tag", [""])[0],
                name=q.get("gene", [""])[0],
                product=q.get("product", q.get("note", [""]))[0] if (q.get("product") or q.get("note")) else
                        (q.get("mobile_element_type", [""])[0] or q.get("rpt_family", [""])[0]),
                pseudo="pseudo" in q or "pseudogene" in q,
                translation=q.get("translation", [""])[0],
                transl_table=table_number(q.get("transl_table", [""])[0], default_table),
            ))
    ref._finish()
    return ref


def load_reference(path: str | Path, default_table: int = DEFAULT_TABLE) -> Reference:
    """default_table: genetic code for genes that have no /transl_table of their own."""
    p = Path(path)
    with open(p, encoding="utf-8", errors="replace") as fh:
        head = fh.read(200)
    if head.startswith("##gff-version"):
        return load_gff3(p, default_table)
    if head.startswith("LOCUS"):
        return load_genbank(p, default_table)
    raise ValueError(f"{p.name}: expected breseq's reference.gff3 or a GenBank file")


def find_run_reference(run_dir: Path) -> Path | None:
    """The best reference for drawing a run: the original GenBank file when breseqy started the run
    and the file is still there (it keeps notes breseq's GFF copy drops, like signal peptides and
    heme sites), otherwise breseq's data/reference.gff3."""
    try:
        import json
        refs = json.loads((run_dir / "breseqy_run.json").read_text())["config"]["references"]
        if len(refs) == 1 and Path(refs[0]).is_file():
            with open(refs[0], encoding="utf-8", errors="replace") as fh:
                if fh.read(5) == "LOCUS":
                    return Path(refs[0])
    except (OSError, ValueError, KeyError, TypeError):
        pass
    for cand in (run_dir / "data" / "reference.gff3", run_dir.parent / "data" / "reference.gff3"):
        if cand.exists():
            return cand
    return None


def run_genetic_code(run_dir: Path) -> int | None:
    """Genetic code a breseqy run was started with (11 unless changed in Advanced › Reference);
    None when the folder has no readable breseqy_run.json (breseq was run some other way)."""
    try:
        import json
        opts = json.loads((Path(run_dir) / "breseqy_run.json").read_text())["config"].get("options") or {}
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None
    return table_number(opts.get("genetic_code"))


def neighbors(ref: Reference, seq_id: str, pos: int, n: int = 1) -> list[Feature]:
    """n nearest gene features on each side of pos (for intergenic changes)."""
    feats = [f for f in ref.features.get(ref.resolve(seq_id), []) if f.type != "repeat_region"]
    starts = [f.start for f in feats]
    i = bisect.bisect_left(starts, pos)
    return feats[max(0, i - n): i + n]
