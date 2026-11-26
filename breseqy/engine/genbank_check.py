"""Find and fix common problems in GenBank and FASTA reference files before breseq sees them.

Works on the text, line by line, so a fixed copy differs from the original only where
a problem was fixed (re-writing the file with a GenBank library would reformat everything
and can drop qualifiers it doesn't know).

Problems found and fixed:
  * Windows (CRLF) or old Mac (CR) line endings, and a byte-order mark at the start
  * A LOCUS line whose name and length run together (some Geneious/SnapGene exports),
    or whose length is missing or doesn't match the sequence under ORIGIN
  * The same /locus_tag used for genes at different places, e.g. every copy of an
    IS element tagged GSU0046. breseq and breseqy then treat them as one gene;
    copies after the first are renamed GSU0046_2, GSU0046_3, ...
  * Letters other than A, C, G, T or N in the sequence (IUPAC codes such as R or Y,
    dashes, digits): replaced with N, which breseq accepts
  * A source feature that doesn't cover the whole sequence: set to 1..length
  * CDS whose length isn't a multiple of 3 (breseq warns its translations of mutations in
    them may be wrong): marked /pseudo, as breseq itself recommends
  * Sequence names (LOCUS names, FASTA headers) with characters other than letters, digits,
    _ . - (e.g. NCBI's "gi|49175990|ref|NC_000913.2|"), or the same name used twice, in one
    file or across reference files: replaced with a clean, unique name

FASTA references get the line-ending, letter, name and empty-record checks.

The fixed file is saved next to the original as NAME_breseqy.EXT; the original is never changed.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

BOM = b"\xef\xbb\xbf"
FEATURE_RE = re.compile(r"^ {5}(\S+)\s+(\S.*)$")
QUALIFIER_RE = re.compile(r"^ {21}/(\w+)(?:=(.*))?$")
LOCUS_GOOD_RE = re.compile(r"^LOCUS\s+(\S+)\s+(\d+)\s+bp\b(.*)$")
LOCUS_GLUED_RE = re.compile(r"^LOCUS\s+(\S*?)(\d+)\s+bp\b(.*)$")
LOCUS_NAME_RE = re.compile(r"^LOCUS\s+(\S+)(.*)$")
ALLOWED_BASES = set("ACGTN")
SUFFIX = "_breseqy"
NAME_BAD_RE = re.compile(r"[^A-Za-z0-9_.\-]+")


def clean_name(name: str) -> str:
    """A sequence name breseq and the report handle safely. NCBI 'gi|123|ref|NC_000913.2|' headers
    keep the accession; anything else odd becomes _."""
    parts = [x for x in name.split("|") if x]
    if len(parts) > 1:
        acc = next((x for x in reversed(parts) if re.match(r"^[A-Z]{1,6}_?\d+(\.\d+)?$", x)), None)
        if acc:
            return acc
    return NAME_BAD_RE.sub("_", name).strip("_") or "seq"


def _unique(name: str, taken: set[str]) -> str:
    out, n = name, 2
    while out in taken:
        out, n = f"{name}_{n}", n + 1
    taken.add(out)
    return out


@dataclass
class Problem:
    kind: str        # line_endings | bom | locus | name | duplicate_tag | source | frame | bases | empty | format
    record: str      # LOCUS name ('' for whole-file problems)
    message: str


@dataclass
class _Feature:
    key: str
    first_line: int                  # index into lines
    location: str
    tag: str | None = None
    tag_line: int | None = None
    span: tuple[int, int] = (0, 0)
    last_line: int = 0
    loc_lines: list[int] = field(default_factory=list)
    quals: set[str] = field(default_factory=set)

    def nt_length(self) -> int | None:
        """Total length of the location's ranges (joins added up); None if it isn't ranges."""
        ranges = re.findall(r"<?(\d+)\.\.>?(\d+)", self.location)
        return sum(int(b) - int(a) + 1 for a, b in ranges) if ranges else None


@dataclass
class _Record:
    name: str
    locus_line: int
    new_name: str | None = None
    features: list[_Feature] = field(default_factory=list)
    origin_lines: list[int] = field(default_factory=list)
    seq_len: int = 0
    bad_bases: dict[str, int] = field(default_factory=dict)


@dataclass
class _FastaRecord:
    header_line: int
    name: str
    rest: str
    seq_lines: list[int] = field(default_factory=list)
    length: int = 0
    bad_bases: dict[str, int] = field(default_factory=dict)
    new_name: str | None = None


@dataclass
class GenBankCheck:
    path: Path
    problems: list[Problem]
    _text: str = ""
    _records: list[_Record] = field(default_factory=list)
    _bom: bool = False
    _newlines: bool = False
    kind: str = "genbank"                     # genbank | fasta
    _fasta: list[_FastaRecord] = field(default_factory=list)
    names: list[str] = field(default_factory=list)   # sequence names after fixing

    @property
    def ok(self) -> bool:
        return not self.problems

    def fixed_path(self) -> Path:
        """NAME_breseqy.EXT next to the original (a file already named *_breseqy is overwritten)."""
        p = self.path
        stem = p.stem if p.stem.endswith(SUFFIX) else p.stem + SUFFIX
        return p.with_name(stem + p.suffix)

    def summary(self, limit: int = 8) -> str:
        lines = [f"• {p.message}" for p in self.problems[:limit]]
        if len(self.problems) > limit:
            lines.append(f"• …and {len(self.problems) - limit} more.")
        return "\n".join(lines)

    def write_fixed(self, dest: Path | None = None) -> Path:
        """Write a copy with every problem fixed and return its path."""
        dest = Path(dest) if dest else self.fixed_path()
        lines = self._text.split("\n")
        if self.kind == "fasta":
            return _write_fasta(lines, self._fasta, dest)
        inserts: list[tuple[int, str]] = []
        for rec in self._records:
            _fix_locus(lines, rec)
            _fix_duplicate_tags(lines, rec)
            _fix_source(lines, rec)
            inserts += [(f.last_line + 1, " " * 21 + "/pseudo") for f in _bad_frames(rec)]
            if rec.bad_bases:
                for i in rec.origin_lines:
                    lines[i] = _clean_origin_line(lines[i])
        for at, line in sorted(inserts, reverse=True):     # bottom up, so earlier indexes stay valid
            lines.insert(at, line)
        text = "\n".join(lines)
        if not text.endswith("\n"):
            text += "\n"
        dest.write_text(text, encoding="utf-8")
        return dest


# ----------------------------------------------------------------------- check
def _read_text(p: Path) -> tuple[str, list[Problem], bool, bool]:
    raw = p.read_bytes()
    problems: list[Problem] = []
    bom = raw.startswith(BOM)
    if bom:
        raw = raw[len(BOM):]
        problems.append(Problem("bom", "", "The file starts with an invisible byte-order mark "
                                           "(added by some Windows editors)."))
    crlf = b"\r" in raw
    text = raw.decode("utf-8", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
    if crlf:
        problems.append(Problem("line_endings", "", "The file has Windows or old-Mac line endings."))
    return text, problems, bom, crlf


def check_reference(path: str | Path, taken: set[str] | None = None) -> GenBankCheck | None:
    """check_genbank or check_fasta by content; None for other formats (GFF3, unreadable)."""
    p = Path(path)
    with open(p, "rb") as fh:
        head = fh.read(400).lstrip(BOM).lstrip()
    if head.startswith(b"LOCUS"):
        return check_genbank(p, taken)
    if head.startswith(b">"):
        return check_fasta(p, taken)
    return None


def _check_name(rec_name: str, record: str, taken: set[str], what: str) -> tuple[str | None, list[Problem]]:
    clean = clean_name(rec_name)
    final = _unique(clean, taken)
    if final == rec_name:
        return None, []
    if clean != rec_name and final == clean:
        why = f"the {what} name “{rec_name}” has characters breseq can mangle"
    else:
        why = f"the {what} name “{rec_name}” is used more than once (here or in another reference file)"
    return final, [Problem("name", record, f"{record or rec_name}: {why}; it will be renamed “{final}”.")]


def check_genbank(path: str | Path, taken: set[str] | None = None) -> GenBankCheck:
    """Read a GenBank file and list its problems. Never raises for bad content.
    taken: sequence names already used by other reference files (updated with this file's names)."""
    p = Path(path)
    taken = set() if taken is None else taken
    text, problems, bom, crlf = _read_text(p)
    records = _parse(text.split("\n"))
    lines = text.split("\n")
    for rec in records:
        problems += _check_locus(lines, rec)
        rec.new_name, probs = _check_name(rec.name, rec.name, taken, "LOCUS")
        problems += probs
        problems += _check_duplicate_tags(rec)
        problems += _check_source(rec)
        problems += _check_frames(rec)
        if rec.bad_bases:
            letters = ", ".join(f"{b}×{n:,}" for b, n in sorted(rec.bad_bases.items(), key=lambda x: -x[1])[:6])
            problems.append(Problem("bases", rec.name,
                                    f"{rec.name}: the sequence has {sum(rec.bad_bases.values()):,} "
                                    f"letter{'s' if sum(rec.bad_bases.values()) != 1 else ''} "
                                    f"other than A, C, G, T or N ({letters}). They'll be replaced with N."))
    return GenBankCheck(p, problems, text, records, bom, crlf,
                        names=[r.new_name or r.name for r in records])


def check_fasta(path: str | Path, taken: set[str] | None = None) -> GenBankCheck:
    """Read a FASTA reference and list its problems. Never raises for bad content."""
    p = Path(path)
    taken = set() if taken is None else taken
    text, problems, bom, crlf = _read_text(p)
    lines = text.split("\n")
    recs: list[_FastaRecord] = []
    for i, line in enumerate(lines):
        if line.startswith(">"):
            parts = line[1:].strip().split(None, 1)
            recs.append(_FastaRecord(i, parts[0] if parts else "", parts[1] if len(parts) > 1 else ""))
        elif recs and line.strip():
            r = recs[-1]
            r.seq_lines.append(i)
            for ch in line.strip():
                r.length += 1
                up = ch.upper()
                if up not in ALLOWED_BASES:
                    r.bad_bases[up] = r.bad_bases.get(up, 0) + 1
    if not recs:
        problems.append(Problem("format", "", "No sequences found (a FASTA file starts with a “>name” line)."))
    for r in recs:
        label = r.name or f"sequence {recs.index(r) + 1}"
        if not r.length:
            problems.append(Problem("empty", label, f"{label}: has a name but no sequence; it will be left out."))
            continue
        r.new_name, probs = _check_name(r.name, label, taken, "sequence")
        problems += probs
        if r.bad_bases:
            n = sum(r.bad_bases.values())
            letters = ", ".join(f"{b}×{c:,}" for b, c in sorted(r.bad_bases.items(), key=lambda x: -x[1])[:6])
            problems.append(Problem("bases", label, f"{label}: {n:,} letter{'s' if n != 1 else ''} other than "
                                                    f"A, C, G, T or N ({letters}). They'll be replaced with N."))
    return GenBankCheck(p, problems, text, [], bom, crlf, kind="fasta", _fasta=recs,
                        names=[r.new_name or r.name for r in recs if r.length])


def _write_fasta(lines: list[str], recs: list[_FastaRecord], dest: Path) -> Path:
    out = []
    for r in recs:
        if not r.length:
            continue
        name = r.new_name or r.name
        out.append(f">{name}" + (f" {r.rest}" if r.rest else "") +
                   (f" [was {r.name}]" if r.new_name else ""))
        for i in r.seq_lines:
            out.append(_clean_origin_line(lines[i].strip()))
    dest.write_text("\n".join(out) + "\n", encoding="utf-8")
    return dest


def _parse(lines: list[str]) -> list[_Record]:
    records: list[_Record] = []
    rec: _Record | None = None
    section = None
    feat: _Feature | None = None
    in_location = False
    for i, line in enumerate(lines):
        if line.startswith("LOCUS"):
            m = LOCUS_NAME_RE.match(line)
            rec = _Record(name=m.group(1) if m else "?", locus_line=i)
            records.append(rec)
            section, feat = None, None
            continue
        if rec is None:
            continue
        if line.startswith("FEATURES"):
            section = "features"
            continue
        if line.startswith("ORIGIN"):
            section, feat = "origin", None
            continue
        if line.startswith("//"):
            section, feat = None, None
            continue
        if line[:1].strip():          # any other top-level keyword (CONTIG, BASE COUNT, ...)
            section = None if not line.startswith(" ") else section
            feat = None
            continue
        if section == "features":
            m = FEATURE_RE.match(line)
            if m:
                feat = _Feature(m.group(1), i, m.group(2).strip(), last_line=i, loc_lines=[i])
                rec.features.append(feat)
                in_location = True
                continue
            if feat is None:
                continue
            feat.last_line = i
            q = QUALIFIER_RE.match(line)
            if q:
                in_location = False
                feat.quals.add(q.group(1))
                if q.group(1) == "locus_tag" and feat.tag is None and q.group(2):
                    feat.tag = q.group(2).strip().strip('"')
                    feat.tag_line = i
            elif in_location and line.startswith(" " * 21):
                feat.location += line.strip()
                feat.loc_lines.append(i)
        elif section == "origin":
            rec.origin_lines.append(i)
            for ch in line:
                if ch.isalpha() or ch in "-*.?":
                    rec.seq_len += 1
                    up = ch.upper()
                    if up not in ALLOWED_BASES:
                        rec.bad_bases[up] = rec.bad_bases.get(up, 0) + 1
    for rec in records:
        for f in rec.features:
            nums = [int(n) for n in re.findall(r"\d+", f.location)]
            if nums:
                f.span = (min(nums), max(nums))
    return records


def _check_locus(lines: list[str], rec: _Record) -> list[Problem]:
    line = lines[rec.locus_line]
    good = LOCUS_GOOD_RE.match(line)
    if good:
        if rec.seq_len and int(good.group(2)) != rec.seq_len:
            return [Problem("locus", rec.name, f"{rec.name}: the LOCUS line says {int(good.group(2)):,} bp but "
                                               f"the sequence is {rec.seq_len:,} bp.")]
        return []
    glued = _split_glued(line, rec.seq_len)
    if glued:
        rec.name = glued[0]
        return [Problem("locus", rec.name, f"The LOCUS line has the name and length run together "
                                           f"(“{glued[0]}{glued[1]}”); it will be split into "
                                           f"“{glued[0]}” and {rec.seq_len:,} bp.")]
    if not rec.seq_len:
        return [Problem("locus", rec.name, f"{rec.name}: no sequence was found under ORIGIN; breseq needs the "
                                           "full GenBank file with the DNA sequence (can't be fixed here).")]
    return [Problem("locus", rec.name, f"{rec.name}: the LOCUS line has no sequence length.")]


def _split_glued(line: str, seq_len: int) -> tuple[str, str, str] | None:
    """'LOCUS  AE017180.33812553 bp ...' -> ('AE017180.3', '3812553', rest). The real sequence
    length says where the name ends; without it, digits can't be told apart."""
    m = LOCUS_GLUED_RE.match(line)
    if not m:
        return None
    token = m.group(1) + m.group(2)
    n = str(seq_len) if seq_len else ""
    if n and token.endswith(n) and len(token) > len(n):
        return token[:-len(n)], n, m.group(3)
    if m.group(1):
        return m.group(1), m.group(2), m.group(3)
    return None


def _clusters(feats: list[_Feature]) -> list[list[_Feature]]:
    """Group features with one tag into copies: features that overlap belong to the same copy
    (a gene and its CDS), features elsewhere are other copies."""
    out: list[list[_Feature]] = []
    for f in sorted(feats, key=lambda f: f.span):
        if out and f.span[0] <= max(g.span[1] for g in out[-1]):
            out[-1].append(f)
        else:
            out.append([f])
    return out


def _tag_groups(rec: _Record) -> dict[str, list[list[_Feature]]]:
    by_tag: dict[str, list[_Feature]] = {}
    for f in rec.features:
        if f.tag and f.key != "source":
            by_tag.setdefault(f.tag, []).append(f)
    return {t: c for t, fs in by_tag.items() if len(c := _clusters(fs)) > 1}


def _check_duplicate_tags(rec: _Record) -> list[Problem]:
    groups = _tag_groups(rec)
    if not groups:
        return []
    shown = []
    for tag, copies in list(groups.items())[:5]:
        where = ", ".join(f"{c[0].span[0]:,}" for c in copies[:4]) + (" …" if len(copies) > 4 else "")
        shown.append(f"{tag} ×{len(copies)} (at {where})")
    more = f" and {len(groups) - 5} more" if len(groups) > 5 else ""
    return [Problem("duplicate_tag", rec.name,
                    f"{rec.name}: {len(groups)} locus tag{'s are' if len(groups) != 1 else ' is'} used for genes "
                    f"at different places: {'; '.join(shown)}{more}. Copies after the first will be renamed "
                    f"TAG_2, TAG_3, … so each gene is drawn and reported separately.")]


def _bad_source(rec: _Record) -> tuple[list[_Feature], list[_Feature]]:
    """(source features to stretch to 1..length, stray source features in the middle of the sequence).
    breseq reads a source feature's end as the sequence length, so either kind confuses it."""
    if not rec.seq_len:
        return [], []
    stretch, stray = [], []
    for f in rec.features:
        if f.key != "source" or f.span == (1, rec.seq_len):
            continue
        if f.span[0] == 1 and len(f.loc_lines) == 1 and re.fullmatch(r"1\.\.>?\d+", f.location):
            stretch.append(f)
        else:
            stray.append(f)
    return stretch, stray


def _check_source(rec: _Record) -> list[Problem]:
    stretch, stray = _bad_source(rec)
    out = [Problem("source", rec.name, f"{rec.name}: the source feature covers 1..{f.span[1]:,} but the sequence "
                                       f"is {rec.seq_len:,} bp; it will be set to 1..{rec.seq_len:,}.")
           for f in stretch]
    out += [Problem("source", rec.name, f"{rec.name}: a ‘source’ feature covers only {f.location} (probably left "
                                        "over from merging annotations); breseq takes its end as the genome length. "
                                        "It will be changed to a misc_feature, keeping its notes.")
            for f in stray]
    return out


# genes whose odd length is intended. (/artificial_location isn't here: breseq still warns about those.)
SKIP_FRAME_QUALS = {"pseudo", "pseudogene", "ribosomal_slippage", "trans_splicing"}


def _bad_frames(rec: _Record) -> list[_Feature]:
    out = []
    for f in rec.features:
        if f.key == "CDS" and not (f.quals & SKIP_FRAME_QUALS):
            n = f.nt_length()
            if n and n % 3:
                out.append(f)
    return out


def _check_frames(rec: _Record) -> list[Problem]:
    bad = _bad_frames(rec)
    if not bad:
        return []
    names = ", ".join(f"{f.tag or f.span[0]} ({f.nt_length():,} bp)" for f in bad[:6]) + (" …" if len(bad) > 6 else "")
    return [Problem("frame", rec.name,
                    f"{rec.name}: {len(bad)} CDS {'have lengths that aren’t' if len(bad) != 1 else 'has a length that isn’t'} "
                    f"a multiple of 3 ({names}), so breseq can't translate mutations in "
                    f"{'them' if len(bad) != 1 else 'it'} reliably. They'll be marked /pseudo, as breseq recommends.")]


# ------------------------------------------------------------------------- fix
def _fix_source(lines: list[str], rec: _Record) -> None:
    stretch, stray = _bad_source(rec)
    for f in stretch:
        lines[f.first_line] = re.sub(r"1\.\.>?\d+\s*$", f"1..{rec.seq_len}", lines[f.first_line])
    for f in stray:
        lines[f.first_line] = "     misc_feature    " + lines[f.first_line][21:]


def _fix_locus(lines: list[str], rec: _Record) -> None:
    line = lines[rec.locus_line]
    m = LOCUS_GOOD_RE.match(line)
    if m and not rec.new_name and int(m.group(2)) == rec.seq_len:
        return                                    # nothing to change: keep the line exactly as it was
    glued = None if m else _split_glued(line, rec.seq_len)
    if m:
        name, rest = m.group(1), m.group(3)
    elif glued:
        name, rest = glued[0], glued[2]
    else:
        nm = LOCUS_NAME_RE.match(line)
        name, rest = (nm.group(1), nm.group(2)) if nm else (rec.name, "")
        rest = re.sub(r"^\s*\d*\s*(bp\b)?", "", rest)
    if not rec.seq_len:
        return
    name = rec.new_name or name
    rest = rest.strip()
    if not rest:
        rest = "DNA     linear   BCT"
    lines[rec.locus_line] = f"LOCUS       {name:<16} {rec.seq_len:>11} bp    {rest}"


def _fix_duplicate_tags(lines: list[str], rec: _Record) -> None:
    for tag, copies in _tag_groups(rec).items():
        for n, copy in enumerate(copies[1:], start=2):
            new = f"{tag}_{n}"
            for f in copy:
                if f.tag_line is not None:
                    lines[f.tag_line] = lines[f.tag_line].replace(f'"{tag}"', f'"{new}"', 1)


def _clean_origin_line(line: str) -> str:
    return "".join(("n" if c.islower() else "N") if (c.isalpha() and c.upper() not in ALLOWED_BASES)
                   or c in "-*.?" else c for c in line)
