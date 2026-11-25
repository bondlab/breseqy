"""Pre-flight checks on reference and read files, in plain English.

These only read file headers, so they're fast enough to run when the user
clicks Run. Errors block the run; warnings ask "run anyway?".
"""
from __future__ import annotations

import gzip
import os
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

ERROR, WARNING, INFO = "error", "warning", "info"

# Illumina-style mate markers: sample_S1_L001_R1_001.fastq.gz, x_1.fq, x.R2.fastq
_MATE_RE = re.compile(r"^(?P<pre>.*?)(?P<sep>[._])(?P<tag>R?)(?P<mate>[12])(?P<post>(_\d{3})?\.(fastq|fq)(\.gz)?)$", re.I)


@dataclass
class Issue:
    level: str
    message: str


@dataclass
class ReferenceInfo:
    path: str
    format: str  # genbank | gff3 | fasta | unknown
    records: int = 0
    length: int = 0
    cds: int = 0
    compressed: bool = False


@dataclass
class ReadsInfo:
    path: str
    format: str  # fastq | sam | bam | unknown
    first_read_length: int = 0
    size: int = 0
    compressed: bool = False


@dataclass
class Preflight:
    issues: list[Issue] = field(default_factory=list)
    references: list[ReferenceInfo] = field(default_factory=list)
    reads: list[ReadsInfo] = field(default_factory=list)

    def errors(self) -> list[str]:
        return [i.message for i in self.issues if i.level == ERROR]

    def warnings(self) -> list[str]:
        return [i.message for i in self.issues if i.level == WARNING]

    def add(self, level: str, msg: str) -> None:
        self.issues.append(Issue(level, msg))


def _is_gzip(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def _open_text(path: Path):
    if _is_gzip(path):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


# ---------------------------------------------------------------- references
def inspect_reference(path: str | Path) -> ReferenceInfo:
    p = Path(path)
    info = ReferenceInfo(path=str(p), format="unknown", compressed=_is_gzip(p))
    try:
        with _open_text(p) as fh:
            first = ""
            for line in fh:
                if line.strip():
                    first = line
                    break
            if first.startswith("LOCUS"):
                info.format = "genbank"
                _scan_genbank(first, fh, info)
            elif first.startswith("##gff-version"):
                info.format = "gff3"
                _scan_gff(fh, info)
            elif first.startswith(">"):
                info.format = "fasta"
                info.records = 1
                _scan_fasta(fh, info)
    except (OSError, UnicodeError, EOFError):
        info.format = "unknown"
    return info


def _scan_genbank(first: str, fh, info: ReferenceInfo) -> None:
    def locus(line: str) -> None:
        info.records += 1
        m = re.search(r"\s(\d+)\s+(bp|aa)\b", line)
        if m:
            info.length += int(m.group(1))
            if m.group(2) == "aa":
                info.format = "genbank-protein"

    locus(first)
    for line in fh:
        if line.startswith("LOCUS"):
            locus(line)
        elif line.startswith("     CDS "):
            info.cds += 1


def _scan_gff(fh, info: ReferenceInfo) -> None:
    in_fasta = False
    for line in fh:
        if line.startswith("##FASTA"):
            in_fasta = True
        elif in_fasta:
            if line.startswith(">"):
                info.records += 1
            else:
                info.length += len(line.strip())
        elif not line.startswith("#"):
            cols = line.split("\t")
            if len(cols) > 2 and cols[2] == "CDS":
                info.cds += 1


def _scan_fasta(fh, info: ReferenceInfo) -> None:
    for line in fh:
        if line.startswith(">"):
            info.records += 1
        else:
            info.length += len(line.strip())


# --------------------------------------------------------------------- reads
def inspect_reads(path: str | Path) -> ReadsInfo:
    p = Path(path)
    info = ReadsInfo(path=str(p), format="unknown", compressed=_is_gzip(p))
    try:
        info.size = p.stat().st_size
        with open(p, "rb") as fh:
            if fh.read(4) == b"BAM\x01":
                info.format = "bam"
                return info
        if info.compressed:
            with gzip.open(p, "rb") as fh:
                if fh.read(4) == b"BAM\x01":
                    info.format = "bam"
                    return info
        with _open_text(p) as fh:
            lines = [fh.readline().rstrip("\n\r") for _ in range(4)]
        if lines[0].startswith("@") and lines[2].startswith("+") and len(lines[1]) == len(lines[3]) > 0:
            info.format = "fastq"
            info.first_read_length = len(lines[1])
        elif lines[0].startswith(("@HD", "@SQ", "@PG")) or lines[0].count("\t") >= 10:
            info.format = "sam"
    except (OSError, UnicodeError, EOFError):
        info.format = "unknown"
    return info


def mate_key(path: str) -> tuple[str, str] | None:
    """('sample_prefix+suffix', '1'|'2') for files that look like paired mates."""
    m = _MATE_RE.match(Path(path).name)
    if not m:
        return None
    return (m.group("pre") + m.group("sep") + m.group("tag") + "#" + m.group("post"), m.group("mate"))


# ------------------------------------------------------------------ preflight
def preflight(references: list[str], reads: list[str], output_dir: str,
              extra_references: list[str] = (), aligned_sam: bool = False,
              nanopore: bool = False) -> Preflight:
    pf = Preflight()

    # references
    any_annotation = False
    for path in [*references, *extra_references]:
        info = inspect_reference(path)
        pf.references.append(info)
        name = Path(path).name
        if info.format == "genbank":
            if info.cds:
                any_annotation = True
            else:
                pf.add(WARNING, f"{name} is GenBank but has no genes (CDS features). "
                                "Mutations can't be linked to genes. Download the "
                                "“GenBank (full)” version from NCBI if possible.")
            if info.length == 0:
                pf.add(ERROR, f"{name} looks like a GenBank file but has no sequence length.")
        elif info.format == "genbank-protein":
            pf.add(ERROR, f"{name} is a protein GenBank file. breseq needs the DNA genome (nucleotide) record.")
        elif info.format == "gff3":
            any_annotation = any_annotation or info.cds > 0
            if info.length == 0:
                pf.add(ERROR, f"{name} is a GFF3 file without a ##FASTA sequence section. "
                              "breseq needs the genome sequence too; use the GenBank file instead.")
        elif info.format == "fasta":
            pf.add(INFO, f"{name} is FASTA (sequence only).")
        else:
            pf.add(ERROR, f"{name} doesn't look like a GenBank, GFF3 or FASTA reference genome.")
        if info.compressed:
            pf.add(ERROR, f"{name} is gzip-compressed. Please decompress reference files first.")
    if references and not any_annotation and not any(i.level == ERROR for i in pf.issues):
        pf.add(WARNING, "None of the reference files contain gene annotations (they are FASTA or "
                        "unannotated). breseq will find mutations but can't say which genes they hit, "
                        "and the breseqy gene/protein drawings won't work. A GenBank file is best.")

    # reads
    seen = set()
    for path in reads:
        info = inspect_reads(path)
        pf.reads.append(info)
        name = Path(path).name
        if path in seen:
            pf.add(ERROR, f"{name} was added twice.")
        seen.add(path)
        if path in references:
            pf.add(ERROR, f"{name} is listed as both a reference and a read file.")
        if aligned_sam:
            if info.format != "sam":
                pf.add(ERROR, f"{name} isn't a SAM file, but “Inputs are aligned SAM files” is on.")
            continue
        if info.format == "bam":
            pf.add(ERROR, f"{name} is a BAM file. breseq needs FASTQ reads "
                          "(or SAM with the “aligned SAM” advanced option).")
        elif info.format == "sam":
            pf.add(ERROR, f"{name} is a SAM file. Turn on “Inputs are aligned SAM files” "
                          "under Advanced › Reads, or use FASTQ reads.")
        elif info.format != "fastq":
            pf.add(ERROR, f"{name} doesn't look like a FASTQ read file.")
        elif info.size < 1000:
            pf.add(WARNING, f"{name} is almost empty ({info.size} bytes).")
        if info.format == "fastq" and info.first_read_length >= 1000 and not nanopore:
            pf.add(WARNING, f"{name} has long reads ({info.first_read_length:,} bp). If these are "
                            "Oxford Nanopore reads from fast basecalling, turn on the nanopore option.")

    # pairing (breseq treats mates as single reads, but a missing mate usually
    # means the user forgot a file)
    mates: dict[str, set[str]] = {}
    for path in reads:
        k = mate_key(path)
        if k:
            mates.setdefault(k[0], set()).add(k[1])
    for key, have in mates.items():
        if have != {"1", "2"}:
            missing = "R2" if "1" in have else "R1"
            sample = next(Path(p).name for p in reads if (mate_key(p) or ("",))[0] == key)
            pf.add(WARNING, f"{sample} looks like one half of a read pair, but its {missing} "
                            "partner wasn't added. Add both files if you have them.")

    # output folder
    if output_dir:
        out = Path(output_dir)
        parent = out
        while not parent.exists() and parent != parent.parent:
            parent = parent.parent
        if not os.access(parent, os.W_OK):
            pf.add(ERROR, f"breseqy can't write to {parent}. Choose a different place to save results.")
        else:
            free = shutil.disk_usage(parent).free
            need = 3 * sum(r.size for r in pf.reads)
            if need and free < need:
                pf.add(WARNING, f"Only {free / 1e9:.1f} GB free where results will be saved; this run "
                                f"may need about {need / 1e9:.1f} GB.")
        if out.exists() and out.is_file():
            pf.add(ERROR, f"{out} is a file, not a folder.")
    return pf
