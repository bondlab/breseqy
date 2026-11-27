"""Reads that didn't match the reference: save them, and estimate how much foreign DNA they hold.

breseq always writes the reads it couldn't place to data/*.unmatched.fastq. breseqy copies them
(gzipped) to RESULTS/unmapped_reads/ with a README, so they're easy to find for assembly or for
mapping to a plasmid, and analyses them:

DNA that's in the sample but not in the reference (a missing plasmid, a phage, a large insertion)
is read over and over, so its k-mers (31-letter words) turn up many times among the unmatched
reads. Junk (adapters, low-quality reads, a little contamination) is mostly k-mers seen once or
twice. Counting k-mers seen at least a few times estimates the size of the foreign DNA, and their
typical count estimates its coverage. Compared with the chromosome's coverage, that separates
"probably a plasmid or insertion" (similar or higher coverage) from "probably contamination or
noise" (much lower coverage). This is the same idea genome assemblers use to size a genome.
"""
from __future__ import annotations

import gzip
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

K = 31
SOLID_MIN = 4                 # k-mers seen at least this often are "real" sequence, not errors
MAX_READS = 400_000           # sample at most this many reads (scaled up afterwards)
MIN_FOREIGN_BP = 2_000        # below this, nothing worth reporting
MIN_CONTIG = 200              # shortest piece written to nonreference_contigs.fasta
MAX_ASSEMBLE = 2_000_000      # more solid k-mers than this (heavy contamination): skip the assembly
# 2-colour Illumina instruments (NextSeq, NovaSeq) read "no signal" as G, giving poly-G reads; other long
# single-letter runs are usually errors too. Runs this long are masked so they can't form k-mers.
HOMOPOLYMER_RE = re.compile(r"A{12,}|C{12,}|G{12,}|T{12,}")
FOLDER = "unmapped_reads"


@dataclass
class ForeignDNA:
    reads: int = 0                 # unmatched reads in total
    bases: int = 0
    sampled: int = 0               # reads used for the k-mer count
    size_bp: int = 0               # estimated length of high-coverage foreign DNA
    coverage: float = 0.0          # its typical k-mer coverage, converted to read coverage
    files: list[Path] = field(default_factory=list)
    contigs: list[str] = field(default_factory=list)   # longest first, each >= MIN_CONTIG

    def contigs_fasta(self, sample: str = "sample") -> str:
        return "".join(f">{sample}_nonref_{i}_len{len(c)}\n" + "\n".join(c[j:j + 70] for j in range(0, len(c), 70))
                       + "\n" for i, c in enumerate(self.contigs, 1))

    def verdict(self, chromosome_coverage: float | None) -> str | None:
        """Plain-English sentence, or None if there's nothing notable."""
        if self.size_bp < MIN_FOREIGN_BP:
            return None
        kb = self.size_bp / 1000
        size = f"about {kb:,.0f} kb" if kb >= 2 else f"about {self.size_bp:,} bp"
        cov = f"{self.coverage:,.0f}×"
        rel = self.coverage / chromosome_coverage if chromosome_coverage else None
        if rel is not None and rel >= 0.3:
            kind = ("This looks like a plasmid, phage or large insertion that isn't in your reference"
                    + (" (present at several copies per chromosome)" if rel >= 2 else "") + ".")
        elif rel is not None:
            kind = ("Its coverage is much lower than the chromosome's, so it's more likely contamination, "
                    "a low-copy element, or DNA carried over from another sample.")
        else:
            kind = "It may be a plasmid, an insertion, or contamination."
        pieces = ""
        if self.contigs:
            pieces = (f" breseqy pieced it together into {len(self.contigs)} contig"
                      f"{'s' if len(self.contigs) != 1 else ''} (longest {len(self.contigs[0]):,} bp) in "
                      f"{FOLDER}/nonreference_contigs.fasta; BLAST them at NCBI to see what they are.")
        return (f"{size} of DNA in the reads isn't in the reference (coverage {cov}"
                + (f", chromosome {chromosome_coverage:,.0f}×" if chromosome_coverage else "") + "). " + kind
                + pieces + f" The {self.reads:,} unmatched reads are saved in {FOLDER}/ for assembly or for "
                "mapping to a candidate plasmid; see the README there.")


def unmatched_files(run_dir: Path) -> list[Path]:
    """breseq's data/*.unmatched.fastq, or breseqy's saved copies if data/ was cleaned up."""
    run_dir = Path(run_dir)
    return (sorted((run_dir / "data").glob("*.unmatched.fastq"))
            or sorted((run_dir / FOLDER).glob("*.unmatched.fastq.gz")))


def _open(p: Path):
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p, "r")


def _read_seqs(paths: list[Path], limit: int) -> tuple[list[str], int, int]:
    seqs, n, bases = [], 0, 0
    for p in paths:
        with _open(p) as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    s = HOMOPOLYMER_RE.sub(lambda m: "N" * len(m.group()), line.strip().upper())
                    n += 1
                    bases += len(s)
                    if len(seqs) < limit:
                        seqs.append(s)
    return seqs, n, bases


def _kmer_counts(seqs: list[str], unique: bool = False):
    """Counts of canonical 31-mers (both strands as one), using numpy.
    Returns (kmers, counts) arrays; with unique=True only the distinct k-mers matter."""
    import numpy as np
    if not seqs:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
    table = np.full(256, 4, dtype=np.uint8)
    for i, b in enumerate(b"ACGT"):
        table[b] = i
        table[b + 32] = i                                    # lowercase
    out = []
    chunk: list[str] = []
    size = 0
    for s in seqs + [None]:
        if s is not None:
            chunk.append(s)
            size += len(s) + 1
        if s is None or size > 8_000_000:
            if chunk:
                raw = np.frombuffer(("N".join(chunk) + "N").encode(), dtype=np.uint8)
                code = table[raw]
                bad = (code == 4).astype(np.int32)
                n = len(code) - K + 1
                if n > 0:
                    c = np.where(code == 4, 0, code).astype(np.uint64)
                    fwd = np.zeros(n, dtype=np.uint64)
                    rev = np.zeros(n, dtype=np.uint64)
                    for j in range(K):
                        fwd = (fwd << np.uint64(2)) | c[j:j + n]
                        rev = rev | ((np.uint64(3) - c[j:j + n]) << np.uint64(2 * j))
                    csum = np.concatenate(([0], np.cumsum(bad)))
                    ok = (csum[K:K + n] - csum[:n]) == 0             # window has no N
                    out.append(np.minimum(fwd, rev)[ok])
            chunk, size = [], 0
    if not out:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
    kmers, counts = np.unique(np.concatenate(out), return_counts=True)
    return kmers, counts


def reference_kmers(fasta: Path):
    """Distinct canonical 31-mers of a FASTA reference (breseq's data/reference.fasta)."""
    seqs, cur = [], []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip().upper())
    if cur:
        seqs.append("".join(cur))
    return sequence_kmers(seqs)


def sequence_kmers(seqs: list[str]):
    """Distinct canonical 31-mers of reference sequences. Circular replicons: the first K-1 bases are
    added to the end so k-mers across the origin count too."""
    return _kmer_counts([x + x[:K - 1] for x in seqs])[0]


def _decode(kmers) -> list[str]:
    out = []
    for v in kmers.tolist():
        out.append("".join("ACGT"[(v >> (2 * (K - 1 - j))) & 3] for j in range(K)))
    return out


_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def assemble(kmers: list[str], min_len: int = MIN_CONTIG) -> list[str]:
    """Join k-mers into contigs wherever the path is unambiguous (a minimal de Bruijn assembly).
    Enough to turn a missing plasmid or cassette into a few BLAST-able pieces."""
    solid = {min(k, _rc(k)) for k in kmers}
    used: set[str] = set()
    contigs = []

    def canon(k):
        return min(k, _rc(k))

    for k0 in solid:
        if k0 in used:
            continue
        used.add(k0)
        contig = k0
        for _ in (0, 1):
            while True:
                end = contig[-(K - 1):]
                nxt = [end + b for b in "ACGT" if canon(end + b) in solid and canon(end + b) not in used]
                if len(nxt) != 1:
                    break
                used.add(canon(nxt[0]))
                contig += nxt[0][-1]
            contig = _rc(contig)
        if len(contig) >= min_len:
            contigs.append(contig)
    return sorted(contigs, key=len, reverse=True)


def analyse(paths: list[Path], reference_fasta: Path | None = None, read_length: float | None = None,
            max_reads: int = MAX_READS) -> ForeignDNA:
    """Estimate size and coverage of DNA in the unmatched reads that isn't in the reference.

    With reference_fasta, k-mers found in the reference are dropped first (unmatched reads often
    hold reference DNA that failed to map, e.g. next to a poly-G tail). Never raises for bad input."""
    import numpy as np
    res = ForeignDNA(files=list(paths))
    try:
        seqs, res.reads, res.bases = _read_seqs(list(paths), max_reads)
    except (OSError, EOFError, UnicodeError):
        return res
    res.sampled = len(seqs)
    kmers, counts = _kmer_counts(seqs)
    if not len(counts):
        return res
    if reference_fasta and Path(reference_fasta).exists():
        try:
            keep = ~np.isin(kmers, reference_kmers(Path(reference_fasta)), assume_unique=True)
            kmers, counts = kmers[keep], counts[keep]
        except (OSError, MemoryError):
            pass
    scale = res.reads / res.sampled if res.sampled else 1.0
    is_solid = counts >= (SOLID_MIN / scale if scale > 1 else SOLID_MIN)
    solid = counts[is_solid]
    if not len(solid):
        return res
    if len(solid) <= MAX_ASSEMBLE:
        res.contigs = assemble(_decode(kmers[is_solid]))
    res.size_bp = int(len(solid))
    kcov = float(np.median(solid)) * scale
    rl = read_length or (res.bases / res.reads if res.reads else 150)
    # k-mer coverage -> read coverage: each read of length L contributes L-K+1 k-mers
    res.coverage = kcov * rl / max(rl - K + 1, 1)
    return res


def save(run_dir: Path, foreign: ForeignDNA | None = None, chromosome_coverage: float | None = None) -> Path | None:
    """Copy data/*.unmatched.fastq to RUN/unmapped_reads/*.fastq.gz with a README. Returns the folder."""
    run_dir = Path(run_dir)
    src = sorted((run_dir / "data").glob("*.unmatched.fastq"))
    if not src:
        return None
    dest = run_dir / FOLDER
    dest.mkdir(exist_ok=True)
    names = []
    for p in src:
        target = dest / (p.name + ".gz")
        if not target.exists() or target.stat().st_mtime < p.stat().st_mtime:
            with open(p, "rb") as fi, gzip.open(target, "wb", compresslevel=6) as fo:
                shutil.copyfileobj(fi, fo, 1 << 20)
        names.append(target.name)
    verdict = foreign.verdict(chromosome_coverage) if foreign else None
    contigs = dest / "nonreference_contigs.fasta"
    if foreign and foreign.contigs:
        contigs.write_text(foreign.contigs_fasta(run_dir.name), encoding="utf-8")
    elif contigs.exists():
        contigs.unlink()
    (dest / "README.txt").write_text(_readme(names, foreign, verdict), encoding="utf-8")
    return dest


def _readme(names: list[str], f: ForeignDNA | None, verdict: str | None) -> str:
    lines = [
        "Reads that didn't match the reference",
        "=====================================",
        "",
        "These are the reads breseq could not place anywhere on the reference genome (breseq writes them",
        "to data/*.unmatched.fastq; breseqy copied and compressed them here). Files:",
        *[f"  {n}" for n in names],
        "",
    ]
    if f and f.reads:
        lines += [f"{f.reads:,} reads, {f.bases:,} bases.", ""]
    if verdict:
        found = verdict
    elif f and f.contigs:
        found = (f"Only a little DNA that isn't in the reference (about {f.size_bp:,} bp, below the "
                 f"{MIN_FOREIGN_BP:,} bp breseqy reports on). It's in nonreference_contigs.fasta in case it's of "
                 "interest; at low coverage a larger element can look this small.")
    else:
        found = ("Nothing that looks like a sizeable piece of foreign DNA (mostly adapters, low-quality reads or "
                 "scattered errors). That's normal.")
    lines += ["What breseqy found:", "  " + found, ""]
    if f and f.contigs:
        lines += ["nonreference_contigs.fasta holds that DNA, pieced together by breseqy from the reads",
                  f"({len(f.contigs)} piece(s), longest {len(f.contigs[0]):,} bp). Paste it into NCBI BLAST",
                  "(blast.ncbi.nlm.nih.gov, 'Nucleotide BLAST') to see what it is. It's a quick assembly:",
                  "pieces may be broken at repeats, so a full assembly (option 2) gives longer contigs.", ""]
    lines += [
        "What you can do with them",
        "-------------------------",
        "1. Map them to a plasmid or element you suspect (fastest):",
        "   In breseqy, start a New run with these .fastq.gz files as the reads and the plasmid's GenBank",
        "   or FASTA file as the reference. Good coverage across the plasmid means it's in your strain.",
        "   To keep it in future runs, add the plasmid as a second reference file next to the chromosome.",
        "",
        "2. Assemble them to see what the extra DNA is:",
        "   Use an assembler such as SPAdes (spades.py --isolate -s READS.fastq.gz -o asm) or Unicycler,",
        "   on a lab server or Galaxy (usegalaxy.org). Then BLAST the longer contigs (>1 kb) at NCBI.",
        "   A contig that BLASTs to a plasmid, phage or transposon is the likely source; one that BLASTs",
        "   to a different species suggests contamination.",
        "",
        "3. Find where foreign DNA is inserted:",
        "   Add the assembled contig (FASTA) as a 'Junction-only reference' under Advanced options >",
        "   Reference and rerun breseq. New junctions between it and the chromosome show the insertion site.",
        "",
    ]
    return "\n".join(lines)
