"""“Is this the right reference?” Before a run that can take hours, sample reads and see how much
of their DNA occurs in the reference (canonical 31-mers, as in report/unmapped.py).

Reads from the strain the reference describes share ~95–98% of their 31-mers with it (the rest is
sequencing errors); reads from another species share almost none. Takes about a second.
"""
from __future__ import annotations

import gzip
import time
from dataclasses import dataclass
from pathlib import Path

from breseqy.report.unmapped import HOMOPOLYMER_RE, _kmer_counts, sequence_kmers

SAMPLE_READS = 20_000
WARN_BELOW = 0.60


@dataclass
class RefMatch:
    fraction: float | None        # share of sampled read 31-mers found in the reference; None = couldn't tell
    reads: int = 0
    seconds: float = 0.0
    note: str = ""                # why it couldn't tell

    @property
    def suspicious(self) -> bool:
        return self.fraction is not None and self.fraction < WARN_BELOW

    def summary(self) -> str:
        if self.fraction is None:
            return f"Reference check skipped: {self.note}"
        return (f"Reference check: {self.fraction:.0%} of the DNA in {self.reads:,} sampled reads occurs in the "
                f"reference ({self.seconds:.1f} s).")

    def warning(self) -> str:
        return (f"Only {self.fraction:.0%} of the DNA in {self.reads:,} sampled reads occurs in the reference "
                f"(reads from the strain it describes usually match 95% or more).\n\n"
                "These reads may not be from this strain or species, the reference may be missing part of the "
                "genome (for example a large plasmid: add it as a second reference), or the sample may be "
                "contaminated. breseq would still run, but would report little or nothing useful.")


def reference_sequences(path: str | Path) -> list[str]:
    """DNA sequences of a GenBank (ORIGIN sections), FASTA, or GFF3-with-FASTA reference file."""
    seqs: list[str] = []
    cur: list[str] = []
    inseq = False
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith((">", "ORIGIN")):
                if cur:
                    seqs.append("".join(cur))
                cur, inseq = [], True
            elif line.startswith(("//", "LOCUS")):
                if cur:
                    seqs.append("".join(cur))
                cur, inseq = [], False
            elif inseq:
                cur.append("".join(ch for ch in line if ch.isalpha()).upper())
    if cur:
        seqs.append("".join(cur))
    return [s for s in seqs if s]


def _open(p: Path):
    with open(p, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt", errors="replace") if gz else open(p, encoding="utf-8", errors="replace")


def sample_reads(paths: list[str | Path], n: int = SAMPLE_READS) -> list[str]:
    """The first reads of each file (n in all), with long homopolymer runs (2-colour poly-G
    artefacts) masked so they don't count either way."""
    per = max(1, n // max(len(paths), 1))
    out: list[str] = []
    for p in paths:
        got = 0
        with _open(Path(p)) as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    out.append(HOMOPOLYMER_RE.sub(lambda m: "N" * len(m.group()), line.strip().upper()))
                    got += 1
                    if got >= per:
                        break
    return out


def mapping_references(cfg) -> list[str]:
    """The files breseq maps reads to: the references plus any contig references (-c)."""
    return list(cfg.references) + list((cfg.options or {}).get("contig_reference") or [])


def reference_kmers(references: list[str | Path]):
    """Distinct 31-mers of the reference files, or None if they hold no DNA sequence."""
    seqs = [s for r in references for s in reference_sequences(r)]
    return sequence_kmers(seqs) if seqs else None


def check_reference_match(reads: list[str | Path], references: list[str | Path],
                          n: int = SAMPLE_READS, ref_kmers=None) -> RefMatch:
    """ref_kmers: reference_kmers(references) worked out already (several samples, one reference)."""
    import numpy as np
    t0 = time.monotonic()
    try:
        ref = ref_kmers if ref_kmers is not None else reference_kmers(references)
        if ref is None:
            return RefMatch(None, note="no DNA sequence found in the reference file(s)")
        sample = sample_reads(reads, n)
    except (OSError, EOFError, ValueError) as exc:
        return RefMatch(None, note=f"couldn't read the files ({exc})")
    kmers, counts = _kmer_counts(sample)
    total = int(counts.sum())
    if not total:
        return RefMatch(None, len(sample), note="the reads are too short to compare")
    hit = np.isin(kmers, ref, assume_unique=True)
    return RefMatch(float(counts[hit].sum()) / total, len(sample), time.monotonic() - t0)


def check_samples(samples: list[tuple[str, list, list]], progress=None) -> dict[str, RefMatch]:
    """check_reference_match for many (key, reads, references) at once; each reference is read once."""
    out: dict[str, RefMatch] = {}
    cache: dict[tuple, object] = {}
    for i, (key, reads, refs) in enumerate(samples, 1):
        if progress:
            progress(f"Checking that reads match the reference ({i} of {len(samples)})", i, len(samples))
        k = tuple(str(r) for r in refs)
        if k not in cache:
            try:
                cache[k] = reference_kmers(refs)
            except (OSError, ValueError):
                cache[k] = None
        out[key] = (check_reference_match(reads, refs, ref_kmers=cache[k]) if cache[k] is not None
                    else RefMatch(None, note="couldn't read DNA sequence from the reference file(s)"))
    return out
