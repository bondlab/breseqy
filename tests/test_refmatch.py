"""“Is this the right reference?” before a run (B2)."""
import gzip
import random
from pathlib import Path

import pytest

from breseqy.engine.refmatch import WARN_BELOW, check_reference_match, reference_sequences, sample_reads

rng = random.Random(5)
GENOME = "".join(rng.choice("ACGT") for _ in range(60_000))
OTHER = "".join(rng.choice("ACGT") for _ in range(60_000))


def _reads(genome: str, n: int, err: float = 0.005, length: int = 150) -> str:
    out = []
    for i in range(n):
        p = rng.randrange(0, len(genome) - length)
        s = list(genome[p:p + length])
        for j in range(length):
            if rng.random() < err:
                s[j] = rng.choice("ACGT")
        if i % 2:
            s = list("".join(s).translate(str.maketrans("ACGT", "TGCA"))[::-1])
        out.append(f"@r{i}\n{''.join(s)}\n+\n{'I' * length}\n")
    return "".join(out)


def _gbk(path: Path, seq: str) -> Path:
    origin = "".join(f"{i + 1:>9} " + " ".join(seq[i + j:i + j + 10].lower() for j in range(0, 60, 10)) + "\n"
                     for i in range(0, len(seq), 60))
    path.write_text(f"LOCUS       chr  {len(seq)} bp    DNA     circular BCT 01-JAN-2026\nFEATURES             "
                    f"Location/Qualifiers\n     source          1..{len(seq)}\nORIGIN\n{origin}//\n")
    return path


def test_reads_from_the_reference_pass(tmp_path):
    ref = _gbk(tmp_path / "ref.gbk", GENOME)
    r1 = tmp_path / "s_R1.fastq.gz"
    with gzip.open(r1, "wt") as fh:
        fh.write(_reads(GENOME, 3000))
    m = check_reference_match([r1], [ref])
    assert m.fraction > 0.8 and not m.suspicious and m.reads == 3000      # ~0.996^31 with 0.4% errors
    assert "of the DNA in 3,000 sampled reads occurs in the reference" in m.summary()


def test_reads_from_something_else_are_flagged(tmp_path):
    ref = tmp_path / "ref.fasta"
    ref.write_text(">chr\n" + GENOME + "\n")
    reads = tmp_path / "other.fastq"
    reads.write_text(_reads(OTHER, 2000))
    m = check_reference_match([reads], [ref])
    assert m.fraction < 0.05 and m.suspicious
    assert "may not be from this strain" in m.warning()


def test_missing_plasmid_lowers_the_match(tmp_path):
    ref = tmp_path / "chromosome.fasta"
    ref.write_text(">chr\n" + GENOME[:20_000] + "\n")           # the reference lacks 2/3 of the DNA
    reads = tmp_path / "r.fastq"
    reads.write_text(_reads(GENOME, 3000))
    m = check_reference_match([reads], [ref])
    assert m.fraction < WARN_BELOW
    # adding the missing piece as a second (contig) reference fixes it
    extra = tmp_path / "plasmid.fasta"
    extra.write_text(">p\n" + GENOME[20_000:] + "\n")
    assert not check_reference_match([reads], [ref, extra]).suspicious


def test_sampling_and_parsing(tmp_path):
    reads = tmp_path / "r.fastq"
    reads.write_text("".join(f"@r{i}\n{'G' * 40 + 'ACGTTGCA' * 10}\n+\n{'I' * 120}\n" for i in range(50)))
    s = sample_reads([reads, reads], n=40)
    assert len(s) == 40 and all(x.startswith("N" * 40) for x in s)     # poly-G run masked
    gff = tmp_path / "ref.gff3"
    gff.write_text("##gff-version 3\nchr\t.\tCDS\t1\t9\t.\t+\t0\tID=a\n##FASTA\n>chr\nACGT\nACGT\n>p2\nGGCC\n")
    assert reference_sequences(gff) == ["ACGTACGT", "GGCC"]


def test_cannot_tell(tmp_path):
    empty = tmp_path / "e.gbk"
    empty.write_text("LOCUS       x  0 bp\nFEATURES             Location/Qualifiers\n//\n")
    reads = tmp_path / "r.fastq"
    reads.write_text("@a\nACGT\n+\nIIII\n")
    assert check_reference_match([reads], [empty]).fraction is None
    ref = tmp_path / "r.fasta"
    ref.write_text(">c\n" + GENOME + "\n")
    m = check_reference_match([reads], [ref])          # 4-bp reads have no 31-mers
    assert m.fraction is None and not m.suspicious and "too short" in m.summary()
    assert check_reference_match([tmp_path / "missing.fastq"], [ref]).fraction is None


H = Path.home()
ES_P1 = sorted((H / "Projects/breseq_testing").glob("ES_P1*.fastq.gz"))
GSU = H / "Desktop/DSMZ/GSU_DSMZ_signal_beta_multiheme.gbk"
EHH = H / "Projects/Emily_mutants/old breseq/EHH_25/data/reference.fasta"


@pytest.mark.skipif(not (ES_P1 and GSU.exists() and EHH.exists()), reason="the lab's test data isn't on this Mac")
def test_real_reads_against_right_and_wrong_reference():
    right, wrong = check_reference_match(ES_P1, [GSU]), check_reference_match(ES_P1, [EHH])
    assert right.fraction > 0.95 and not right.suspicious
    assert wrong.fraction < 0.05 and wrong.suspicious
    assert right.seconds < 10 and wrong.seconds < 10
