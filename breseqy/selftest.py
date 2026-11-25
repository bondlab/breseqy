"""End-to-end check of an installation: synthetic genome -> breseq -> report.

    breseqy --selftest [OUTDIR]          (or: python -m breseqy --selftest)

A 12 kb genome with 8 genes is written as GenBank; a mutant copy carries a
missense SNP and a 1-bp frameshift deletion; error-free paired reads are
simulated from the mutant; the bundled breseq must find exactly those changes
and the breseqy report must build.
"""
from __future__ import annotations

import os
import random
import subprocess
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from breseqy.engine.locate import Engine

GENOME_LEN = 12_000
SNP_POS = 2_420          # inside gene 2 (1-based), see _layout
DEL_POS = 6_910          # inside gene 5


@dataclass
class SelfTestResult:
    ok: bool
    out_dir: Path
    messages: list[str] = field(default_factory=list)
    report_html: Path | None = None
    seconds: float = 0.0


def _layout():
    """(start, end, strand) of 8 genes, 1-based inclusive, all multiples of 3."""
    return [(201, 1400, 1), (1601, 3200, 1), (3401, 4400, -1), (4601, 5600, 1),
            (5801, 7400, 1), (7601, 8600, -1), (8801, 10400, 1), (10601, 11600, -1)]


def _rand_cds(rng: random.Random, n_codons: int) -> str:
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
    sense = [c for c in codons if c not in ("TAA", "TAG", "TGA")]
    return "ATG" + "".join(rng.choice(sense) for _ in range(n_codons - 2)) + "TAA"


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def make_test_data(d: Path, seed: int = 7, mutations=(("SNP", SNP_POS), ("DEL", DEL_POS)),
                   prefix: str = "selftest") -> dict:
    """Reference GenBank + paired reads carrying `mutations` [(SNP|DEL, position)]."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord
    from Bio import SeqIO

    rng = random.Random(seed)
    g = [rng.choice("ACGT") for _ in range(GENOME_LEN)]
    feats = []
    for i, (s, e, strand) in enumerate(_layout(), 1):
        cds = _rand_cds(rng, (e - s + 1) // 3)
        g[s - 1:e] = list(cds if strand > 0 else _rc(cds))
        feats.append(SeqFeature(FeatureLocation(s - 1, e, strand=strand), type="CDS",
                                qualifiers={"locus_tag": [f"TEST_{i:04d}"], "gene": [f"tst{chr(64 + i)}"],
                                            "product": [f"test protein {i}"], "transl_table": ["11"]}))
    ref = "".join(g)
    mut = ref
    planted = {}
    for kind, pos in sorted(mutations, key=lambda m: -m[1]):   # right to left keeps coordinates valid
        if kind == "SNP":
            new = next(b for b in "ACGT" if b != ref[pos - 1])
            mut = mut[:pos - 1] + new + mut[pos:]
            planted[(kind, pos)] = new
        else:
            mut = mut[:pos - 1] + mut[pos:]
            planted[(kind, pos)] = ""
    rec = SeqRecord(Seq(ref), id="TESTCHR", name="TESTCHR", description="breseqy self-test genome",
                    annotations={"molecule_type": "DNA", "topology": "linear"}, features=feats)
    d.mkdir(parents=True, exist_ok=True)
    gbk = d / f"{prefix}_reference.gbk"
    SeqIO.write(rec, gbk, "genbank")
    # paired 150-bp reads, ~40x, no errors
    r1, r2 = d / f"{prefix}_R1.fastq", d / f"{prefix}_R2.fastq"
    n_pairs = int(len(mut) * 40 / 300)
    q = "I" * 150
    with open(r1, "w") as f1, open(r2, "w") as f2:
        for k in range(n_pairs):
            frag = rng.randint(300, 500)
            s = rng.randint(0, len(mut) - frag)
            f = mut[s:s + frag]
            f1.write(f"@p{k}/1\n{f[:150]}\n+\n{q}\n")
            f2.write(f"@p{k}/2\n{_rc(f[-150:])}\n+\n{q}\n")
    return {"reference": gbk, "reads": [r1, r2], "planted": planted,
            "snp": (SNP_POS, planted.get(("SNP", SNP_POS))), "del": DEL_POS}


def run_selftest(engine: Engine, out_dir: str | Path | None = None, progress=None) -> SelfTestResult:
    from breseqy.engine.runner import RunConfig
    from breseqy.report.gd import parse_gd
    from breseqy.report.report import build_report

    def say(m):
        if progress:
            progress(m)

    t0 = time.time()
    out = Path(out_dir) if out_dir else Path(tempfile.mkdtemp(prefix="breseqy_selftest_"))
    res = SelfTestResult(False, out)
    say("Writing a small test genome and reads")
    data = make_test_data(out / "input")
    cfg = RunConfig([str(data["reference"])], [str(p) for p in data["reads"]], str(out / "breseq"),
                    name="breseqy self-test", threads=min(4, os.cpu_count() or 2))
    say("Running breseq on the test data (under a minute)")
    log = out / "breseq_console.log"
    with open(log, "w") as fh:
        proc = subprocess.run(cfg.argv(engine), cwd=out, stdout=fh, stderr=subprocess.STDOUT,
                              env=engine.environment())
    if proc.returncode != 0:
        res.messages.append(f"breseq failed (exit code {proc.returncode}); see {log}")
        res.seconds = time.time() - t0
        return res
    res.messages.append("breseq ran successfully")
    gd = parse_gd(out / "breseq" / "data" / "annotated.gd")
    muts = {(m.type, m.start) for m in gd.mutations()}
    want = {("SNP", data["snp"][0]), ("DEL", data["del"])}
    found = muts & want
    extra = muts - want
    for t, p in sorted(want):
        res.messages.append(f"{'found' if (t, p) in found else 'MISSED'} planted {t} at {p:,}")
    if extra:
        res.messages.append(f"unexpected extra mutations: {sorted(extra)}")
    say("Building the breseqy report")
    try:
        rep = build_report(out / "breseq", png=True, pdf=True)
        res.report_html = rep.html
        res.messages.append(f"report built ({rep.n_mutations} mutations)")
        report_ok = rep.n_mutations == len(want)
    except Exception as exc:  # report the problem rather than crash the test
        res.messages.append(f"report failed: {exc}")
        report_ok = False
    res.ok = found == want and not extra and report_ok
    res.seconds = time.time() - t0
    return res
