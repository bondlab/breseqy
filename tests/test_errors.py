"""Plain-English explanations of breseq failures (B1), from captured log endings."""
from pathlib import Path

import pytest

from breseqy.engine.errors import RULES, explain, explain_failure, read_tail

FIX = Path(__file__).parent / "fixtures" / "breseq_errors"

CASES = {
    "missing_input": ("missing_file", "Could not open file for input"),
    "missing_reference": ("missing_file", "Could not open reference file"),
    "bad_fasta": ("reference_format", "Could not determine format of reference file"),
    "bad_genbank": ("reference_format", "THIS GENBANK FILE APPEARS TO BE INCOMPLETE"),
    "all_n_reference": ("empty_reference", "reference sequence with only gaps"),
    "bad_quality": ("fastq_format", "FASTQ QUALITY line length does not match"),
    "permission_denied": ("permission", "Could not create path"),
    "reads_dont_match": ("reads_dont_match", "(100.00%) aligned 0 times"),   # beats the R error that follows
    "r_failed": ("r_failed", "Execution halted"),             # stage 2's 98% unaligned is normal, not a mismatch
    "out_of_memory": ("out_of_memory", "std::bad_alloc"),      # beats the bowtie2 error it caused
    "killed": ("out_of_memory", "stopped by macOS"),
    "disk_full": ("disk_full", "No space left on device"),
    "engine": ("engine", "Required executable"),
    "divergent": ("divergent", "sequence divergence"),
}


@pytest.mark.parametrize("name", sorted(CASES))
def test_each_failure_is_explained(name):
    key, evidence = CASES[name]
    e = explain(read_tail(FIX / f"{name}.log"))
    assert e is not None and e.key == key, name
    assert evidence in e.evidence
    assert e.cause and e.fix and e.known
    assert e.short and len(e.short) < 90 and "\n" not in e.short


def test_unknown_error_shows_last_lines_and_diagnostics():
    lines = read_tail(FIX / "unknown.log")
    assert explain(lines) is None
    e = explain_failure(lines)
    assert not e.known and "Help › Save Diagnostics" in e.fix
    assert "Attempt to splice output alignment" in e.evidence                # the real message is kept
    assert "0x0000" not in e.evidence and "STACK TRACE" not in e.evidence    # stack-trace noise is not
    assert "Last lines of the log" in e.text()


def test_every_rule_has_a_fixture():
    assert {k for k, _ in CASES.values()} | {"bowtie2_index", "bowtie2_failed"} == {r.key for r in RULES}


def test_bowtie2_rules():
    idx = ["!!!> FATAL ERROR <!!!", "Error running command:", '[system] bowtie2-build -q "ref.fasta" "ref"', "Result code: 256"]
    aln = ["Error running command:", "[system] bowtie2 -t --no-unal -p 4 -x ref -U r.fastq", "Result code: 256"]
    assert explain(idx).key == "bowtie2_index"
    assert explain(aln).key == "bowtie2_failed"


def test_only_the_tail_counts_for_most_rules():
    old = ["Error: something about Permission denied long ago"] + ["fine"] * 500
    assert explain(old) is None


def test_read_tail_missing_file(tmp_path):
    assert read_tail(tmp_path / "nope.log") == []


def test_diagnostics_zip_has_logs_but_no_reads_or_email(tmp_path):
    import json
    import zipfile
    from breseqy.engine.diagnostics import make_diagnostics
    run = tmp_path / "breseq_S1"
    (run / "output").mkdir(parents=True)
    (run / "data").mkdir()
    reads = run / "S1_R1.fastq"
    reads.write_text("@read1\nACGT\n+\nIIII\n")
    (run / "data" / "reference.fasta").write_text(">chr\nACGTACGT\n")
    (run / "breseqy_run.json").write_text(json.dumps({"config": {"reads": [str(reads)], "options": {}},
                                                      "status": "failed", "note": "contact lab.member@uni.example.edu"}))
    (run / "breseqy_run.log").write_text((FIX / "disk_full.log").read_text() + "sent by someone@example.org\n")
    (run / "output" / "summary.json").write_text("{}")
    (run / "output" / "output.gd").write_text("#=GENOME_DIFF\t1.0\n")
    prefs = {"interpro_email": "me@lab.org", "lab/email": "pi@lab.org", "threads": 8, "note": "write to x@y.com"}
    z = zipfile.ZipFile(make_diagnostics(tmp_path, run, prefs, {"breseq": "0.40.1"}, "/engine"))
    names = set(z.namelist())
    assert names == {"about.txt", "preferences.json", "why_it_stopped.txt", "run/breseqy_run.json",
                     "run/breseqy_run.log", "run/output/summary.json", "run/output/output.gd"}
    text = "\n".join(z.read(n).decode() for n in names)
    assert "@" not in text.replace("[email removed]", "")       # no address survives anywhere
    assert "@read1" not in text and "ACGTACGT" not in text       # no reads, no genome
    assert "The disk filled up" in z.read("why_it_stopped.txt").decode()
    assert json.loads(z.read("preferences.json")) == {"note": "write to [email removed]", "threads": 8}
    assert "breseq 0.40.1" in z.read("about.txt").decode()
