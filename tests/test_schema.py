import re
import subprocess

import pytest

from breseqy.engine.locate import find_engine
from breseqy.engine.schema import EMPTY_TOKEN, load_schema


def test_schema_loads_and_has_unique_keys():
    s = load_schema()
    keys = [o.key for o in s.options()]
    assert len(keys) == len(set(keys))
    assert {o.key for o in s.basic_options()} >= {"polymorphism", "nanopore", "limit_fold_coverage",
                                                  "targeted_sequencing"}
    ref_tab = next(g for g in s.advanced_groups() if g.title == "Reference")
    assert "contig_reference" in [o.key for o in ref_tab.options]   # under Advanced › Reference


def test_every_schema_flag_exists_in_bundled_breseq_help():
    """Guards against typos and breseq renaming flags in a new version."""
    eng = find_engine()
    help_text = subprocess.run([str(eng.tool("breseq")), "-h"], capture_output=True,
                               text=True, env=eng.environment()).stdout
    flags = set(re.findall(r"(?<![\w-])(-{1,2}[A-Za-z][\w-]*)", help_text))
    missing = [o.flag for o in load_schema().options() if o.flag and o.flag not in flags]
    assert missing == []


def test_every_help_option_is_covered_by_schema_or_core_widgets():
    eng = find_engine()
    help_text = subprocess.run([str(eng.tool("breseq")), "-h"], capture_output=True,
                               text=True, env=eng.environment()).stdout
    long_flags = set(re.findall(r"^\s+(?:-\w,)?(--[\w-]+)", help_text, re.M))
    schema_long = {o.flag for o in load_schema().options() if o.flag.startswith("--")}
    short_to_long = dict(re.findall(r"^\s+(-\w),(--[\w-]+)", help_text, re.M))
    for o in load_schema().options():
        if o.flag in short_to_long:
            schema_long.add(short_to_long[o.flag])
    core = {"--help", "--reference", "--name", "--num-processors", "--output"}
    assert sorted(long_flags - schema_long - core) == []


def test_to_args_types_and_order(tmp_path):
    s = load_schema()
    c = tmp_path / "contig.fa"
    c.write_text(">x\nACGT\n")
    args = s.to_args({"bowtie2_stage2": EMPTY_TOKEN, "polymorphism": True,
                      "contig_reference": [str(c), str(c)], "polymorphism_frequency_cutoff": 0.1,
                      "minimum_mapping_quality": 20, "genbank_field_for_seq_id": "LOCUS"})
    assert args[:1] == ["-p"]  # schema order, basic group first
    assert args.count("-c") == 2
    assert ["--bowtie2-stage2", ""] == args[args.index("--bowtie2-stage2"):][:2]
    assert ["--polymorphism-frequency-cutoff", "0.1"] == args[args.index("--polymorphism-frequency-cutoff"):][:2]
    assert ["-m", "20"] == args[args.index("-m"):][:2]


@pytest.mark.parametrize("key,value,ok", [
    ("minimum_mapping_quality", 20, True),
    ("minimum_mapping_quality", 300, False),
    ("minimum_mapping_quality", "abc", False),
    ("minimum_mapping_quality", 2.5, False),
    ("polymorphism_frequency_cutoff", 0.6, False),
    ("genbank_field_for_seq_id", "NAME", False),
    ("bowtie2_stage1", EMPTY_TOKEN, False),
    ("bowtie2_stage2", EMPTY_TOKEN, True),
    ("user_evidence_gd", "/no/such.gd", False),
])
def test_value_checks(key, value, ok):
    assert (load_schema().get(key).check(value) is None) == ok


def test_mode_dependent_defaults():
    o = load_schema().get("polymorphism_frequency_cutoff")
    assert o.default_text(False) == "0.2" and o.default_text(True) == "0.05"
