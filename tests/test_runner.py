from pathlib import Path

from breseqy.engine.locate import Engine, find_engine
from breseqy.engine.runner import RunConfig


def test_argv_keeps_paths_with_spaces_intact(tmp_path):
    ref = tmp_path / "my ref.gbk"
    r1 = tmp_path / "old breseq" / "s_R1.fastq.gz"
    r1.parent.mkdir()
    ref.write_text("x")
    r1.write_text("x")
    cfg = RunConfig(references=[str(ref)], reads=[str(r1)],
                    output_dir=str(tmp_path / "out dir"), name="EHH 25",
                    threads=4, options={"polymorphism": True, "limit_fold_coverage": 20})
    argv = cfg.argv(Engine(root=Path("/eng")))
    assert argv[0] == "/eng/bin/breseq"
    assert argv[1:3] == ["-r", str(ref)]
    assert ["-o", str(tmp_path / "out dir")] == argv[3:5]
    assert "-p" in argv and ["-l", "20"] == argv[argv.index("-l"):argv.index("-l") + 2]
    assert argv[-1] == str(r1)  # reads are last positional args
    assert cfg.validate() == []


def test_validate_reports_plain_english_problems(tmp_path):
    cfg = RunConfig(references=[], reads=[str(tmp_path / "nope.fastq")], output_dir="")
    problems = " ".join(cfg.validate())
    assert "reference genome" in problems
    assert "can't be found" in problems
    assert "folder" in problems


def test_engine_environment_ignores_user_path():
    eng = Engine(root=Path("/eng"))
    env = eng.environment({"PATH": "/opt/homebrew/bin:/Users/x/miniforge3/bin", "R_HOME": "/x"})
    assert env["PATH"].split(":")[0] == "/eng/bin"
    assert "miniforge3" not in env["PATH"]
    assert "R_HOME" not in env


def test_dev_engine_is_found_and_complete():
    eng = find_engine()
    assert eng.missing_tools() == []


def test_relative_paths_are_made_absolute(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cfg = RunConfig(references=["ref.gbk"], reads=["r1.fq"], output_dir="runs/out")
    assert cfg.output_dir == str(tmp_path / "runs" / "out")
    assert cfg.references == [str(tmp_path / "ref.gbk")]
    assert cfg.reads == [str(tmp_path / "r1.fq")]


def test_settings_round_trip_and_m1_record(tmp_path):
    ref = tmp_path / "r.gbk"; ref.write_text("x")
    cfg = RunConfig([str(ref)], [str(ref)], str(tmp_path / "o"), name="n", threads=3,
                    options={"polymorphism": True, "minimum_mapping_quality": 20,
                             "bogus": 1, "nanopore": False, "bowtie2_stage1": ""})
    assert cfg.options == {"polymorphism": True, "minimum_mapping_quality": 20}
    again = RunConfig.from_dict(cfg.to_dict())
    assert again == cfg
    m1 = {"config": {"references": [str(ref)], "reads": [str(ref)], "output_dir": "o",
                     "threads": 2, "polymorphism": True, "nanopore": False,
                     "limit_fold_coverage": 10, "extra_args": []}, "argv": []}
    old = RunConfig.from_dict(m1)
    assert old.options == {"polymorphism": True, "limit_fold_coverage": 10}
