from breseqy.engine.queue import JobQueue, group_reads, sample_name
from breseqy.engine.runner import RunConfig


def test_group_reads_pairs_and_lanes():
    files = ["/d/EHH_23_S70_R1_001.fastq.gz", "/d/EHH_23_S70_R2_001.fastq.gz",
             "/d/EHH_24_S71_L001_R1_001.fastq.gz", "/d/EHH_24_S71_L002_R1_001.fastq.gz",
             "/d/EHH_24_S71_L001_R2_001.fastq.gz", "/d/EHH_24_S71_L002_R2_001.fastq.gz",
             "/d/single.fq", "/d/notes.txt"]
    groups = dict(group_reads(files))
    assert set(groups) == {"EHH_23", "EHH_24", "single"}
    assert len(groups["EHH_23"]) == 2 and len(groups["EHH_24"]) == 4
    assert sample_name("x/ESZ_P3_S36_R2_001.fastq.gz") == "ESZ_P3"


def test_queue_persists_and_resumes_interrupted(tmp_path):
    path = tmp_path / "queue.json"
    q = JobQueue(path)
    cfg = RunConfig([str(tmp_path / "ref.gbk")], [str(tmp_path / "r.fq")], str(tmp_path / "out"), "s1", 2,
                    {"polymorphism": True})
    a = q.add(cfg, "s1", batch="b", compare=True)
    b = q.add(cfg, "s2", batch="b")
    q.update(a, status="running")
    q.move(b.id, -1)
    q2 = JobQueue(path)                       # app restarted
    assert [j.name for j in q2.jobs] == ["s2", "s1"]
    s1 = q2.get(a.id)
    assert s1.status == "queued" and "interrupted" in s1.message
    assert s1.compare and s1.run_config.options == {"polymorphism": True}
    assert q2.next_queued().name == "s2"
    q2.update(s1, status="failed")
    q2.requeue(s1.id)
    assert q2.get(s1.id).status == "queued"
    q2.update(s1, status="running")
    q2.remove(s1.id)                          # running jobs can't be removed
    assert q2.get(s1.id) is not None


def test_test_settings_get_their_own_queue(monkeypatch):
    from breseqy.engine.queue import QUEUE_FILE, default_queue_file
    monkeypatch.delenv("BRESEQY_SETTINGS", raising=False)
    assert default_queue_file() == QUEUE_FILE
    monkeypatch.setenv("BRESEQY_SETTINGS", "breseqy-test")
    assert default_queue_file().name == "queue-breseqy-test.json"
