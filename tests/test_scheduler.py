"""Overlapping queue: when the next sample may start, and with how many processors."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QApplication

from breseqy.engine import scheduler
from breseqy.engine.queue import JobQueue
from breseqy.engine.runner import RunConfig
from breseqy.engine.scheduler import Machine, threads_for_next


def test_threads_for_next():
    assert threads_for_next([], 12, 11, 4) == 11                 # nothing running: as set up
    assert threads_for_next([True], 12, 11, 4) is None           # wait while a sample aligns
    assert threads_for_next([False], 12, 11, 4) == 9             # 12 - 1 running - 2 reserved
    assert threads_for_next([False, False], 12, 11, 4) == 8
    assert threads_for_next([False, True], 12, 11, 4) is None
    assert threads_for_next([False] * 4, 12, 11, 4) is None      # at the limit
    assert threads_for_next([False], 12, 4, 4) == 4              # never more than the sample asked for
    assert threads_for_next([False, False], 4, 4, 4) is None     # too few processors left
    assert threads_for_next([], 4, 0, 4) == 1


def test_suggested_max():
    assert scheduler.suggested_max(Machine(12, 36)) == 4         # by processors
    assert scheduler.suggested_max(Machine(12, 8)) == 1          # by memory
    assert scheduler.suggested_max(Machine(2, 0)) == 1           # unknown memory
    m = scheduler.machine()
    assert m.cores >= 1 and m.memory_gb > 0


def test_alignment_finished(tmp_path):
    assert not scheduler.alignment_finished(tmp_path)
    (tmp_path / "02_reference_alignment").mkdir()
    (tmp_path / "02_reference_alignment" / "alignment.done").write_text("")
    assert scheduler.alignment_finished(tmp_path)


# ---------------------------------------------------------------- the queue runner, with breseq faked
class FakeRun(QObject):
    output = Signal(str)
    stage_changed = Signal(str, int, int)
    finished = Signal(int, str)
    made = []

    def __init__(self, engine, config, parent=None):
        super().__init__(parent)
        self.config, self.keep_awake, self.explanation, self.running = config, False, None, False
        FakeRun.made.append(self)

    def start(self):
        self.running = True

    def is_running(self):
        return self.running

    def cancel(self):
        self.running = False
        self.finished.emit(-1, "cancelled")

    def end(self, status="failed"):
        self.running = False
        self.finished.emit(1, status)


@pytest.fixture
def runner(tmp_path, monkeypatch):
    QApplication.instance() or QApplication([])
    from breseqy.app import queue_tab
    FakeRun.made = []
    monkeypatch.setattr(queue_tab, "BreseqRun", FakeRun)
    q = JobQueue(tmp_path / "queue.json")
    for i in range(5):
        q.add(RunConfig([str(tmp_path / "ref.gbk")], [str(tmp_path / "r.fq")], str(tmp_path / f"s{i}"), f"s{i}", 11),
              f"s{i}")
    r = queue_tab.QueueRunner(q, lambda: object(), lambda: None, lambda: False)
    r.machine = Machine(12, 36)
    r.max_jobs_fn = lambda: 3
    return r


def _align_done(run):
    run.stage_changed.emit(scheduler.AFTER_ALIGNMENT_STAGE, 3, 15)


def test_one_at_a_time(runner):
    runner.start()
    assert len(runner.slots) == 1 and FakeRun.made[0].config.threads == 11
    _align_done(FakeRun.made[0])
    assert len(runner.slots) == 1                                # still one at a time
    FakeRun.made[0].end()
    assert len(runner.slots) == 1 and len(FakeRun.made) == 2     # the next starts when the first ends


def test_overlap_staggers_and_shares_processors(runner, tmp_path):
    runner.overlap_fn = lambda: True
    runner.start()
    first = FakeRun.made[0]
    assert len(runner.slots) == 1 and first.config.threads == 11
    _align_done(first)
    assert [r.config.threads for r in FakeRun.made] == [11, 9]
    # the second sample's alignment is noticed from breseq's own alignment.done file
    out = tmp_path / "s1" / "02_reference_alignment"
    out.mkdir(parents=True)
    (out / "alignment.done").write_text("")
    runner._check_alignment()
    assert [r.config.threads for r in FakeRun.made] == [11, 9, 8]
    _align_done(FakeRun.made[2])
    assert len(runner.slots) == 3                                # limit of 3 at once
    first.end()                                                  # a sample finishes: the next may start
    assert len(runner.slots) == 3 and FakeRun.made[3].config.threads == 8
    assert runner.queue.jobs[0].status == "failed"
    assert "overlapping" in runner.queue.jobs[3].message


def test_cancel_one_of_several(runner):
    runner.overlap_fn = lambda: True
    runner.start()
    _align_done(FakeRun.made[0])
    a, b = runner.queue.jobs[0], runner.queue.jobs[1]
    runner.cancel([b.id])
    assert b.status == "cancelled" and a.id in runner.slots and FakeRun.made[0].running
    assert not runner.active                                     # no new samples start after a cancel
