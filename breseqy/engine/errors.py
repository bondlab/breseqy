"""Explain why breseq stopped, in plain English.

breseq's own error output is a FATAL ERROR banner, a message and a C++ stack trace. Each rule
below recognises one kind of failure in the last lines of the run's log and says what caused it
and what to do. Rules are tried in order, so a root cause (a full disk, too little memory) wins
over the downstream error it triggers (R or bowtie2 failing).

The message texts in the tests come from real breseq 0.40.1 runs on deliberately broken input.
"""
from __future__ import annotations

import re
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable

TAIL_LINES = 200
DIAGNOSTICS_HINT = ("To get help, choose Help › Save Diagnostics and send the zip it makes (logs and settings "
                    "only, never reads or the genome).")


@dataclass(frozen=True)
class Explanation:
    key: str
    short: str             # a few words, for a status line or the queue table
    cause: str
    fix: str
    evidence: str = ""     # the log line that matched, or the last lines for an unknown error

    @property
    def known(self) -> bool:
        return self.key != "unknown"

    def text(self) -> str:
        label = "From the log" if self.known else "Last lines of the log"
        return f"{self.cause}\n\nWhat to do: {self.fix}" + (f"\n\n{label}:\n{self.evidence}" if self.evidence else "")

    def log_lines(self) -> list[str]:
        return [f"Why breseq stopped: {self.cause}", f"What to do: {self.fix}"]


@dataclass(frozen=True)
class _Rule:
    key: str
    short: str
    find: Callable[[str, str], str | None]     # (tail text, whole text) -> matching line or None
    cause: str
    fix: str


def _regex(pattern: str, flags: int = 0, whole: bool = False):
    rx = re.compile(pattern, flags | re.M)

    def find(tail: str, full: str) -> str | None:
        m = rx.search(full if whole else tail)
        return _line_at(full if whole else tail, m.start()) if m else None
    return find


def _line_at(text: str, i: int) -> str:
    a = text.rfind("\n", 0, i) + 1
    b = text.find("\n", i)
    return text[a:b if b >= 0 else None].strip()[:300]


def _stage1_unaligned(tail: str, full: str) -> str | None:
    """Almost no reads placed in breseq's first alignment pass (the second pass only sees reads the
    first couldn't place, so a high unaligned share there is normal)."""
    for m in re.finditer(r"^\[system\] bowtie2 [^\n]*stage1\.sam[^\n]*\n(?:[^\n]*\n){0,12}?"
                         r"[^\n]*\((\d+(?:\.\d+)?)%\) aligned 0 times", full, re.M):
        if float(m.group(1)) >= 95:
            return _line_at(full, m.start(1))
    return None


RULES: list[_Rule] = [
    _Rule("disk_full", "The disk is full", _regex(r"No space left on device|Disk quota exceeded|\bENOSPC\b"),
          "The disk filled up while breseq was writing its results.",
          "Free some space (breseq needs roughly 10–20 times the size of the read files while it runs) or choose "
          "a results folder on a disk with more room. Then run again in the same folder: breseq carries on "
          "where it stopped."),
    _Rule("out_of_memory", "Ran out of memory", _regex(r"std::bad_alloc|Cannot allocate memory|\b[Oo]ut of memory|^Killed(?:: 9)?\s*$"
                                  r"|breseq was stopped by macOS|^Result code: (?:9|137)\s*$"),
          "breseq ran out of memory, or macOS stopped it.",
          "Close other programs, lower “Number of processors” (each one needs its own memory), or turn on the "
          "coverage limit in Options. Then run again in the same folder: breseq carries on where it stopped."),
    _Rule("permission", "Not allowed to write the results folder", _regex(r"Permission denied|Operation not permitted|Read-only file system|Could not create path"),
          "breseq wasn't allowed to write to the results folder (or to read one of the input files).",
          "Choose a results folder you can write to, for example in Documents or on the Desktop. On a shared or "
          "network drive, check that you have write access. If macOS asked about access to a folder and it was "
          "refused, allow breseqy in System Settings › Privacy & Security › Files and Folders."),
    _Rule("missing_file", "An input file couldn't be found", _regex(r"Could not open file for input|Could not open reference file|Could not open GenBank "
                                 r"file|Failed to open FASTA file|No such file or directory"),
          "breseq couldn't find one of the input files.",
          "Check that the read and reference files are still where they were when you added them (an external "
          "or network drive may have disconnected or been renamed), then add them again."),
    _Rule("engine", "breseqy's copy of breseq is damaged", _regex(r"---> ERROR Required executable|Could not determine version of installed executable|"
                           r"Could not find expected R scripts"),
          "Part of breseqy's built-in copy of breseq (bowtie2 or R) is missing or damaged.",
          "Choose Help › Test breseqy Installation. If the test fails, install breseqy again from its installer."),
    _Rule("reference_format", "The reference file couldn't be read", _regex(r"Could not determine format of reference file|GENBANK FILE APPEARS TO BE "
                                     r"INCOMPLETE|Error reading GenBank entry|Error in reference file|Could not find "
                                     r"valid sequence ID|CANNOT PARSE|Could not load the reference file|Failed to load "
                                     r"reference"),
          "breseq couldn't read the reference file.",
          "Make sure it's a complete GenBank (.gbk) or FASTA file. A GenBank file must end with a line containing "
          "only //; a download that stopped early is cut short, so download it again. breseqy's reference check "
          "before a run fixes many other problems in a _breseqy copy."),
    _Rule("empty_reference", "The reference has no DNA sequence", _regex(r"No unambiguous stretches of characters|reference sequence with only gaps"),
          "The reference has no usable DNA sequence (it's empty or all N), so bowtie2 couldn't index it.",
          "Check that the reference file contains the genome sequence (the ORIGIN section of a GenBank file). "
          "Some downloads include only the annotation."),
    _Rule("bowtie2_index", "bowtie2 couldn't index the reference", _regex(r"^Error running command:\s*\n\[system\] bowtie2-build"),
          "bowtie2 couldn't build its index of the reference.",
          "Check the free disk space and the reference file, then run again."),
    _Rule("fastq_format", "A read file isn't valid FASTQ", _regex(r"FASTQ QUALITY line length does not match|FASTQ sequence character not allowed|"
                                 r"FASTQ sequence record does not|SEQUENCE and numerical QUALITY lengths|Incomplete "
                                 r"FASTQ sequence record|Unknown FASTQ quality score format|Unknown base quality "
                                 r"score type"),
          "One of the read files isn't valid FASTQ: a record is broken or the quality scores are in a format breseq "
          "doesn't recognise.",
          "The file is probably damaged or was cut short: copy or download it again (breseqy's read check before "
          "a run finds most damaged files). Reads must be FASTQ (.fastq or .fastq.gz), not FASTA or BAM."),
    _Rule("reads_dont_match", "Almost no reads matched the reference", _stage1_unaligned,
          "Almost none of the reads matched the reference.",
          "Check that the reference is the right organism and strain for this sample and that the read files "
          "belong to it. If the sample carries a plasmid, add the plasmid as a second reference."),
    _Rule("divergent", "Reads differ greatly from the reference", _regex(r"sequence divergence\)\. If this is unexpected", whole=True),
          "The reads differ from the reference at a great many places.",
          "Use the closest available reference for this strain. A distant reference makes breseq very slow and "
          "its predictions less reliable."),
    _Rule("r_failed", "R stopped with an error", _regex(r"^Error running command:\s*\n\[system\][^\n]*\b(?:R --vanilla|Rscript)\b|"
                             r"^Execution halted"),
          "R, which breseq uses to model coverage and draw plots, stopped with an error.",
          "This usually follows very low or very uneven coverage: check how many reads matched (near the top of "
          "the log). Help › Test breseqy Installation checks that R works."),
    _Rule("bowtie2_failed", "bowtie2 stopped with an error", _regex(r"^Error running command:\s*\n\[system\] bowtie2 |Encountered internal Bowtie 2 "
                                   r"exception"),
          "bowtie2, which lines the reads up against the reference, stopped with an error.",
          "This is most often a lack of memory or disk space, or a damaged read file. Check the free space, use "
          "fewer processors, and run again in the same folder."),
]

_NOISE = re.compile(r"^(?:!{5,}.*|0x[0-9a-f]{8,}\s.*|FILE: .*LINE: \d+|\s*)$")


def explain(lines: Iterable[str]) -> Explanation | None:
    """The first rule matching the end of a breseq log, or None."""
    lines = list(lines)
    full = "\n".join(lines)
    tail = "\n".join(lines[-TAIL_LINES:])
    for rule in RULES:
        hit = rule.find(tail, full)
        if hit is not None:
            return Explanation(rule.key, rule.short, rule.cause, rule.fix, hit)
    return None


def explain_failure(lines: Iterable[str]) -> Explanation:
    """explain(), or an 'unknown' explanation that shows the last meaningful lines of the log."""
    lines = list(lines)
    e = explain(lines)
    if e:
        return e
    last = [ln.rstrip() for ln in lines if not _NOISE.match(ln)][-8:]
    return Explanation("unknown", "breseq stopped; see the log", "breseq stopped with an error that breseqy doesn't recognise.",
                       "Read the last lines of the log (below and in the log panel). " + DIAGNOSTICS_HINT,
                       "\n".join(last))


def read_tail(path: str | Path, n: int = 2000) -> list[str]:
    """Last n lines of a log file ([] if it can't be read)."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            return [ln.rstrip("\n") for ln in deque(fh, maxlen=n)]
    except OSError:
        return []
