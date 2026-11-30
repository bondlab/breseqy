"""Quality checks on a finished breseq run, from its output/summary.json.

Catches the problems that make every result untrustworthy, in plain English:
a wrong reference or contaminated sample (few reads match the reference), and
coverage too low to call mutations reliably.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

MIN_MAPPED = 0.70          # below this, suspect the reference or contamination
VERY_LOW_MAPPED = 0.30
MIN_COVERAGE = 20.0        # breseq's own guidance for reliable clonal calls
VERY_LOW_COVERAGE = 8.0


@dataclass
class QCResult:
    warnings: list[str] = field(default_factory=list)
    info: list[str] = field(default_factory=list)
    mapped_fraction: float | None = None
    coverage: dict[str, float] = field(default_factory=dict)
    coverage_limit: float = 0.0
    total_reads: int = 0
    total_bases: int = 0

    @property
    def main_coverage(self) -> float | None:
        """Coverage of the largest-coverage sequence (the chromosome, in practice)."""
        return max(self.coverage.values()) if self.coverage else None

    @property
    def low_coverage(self) -> bool:
        """Too low for missing-coverage regions to mean much (chance gaps in read coverage)."""
        c = self.main_coverage
        return c is not None and c < MIN_COVERAGE

    def missing_coverage_note(self, n_regions: int, hidden: bool) -> str:
        """Plain-English note for the top of the report when coverage is low."""
        c = self.main_coverage or 0
        why = (f"reads were limited to about {self.coverage_limit:.0f}× coverage for this run"
               if self.coverage_limit else f"average coverage is only {c:.0f}×")
        msg = (f"Because {why}, most of the {n_regions:,} missing-coverage regions are probably chance gaps "
               "where no reads happened to land, not deletions. ")
        if hidden:
            msg += "They aren't drawn here; they're listed in the table (mutations.tsv). "
        return msg + "Rerun with all reads (or sequence more) to find real deletions."

    @property
    def ok(self) -> bool:
        return not self.warnings


def run_qc(summary: str | Path | None) -> QCResult:
    res = QCResult()
    if not summary:
        return res
    try:
        d = json.loads(Path(summary).read_text())
    except (OSError, ValueError):
        return res
    files = ((d.get("reads") or {}).get("read_file") or {})
    total = sum(f.get("num_reads", 0) or 0 for f in files.values())
    res.total_reads = total
    res.total_bases = sum(f.get("num_bases", 0) or 0 for f in files.values())
    aligned = sum(f.get("num_aligned_reads", 0) or 0 for f in files.values())
    if total:
        frac = aligned / total
        res.mapped_fraction = frac
        res.info.append(f"{frac:.1%} of {total:,} reads matched the reference.")
        if frac < MIN_MAPPED:
            worst = sorted(files.items(), key=lambda kv: kv[1].get("fraction_aligned_reads", 1))
            per = ", ".join(f"{k} {v.get('fraction_aligned_reads', 0):.0%}" for k, v in worst[:4])
            level = "Very few" if frac < VERY_LOW_MAPPED else "Only"
            res.warnings.append(
                f"{level} {frac:.0%} of reads matched the reference ({per}). Usually this means the "
                "reference isn't the right strain, the sample is contaminated, or reads are of poor quality. "
                "Mutations found may be wrong; check the reference before trusting these results.")
    limit = (((d.get("options") or {}).get("read_file") or {}).get("read_file_coverage_fold_limit") or 0)
    res.coverage_limit = float(limit)
    refs = ((d.get("references") or {}).get("reference") or {})
    for name, r in refs.items():
        if r.get("junction_only"):
            continue
        cov = r.get("coverage_average")
        if cov is None:
            continue
        res.coverage[name] = float(cov)
        # a coverage limit chosen by the user (e.g. 10x for a quick test) isn't a problem
        limited = limit and cov >= 0.8 * limit
        if cov < MIN_COVERAGE and not limited and (r.get("length") or 0) >= 10_000:
            level = "very low" if cov < VERY_LOW_COVERAGE else "low"
            res.warnings.append(
                f"Average coverage of {name} is {level} ({cov:.0f}×). breseq needs about {MIN_COVERAGE:.0f}× "
                "or more to call mutations reliably, so some will be missed and missing-coverage regions are "
                "less meaningful. Sequence more reads if you can.")
    if limit:
        res.info.append(f"Reads were limited to about {limit:.0f}× coverage (option chosen for this run).")
    if res.coverage:
        res.info.append("Average coverage: " + ", ".join(f"{k} {v:.0f}×" for k, v in res.coverage.items()) + ".")
    return res
