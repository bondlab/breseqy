"""c-type heme-binding motifs and multiheme cytochrome domains, found in the protein
sequence itself (no network). Rules follow the lab's hemehunter.py:

1. Canonical CXXCH motifs are found first, left to right.
2. Only if a protein has at least MIN_CANONICAL of them (so it is clearly a multiheme
   cytochrome) are non-canonical motifs added: CXXXCH and CXCH (X not C or H), then
   long spacings CX4CH ... CX19CH (e.g. MccA's CX15CH), shortest spacing first.
3. No residue is used twice: each motif's first C, and its C and H, can belong to only
   one motif. hemehunter only checked the CH; also checking the first C stops a
   long-spaced match starting on a cysteine that already belongs to a motif.

Motifs closer than CLUSTER_GAP residues are grouped; a group of MIN_DOMAIN or more
motifs is drawn as a "multiheme" domain.
"""
from __future__ import annotations

from dataclasses import dataclass, field

MIN_CANONICAL = 3      # CXXCH motifs needed before non-canonical ones are searched for
MIN_DOMAIN = 3         # motifs needed to call a cluster a multiheme domain
CLUSTER_GAP = 120      # residues between motifs that start a new cluster (gaps in GSU cytochromes are almost all < 120)
LONG_SPACINGS = range(4, 20)

# (name, spacing, may the X residues be C or H?)
CANONICAL = ("CXXCH", 2, True)
NONCANONICAL = [("CXXXCH", 3, False), ("CXCH", 1, False)] + [(f"CX{n}CH", n, True) for n in LONG_SPACINGS]


@dataclass
class HemeMotif:
    kind: str        # CXXCH, CXXXCH, CXCH, CX4CH ... CX19CH
    start: int       # 1-based position of the first C
    end: int         # 1-based position of the H
    seq: str

    @property
    def canonical(self) -> bool:
        return self.kind == "CXXCH"

    def role(self, pos: int) -> str:
        """What residue `pos` does in this motif: cysteine, histidine, spacer or ''."""
        if pos in (self.start, self.end - 1):
            return "cysteine"
        if pos == self.end:
            return "histidine"
        return "spacer" if self.start < pos < self.end else ""


@dataclass
class HemeCluster:
    motifs: list[HemeMotif]

    @property
    def start(self) -> int:
        return self.motifs[0].start

    @property
    def end(self) -> int:
        return self.motifs[-1].end

    @property
    def multiheme(self) -> bool:
        return len(self.motifs) >= MIN_DOMAIN


@dataclass
class HemeScan:
    motifs: list[HemeMotif] = field(default_factory=list)
    clusters: list[HemeCluster] = field(default_factory=list)

    @property
    def n_canonical(self) -> int:
        return sum(m.canonical for m in self.motifs)

    @property
    def multiheme(self) -> bool:
        return any(c.multiheme for c in self.clusters)

    def number(self, m: HemeMotif) -> int:
        return self.motifs.index(m) + 1


def _scan(seq: str, name: str, n: int, x_may_be_ch: bool, used: set[int]) -> list[HemeMotif]:
    """Left-to-right search for C X(n) CH, skipping residues already in a motif (0-based)."""
    found = []
    for i, aa in enumerate(seq):
        j = i + n + 1                       # the C of CH
        if j + 1 >= len(seq):
            break
        if aa != "C" or seq[j] != "C" or seq[j + 1] != "H" or {i, j, j + 1} & used:
            continue
        if not x_may_be_ch and any(c in "CH" for c in seq[i + 1:j]):
            continue
        used |= {i, j, j + 1}
        found.append(HemeMotif(name, i + 1, j + 2, seq[i:j + 2]))
    return found


def cluster(motifs: list[HemeMotif], gap: int = CLUSTER_GAP) -> list[HemeCluster]:
    out: list[HemeCluster] = []
    for m in motifs:
        if out and m.start - out[-1].end <= gap:
            out[-1].motifs.append(m)
        else:
            out.append(HemeCluster([m]))
    return out


def find_hemes(protein: str) -> HemeScan:
    seq = protein.upper().rstrip("*")
    used: set[int] = set()
    motifs = _scan(seq, *CANONICAL, used)
    if len(motifs) >= MIN_CANONICAL:
        for name, n, loose in NONCANONICAL:
            motifs += _scan(seq, name, n, loose, used)
    motifs.sort(key=lambda m: m.start)
    return HemeScan(motifs, cluster(motifs))


# ------------------------------------------------------------ sentences
def _motif_text(scan: HemeScan, m: HemeMotif) -> str:
    return f"heme motif {scan.number(m)} of {len(scan.motifs)} ({m.seq}, residues {m.start}–{m.end})"


def _count(n: int) -> str:
    return f"{n} heme-binding motif{'s' if n != 1 else ''}"


def heme_effect(pc, scan: HemeScan | None) -> str:
    """One sentence on what a protein change does to the heme-binding motifs."""
    if pc is None or scan is None or not scan.motifs:
        return ""
    n, k = len(scan.motifs), pc.kind
    if k in ("deleted", "start_lost"):
        return f"The missing protein had {_count(n)}" + (" (a multiheme cytochrome)." if scan.multiheme else ".")
    if k in ("nonsense", "interrupted", "frameshift", "partial_deletion"):
        if k in ("nonsense", "interrupted"):
            keep = pc.new_len if pc.new_len is not None else max((pc.aa_start or 1) - 1, 0)
        else:
            keep = max((pc.aa_start or 1) - 1, 0)
        kept = sum(m.end <= keep for m in scan.motifs)
        if kept == n:
            return f"All {_count(n)} lie before the change." if n > 1 else ""
        if kept == 0:
            return f"The shortened protein loses all {_count(n)}." if n > 1 else "The shortened protein loses its heme-binding motif."
        return f"The shortened protein keeps {kept} and loses {n - kept} of its {_count(n)}."
    if k == "inframe_deletion" and pc.aa_start:
        a, b = pc.aa_start, pc.aa_end or pc.aa_start
        hit = [m for m in scan.motifs if m.start <= b and m.end >= a]
        if not hit:
            return ""
        if len(hit) == n and n > 1:
            return f"The deleted residues remove or break all {_count(n)}."
        nums = [scan.number(m) for m in hit]
        which = f"heme motif {nums[0]}" if len(nums) == 1 else f"heme motifs {nums[0]}–{nums[-1]}"
        return f"The deleted residues remove or break {which} of {n}."
    if k in ("missense", "inframe_insertion") and pc.aa_start:
        a, b = pc.aa_start, pc.aa_end or pc.aa_start
        for m in scan.motifs:
            role = next((m.role(p) for p in range(a, b + 1) if m.role(p)), "")
            if not role:
                continue
            if k == "inframe_insertion":
                return f"The insertion falls inside {_motif_text(scan, m)}, changing its spacing."
            if role == "cysteine":
                return f"It changes one of the two cysteines that attach the heme in {_motif_text(scan, m)}."
            if role == "histidine":
                return f"It changes the histidine that holds the heme in {_motif_text(scan, m)}."
            return f"It is inside {_motif_text(scan, m)}, but not on its cysteines or histidine."
    return ""
