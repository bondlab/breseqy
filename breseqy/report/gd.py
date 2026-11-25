"""GenomeDiff (.gd) parser.

Format: https://github.com/barricklab/breseq/wiki/GenomeDiff-File-Format
Each data line: TYPE  id  parent_ids  <type-specific positional fields>  key=value ...
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

POSITIONAL = {
    # mutations
    "SNP": ["seq_id", "position", "new_seq"],
    "SUB": ["seq_id", "position", "size", "new_seq"],
    "DEL": ["seq_id", "position", "size"],
    "INS": ["seq_id", "position", "new_seq"],
    "MOB": ["seq_id", "position", "repeat_name", "strand", "duplication_size"],
    "AMP": ["seq_id", "position", "size", "new_copy_number"],
    "CON": ["seq_id", "position", "size", "region"],
    "INT": ["seq_id", "position", "size", "region"],
    "INV": ["seq_id", "position", "size"],
    # evidence
    "RA": ["seq_id", "position", "insert_position", "ref_base", "new_base"],
    "MC": ["seq_id", "start", "end", "start_range", "end_range"],
    "JC": ["side_1_seq_id", "side_1_position", "side_1_strand",
           "side_2_seq_id", "side_2_position", "side_2_strand", "overlap"],
    "UN": ["seq_id", "start", "end"],
}
MUTATION_TYPES = ("SNP", "SUB", "DEL", "INS", "MOB", "AMP", "CON", "INT", "INV")
EVIDENCE_TYPES = ("RA", "MC", "JC", "UN")
_INT_FIELDS = {"position", "size", "duplication_size", "new_copy_number", "insert_position",
               "start", "end", "start_range", "end_range", "side_1_position", "side_1_strand",
               "side_2_position", "side_2_strand", "overlap", "strand"}


@dataclass
class GDItem:
    type: str
    id: str
    parents: list[str]
    fields: dict[str, object]
    attrs: dict[str, str] = field(default_factory=dict)

    @property
    def is_mutation(self) -> bool:
        return self.type in MUTATION_TYPES

    def get(self, key: str, default=None):
        if key in self.fields:
            return self.fields[key]
        return self.attrs.get(key, default)

    def int(self, key: str, default: int = 0) -> int:
        v = self.get(key)
        try:
            return int(v)
        except (TypeError, ValueError):
            try:
                return int(float(v))
            except (TypeError, ValueError):
                return default

    def float(self, key: str, default: float | None = None) -> float | None:
        try:
            return float(self.get(key))
        except (TypeError, ValueError):
            return default

    @property
    def seq_id(self) -> str:
        return str(self.fields.get("seq_id") or self.fields.get("side_1_seq_id") or "")

    @property
    def start(self) -> int:
        if "position" in self.fields:
            return int(self.fields["position"])
        return self.int("start")

    @property
    def end(self) -> int:
        """Last reference base affected (inclusive)."""
        t = self.type
        if t in ("SNP",):
            return self.start
        if t == "INS":
            return self.start  # inserted after this base
        if t in ("SUB", "DEL", "AMP", "CON", "INT", "INV"):
            return self.start + max(self.int("size"), 1) - 1
        if t == "MOB":
            return self.start + max(self.int("duplication_size"), 1) - 1
        if t in ("MC", "UN"):
            return self.int("end")
        return self.start

    @property
    def frequency(self) -> float:
        f = self.float("frequency")
        return 1.0 if f is None else f

    @property
    def rejected(self) -> bool:
        return "reject" in self.attrs


@dataclass
class GenomeDiff:
    path: str
    meta: dict[str, list[str]]
    items: list[GDItem]

    def by_id(self) -> dict[str, GDItem]:
        return {i.id: i for i in self.items}

    def mutations(self) -> list[GDItem]:
        return [i for i in self.items if i.is_mutation]

    def evidence(self, type_: str | None = None) -> list[GDItem]:
        return [i for i in self.items if i.type in EVIDENCE_TYPES and (type_ is None or i.type == type_)]

    def unassigned_evidence(self) -> list[GDItem]:
        """Evidence not used by any mutation (breseq's 'unassigned' items)."""
        used = {p for m in self.mutations() for p in m.parents}
        return [e for e in self.evidence() if e.id not in used]

    def seq_ids(self) -> list[str]:
        out = []
        for i in self.items:
            for k in ("seq_id", "side_1_seq_id", "side_2_seq_id"):
                v = i.fields.get(k)
                if v and v not in out:
                    out.append(str(v))
        return out

    def name(self) -> str:
        for key in ("TITLE", "NAME"):
            if self.meta.get(key):
                return self.meta[key][0]
        return ""


def _convert(key: str, value: str):
    if key in _INT_FIELDS:
        try:
            return int(value)
        except ValueError:
            return value
    return value


def parse_gd(path: str | Path) -> GenomeDiff:
    meta: dict[str, list[str]] = {}
    items: list[GDItem] = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#="):
                k, _, v = line[2:].partition("\t")
                if not v:
                    k, _, v = line[2:].partition(" ")
                meta.setdefault(k.strip(), []).append(v.strip())
                continue
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            t, iid, parents = cols[0], cols[1], cols[2]
            names = POSITIONAL.get(t, [])
            fields, attrs = {}, {}
            pos_cols = []
            for c in cols[3:]:
                if "=" in c and (len(pos_cols) >= len(names) or _looks_like_attr(c)):
                    k, _, v = c.partition("=")
                    attrs[k] = v
                else:
                    pos_cols.append(c)
            for name, value in zip(names, pos_cols):
                fields[name] = _convert(name, value)
            items.append(GDItem(t, iid, [p for p in parents.split(",") if p and p != "."],
                                fields, attrs))
    return GenomeDiff(str(path), meta, items)


def _looks_like_attr(col: str) -> bool:
    key = col.split("=", 1)[0]
    return bool(key) and all(ch.isalnum() or ch == "_" for ch in key)
