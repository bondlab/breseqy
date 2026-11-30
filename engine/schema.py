"""Load options_schema.yaml and turn option values into breseq arguments."""
from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

SCHEMA_PATH = Path(__file__).resolve().parent.parent / "options_schema.yaml"
TYPES = {"bool", "int", "float", "text", "choice", "file", "files"}
EMPTY_TOKEN = '""'  # typed by the user to pass an explicit empty string


@dataclass
class Option:
    key: str
    type: str
    label: str
    flag: str = ""          # empty: a breseqy setting that isn't passed to breseq
    help: str = ""
    default: Any = None
    mode_defaults: dict | None = None
    choices: list[str] = field(default_factory=list)
    min: float | None = None
    max: float | None = None
    basic: bool = False
    empty_ok: bool = False
    filter: str = "All files (*)"
    allowed: list = field(default_factory=list)   # int options: the only valid values
    group: str = ""

    def default_text(self, polymorphism: bool = False) -> str:
        if self.mode_defaults:
            v = self.mode_defaults["polymorphism" if polymorphism else "consensus"]
        else:
            v = self.default
        return "" if v is None else str(v)

    def check(self, value: Any) -> str | None:
        """Return a plain-English problem with value, or None if fine/unset."""
        if is_unset(value):
            return None
        if self.type == "bool":
            return None if isinstance(value, bool) else f"{self.label}: expected on/off."
        if self.type in ("int", "float"):
            try:
                num = int(value) if self.type == "int" else float(value)
                if self.type == "int" and float(value) != num:
                    raise ValueError
            except (TypeError, ValueError):
                kind = "a whole number" if self.type == "int" else "a number"
                return f"“{self.label}” must be {kind} (got “{value}”)."
            if self.min is not None and num < self.min:
                return f"“{self.label}” must be at least {self.min:g}."
            if self.max is not None and num > self.max:
                return f"“{self.label}” must be at most {self.max:g}."
            if self.allowed and num not in self.allowed:
                return f"“{self.label}” must be one of {', '.join(str(a) for a in self.allowed)} (got {num:g})."
            return None
        if self.type == "choice":
            return None if value in self.choices else f"“{self.label}” must be one of {', '.join(self.choices)}."
        if self.type == "file":
            return None if Path(value).is_file() else f"“{self.label}”: file not found: {value}"
        if self.type == "files":
            missing = [p for p in value if not Path(p).is_file()]
            return f"“{self.label}”: file not found: {missing[0]}" if missing else None
        if self.type == "text":
            if value == EMPTY_TOKEN and not self.empty_ok:
                return f"“{self.label}” can't be empty."
            return None
        return None

    def to_args(self, value: Any) -> list[str]:
        if is_unset(value) or not self.flag:
            return []
        if self.type == "bool":
            return [self.flag] if value else []
        if self.type == "files":
            out: list[str] = []
            for p in value:
                out += [self.flag, _abs(p)]
            return out
        if self.type == "file":
            return [self.flag, _abs(value)]
        if self.type == "text" and value == EMPTY_TOKEN:
            return [self.flag, ""]
        if self.type == "int":
            return [self.flag, str(int(value))]
        if self.type == "float":
            return [self.flag, f"{float(value):g}"]
        return [self.flag, str(value)]


@dataclass
class Group:
    id: str
    title: str
    note: str
    options: list[Option]


@dataclass
class Schema:
    version: int
    breseq_version: str
    groups: list[Group]

    def options(self) -> list[Option]:
        return [o for g in self.groups for o in g.options]

    def get(self, key: str) -> Option | None:
        return self._index().get(key)

    def _index(self) -> dict[str, Option]:
        if not hasattr(self, "_idx"):
            self._idx = {o.key: o for o in self.options()}
        return self._idx

    def basic_options(self) -> list[Option]:
        return [o for o in self.options() if o.basic]

    def advanced_groups(self) -> list[Group]:
        out = []
        for g in self.groups:
            opts = [o for o in g.options if not o.basic]
            if opts:
                out.append(Group(g.id, g.title, g.note, opts))
        return out

    def clean(self, values: dict[str, Any]) -> dict[str, Any]:
        """Drop unknown keys and unset values; normalise file paths."""
        out = {}
        for k, v in values.items():
            opt = self.get(k)
            if opt is None or is_unset(v) or (opt.type == "bool" and not v):
                continue
            if opt.type == "files":
                v = [_abs(p) for p in v]
            elif opt.type == "file":
                v = _abs(v)
            out[k] = v
        return out

    def check(self, values: dict[str, Any]) -> list[str]:
        problems = []
        for k, v in values.items():
            opt = self.get(k)
            if opt is None:
                problems.append(f"Unknown option “{k}” (from an older or newer breseqy?) was ignored.")
                continue
            p = opt.check(v)
            if p:
                problems.append(p)
        return problems

    def to_args(self, values: dict[str, Any]) -> list[str]:
        args: list[str] = []
        for opt in self.options():  # schema order => stable command lines
            if opt.key in values:
                args += opt.to_args(values[opt.key])
        return args


def is_unset(value: Any) -> bool:
    return value is None or value == "" or value == []


def _abs(p: str) -> str:
    return str(Path(p).expanduser().absolute())


@lru_cache(maxsize=None)
def load_schema(path: str | None = None) -> Schema:
    raw = yaml.safe_load(Path(path or SCHEMA_PATH).read_text(encoding="utf-8"))
    groups = []
    seen_keys, seen_flags = set(), set()
    for g in raw["groups"]:
        opts = []
        for o in g["options"]:
            opt = Option(group=g["id"], **o)
            if opt.type not in TYPES:
                raise ValueError(f"schema: {opt.key} has unknown type {opt.type}")
            if opt.key in seen_keys or (opt.flag and opt.flag in seen_flags):
                raise ValueError(f"schema: duplicate {opt.key} / {opt.flag}")
            seen_keys.add(opt.key)
            if opt.flag:
                seen_flags.add(opt.flag)
            opts.append(opt)
        groups.append(Group(g["id"], g["title"], g.get("note", ""), opts))
    return Schema(raw["schema_version"], str(raw["breseq_version"]), groups)
