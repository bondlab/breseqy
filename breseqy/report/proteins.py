"""Attach protein features (InterPro + reference-file annotations) to mutation
events, and describe what each mutation does to them."""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Callable

from breseqy.report.effects import Event, GeneHit, describe
from breseqy.report.hemes import find_hemes, heme_effect
from breseqy.report.interpro import InterProClient, ProteinAnnotation, ProteinFeature
from breseqy.report.reference import Reference

TRUNCATING = {"nonsense", "frameshift", "interrupted", "partial_deletion"}
ABSENT = {"deleted", "start_lost"}
POINT = {"missense", "synonymous", "inframe_deletion", "inframe_insertion"}


@dataclass
class InterProSettings:
    online: bool = False         # look up precomputed matches (sends MD5 checksums only)
    email: str = ""              # also run InterProScan jobs for unknown proteins (sends sequences)
    max_wait: float = 600        # seconds to wait for jobs before giving up for this report


def features_from_notes(notes: list[tuple[int, int, str, str]]) -> list[ProteinFeature]:
    feats = []
    for a, b, note, typ in notes:
        n = note.lower()
        length = b - a + 1
        if "signal" in n or typ == "sig_peptide":
            kind, name = "signal", "signal peptide"
        elif "transmembrane" in n or typ == "transmembrane":
            kind, name = "tm", "TM"
        elif length >= 20 and typ not in ("misc_binding", "binding_site", "Site"):
            kind, name = "domain", note
        else:
            kind, name = "site", note
        feats.append(ProteinFeature(kind, a, b, name, note, "your GenBank file"))
    return feats


def merged_features(ann: ProteinAnnotation | None, notes: list) -> list[ProteinFeature]:
    mine = features_from_notes(notes)
    theirs = list(ann.features) if ann else []
    if any(f.kind == "signal" for f in mine):
        theirs = [f for f in theirs if f.kind != "signal"]
    return sorted(mine + theirs, key=lambda f: (f.start, f.end))


def _fname(f: ProteinFeature, n_tm: dict | None = None) -> str:
    if f.kind == "signal":
        return f"the signal peptide (residues {f.start}–{f.end})"
    if f.kind == "tm":
        return f"a transmembrane helix (residues {f.start}–{f.end})"
    if f.kind == "site":
        return f"the annotated {f.name} (residue{'s' if f.end > f.start else ''} {f.start}" + (
            f"–{f.end})" if f.end > f.start else ")")
    if f.kind in ("disorder", "coil"):
        return f"a {f.name} region (residues {f.start}–{f.end})"
    ids = []
    if f.source != "your GenBank file":
        ids.append(f"{f.source} {f.accession}".strip())
        if f.entry:
            ids.append(f"InterPro {f.entry}")
    else:
        ids.append("your GenBank file")
    word = "repeat" if f.kind == "repeat" else "domain"
    base = f.description if f.description and len(f.description) <= 60 and f.source != "your GenBank file" else f.name
    name = base if re.search(r"domain|cytochrome|region|repeat|motif|family", base, re.I) else f"{base} {word}"
    return f"the {name} ({', '.join(ids)}, residues {f.start}–{f.end})"


def _list(items: list[str]) -> str:
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _summarise(feats: list[ProteinFeature]) -> list[str]:
    """Readable list: domains/sites by name, TM helices and disorder as counts."""
    out, tm, other = [], 0, 0
    for f in feats:
        if f.kind == "tm":
            tm += 1
        elif f.kind in ("disorder", "coil"):
            other += 1
        else:
            out.append(_fname(f))
    if tm:
        out.append(f"{tm} transmembrane helix" if tm == 1 else f"{tm} transmembrane helices")
    return out


def domain_effect(h: GeneHit, feats: list[ProteinFeature]) -> str:
    pc = h.protein
    if pc is None or not feats:
        return ""
    k = pc.kind
    key = [f for f in feats if f.kind in ("domain", "repeat", "signal", "tm", "site")]
    if k in ABSENT:
        if not key:
            return ""
        return f"The missing protein would have contained {_list(_summarise(key))}."
    if k in TRUNCATING:
        if k == "nonsense":
            keep = pc.new_len or 0
        elif k == "interrupted":
            keep = pc.new_len or max((pc.aa_start or 1) - 1, 0)
        else:
            keep = max((pc.aa_start or 1) - 1, 0)
        kept = [f for f in key if f.end <= keep]
        cut = [f for f in key if f.start <= keep < f.end]
        lost = [f for f in key if f.start > keep]
        if not (cut or lost):
            return f"All annotated features ({_list(_summarise(kept))}) lie before the change and are kept." if kept else ""
        bits = []
        if kept:
            bits.append(f"keeps {_list(_summarise(kept))}")
        if cut:
            bits.append(f"cuts through {_list(_summarise(cut))}")
        if lost:
            bits.append(f"loses {_list(_summarise(lost))}")
        return "The shortened protein " + "; ".join(bits) + "."
    if k == "inframe_deletion" and pc.aa_start:
        a, b = pc.aa_start, pc.aa_end or pc.aa_start
        removed = [f for f in key if f.start >= a and f.end <= b]
        cut = [f for f in key if f.overlaps(a, b) and f not in removed]
        bits = []
        if removed:
            bits.append(f"removes {_list(_summarise(removed))} entirely")
        if cut:
            bits.append(f"cuts into {_list(_summarise(cut))}")
        if bits:
            return f"The deleted residues ({a}–{b}) " + " and ".join(bits).replace("removes", "remove", 1).replace("cuts into", "cut into") + "."
        return f"The deleted residues ({a}–{b}) lie outside the annotated features."
    if k in POINT and pc.aa_start:
        a, b = pc.aa_start, pc.aa_end or pc.aa_start
        inside = [f for f in feats if f.overlaps(a, b) and f.kind != "disorder"]
        where = "This change is " if k != "synonymous" else "This silent change is "
        if inside:
            return where + "in " + _list([_fname(f) for f in inside]) + "."
        doms = [f for f in key if f.kind in ("domain", "repeat")]
        before = [f for f in doms if f.end < a]
        after = [f for f in doms if f.start > b]
        if before and after:
            return where + f"between {_fname(before[-1])} and {_fname(after[0])}, outside any annotated domain."
        if doms:
            return where + "outside the annotated domains (" + _list(_summarise(doms)) + ")."
    return ""


def protein_hits(events: list[Event]) -> list[GeneHit]:
    return [h for e in events for h in e.genes if h.protein and h.feature.is_coding]


def annotate_events(events: list[Event], ref: Reference, settings: InterProSettings,
                    progress: Callable | None = None, client: InterProClient | None = None) -> dict:
    """Fill h.domains / h.domain_note / h.families for every protein hit, then
    refresh each event's sentence. Returns a small status summary for the report."""
    hits = protein_hits(events)
    seqs = {}
    for h in hits:
        p = ref.protein(h.feature)
        if p:
            seqs[h.feature.locus_tag or h.feature.label] = p
    client = client or InterProClient(email=settings.email, allow_jobs=bool(settings.email))
    anns: dict[str, ProteinAnnotation] = {}
    if seqs:
        anns = client.annotate(seqs, progress=progress, max_wait=settings.max_wait, online=settings.online)
    summary = {"proteins": len(seqs), "online": settings.online, "statuses": {}}
    for h in hits:
        key = h.feature.locus_tag or h.feature.label
        ann = anns.get(key)
        h.domains = merged_features(ann, ref.protein_notes_for(h.feature))
        h.families = ann.families if ann else []
        h.domain_status = ann.status if ann else "offline"
        protein = ref.protein(h.feature)
        h.hemes = find_hemes(protein) if protein else None
        h.domain_note = " ".join(x for x in (domain_effect(h, h.domains), heme_effect(h.protein, h.hemes)) if x)
        summary["statuses"][h.domain_status] = summary["statuses"].get(h.domain_status, 0) + 1
    for e in events:
        if any(getattr(h, "domain_note", "") for h in e.genes):
            e.title, e.sentence = describe(e, ref)
    return summary
