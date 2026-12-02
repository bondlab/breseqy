"""SVG cartoons for mutation events.

Only plain SVG attributes (no CSS, patterns, or filters) are used so the same
drawings render in browsers and in Qt's SVG renderer for PNG/PDF export.
<title> children give hover tooltips in the HTML report.
"""
from __future__ import annotations

import html
import math
import textwrap

from breseqy.report.effects import Event, GeneHit, fmt_bp
from breseqy.report.reference import Feature, Reference

W = 960
FONT = "Helvetica, Arial, sans-serif"
CHAR_W = 0.56  # approx. glyph width as a fraction of font size

GENE_COLORS = {  # (normal fill, normal stroke, hit fill, hit stroke)
    "cds": ("#d4e0ef", "#8aa2bf", "#3b6fb6", "#1f3f6b"),
    "rna": ("#cfe8cb", "#7fb178", "#3f9a3a", "#245c20"),
    "mobile": ("#f8e2ad", "#d1a54a", "#d99a1a", "#8a5c00"),
    "pseudo": ("#e6e6e6", "#b0b0b0", "#9a9a9a", "#5e5e5e"),
    "other": ("#e9e1f2", "#a996c2", "#8a6bb8", "#4f3a73"),
}
CATEGORY_COLORS = {
    "snp": "#4e79a7", "indel": "#f28e2b", "substitution": "#76b7b2", "deletion": "#e15759",
    "insertion": "#59a14f", "mobile": "#d4a017", "amplification": "#b07aa1", "inversion": "#ff9da7",
    "conversion": "#9c755f", "missing": "#8c8c8c", "junction": "#7f3c8d",
}
RED = "#d62728"
INK = "#222222"
MUTED = "#6b6b6b"
SEVERITY_COLORS = {"high": "#c0392b", "moderate": "#d68910", "low": "#7f8c8d",
                   "noncoding": "#2e86c1", "unknown": "#7f8c8d"}


def esc(s) -> str:
    return html.escape(str(s), quote=True)


def text_w(s: str, size: float) -> float:
    return len(s) * size * CHAR_W


class Svg:
    def __init__(self, width: int = W):
        self.w = width
        self.parts: list[str] = []
        self.h = 0

    def add(self, s: str) -> None:
        self.parts.append(s)

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=1, title=None, opacity=None, dash=None, rx=0):
        extra = (f' fill-opacity="{opacity}"' if opacity is not None else "") + \
                (f' stroke-dasharray="{dash}"' if dash else "") + (f' rx="{rx}"' if rx else "")
        body = f"<title>{esc(title)}</title>" if title else ""
        self.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" fill="{fill}" '
                 f'stroke="{stroke}" stroke-width="{sw}"{extra}>{body}</rect>')

    def line(self, x1, y1, x2, y2, stroke=INK, sw=1, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{stroke}" '
                 f'stroke-width="{sw}"{d}/>')

    def poly(self, pts, fill="none", stroke="none", sw=1, title=None, opacity=None):
        p = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        o = f' fill-opacity="{opacity}"' if opacity is not None else ""
        body = f"<title>{esc(title)}</title>" if title else ""
        self.add(f'<polygon points="{p}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{o}>{body}</polygon>')

    def path(self, d, fill="none", stroke=INK, sw=1, dash=None):
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{ds}/>')

    def circle(self, x, y, r, fill=RED, stroke="white", sw=1, title=None):
        body = f"<title>{esc(title)}</title>" if title else ""
        self.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}">{body}</circle>')

    def text(self, x, y, s, size=11, anchor="start", weight="normal", fill=INK, title=None, italic=False):
        st = ' font-style="italic"' if italic else ""
        body = esc(s) + (f"<title>{esc(title)}</title>" if title else "")
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" '
                 f'text-anchor="{anchor}" font-weight="{weight}" fill="{fill}"{st}>{body}</text>')

    def link_open(self, href: str):
        self.add(f'<a href="{esc(href)}">')

    def link_close(self):
        self.add("</a>")

    def group(self, dy: float):
        self.add(f'<g transform="translate(0,{dy:.1f})">')

    def end(self):
        self.add("</g>")

    def render(self, height: float | None = None) -> str:
        h = height if height is not None else self.h
        return (f'<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="{self.w}" height="{h:.0f}" '
                f'viewBox="0 0 {self.w} {h:.0f}">'
                f'<rect x="0" y="0" width="{self.w}" height="{h:.0f}" fill="white"/>'
                + "".join(self.parts) + "</svg>")


# ------------------------------------------------------------ small pieces
def nice_step(span: float, target: int = 8) -> float:
    raw = span / max(target, 1)
    mag = 10 ** math.floor(math.log10(max(raw, 1e-9)))
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def fmt_pos(p: float, span: float) -> str:
    if span >= 2_000_000:
        return f"{p / 1e6:.1f} Mb"
    if span >= 20_000:
        return f"{p / 1e3:,.0f} kb"
    if span >= 2_000:
        return f"{p / 1e3:,.1f} kb"
    return f"{p:,.0f}"


def gene_tooltip(f: Feature) -> str:
    strand = "+" if f.strand > 0 else "−"
    head = " ".join(x for x in (f.name, f.locus_tag) if x) or f.type
    return f"{head}\n{f.product or f.type}\n{f.seq_id}:{f.start:,}–{f.end:,} ({strand}), {f.length:,} bp"


def _gene_shape(svg: Svg, x1, x2, y, h, strand, clip_l, clip_r, fill, stroke, title, sw=1):
    head = min(10.0, (x2 - x1) * 0.6)
    if strand > 0 and not clip_r:
        pts = [(x1, y), (x2 - head, y), (x2, y + h / 2), (x2 - head, y + h), (x1, y + h)]
    elif strand < 0 and not clip_l:
        pts = [(x1 + head, y), (x2, y), (x2, y + h), (x1 + head, y + h), (x1, y + h / 2)]
    else:
        pts = [(x1, y), (x2, y), (x2, y + h), (x1, y + h)]
    svg.poly(pts, fill=fill, stroke=stroke, sw=sw, title=title)


def genome_strip(svg: Svg, ref: Reference, seq_id: str, a: int, b: int, y: float, color=RED) -> float:
    L = ref.length(seq_id)
    X0, X1 = 170, W - 20
    name = seq_id
    while len(name) > 4 and len(name) * 11 * 0.72 > X0 - 30:  # bold caps run wide
        name = name[:-2]
    if name != seq_id:
        name = name[:-1] + "…"
    svg.text(20, y + 9, name, 11, weight="bold", title=seq_id)
    if L:
        svg.text(20, y + 21, fmt_bp(L), 10, fill=MUTED)
    svg.rect(X0, y + 3, X1 - X0, 6, fill="#e6e6e6", stroke="#c8c8c8", rx=3)
    if L:
        xa = X0 + (a - 1) / L * (X1 - X0)
        xb = X0 + b / L * (X1 - X0)
        svg.rect(xa, y + 1, max(xb - xa, 2.5), 10, fill=color, title=f"{seq_id}:{a:,}–{b:,}")
        svg.poly([(xa + max(xb - xa, 2.5) / 2 - 5, y - 6), (xa + max(xb - xa, 2.5) / 2 + 5, y - 6),
                  (xa + max(xb - xa, 2.5) / 2, y)], fill=color)
    return y + 26


def locus(svg: Svg, ref: Reference, seq_id: str, w0: int, w1: int, y: float,
          X0: float = 20, X1: float = W - 20, hit_keys: set = frozenset(),
          show_labels: bool = True) -> tuple[float, callable, dict]:
    """Ruler + genes on two strand lanes. Returns (bottom y, x(), lane info)."""
    span = max(w1 - w0, 1)

    def x(p: float) -> float:
        return X0 + (p - w0) / span * (X1 - X0)

    lane_plus, lane_minus, gh = y + 18, y + 44, 16
    feats = [f for f in ref.features_in(seq_id, w0, w1) if not f.wraps or True]
    last_label_r = {1: -1e9, -1: -1e9}
    if not feats:
        svg.text((X0 + X1) / 2, lane_minus + 4, "no annotated genes in this region", 10,
                 anchor="middle", fill=MUTED, italic=True)
    for f in sorted(feats, key=lambda f: (f.category == "mobile", f.start)):
        if f.wraps:
            fa, fb = (f.start, f.seq_len) if f.start <= w1 and f.start >= w0 else (1, f.end)
        else:
            fa, fb = f.start, f.end
        xa, xb = x(max(fa, w0)), x(min(fb, w1) + 1)
        if xb - xa < 0.5:
            continue
        hit = (f.locus_tag or f.label) in hit_keys
        nf, ns, hf, hs = GENE_COLORS.get(f.category, GENE_COLORS["other"])
        lane = lane_plus if f.strand > 0 else lane_minus
        _gene_shape(svg, xa, xb, lane, gh, f.strand, fa < w0, fb > w1,
                    hf if hit else nf, hs if hit else ns, gene_tooltip(f), sw=1.4 if hit else 1)
        if show_labels:
            lab = f.label
            size = 10
            tw = text_w(lab, size)
            cx = (xa + xb) / 2
            lx = min(max(cx - tw / 2, X0), X1 - tw)
            if lx > last_label_r[f.strand] + 4 and (tw < (xb - xa) * 2.2 or hit):
                ly = lane - 4 if f.strand > 0 else lane + gh + 12
                svg.text(lx, ly, lab, size, weight="bold" if hit else "normal",
                         fill=INK if hit else MUTED, title=gene_tooltip(f))
                last_label_r[f.strand] = lx + tw
    # ruler below the genes
    ry = lane_minus + gh + 20
    step = nice_step(span, 7 if X1 - X0 > 500 else 3)
    svg.line(X0, ry, X1, ry, stroke="#9a9a9a")
    t = math.ceil(w0 / step) * step
    while t <= w1:
        svg.line(x(t), ry, x(t), ry + 4, stroke="#9a9a9a")
        svg.text(x(t), ry + 14, fmt_pos(t, span), 9, anchor="middle", fill=MUTED)
        t += step
    return ry + 20, x, {"plus": lane_plus, "minus": lane_minus, "h": gh}


def window_for(ev: Event, ref: Reference, pad_min: int = 2500) -> tuple[int, int]:
    L = ref.length(ev.seq_id) or (ev.end + pad_min)
    span = ev.end - ev.start + 1
    pad = max(pad_min, int(span * 0.25))
    w0, w1 = ev.start - pad, ev.end + pad
    for h in ev.genes:
        if h.relation in ("coding", "partial") and not h.feature.wraps and h.feature.length < 20000:
            w0, w1 = min(w0, h.feature.start - 300), max(w1, h.feature.end + 300)
    return max(1, w0), min(L, w1)


def _hit_keys(ev: Event) -> set:
    return {h.feature.locus_tag or h.feature.label for h in ev.genes
            if h.relation in ("coding", "whole", "partial", "inside")}


# ------------------------------------------------------------ locus panel
def draw_locus_panel(svg: Svg, ev: Event, ref: Reference, y: float) -> float:
    color = CATEGORY_COLORS.get(ev.category, RED)
    if ev.category == "junction":
        return _draw_junction(svg, ev, ref, y)
    y = genome_strip(svg, ref, ev.seq_id, ev.start, ev.end, y + 8, color) + 6
    if not ref.length(ev.seq_id):
        svg.text(20, y + 14, "Reference sequence not available for this replicon.", 11, fill=MUTED)
        return y + 24
    w0, w1 = window_for(ev, ref)
    top = y
    if ev.category in ("mobile", "insertion") or (ev.type == "INS" and ev.extra.get("inserted", 0) > 6):
        y += 34  # room for the inserted element
    bottom, x, lanes = locus(svg, ref, ev.seq_id, w0, w1, y + 28, hit_keys=_hit_keys(ev))
    y_lo, y_hi = lanes["plus"] - 16, lanes["minus"] + lanes["h"] + 4
    xa, xb = x(ev.start), x(ev.end + 1)
    cat = ev.category
    if cat in ("deletion", "missing") or (ev.type in ("DEL", "SUB") and ev.size > 1):
        fill = "#8c8c8c" if cat == "missing" else RED
        svg.rect(xa, y_lo, max(xb - xa, 2), y_hi - y_lo, fill=fill, opacity=0.18,
                 stroke=fill, dash="4,3", title=ev.sentence)
        lab = ev.change
        svg.text((xa + xb) / 2, y_lo - 2 if cat != "missing" else y_hi + 12, lab, 11, anchor="middle",
                 weight="bold", fill=fill)
    elif cat == "amplification":
        svg.rect(xa, y_lo, max(xb - xa, 2), y_hi - y_lo, fill=color, opacity=0.15, stroke=color)
        svg.text((xa + xb) / 2, y_lo - 3, f"×{ev.extra.get('copies', 2)} copies", 11, anchor="middle",
                 weight="bold", fill=color)
    elif cat == "inversion":
        svg.rect(xa, y_lo, max(xb - xa, 2), y_hi - y_lo, fill=color, opacity=0.15, stroke=color)
        svg.path(f"M{xa:.1f},{y_lo - 4:.1f} Q{(xa + xb) / 2:.1f},{y_lo - 26:.1f} {xb:.1f},{y_lo - 4:.1f}",
                 stroke=color, sw=1.5)
        svg.text((xa + xb) / 2, y_lo - 18, "inverted", 11, anchor="middle", weight="bold", fill=color)
    elif cat == "conversion":
        svg.rect(xa, y_lo, max(xb - xa, 2), y_hi - y_lo, fill=color, opacity=0.18, stroke=color)
        svg.text((xa + xb) / 2, y_lo - 3, "converted", 11, anchor="middle", weight="bold", fill=color)
    elif cat == "mobile" or (cat == "insertion" and ev.type == "JC"):
        _draw_element(svg, ev, x, top + 2, y_lo, y_hi, color)
    elif ev.type == "INS" and ev.extra.get("inserted", 0) > 6:
        xi = x(ev.start + 0.5)
        svg.poly([(xi - 12, top + 26), (xi + 12, top + 26), (xi, y_lo)], fill=RED, opacity=0.8, title=ev.sentence)
        svg.text(xi, top + 20, ev.change, 11, anchor="middle", weight="bold", fill=RED)
        svg.line(xi, y_lo, xi, y_hi, stroke=RED, sw=1.5)
    else:  # point-like
        xi = x(ev.start + (0.5 if ev.type == "INS" else 0.5))
        svg.line(xi, y_lo - 6, xi, y_hi, stroke=RED, sw=2)
        svg.poly([(xi - 6, y_lo - 14), (xi + 6, y_lo - 14), (xi, y_lo - 5)], fill=RED, title=ev.sentence)
        tw = text_w(ev.change, 11)
        tx = min(max(xi, 20 + tw / 2), W - 20 - tw / 2)
        svg.text(tx, y_lo - 18, ev.change, 11, anchor="middle", weight="bold", fill=RED)
    return bottom + 4


def _draw_element(svg: Svg, ev: Event, x, top, y_lo, y_hi, color):
    xi = x(ev.start + 0.5)
    name = ev.extra.get("element", "element")
    elen = ev.extra.get("element_length") or 0
    strand = ev.extra.get("element_strand", 1)
    ew = 150
    ex0 = min(max(xi - ew / 2, 20), W - 20 - ew)
    ey = top + 6
    _gene_shape(svg, ex0, ex0 + ew, ey, 16, strand, False, False, "#f6c445", "#8a5c00",
                f"{name}" + (f", {elen:,} bp" if elen else "") + f" ({'+' if strand > 0 else '−'} orientation)", 1.4)
    label = f"{name}" + (f" ({fmt_bp(elen)})" if elen else "")
    svg.text(ex0 + ew + 6, ey + 12, label, 11, weight="bold", fill="#8a5c00")
    dup = ev.extra.get("duplication") or 0
    if dup:
        svg.text(ex0 - 6, ey + 12, f"{dup}-bp target duplication", 10, anchor="end", fill=MUTED)
    svg.line(ex0, ey + 16, xi, y_lo, stroke="#8a5c00", dash="3,2")
    svg.line(ex0 + ew, ey + 16, xi, y_lo, stroke="#8a5c00", dash="3,2")
    svg.line(xi, y_lo, xi, y_hi, stroke=RED, sw=2)


def _draw_junction(svg: Svg, ev: Event, ref: Reference, y: float) -> float:
    s1, s2 = ev.extra["side1"], ev.extra["side2"]
    half = (W - 60) / 2
    boxes = [(20, 20 + half, s1), (40 + half, W - 20, s2)]
    y0 = y + 44
    bottoms, xs = [], []
    for X0, X1, s in boxes:
        L = ref.length(s["seq_id"])
        p = s["pos"]
        w0, w1 = max(1, p - 2000), min(L or p + 2000, p + 2000)
        svg.text(X0, y + 14, f"{s['seq_id']}:{p:,}" + (f"  ({s['gene_name']})" if s["gene_name"] else ""), 11,
                 weight="bold")
        if not L:
            bottoms.append(y0 + 30)
            xs.append((X0 + X1) / 2)
            continue
        hits = {f.locus_tag or f.label for f in ref.features_in(s["seq_id"], p, p)}
        b, x, lanes = locus(svg, ref, s["seq_id"], w0, w1, y0, X0, X1, hit_keys=hits)
        xp = x(p + (0.5 if s["strand"] < 0 else -0.5) + 0.5)
        y_lo, y_hi = lanes["plus"] - 16, lanes["minus"] + lanes["h"] + 4
        # shade the part of the reference that is kept on this side of the junction
        if s["strand"] > 0:
            svg.rect(xp, y_lo, X1 - xp, y_hi - y_lo, fill=CATEGORY_COLORS["junction"], opacity=0.07)
        else:
            svg.rect(X0, y_lo, xp - X0, y_hi - y_lo, fill=CATEGORY_COLORS["junction"], opacity=0.07)
        svg.line(xp, y_lo - 8, xp, y_hi, stroke=CATEGORY_COLORS["junction"], sw=2)
        bottoms.append(b)
        xs.append(xp)
    jy = y0 + 2
    svg.path(f"M{xs[0]:.1f},{jy:.1f} C{xs[0]:.1f},{y0 - 26:.1f} {xs[1]:.1f},{y0 - 26:.1f} {xs[1]:.1f},{jy:.1f}",
             stroke=CATEGORY_COLORS["junction"], sw=2, dash="6,3")
    svg.text((xs[0] + xs[1]) / 2, y0 - 22, "joined in this sample", 10, anchor="middle",
             fill=CATEGORY_COLORS["junction"], weight="bold")
    return max(bottoms) + 4


# ----------------------------------------------------------- protein panel
def draw_protein(svg: Svg, h: GeneHit, ref: Reference, y: float) -> float:
    f, pc = h.feature, h.protein
    ref_len = pc.ref_len or len(ref.protein(f))
    if ref_len <= 0:
        return y
    new_len = pc.new_len if pc.new_len is not None else ref_len
    axis_len = max(ref_len, new_len if pc.kind in ("frameshift", "stop_lost") else 0)
    X0, X1 = 20, W - 20
    head = " · ".join(x for x in (f.name or f.locus_tag, f.product, f"{ref_len:,} aa") if x)
    svg.text(X0, y + 12, "Protein: " + head, 11, weight="bold")
    svg.text(X1, y + 12, pc.detail if len(pc.detail) < 90 else pc.detail[:88] + "…", 10, anchor="end",
             fill=MUTED, title=pc.detail)
    by = y + 40
    bh = 14

    def x(aa: float) -> float:
        return X0 + (aa - 0.5) / axis_len * (X1 - X0)

    base_fill, base_stroke = "#c7d7ee", "#5b7fb0"
    faded = dict(fill="#ffffff", stroke="#a0a0a0", dash="3,2")
    k = pc.kind
    a = pc.aa_start or 1
    if k in ("deleted", "start_lost"):
        svg.rect(x(1), by, x(ref_len + 1) - x(1), bh, title=pc.detail, **faded)
        svg.text((x(1) + x(ref_len + 1)) / 2, by + 11, "not made" if k == "start_lost" else "gene deleted", 11,
                 anchor="middle", weight="bold", fill=RED)
    elif k in ("nonsense", "interrupted", "partial_deletion") or (k == "frameshift"):
        keep = max(a - 1, 0) if k != "nonsense" else (pc.new_len or 0)
        if k == "interrupted":
            keep = pc.new_len or max(a - 1, 0)  # residues kept before the insertion
        svg.rect(x(1), by, x(keep + 1) - x(1), bh, fill=base_fill, stroke=base_stroke,
                 title=f"kept: amino acids 1–{keep}")
        svg.rect(x(keep + 1), by, x(ref_len + 1) - x(keep + 1), bh, title=f"lost: {keep + 1}–{ref_len}", **faded)
        if k in ("frameshift", "partial_deletion") and pc.new_len and pc.new_len > keep:
            svg.rect(x(keep + 1), by + 3, x(pc.new_len + 1) - x(keep + 1), bh - 6, fill=RED, opacity=0.45,
                     title=f"new, out-of-frame sequence: {pc.new_len - keep} aa")
            end = pc.new_len
        else:
            end = keep
        xe = x(end + 1)
        svg.poly(_octagon(xe, by + bh / 2, 6), fill=RED, title="stop")
        label = {"interrupted": f"insertion after aa {keep}", "nonsense": f"stop at aa {keep + 1}",
                 "frameshift": f"frameshift at aa {a}", "partial_deletion": f"changed from aa {a}"}[k]
        xm = x(keep + 0.5) if k == "interrupted" else x(a)
        svg.line(xm, by - 4, xm, by - 12, stroke=RED, sw=1.5)
        svg.text(min(max(xm, 80), X1 - 80), by - 15, label, 10, anchor="middle", weight="bold", fill=RED)
        svg.text(x(ref_len + 1) - 2, by - 4, "lost", 9, anchor="end", fill=MUTED)
    elif k == "inframe_deletion":
        b = pc.aa_end or a
        svg.rect(x(1), by, x(ref_len + 1) - x(1), bh, fill=base_fill, stroke=base_stroke)
        svg.rect(x(a), by - 2, max(x(b + 1) - x(a), 3), bh + 4, fill="white", stroke=RED, dash="2,2",
                 title=pc.detail)
        svg.text(x(a), by - 6, pc.label, 10, anchor="middle", weight="bold", fill=RED)
    elif k == "stop_lost":
        svg.rect(x(1), by, x(ref_len + 1) - x(1), bh, fill=base_fill, stroke=base_stroke)
        svg.rect(x(ref_len + 1), by + 3, x(new_len + 1) - x(ref_len + 1), bh - 6, fill=RED, opacity=0.45,
                 title=pc.detail)
        svg.text(x(ref_len + 1), by - 6, "stop lost", 10, anchor="middle", weight="bold", fill=RED)
    else:  # missense, synonymous, inframe_insertion, amplified, inverted
        svg.rect(x(1), by, x(ref_len + 1) - x(1), bh, fill=base_fill, stroke=base_stroke,
                 title=f"{f.label}: {ref_len} aa")
        if pc.aa_start:
            xm = x(a)
            col = MUTED if k == "synonymous" else RED
            svg.line(xm, by, xm, by - 14, stroke=col, sw=1.5)
            if k == "inframe_insertion":
                svg.poly([(xm - 6, by - 20), (xm + 6, by - 20), (xm, by - 8)], fill=col, title=pc.detail)
            else:
                svg.circle(xm, by - 17, 5, fill=col, title=pc.detail)
            lab = pc.label if k != "synonymous" else f"{pc.label or 'silent'} (silent)"
            tx = min(max(xm, 20 + text_w(lab, 10) / 2), X1 - text_w(lab, 10) / 2)
            svg.text(tx, by - 25, lab, 10, anchor="middle", weight="bold", fill=col)
        elif k == "amplified":
            svg.text(x(ref_len / 2), by + 11, pc.detail, 10, anchor="middle", weight="bold", fill=INK)
    ay = by + bh
    if h.domains:
        ay = _domain_track(svg, h, x, ref_len, by + bh + 6)
    elif h.domain_status in ("error", "pending"):
        svg.text(X1, by + bh + 26, "protein features: InterPro " + ("still running" if h.domain_status == "pending"
                 else "lookup failed"), 9, anchor="end", fill=MUTED, italic=True)
    hemes = h.hemes if h.hemes is not None and h.hemes.motifs else None
    if hemes:
        ay = _heme_track(svg, h, x, ref_len, ay + 6)
    # axis
    step = nice_step(axis_len, 8)
    t = step
    while t <= axis_len:
        svg.line(x(t), ay, x(t), ay + 3, stroke="#9a9a9a")
        svg.text(x(t), ay + 13, f"{t:,.0f}", 9, anchor="middle", fill=MUTED)
        t += step
    svg.text(x(1), ay + 13, "1", 9, anchor="middle", fill=MUTED)
    if h.domains or hemes:
        bits = []
        if h.families:
            bits.append(f"Family: {h.families[0]}.")
        if h.domains:
            bits.append(f"Protein features from {', '.join(sorted({f.source for f in h.domains}))}.")
        if hemes:
            bits.append("Heme motifs found by breseqy (solid = CXXCH, dashed = other spacings).")
        svg.text(X0, ay + 28, " ".join(bits) + " Hover for details.", 9, fill="#9a9a9a")
        return ay + 34
    return ay + 22


DOMAIN_PALETTE = ["#4e79a7", "#59a14f", "#b07aa1", "#76b7b2", "#9c755f", "#edc948", "#e15759", "#bab0ac",
                  "#86bcb6", "#d37295"]
SIGNAL_COLOR = "#f28e2b"
TM_COLOR = "#3d3d3d"
SITE_COLOR = "#c0392b"


def _feature_tip(f) -> str:
    ids = " · ".join(x for x in (f"{f.source} {f.accession}".strip(), f"InterPro {f.entry}" if f.entry else "") if x)
    desc = f.description if f.description and f.description != f.name else ""
    return f"{f.name}" + (f"\n{desc}" if desc else "") + f"\nresidues {f.start}–{f.end}" + (f"\n{ids}" if ids else "")


def _domain_track(svg: Svg, h: GeneHit, x, ref_len: int, ty: float) -> float:
    """Domains / signal peptide / TM helices / sites under the protein bar."""
    th = 12
    svg.line(x(1), ty + th / 2, x(ref_len + 1), ty + th / 2, stroke="#c8c8c8", sw=1)
    colors: dict[str, str] = {}
    for f in h.domains:
        a, b = max(1, f.start), min(ref_len, f.end)
        if b < a:
            continue
        xa, xb = x(a), x(b + 1)
        tip = _feature_tip(f)
        if f.kind in ("domain", "repeat"):
            key = f.entry or f.accession or f.name
            col = colors.setdefault(key, DOMAIN_PALETTE[len(colors) % len(DOMAIN_PALETTE)])
            svg.rect(xa, ty, max(xb - xa, 2), th, fill=col, stroke="white", sw=0.5, rx=3, title=tip, opacity=0.9)
            lab = f.name
            if text_w(lab, 8.5) < xb - xa - 4:
                svg.text((xa + xb) / 2, ty + 9, lab, 8.5, anchor="middle", fill="white", weight="bold", title=tip)
        elif f.kind == "signal":
            svg.rect(xa, ty, max(xb - xa, 2), th, fill=SIGNAL_COLOR, stroke="white", sw=0.5, rx=2, title=tip)
            if xb - xa > 16:
                svg.text((xa + xb) / 2, ty + 9, "SP", 8.5, anchor="middle", fill="white", weight="bold", title=tip)
        elif f.kind == "tm":
            svg.rect(xa, ty - 2, max(xb - xa, 2.5), th + 4, fill=TM_COLOR, title=tip)
        elif f.kind == "site":
            xm = (xa + xb) / 2
            svg.poly([(xm - 4, ty + th + 7), (xm + 4, ty + th + 7), (xm, ty + th + 1)], fill=SITE_COLOR, title=tip)
        elif f.kind == "disorder":
            svg.line(xa, ty + th + 3, xb, ty + th + 3, stroke="#9a9a9a", sw=2, dash="2,2")
            svg.rect(xa, ty + th, xb - xa, 6, fill="#ffffff", opacity=0.01, title=tip)
        elif f.kind == "coil":
            svg.line(xa, ty + th + 3, xb, ty + th + 3, stroke="#8e44ad", sw=2)
            svg.rect(xa, ty + th, xb - xa, 6, fill="#ffffff", opacity=0.01, title=tip)
    pc = h.protein
    _fade_lost(svg, pc, x, ref_len, ty, th)
    if pc.aa_start and pc.kind in ("missense", "synonymous", "inframe_insertion"):
        xm = x(pc.aa_start)
        svg.line(xm, ty - 6, xm, ty + th + 2, stroke=RED if pc.kind != "synonymous" else MUTED, sw=1, dash="2,2")
    return ty + th + 10


def _fade_lost(svg: Svg, pc, x, ref_len: int, ty: float, th: float) -> None:
    """Pale veil over the part of a feature track that the mutation removes."""
    lost_from = None
    if pc.kind in ("deleted", "start_lost"):
        lost_from = 1
    elif pc.kind in ("nonsense", "interrupted"):
        lost_from = (pc.new_len or 0) + 1
    elif pc.kind in ("frameshift", "partial_deletion"):
        lost_from = pc.aa_start or 1
    if lost_from and lost_from <= ref_len:
        svg.rect(x(lost_from), ty - 3, x(ref_len + 1) - x(lost_from), th + 12, fill="#ffffff", opacity=0.72)
    if pc.kind == "inframe_deletion" and pc.aa_start:
        svg.rect(x(pc.aa_start), ty - 3, x((pc.aa_end or pc.aa_start) + 1) - x(pc.aa_start), th + 12,
                 fill="#ffffff", opacity=0.72)


HEME_COLOR = "#a8432a"
HEME_FILL = "#f7e2da"


def _heme_track(svg: Svg, h: GeneHit, x, ref_len: int, ty: float) -> float:
    """Multiheme domains as boxes, with a tick at every heme-binding motif."""
    scan, pc = h.hemes, h.protein
    th = 12
    svg.line(x(1), ty + th / 2, x(ref_len + 1), ty + th / 2, stroke="#e0d0ca", sw=1)
    n = len(scan.motifs)
    for c in scan.clusters:
        if not c.multiheme:
            continue
        xa, xb = x(c.start), x(c.end + 1)
        kinds = sorted({m.kind for m in c.motifs} - {"CXXCH"})
        tip = (f"multiheme cytochrome domain: {len(c.motifs)} heme-binding motifs\nresidues {c.start}–{c.end}"
               + (f"\nincludes {', '.join(kinds)}" if kinds else "") + "\nfound by breseqy (hemehunter rules)")
        svg.rect(xa, ty, max(xb - xa, 3), th, fill=HEME_FILL, stroke=HEME_COLOR, sw=0.8, rx=3, title=tip)
        lab = f"multiheme ({len(c.motifs)} hemes)"
        if text_w(lab, 8.5) < xb - xa - 6:
            svg.text((xa + xb) / 2, ty + 9, lab, 8.5, anchor="middle", fill=HEME_COLOR, weight="bold", title=tip)
        elif xb + 4 + text_w(lab, 8.5) < x(ref_len + 1):
            svg.text(xb + 4, ty + 9, lab, 8.5, fill=HEME_COLOR, weight="bold", title=tip)
    for m in scan.motifs:
        xm = (x(m.start) + x(m.end + 1)) / 2
        tip = (f"heme motif {scan.number(m)} of {n}: {m.kind}\n{m.seq}, residues {m.start}–{m.end}"
               + ("" if scan.multiheme else "\npossible heme-binding site (not part of a multiheme domain)"))
        svg.line(xm, ty - 3, xm, ty + th + 3, stroke=HEME_COLOR, sw=1.4, dash=None if m.canonical else "2,1.5")
        svg.rect(xm - 3, ty - 3, 6, th + 6, fill="#ffffff", opacity=0.01, title=tip)
    if not scan.multiheme:
        lab = f"{n} heme motif{'s' if n != 1 else ''}"
        svg.text(x(ref_len + 1), ty + 9, lab, 8.5, anchor="end", fill=MUTED)
    _fade_lost(svg, pc, x, ref_len, ty, th)
    if pc.aa_start and pc.kind in ("missense", "synonymous", "inframe_insertion"):
        xm = x(pc.aa_start)
        svg.line(xm, ty - 6, xm, ty + th + 2, stroke=RED if pc.kind != "synonymous" else MUTED, sw=1, dash="2,2")
    return ty + th + 10


def _octagon(cx, cy, r):
    return [(cx + r * math.cos(math.pi / 8 + i * math.pi / 4), cy + r * math.sin(math.pi / 8 + i * math.pi / 4))
            for i in range(8)]


# ------------------------------------------------------------ composition
def wrap(s: str, width_px: float, size: float) -> list[str]:
    return textwrap.wrap(s, max(20, int(width_px / (size * CHAR_W))))


def event_svg(ev: Event, ref: Reference, header: bool = False, max_proteins: int = 3) -> str:
    svg = Svg()
    y = 0.0
    if header:
        sev = SEVERITY_COLORS.get(ev.severity, MUTED)
        svg.rect(0, 0, 6, 10_000, fill=CATEGORY_COLORS.get(ev.category, MUTED))
        svg.text(20, 26, ev.title, 17, weight="bold")
        svg.text(W - 20, 26, f"{ev.category_label} · {ev.seq_id}:{ev.start:,}", 11, anchor="end", fill=sev)
        y = 34
        for line in wrap(ev.sentence, W - 40, 12):
            y += 16
            svg.text(20, y, line, 12, fill=INK)
        y += 8
    y = draw_locus_panel(svg, ev, ref, y)
    if ev.extra.get("construct") is not None:
        y = draw_construct(svg, ev.extra["construct"], y + 6)
    shown = 0
    for h in ev.genes:
        if h.protein and h.feature.is_coding and shown < max_proteins:
            if h.protein.kind == "amplified":
                continue
            y = draw_protein(svg, h, ref, y + 4)
            shown += 1
    if header:
        y += 6
        svg.text(20, y + 10, "Made with breseqy from breseq output", 9, fill="#9a9a9a")
        y += 16
    svg.h = y + 8
    return svg.render()


def overview_svg(events: list[Event], ref: Reference, seq_ids: list[str]) -> str:
    """One bar per replicon with a clickable tick per event."""
    svg = Svg()
    y = 10.0
    X0, X1 = 170, W - 20
    for sid in seq_ids:
        L = ref.length(sid) or max([e.end for e in events if e.seq_id == sid] + [1])
        svg.text(20, y + 22, sid, 12, weight="bold")
        svg.text(X0 - 8, y + 22, fmt_bp(L), 10, anchor="end", fill=MUTED)
        svg.rect(X0, y + 14, X1 - X0, 10, fill="#ececec", stroke="#c8c8c8", rx=5)
        step = nice_step(L, 10)
        t = step
        while t < L:
            xx = X0 + t / L * (X1 - X0)
            svg.line(xx, y + 24, xx, y + 28, stroke="#b0b0b0")
            svg.text(xx, y + 38, fmt_pos(t, L), 9, anchor="middle", fill=MUTED)
            t += step
        lanes: list[float] = []
        for e in [e for e in events if e.seq_id == sid]:
            xa = X0 + (e.start - 1) / L * (X1 - X0)
            xb = max(X0 + e.end / L * (X1 - X0), xa + 3)
            lane = next((i for i, r in enumerate(lanes) if xa > r + 2), len(lanes))
            if lane == len(lanes):
                lanes.append(0)
            lanes[lane] = xb
            col = CATEGORY_COLORS.get(e.category, RED)
            svg.link_open(f"#card-{e.key}")
            svg.rect(xa, y + 2 - lane * 7 if lane < 2 else y + 42 + (lane - 2) * 7, xb - xa, 6, fill=col,
                     title=f"{e.title}\n{e.seq_id}:{e.start:,}")
            svg.link_close()
        y += 50 + max(0, len(lanes) - 2) * 7
    svg.h = y + 4
    return svg.render()


# ------------------------------------------------------- inserted-DNA panel
EFFECT_COLORS = {"up": "#1e8449", "down": "#c0392b", "possible": "#d68910", "info": "#7f8c8d"}
EFFECT_MARK = {"up": "▲ may increase", "down": "▼ may reduce", "possible": "● possible", "info": "ℹ"}
PROMOTER = "#1e8449"
TERMINATOR = "#7d3c98"
SHOW_FLANK = 2000


def draw_construct(svg: Svg, c, y: float) -> float:
    """Left flank | inserted DNA | right flank, each on its own scale."""
    ins = c.part("insert")
    zones = [  # (construct from, to, x0, x1)
        (max(0, ins.a - SHOW_FLANK), ins.a - 1, 20, 300),
        (ins.a, ins.b, 330, 630),
        (ins.b + 1, min(len(c.seq) - 1, ins.b + SHOW_FLANK), 660, W - 20),
    ]

    def zx(pos: float) -> float:
        for a, b, x0, x1 in zones:
            if a <= pos <= b + 1:
                return x0 + (pos - a) / max(b + 1 - a, 1) * (x1 - x0)
        return zones[0][2] if pos < zones[0][0] else zones[-1][3]

    ilen = ins.b - ins.a + 1
    svg.text(20, y + 14, f"Inside the inserted DNA: {c.name} ({ilen:,} bp)", 12, weight="bold")
    svg.text(W - 20, y + 14, "in the new location, left to right", 10, anchor="end", fill=MUTED)
    top = y + 28
    lane_p, lane_m, gh = top + 34, top + 62, 16
    mid = (lane_p + gh + lane_m) / 2
    # backgrounds and DNA line
    svg.rect(zones[1][2] - 6, top + 4, zones[1][3] - zones[1][2] + 12, lane_m + gh + 26 - top, fill="#fdf1dc",
             stroke="#d9a441", rx=6, title=f"{c.name}: {ilen:,} bp inserted")
    svg.text((zones[1][2] + zones[1][3]) / 2, top + 16, c.name, 11, anchor="middle", weight="bold", fill="#8a5c00")
    svg.text(zones[0][2], top + 16, "left flank (target)", 10, fill=MUTED)
    svg.text(zones[2][3], top + 16, "right flank (target)", 10, anchor="end", fill=MUTED)
    for a, b, x0, x1 in zones:
        svg.line(x0, mid, x1, mid, stroke="#b5b5b5")
    svg.line(zones[0][3], mid, zones[1][2], mid, stroke="#b5b5b5", dash="2,2")
    svg.line(zones[1][3], mid, zones[2][2], mid, stroke="#b5b5b5", dash="2,2")
    # genes
    last_r: dict = {}
    for f in sorted(c.features, key=lambda f: f.a):
        za = next(z for z in zones if (f.role == "left" and z is zones[0]) or (f.role == "insert" and z is zones[1])
                  or (f.role == "right" and z is zones[2]))
        a, b = max(f.a, za[0]), min(f.b, za[1])
        if b < a:
            continue
        x1, x2 = zx(a), zx(b + 1)
        if x2 - x1 < 0.8:
            continue
        lane = lane_p if f.strand > 0 else lane_m
        cat = "mobile" if f.role == "insert" and f.category in ("cds", "orf", "other") else (
            "cds" if f.category == "orf" else f.category)
        nf, ns, hf, hs = GENE_COLORS.get(cat, GENE_COLORS["other"])
        hit = f.role != "insert" and f.truncated and f.feature is not None and (f.a == ins.b + 1 or f.b == ins.a - 1)
        tip = f"{f.label}\n{f.product}\n{'→' if f.strand > 0 else '←'} in the new arrangement" + (
            "\n(partial)" if f.truncated else "")
        _gene_shape(svg, x1, x2, lane, gh, f.strand, a > f.a if f.strand < 0 else False,
                    b < f.b if f.strand > 0 else False,
                    hf if (hit or f.role == "insert") else nf, hs if (hit or f.role == "insert") else ns, tip,
                    sw=1.3 if hit else 1)
        lab = f.label
        tw = text_w(lab, 9.5)
        lx = min(max((x1 + x2) / 2 - tw / 2, 20), W - 20 - tw)
        key = (f.strand, f.role)
        if lx > last_r.get(f.strand, -1e9) + 3 and tw < (x2 - x1) * 3 + 30:
            svg.text(lx, lane - 3 if f.strand > 0 else lane + gh + 11, lab, 9.5,
                     weight="bold" if (hit or f.role == "insert") else "normal",
                     fill=INK if (hit or f.role == "insert") else MUTED, title=tip)
            last_r[f.strand] = lx + tw
    # promoters and terminators
    for s in c.signals:
        xs = zx(s.pos)
        if s.kind == "promoter":
            yb = lane_p - 14 if s.strand > 0 else lane_m + gh + 14
            yt = yb - 10 if s.strand > 0 else yb + 10
            svg.path(f"M{xs:.1f},{mid:.1f} L{xs:.1f},{yt:.1f} L{xs + 12 * s.strand:.1f},{yt:.1f}",
                     stroke=PROMOTER, sw=2)
            svg.poly([(xs + 12 * s.strand, yt - 4), (xs + 18 * s.strand, yt), (xs + 12 * s.strand, yt + 4)],
                     fill=PROMOTER, title=f"predicted promoter ({'→' if s.strand > 0 else '←'}): {s.text}")
        else:
            yb = lane_p - 4 if s.strand > 0 else lane_m + gh + 4
            yt = yb - 12 if s.strand > 0 else yb + 12
            svg.line(xs, mid, xs, yt, stroke=TERMINATOR, sw=1.5)
            svg.circle(xs, yt, 3.5, fill=TERMINATOR, stroke="white",
                       title=f"predicted terminator ({'→' if s.strand > 0 else '←'}): {s.text}")
    # finding arrows
    for f in c.findings:
        if f.target is None:
            continue
        col = EFFECT_COLORS[f.effect]
        xt = zx(f.target)
        if f.source is None:
            if f.effect != "down":
                continue
            yy = lane_p - 22 if f.strand > 0 else lane_m + gh + 22
            svg.text(xt, yy + 4, "✕", 13, anchor="middle", weight="bold", fill=col, title=f.text)
            continue
        xs = zx(f.source)
        yb = top + 26 if f.strand > 0 else lane_m + gh + 26
        bend = -14 if f.strand > 0 else 14
        svg.path(f"M{xs:.1f},{yb:.1f} Q{(xs + xt) / 2:.1f},{yb + bend:.1f} {xt:.1f},{yb:.1f}",
                 stroke=col, sw=2, dash=None if f.effect == "up" else "5,3")
        dirx = 1 if xt >= xs else -1
        svg.poly([(xt, yb), (xt - 7 * dirx, yb - 4), (xt - 7 * dirx, yb + 4)], fill=col, title=f.text)
    # scale bars
    yy = lane_m + gh + 34
    for a, b, x0, x1 in zones:
        span = b + 1 - a
        if span <= 0:
            continue
        step = nice_step(span, 2)
        px = step / span * (x1 - x0)
        svg.line(x0, yy, x0 + px, yy, stroke="#9a9a9a", sw=1.5)
        svg.text(x0 + px + 4, yy + 3, f"{step:,.0f} bp", 9, fill=MUTED)
    y = yy + 12
    # findings text
    for f in c.findings:
        mark = EFFECT_MARK[f.effect]
        lines = wrap(f.text, W - 60, 11)
        for i, line in enumerate(lines):
            y += 15
            if i == 0:
                svg.text(20, y, mark.split(" ")[0], 11, weight="bold", fill=EFFECT_COLORS[f.effect])
            svg.text(36, y, line, 11, fill=INK if f.effect != "info" else MUTED)
        y += 3
    svg.text(20, y + 16, "Promoters/terminators are sequence-based predictions; treat as hypotheses to test "
                         "(e.g. RT-qPCR of the neighbouring genes).", 9, fill="#9a9a9a", italic=True)
    return y + 24
