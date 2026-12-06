#!/usr/bin/env python3
"""
Generate assets/readme/regime_curves.svg.

The figure shows, for five cases of the scan, the exact curve

    kappa  ->  log E[M^kappa] = kappa * log(a) - log(2^(kappa+1) - 1)

for M = a * 2^-K with K ~ Geom(1/2) on {1,2,...} (a = r for the raw gauge,
a = r/2 for the SSI gauge). The Kesten-Goldie exponent kappa* is where a curve
returns to 0, i.e. E[M^kappa] = 1. No simulated data: every point is the closed
form above, and the three roots are checked against scan_results.csv before the
file is written.

Usage (from the repository root):  python assets/readme/make_regime_curves.py
Standard library only.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent

# (csv label, short label, regime, a, colour) -- colours: dark-surface categorical
# slots 1-5 of the dataviz reference palette, in fixed order.
CASES = [
    ("canonical Collatz, SSI gauge", "3x+1 · SSI gauge", "pinned", 1.5, "#338ced"),
    ("5x+1, SSI gauge", "5x+1 · SSI gauge", "intermittent", 2.5, "#e76624"),
    ("canonical Collatz, raw gauge", "3x+1 · raw gauge", "critical", 3.0, "#00a888"),
    ("7x+1, SSI gauge", "7x+1 · SSI gauge", "intermittent", 3.5, "#d28e05"),
    ("5x+1, raw gauge", "5x+1 · raw gauge", "explosive", 5.0, "#e24d8b"),
]
SURFACE, INK, INK2, GRID, AXIS = "#191919", "#efefef", "#9c9c9c", "#303030", "#474747"

W, H = 880, 500
L, R, T, B = 70, 30, 64, 150          # plot margins
X0, X1 = 0.0, 3.2                      # kappa range
Y0, Y1 = -1.0, 0.6                     # log E[M^kappa] range


def log_moment(a: float, k: float) -> float:
    return k * math.log(a) - math.log(2.0 ** (k + 1.0) - 1.0)


def root(a: float):
    """Positive root of log_moment(a, .) = 0, or None (same criterion as the scanner)."""
    if a / 2.0 <= 1.0 or math.log(a) - 2.0 * math.log(2.0) >= 0.0:
        return None
    lo, hi = 1e-9, 1.0
    while log_moment(a, hi) < 0.0:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if log_moment(a, mid) < 0.0 else (lo, mid)
    return 0.5 * (lo + hi)


def csv_kappa() -> dict:
    out = {}
    pat = re.compile(r"^(.*),(\d+),(\d+),(ssi|raw),(rboi|synthetic),([^,]*),([^,]*),([^,]*),")
    for line in (REPO / "scan_results.csv").read_text().splitlines()[1:]:
        m = pat.match(line)
        if m:
            out[m.group(1)] = m.group(8)
    return out


def sx(k: float) -> float:
    return L + (k - X0) / (X1 - X0) * (W - L - R)


def sy(v: float) -> float:
    return T + (Y1 - v) / (Y1 - Y0) * (H - T - B)


def main() -> None:
    stated = csv_kappa()
    roots = {}
    for label, _, _, a, _ in CASES:
        k = root(a)
        s = stated[label]
        if k is None:
            assert s == "", (label, s)
        else:
            assert abs(k - float(s)) <= 5e-5, (label, k, s)
        roots[label] = k

    o: list[str] = []
    o.append(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
             'role="img" aria-labelledby="t d" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,Helvetica,Arial,sans-serif">')
    o.append('<title id="t">Where each case crosses E[M^kappa] = 1</title>')
    o.append('<desc id="d">Exact curves of log E[M^kappa] against kappa for five cases. '
             '5x+1 SSI returns to zero at kappa* = 2.7635, 3x+1 raw at 1.0000, 7x+1 SSI at 0.3429. '
             '3x+1 SSI stays below zero (pinned) and 5x+1 raw stays above zero (explosive).</desc>')
    o.append('<style>'
             '.c{fill:none;stroke-width:2;stroke-linecap:round;stroke-linejoin:round}'
             '.p{animation:pulse 2.6s ease-in-out infinite;transform-box:fill-box;transform-origin:center}'
             '@keyframes pulse{0%,100%{opacity:.75;transform:scale(1)}50%{opacity:.1;transform:scale(2.1)}}'
             '@media (prefers-reduced-motion:reduce){.p{animation:none;opacity:.35}}'
             '</style>')
    o.append(f'<rect width="{W}" height="{H}" rx="14" fill="{SURFACE}"/>')
    o.append(f'<text x="{L}" y="30" fill="{INK}" font-size="17" font-weight="600">'
             'Where does E[M^κ] return to 1?</text>')
    o.append(f'<text x="{L}" y="50" fill="{INK2}" font-size="12.5">'
             'Exact curves for M = a·2^−K, K ~ Geom(1/2). The crossing point is the tail exponent κ*.</text>')

    # grid + axes
    for v in (-1.0, -0.5, 0.5):
        o.append(f'<line x1="{L}" x2="{W - R}" y1="{sy(v):.1f}" y2="{sy(v):.1f}" stroke="{GRID}" stroke-width="1"/>')
    for v in (-1.0, -0.5, 0.0, 0.5):
        o.append(f'<text x="{L - 10}" y="{sy(v) + 4:.1f}" fill="{INK2}" font-size="12" text-anchor="end">{v:g}</text>')
    for k in (0, 1, 2, 3):
        o.append(f'<text x="{sx(k):.1f}" y="{H - B + 20}" fill="{INK2}" font-size="12" text-anchor="middle">{k}</text>')
    o.append(f'<line x1="{L}" x2="{W - R}" y1="{sy(0):.1f}" y2="{sy(0):.1f}" stroke="{INK2}" stroke-width="1.2" stroke-dasharray="5 4"/>')
    o.append(f'<text x="{sx(1.95):.1f}" y="{sy(0) - 8:.1f}" fill="{INK}" font-size="12.5" text-anchor="middle">E[M^κ] = 1</text>')
    o.append(f'<line x1="{L}" x2="{L}" y1="{T}" y2="{H - B}" stroke="{AXIS}" stroke-width="1"/>')
    o.append(f'<text x="{(L + W - R) / 2:.1f}" y="{H - B + 40}" fill="{INK2}" font-size="12.5" text-anchor="middle">κ</text>')
    o.append(f'<text transform="translate(20 {(T + H - B) / 2:.1f}) rotate(-90)" fill="{INK2}" font-size="12.5" '
             'text-anchor="middle">log E[M^κ]</text>')

    # curves (clipped to the plot)
    o.append(f'<clipPath id="plot"><rect x="{L}" y="{T}" width="{W - L - R}" height="{H - T - B}"/></clipPath>')
    o.append('<g clip-path="url(#plot)">')
    n = 160
    for i, (label, short, regime, a, col) in enumerate(CASES):
        pts = []
        for j in range(n + 1):
            k = X0 + (X1 - X0) * j / n
            v = max(min(log_moment(a, k), Y1 + 0.3), Y0 - 0.3)
            pts.append(f"{sx(k):.1f},{sy(v):.1f}")
        o.append(f'<polyline class="c" stroke="{col}" points="{" ".join(pts)}"/>')
    o.append('</g>')

    # roots: surface ring + marker + pulse, value label in text ink
    label_dy = {"5x+1, SSI gauge": -14, "canonical Collatz, raw gauge": -14, "7x+1, SSI gauge": 32}
    for label, short, regime, a, col in CASES:
        k = roots[label]
        if k is None:
            continue
        x, y = sx(k), sy(0.0)
        o.append(f'<circle class="p" cx="{x:.1f}" cy="{y:.1f}" r="7" fill="{col}"/>')
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{col}" stroke="{SURFACE}" stroke-width="2"/>')
        o.append(f'<text x="{x:.1f}" y="{y + label_dy[label]:.1f}" fill="{INK}" font-size="12.5" font-weight="600" '
                 f'text-anchor="middle">κ* = {k:.4f}</text>')

    # direct labels for the two curves with no crossing
    o.append(f'<text x="{sx(0.62):.1f}" y="{sy(0.47):.1f}" fill="{INK}" font-size="12.5">above 1 for every κ &gt; 0</text>')
    o.append(f'<text x="{sx(1.42):.1f}" y="{sy(-0.86):.1f}" fill="{INK}" font-size="12.5">below 1 for every κ &gt; 0</text>')

    # legend: swatch + case + regime + exponent (identity never by colour alone)
    lx, ly = L, H - B + 66
    colw = (W - L - R) / 2
    for i, (label, short, regime, a, col) in enumerate(CASES):
        x = lx + (i % 2) * colw
        y = ly + (i // 2) * 26
        k = roots[label]
        tail = f"κ* = {k:.4f}" if k is not None else "no positive root"
        o.append(f'<line x1="{x:.1f}" x2="{x + 22:.1f}" y1="{y - 4:.1f}" y2="{y - 4:.1f}" stroke="{col}" stroke-width="3" stroke-linecap="round"/>')
        o.append(f'<text x="{x + 30:.1f}" y="{y:.1f}" fill="{INK}" font-size="12.5">{short} '
                 f'<tspan fill="{INK2}">· a = {a:g} · {regime} · {tail}</tspan></text>')
    o.append('</svg>')
    out = HERE / "regime_curves.svg"
    out.write_text("\n".join(o) + "\n", encoding="utf-8")
    print(f"wrote {out.relative_to(REPO)}; roots: "
          + ", ".join(f"a={a:g}: {('none' if roots[l] is None else format(roots[l], '.4f'))}" for l, _, _, a, _ in CASES))


if __name__ == "__main__":
    main()
