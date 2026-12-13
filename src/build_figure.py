# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT

"""
Generate the parameter figure for the web app: a double-stranded oligo drawn as a
flattened helix (two antiparallel backbones in antiphase, with a rung per base pair),
the clamp and core regions, the sliding k-mer windows and the positional class.

Writes the SVG between the <!-- FIG:oligo --> markers in web/index.html, so re-running
replaces the figure in place. Colours come from CSS custom properties, so the figure
follows the light/dark theme.

Run: python src/build_figure.py
"""
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
PAGE = os.path.join(HERE, '..', 'web', 'index.html')

NBP = 18           # 2 clamp + 14 core + 2 clamp
CLAMP = 2
K = 4              # k-mer length shown
W, H = 760, 274
X0, X1 = 46, W - 46
CY = 74            # centre line of the duplex
AMP = 17           # helix amplitude
TURN = 5.6         # base pairs per visual turn


def x(i):
    """x of base pair i (0-based), at the centre of its rung."""
    return X0 + (X1 - X0) * (i + 0.5) / NBP


def yb(xv, sign):
    return CY + sign * AMP * math.sin(2 * math.pi * (xv - X0) / ((X1 - X0) / NBP) / TURN)


def backbone(sign):
    pts = []
    xv = X0
    while xv <= X1 + 0.01:
        pts.append(f'{xv:.1f},{yb(xv, sign):.1f}')
        xv += 2.5
    return 'M' + ' L'.join(pts)


def svg():
    o = []
    a = o.append
    a(f'<svg class="fig" viewBox="0 0 {W} {H}" role="img" aria-labelledby="figtitle figdesc">')
    a('<title id="figtitle">Anatomy of a Panmer oligonucleotide</title>')
    a('<desc id="figdesc">A double-stranded 18-base-pair oligo: a two-base GC clamp at each '
      'end and a 14-base-pair core between them. The core holds eleven overlapping 4-mer '
      'windows, one per starting offset j; sigma equals the core length minus k plus one. '
      'The positional class d of a window is its distance from the centre of the core, and '
      'the same k-mer sits at offset sigma minus one minus j on the opposite strand.</desc>')

    core_l, core_r = x(CLAMP) - (x(1) - x(0)) / 2, x(NBP - CLAMP - 1) + (x(1) - x(0)) / 2

    # region bands
    a(f'<rect class="band core" x="{core_l:.1f}" y="{CY-AMP-16:.0f}" '
      f'width="{core_r-core_l:.1f}" height="{2*(AMP+16):.0f}" rx="6"/>')
    for xl, xr in ((X0, core_l), (core_r, X1)):
        a(f'<rect class="band clamp" x="{xl:.1f}" y="{CY-AMP-16:.0f}" '
          f'width="{xr-xl:.1f}" height="{2*(AMP+16):.0f}" rx="6"/>')

    # rungs: one base pair each
    for i in range(NBP):
        xi = x(i)
        cls = 'rung clampbp' if (i < CLAMP or i >= NBP - CLAMP) else 'rung corebp'
        a(f'<line class="{cls}" x1="{xi:.1f}" y1="{yb(xi,-1):.1f}" x2="{xi:.1f}" y2="{yb(xi,1):.1f}"/>')

    # backbones, drawn over the rungs
    a(f'<path class="strand w" d="{backbone(-1)}"/>')
    a(f'<path class="strand c" d="{backbone(1)}"/>')

    # strand ends
    a(f'<text class="end" x="{X0-8:.0f}" y="{CY-AMP-6:.0f}" text-anchor="end">5′</text>')
    a(f'<text class="end" x="{X1+8:.0f}" y="{CY-AMP-6:.0f}" text-anchor="start">3′</text>')
    a(f'<text class="end" x="{X0-8:.0f}" y="{CY+AMP+16:.0f}" text-anchor="end">3′</text>')
    a(f'<text class="end" x="{X1+8:.0f}" y="{CY+AMP+16:.0f}" text-anchor="start">5′</text>')
    a(f'<text class="tick" x="{(X0+core_l)/2:.0f}" y="18">clamp</text>')
    a(f'<text class="tick strong" x="{(core_l+core_r)/2:.0f}" y="18">core — what Panmer designs (p = 14 bp)</text>')
    a(f'<text class="tick" x="{(core_r+X1)/2:.0f}" y="18">rc(clamp)</text>')
    a(f'<text class="tick dim" x="{(core_l+core_r)/2:.0f}" y="{CY+AMP+34:.0f}">'
      f'one oligo = clamp + core + rc(clamp) = 18 bp</text>')

    # k-mer windows under the core
    ytop = CY + AMP + 48
    step = x(1) - x(0)
    for n, (j, lab) in enumerate([(0, 'j = 0'), (5, 'j = 5 · centre'), (10, 'j = 10')]):
        xl = x(CLAMP + j) - step / 2
        xr = xl + K * step
        cls = 'win mid' if j == 5 else 'win'
        a(f'<rect class="{cls}" x="{xl:.1f}" y="{ytop}" width="{xr-xl:.1f}" height="22" rx="3"/>')
        a(f'<text class="tick onwin" x="{(xl+xr)/2:.0f}" y="{ytop+15}">{lab}</text>')
        if n:
            a(f'<line class="dots" x1="{prev:.1f}" y1="{ytop+11}" x2="{xl:.1f}" y2="{ytop+11}"/>')
        prev = xr
    a(f'<text class="tick" x="{(core_l+core_r)/2:.0f}" y="{ytop+44}">'
      f'every window is one k-mer (k = 4); windows shift by 1 bp</text>')
    a(f'<text class="tick strong" x="{(core_l+core_r)/2:.0f}" y="{ytop+63}">'
      f'σ = p − k + 1 = 11 windows per core</text>')

    # positional class
    ycl = ytop + 86
    cx = (core_l + core_r) / 2
    xj = x(CLAMP) + (K * step) / 2 - step / 2
    a(f'<line class="axis" x1="{cx:.1f}" y1="{ycl-12}" x2="{cx:.1f}" y2="{ycl+12}"/>')
    a(f'<line class="axis d" x1="{xj:.1f}" y1="{ycl}" x2="{cx:.1f}" y2="{ycl}"/>')
    a(f'<line class="axis" x1="{xj:.1f}" y1="{ycl-6}" x2="{xj:.1f}" y2="{ycl+6}"/>')
    a(f'<text class="tick pos" x="{(xj+cx)/2:.0f}" y="{ycl-8}">positional class d</text>')
    a(f'<text class="tick dim" x="{(xj+cx)/2:.0f}" y="{ycl+20}">distance from the centre — what replica mode changes</text>')
    a(f'<text class="tick dim" x="{(cx+X1)/2:.0f}" y="{ycl-2}">on the other strand the same k-mer</text>')
    a(f'<text class="tick dim" x="{(cx+X1)/2:.0f}" y="{ycl+16}">sits at offset σ − 1 − j</text>')
    a('</svg>')
    return '\n'.join(o)


def main():
    with open(PAGE, encoding='utf-8') as f:
        page = f.read()
    fig = svg()
    n = 0
    for marker in ('oligo', 'oligodoc'):
        pat = re.compile(f'(<!-- FIG:{marker} -->).*?(<!-- /FIG:{marker} -->)', re.S)
        if not pat.search(page):
            continue
        body = fig if marker == 'oligo' else (
            fig.replace('figtitle figdesc', 'dfigtitle dfigdesc')
               .replace('id="figtitle"', 'id="dfigtitle"').replace('id="figdesc"', 'id="dfigdesc"'))
        page = pat.sub(lambda m: m.group(1) + '\n' + body + '\n' + m.group(2), page)
        n += 1
    with open(PAGE, 'w', encoding='utf-8') as f:
        f.write(page)
    print(f'figure written into {n} marker pair(s)')


if __name__ == '__main__':
    main()
