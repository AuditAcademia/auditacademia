"""Independent extraction of Supplementary Figure 1c-1e (Zack et al. 2013).

Input: publisher Supplementary Figures 1-4 PDF (MOESM69, sha256 6fd649968ebe...).
Requires PyMuPDF. Reads vector drawings on the page carrying the S1d axis titles.
The geometric windows are those used by the report's figures/audit_figures.py; this
is a separate implementation of the counting and the correlation.
Run: python3 -I -B verify_supplement_figure.py <MOESM69_ESM.pdf>
"""
import statistics
import sys

import pymupdf

doc = pymupdf.open(sys.argv[1])
page = next(p for p in doc if "WGD Rate (%)" in p.get_text()
            and "SCNA Rate (Events/sample)" in p.get_text())
drawings = page.get_drawings()


def center(d):
    r = d["rect"]
    return (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2


def ellipses(paths, lo, hi):
    return [d for d in paths if d.get("fill") and len(d["items"]) == 4
            and all(it[0] == "c" for it in d["items"])
            and lo < d["rect"].width < hi and lo < d["rect"].height < hi]


# Supplementary Fig. 1c: purity dots in the lower panel.
dots = [d for d in ellipses(drawings, .5, 4)
        if 117 < center(d)[0] < 416 and 1315 < center(d)[1] < 1616 and d["fill"][2] > .5]
print("S1c purity marks:", len(dots))
assert len(dots) == 3735
# Supplementary Fig. 1d: look for the red 2:1 reference stroke described in the legend.
ink = [d for d in drawings if 570 < d["rect"].x0 < 920 and 1310 < d["rect"].y0 < 1610]
red = sum(1 for d in ink if d.get("color") is not None and d["color"][0] > .5
          and d["color"][0] > d["color"][1] + .25)
print("S1d red strokes in the panel:", red)
assert red == 0
# Supplementary Fig. 1e: pairs of red/blue bars at the same x, labels beneath.
bars = sorted((d for d in drawings if d.get("fill") and 1090 < d["rect"].x0 < 1420
               and 7 < d["rect"].width < 8 and abs(d["rect"].y1 - 1595.478) < .01),
              key=lambda d: center(d)[0])
labels = [w[4] for w in sorted(page.get_text("words"))
          if 1090 < w[0] < 1425 and 1598 < w[1] < 1601]
assert len(bars) == 20 and len(labels) == 10
assert all((d["fill"][2] > d["fill"][0]) == (i % 2 == 0) for i, d in enumerate(bars))
deletion = [d["rect"].height for d in bars[::2]]
amplification = [d["rect"].height for d in bars[1::2]]
r = statistics.correlation(amplification, deletion)
rho = statistics.correlation([sorted(amplification).index(v) for v in amplification],
                             [sorted(deletion).index(v) for v in deletion])
loo = [statistics.correlation(amplification[:i] + amplification[i + 1:],
                              deletion[:i] + deletion[i + 1:]) for i in range(10)]
print("S1e labels:", labels)
print(f"S1e Pearson r = {r:.10f}; Spearman rho = {rho:.10f}; r^2 = {r*r:.10f}; "
      f"leave-one-out range = {min(loo):.6f} to {max(loo):.6f}")
assert abs(r - 0.845371381600506) < 1e-12
assert abs(rho - 0.8303030303030303) < 1e-12
assert abs(min(loo) - 0.7872437992522897) < 1e-12
assert abs(max(loo) - 0.909506130413765) < 1e-12
print("ALL SUPPLEMENT-FIGURE CHECKS PASS")
