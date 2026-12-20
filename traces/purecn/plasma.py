import sys
from pathlib import Path

import fitz
import numpy as np
import openpyxl
import pandas as pd
from scipy.optimize import brentq

from rules import RULES, inverse, power, threshold

root = Path(sys.argv[1])
pdf = root / "ra.pdf"
doc = fitz.open(pdf)
draw = doc[7].get_drawings()
left, top, right, bottom = draw[3]["rect"]
subjects = [
    "PBr01",
    "PBr06",
    "PBr02",
    "PBr03",
    "PBr05",
    "PBr04",
    "PBi01",
    "PBi02",
    "PBi03",
]


def vector(x):
    pieces = []
    for seg in x["items"]:
        if seg[0] == "l":
            pieces.append(np.array([tuple(seg[1])]))
        if seg[0] == "c":
            s = np.arange(500)[:, None] / 500
            pieces.append(
                np.array([(1 - s) ** 3, 3 * s * (1 - s) ** 2, 3 * s**2 * (1 - s), s**3])
                .squeeze()
                .T
                @ np.array([tuple(p) for p in seg[1:]])
            )
    pts = np.vstack(pieces)
    xs, ys = pts.T
    dx, dy = np.roll(pts, -1, axis=0).T - pts.T

    def measure(f):
        u = left + f * (right - left) / 0.3
        idx = (xs > u) != ((xs + dx) > u)
        outs = ys[idx] + (u - xs[idx]) * dy[idx] / dx[idx]
        return (bottom - (outs.min() + outs.max()) / 2) / (bottom - top)

    return measure


# RGB path order as in the legend, rendering the vector outlines independently.
rgb = [
    (0, 178, 238),
    (238, 207, 161),
    (233, 150, 122),
    (255, 193, 37),
    (133, 133, 133),
    (188, 238, 104),
    (255, 20, 147),
    (139, 87, 66),
    (121, 205, 205),
]
assert [tuple(round(c * 255) for c in p["fill"]) for p in draw[8:17]] == rgb
a, b = draw[190]["rect"], draw[192]["rect"]
print("4a, final pair of bars, PBi03", a.height / (a.height + b.height))
plasma = {
    a: (int(round(d)), u)
    for a, b, c, d, u, *_ in list(
        openpyxl.load_workbook(
            root / "ra3.xlsx", read_only=True, data_only=True
        ).active.values
    )[1:]
    if c == "Plasma"
}
assert set(plasma) == set(subjects)
ns = np.arange(500, 2501)
k, d = threshold(ns)
x90 = {
    name: inverse(ns, *threshold(ns, tail), 0.9, boundary)
    for name, (tail, boundary) in RULES.items()
}
out, inputs = [], []
for i, s in enumerate(subjects):
    curve = vector(draw[8 + i])
    n, u = plasma[s]
    pos = n - ns[0]
    observed = brentq(lambda y: curve(y) - 0.9, 0.005, 0.29)
    # Anchor the old 90% crossing to the plotted crossing. Other points test the shape.
    scale = x90["original"] / observed
    ploidy = 1 / scale - 2 * (1 - u) / u
    xx = np.arange(0.01, 0.30, 0.005)
    yy = np.array([curve(t) for t in xx])
    use = (yy > 0.005) & (yy < 0.995)
    use &= abs(xx - observed) > 0.0025
    calc = power(ns[:, None], k[:, None], d[:, None], scale[:, None] * xx[use])
    rmse = np.sqrt(((calc - yy[use]) ** 2).mean(axis=1))
    # Illustrative sensitivity band. These bounds and error tolerances are analyst choices.
    ok = (ploidy >= 1) & (ploidy <= 6) & (rmse <= 0.005)
    assert ok[pos]
    row = dict(
        sample=s,
        plasma_mean_rounded=n,
        purity=u,
        inferred_ploidy=ploidy[pos],
        plot90=observed,
        plot_power_at_05=curve(0.05),
        plot_power_at_08=curve(0.08),
        check_points=use.sum(),
        shape_rmse=rmse[pos],
        compatible_depths=ok.sum(),
    )
    for name, (tail, boundary) in RULES.items():
        t = x90[name] / scale
        y = power(ns, *threshold(ns, tail), scale * 0.05, boundary)
        row.update(
            {
                name + "_90": t[pos],
                name + "_low": t[ok].min(),
                name + "_high": t[ok].max(),
                name + "_at_05": y[pos],
                name + "_at_05_low": y[ok].min(),
                name + "_at_05_high": y[ok].max(),
            }
        )
    out.append(row)
    for y in sorted(
        set([0.05, 0.08, 0.175] + [x[pos] / scale[pos] for x in x90.values()])
    ):
        inputs.append([s, n, scale[pos] * y, y])
df = pd.DataFrame(out)
df.to_csv("plasma.csv", index=False, float_format="%.9f")
pd.DataFrame(inputs, columns=["label", "depth", "f", "ccf"]).to_csv(
    "anchors.csv", index=False
)
print(
    df[
        [
            "sample",
            "plot90",
            "boundary_90",
            "fixed_90",
            "fixed_low",
            "fixed_high",
            "shape_rmse",
            "plot_power_at_05",
            "fixed_at_05",
        ]
    ]
    .round(5)
    .to_string(index=False)
)
