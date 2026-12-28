"""Conservative rounding intervals for printed two-arm Student tests."""
from pathlib import Path
import sys
from math import sqrt
import numpy as np
from openpyxl import load_workbook
from scipy.stats import t

for n, name, cells, k in [(12, "Fig. 4d", "C11:M11", 5), (11, "Fig. 3f", "D14:K14", 4)]:
    s = load_workbook(Path(sys.argv[1]) / f"41586_2023_6373_MOESM{n}_ESM.xlsx", data_only=True)[name]
    x = np.array([c.value for c in s[cells][0]])
    a, b = x[:k], x[k:]
    d = abs(a.mean() - b.mean())
    length = np.linalg.norm(np.r_[a-a.mean(), b-b.mean()])
    df = len(x)-2
    # Assume each source number differs from its unrounded value by at most 0.005.
    # The absolute mean contrast then changes by <=0.010. Within-group centering
    # is an orthogonal projection and cannot enlarge the perturbation's length.
    e = 0.005
    radius = sqrt(len(x))*e
    scale = sqrt((1/len(a)+1/len(b))/df)
    assert length > radius
    low = max(0, d-2*e) / ((length+radius)*scale)
    high = (d+2*e) / ((length-radius)*scale)
    print(name, cells, "two-sided p bounded by", 2*t.sf(high, df), 2*t.sf(low, df))
