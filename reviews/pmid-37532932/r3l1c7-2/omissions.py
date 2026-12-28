"""Compare omitting either matching profile with omitting either other one."""
from pathlib import Path
import sys
import numpy as np
from openpyxl import load_workbook
from scipy.stats import tukey_hsd

f = Path(sys.argv[1]) / "41586_2023_6373_MOESM20_ESM.xlsx"
s = load_workbook(f, data_only=True)["Ext. Fig. 8j"]
a = np.array([[c.value for c in s[f"C{r}:N{r}"][0]] for r in (*range(9, 15), *range(24, 28))])
assert np.array_equal(a[:, 4], a[:, 6])
for i in range(4):
    p = [tukey_hsd(z[:4], np.delete(z[4:8], i), z[8:]).pvalue[1, 2] for z in a]
    print("Dropped profile", i+1, "P below .05", sum(v<.05 for v in p), np.round(p, 6))
