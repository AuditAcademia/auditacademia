# Longley regression against the NIST certified values

`run.py` fits y on x1 to x6 with an intercept, from the 16 rows in the NIST file, and prints each result beside its certified value. It compares 16 quantities: seven estimates, their seven standard deviations, the residual standard deviation and R-squared.

To repeat it, download `Longley.dat` from the address in `claim.json` and run `python run.py Longley.dat`. The script stops if the file's sha256 is not the pinned one. The data file is not included here.

Results (full table in `output.txt`):

| Method | Smallest number of agreeing digits |
|---|---|
| Exact rational arithmetic | 14.6 |
| Householder QR, double precision, predictors centred | 13.0 |
| Householder QR, double precision, predictors as printed | 13.0 |

Agreeing digits are -log10(|computed - certified| / |certified|), counted up to 15, the number of digits NIST prints. In the exact run every value agrees when rounded to the 15 printed digits. The declared tolerance is 13 significant digits, set by the double precision runs.

Library: none beyond Python's standard library (CPython 3.13.15). The regression code is in `run.py`.

Difference from a 1967 implementation: no 1967 program was run and the 1967 paper was not read for this task. The two double precision runs use 53-bit arithmetic, and the exact run uses fractions of any length, so nothing is rounded until the square roots and printing.
