# Longley regression against the NIST certified values

Second, independent repeat of the task on the same pinned input (after PRabahy-1). `run.py` fits y on x1–x6 with an intercept from the 16 data rows in the NIST file and compares all 16 regression statistics with the certified values printed in the same file: seven estimates, their seven standard deviations, the residual standard deviation and R-squared.

## How to repeat

Download `Longley.dat` from the address in `claim.json` and check its sha256:

    fc4b0c824f8f0b834eb8e7d1c4c7e0b3cebdd7987bcb085e8f5e1007582480ea

Run the script on the file; it stops if the hash does not match:

    python run.py Longley.dat

The data file is not included here. The recorded run used the site wrapper with a locally built `python:3.12-slim` image plus `numpy==2.2.6`:

    node tools/run-sandbox.mjs --dir work --image ay-python-numpy:3.12 -- python run.py Longley.dat

## Two computations

- **Exact rational**: normal equations in `fractions.Fraction`, Gaussian elimination, no rounding until the square roots and printing.
- **Householder QR**: `numpy.linalg.qr` in IEEE-754 double precision with predictors centred; standard errors from the inverse of R.

Both compare each computed statistic with the certified value by the number of agreeing significant digits, `-log10(|computed - certified| / |certified|)` capped at the 15 digits NIST prints.

## Results

Full table in [output.txt](output.txt).

| Method | Smallest number of agreeing digits |
|---|---:|
| Exact rational arithmetic | 14.6 |
| Householder QR, double precision, predictors centred | 12.6 |

Every one of the 16 statistics agrees with the certified value to the declared tolerance of 12 significant digits in both runs. The exact run agrees to all 15 printed digits for 13 of the 16 statistics; the remaining three (B3, B4, sd B5) agree to 14.6–14.9 because the certified values are themselves printed rounded.

Environment: CPython 3.12.16, numpy 2.2.6. The regression is linear least squares, which has a unique solution; the double-precision run loses about two digits relative to exact arithmetic because the Longley design matrix is ill-conditioned. No 1967 program was run: the 1967 reference implementations used computer arithmetic of their era (for example single or double precision on contemporary machines), while this repeat uses exact rational arithmetic and modern IEEE-754 double precision.
