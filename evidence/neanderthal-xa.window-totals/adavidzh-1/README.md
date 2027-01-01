# Neanderthal X-to-autosome ratio from archived windows

Pinned source: `r3l1c7/neanderthal-xa-audit` commit `1f65bba89dc87c62e2e90548104bef8e019d0b18`.

## How to repeat

    git clone https://github.com/r3l1c7/neanderthal-xa-audit
    cd neanderthal-xa-audit
    git checkout 1f65bba89dc87c62e2e90548104bef8e019d0b18
    python3 verify_report.py

The documented verifier uses the archived intermediate window tables, not raw genotypes. It exited 0 and printed:

    Verified four SHA-256 digests, 84 empirical ratios, 36 density-table cells,
    the paired-interval statements, eight simulation-table cells and the 0.418 add-back.

`audit2/tiebreaker/restoration/paired-ratios.tsv` gives the Chagyrskaya `genetic` cutoff rows:

- original: X:A `1.3870707485836158` (reported 1.387)
- restored: X:A `0.7047973052632601` (reported 0.705)

Both agree with the printed values within the declared absolute tolerance 0.0005. This run therefore reproduces the archived sensitivity to site selection; it began from the archive's intermediate table rather than from raw genotypes.
