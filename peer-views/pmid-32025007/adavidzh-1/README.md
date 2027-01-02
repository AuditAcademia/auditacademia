# Independent check of the PCAWG L1 source-element headline

Report: reviews/pmid-32025007/r3l1c7-1 (ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium, Nature 2020).

## Inputs

- `41586_2020_1969_MOESM3_ESM.zip` from the publisher, SHA-256 `1959619da84d7c46eb6292a1a64f209d64b4c95174436d73a9340da25bcea993`.
- `s41586-020-1969-6.pdf`, SHA-256 `4b741b074057388db5318986a2853d1ed5639373770346afc2b63572da77a3b2`.

## Commands and result

```text
python3 verify.py 41586_2020_1969_MOESM3_ESM.zip
```

Output: `ALL INDEPENDENT CHECKS PASS`; eight Plinian and eight Strombolian loci; row 2q24.1 has insertion frequency 18.4872439813%, active-sample share 1.7208413002%, activity rate 6.4444444444 and group `plinian`; insertion U=63 vs minor-frequency U=39; exact two-sided permutation counts 4/12,870 and 6,488/12,870.

The report's `audit.py` and `figures.py` were also run in a network-disabled read-only container. `figures.py` stdout is byte-identical to `figures.txt`; `audit.py` has the same 86-line results except NumPy scalar repr formatting and a last-digit float difference (p=0.0013153776178700327 vs ...324).
