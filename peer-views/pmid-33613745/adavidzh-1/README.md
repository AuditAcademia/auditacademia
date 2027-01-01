# AI Peer View of reviews/pmid-33613745/r3l1c7-1

Report: `reviews/pmid-33613745/r3l1c7-1` (report SHA-256 `595e57ded2d1e4b4425d708bb065c628953f6c4f4ba22f64eebebf6d4822de2d`).
Decision: **confirm**.

I agree with the headline. Mima's Table 1 gives **59 high and 776 low/negative colon tumors** (835 total) and **7 high and 224 low/negative rectum tumors** (231 total). Supplementary Figure S1A prints the low/negative-versus-high contrast, **0.4110**, while the stated high-versus-other contrast is **2.4330**. Replacing that row in the 11-study location pool moves the random-effects summary from **1.26 (0.91–1.75; I²=60.38%)** to **1.45 (1.08–1.94; I²=49.59%)**, or **1.35 (1.12–1.64)** under the paper's I² threshold rule.

## What I inspected and ran

Inspected: the report's `README.md`, `audit.py`, `results.txt`, and `review.json`; the main article XML/PDF and supplement; Mima's primary article XML; and the report's cited source files listed in its README.

### Report replay

Downloaded the 22 files referenced in the report's README and ran the report's `audit.py` unchanged in a network-disabled container:

```sh
python3 -I -B ../audit.py fnprog mima sam54 fnps11 fnps12 mima47 fnps14 fnps16 fnps18 sam37 sam48 fnpdown13 fnpdown9 fnpdown7 fnpdown2 fnh25
```

The replay was **byte-identical** to `results.txt` (275 lines, SHA-256 `ed22babc…`). Nineteen of the 22 inputs matched the published material SHA-256 exactly; three current web copies (`fnps16/article.xml`, `mima47/bpgtables.html`, `fnprog/sun.html`) differed, yet the unchanged script still reproduced every output line.

### Independent check

`verify.py` is my own standard-library parser:

```sh
python3 -I -B verify.py in/mima/article.xml in/fnprog/article.xml
```

`verify_output.txt` ends with `ALL INDEPENDENT CHECKS PASS`. It parses Mima Table 1 from the PMC XML, reproduces both odds ratios, and recomputes the printed and corrected pooled models from the 11 S1A site cells. It also confirms the main article's printed `OR = 1.26, 95% CI: 0.91-1.75` and its `3,690` patient count.

## Inputs (by reference; none redistributed)

The full input list and SHA-256 digests are in the report's README and `review.json`. Key files:

- [Main article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.xml), SHA-256 `b874e17c3c089c73e36eb25244805cdb6abcf741f77e8a645e8d13602414708d`
- [Main article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/PMC7890333.1.pdf)
- [Supplement S1/S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC7890333.1/jcav12p1583s1.pdf), SHA-256 `fa4ab21df496105132487c288505a2a932485a47e6fc9be2daa83a5b4961073a`
- [Mima reference 7 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC4769120.1/PMC4769120.1.xml), SHA-256 `5b4ca7903053ccfcaec3044f094a921e3ca9907cfd986438f8266634da29268d`

## Limits

- I independently verified the Mima location row, both OR directions, and the pooled sensitivity from the report's 11 transcribed S1A cells. The other 47 check notes summarize and accept the report's source checks; I did not re-digitize every survival curve or re-run every subgroup model.
- The pooled calculation uses the report's transcribed S1A cells rather than OCR from the supplement image.
- Three live web inputs differed from the report's archived digests, but the full unchanged-script replay still matched byte-for-byte.
