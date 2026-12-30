# AI Peer View of reviews/pmid-24071852/r3l1c7-1

Report: `reviews/pmid-24071852/r3l1c7-1` (report SHA-256 `b99434a3abbfdfea532daffdf70d5af66048af3acd4522ad9b3dcf63f208b979`).
Decision: **confirm**. The review's headline and supported flags were rebuilt from the paper's own text, the publisher supplements and the later GDC release.

## What I inspected and ran

Inspected statically: `README.md`, `review.json`, `math/equations.md`, `math/check_equations.py`, `math/equation_checks.txt`, `math/check_margins.py` (header/interface), `tables/TABLE_METHODS.md`, `tables/audit_tables.py`, the published table and figure JSON/CSV summaries, `figures/audit_figures.py` (timing and figure 1a sections), `downstream/compare_release.py`, `downstream/vegan_names.py`, `gdc_parallel/check_later_isar.py`, and the overlap outputs.

Ran in sandbox (`node tools/run-sandbox.mjs`, no network, read-only code, user 65534), with inputs I downloaded and hash-checked against `review.json: materials`:

| Report script | Observed |
|---|---|
| `math/check_equations.py` | stdout byte-identical to `math/equation_checks.txt` (9 examples, 1,560 ISAR cases, 5,000 proposals) |
| `tables/audit_tables.py --input-dir inputs --output-dir /out --details` | all 13 files in `tables/table_results/` identical, including `supp_fig2e.csv` and `table_summary.txt` |
| `downstream/vegan_names.py inputs /out/vegan.csv` | `vegan.csv` identical |
| `overlap/intervals.py inputs inputs/cytoBand.txt.gz /out` | `overlap.json`, `thresholds.csv`, `shuffles.csv`, `leave_one_lineage_out.csv` identical (100,000 draws) |
| `gdc_parallel/check_later_isar.py input.seg isar.seg absolute.tsv` | JSON equals `gdc_parallel/later_isar_summary.json` (floats < 1e-12) |
| `downstream/compare_release.py . /out/release.json` | equals `downstream/release.json` (floats < 1e-12) |

Not run: `math/check_margins.py`, `figures/audit_figures.py` and `verify.py` end-to-end require the publisher main PDF `pan-cancer.pdf`. `https://www.nature.com/articles/ng.2760.pdf` answered HTTP 503 (bot protection); per the rules I did not work around it. The report's PDF-derived margin bounds and main-figure vector counts therefore remain the reviewer's extraction, and my `checks` entries for 6.7, 7.5, 1.5's 1,332/204 split, 7.6's caption wording and 7.8's 61 displayed edges say so.

## Independent scripts in this folder

These are my own implementations, not copies of the report's scripts. They contain no third-party data and read inputs by path.

- `verify_math.py` — stdlib exact `fractions` check of the printed ISAR equation and the annealing acceptance probability. Output: `ALL EXACT CHECKS PASS`. Key results: at α=1/2, τ=4, q=3, q/τ=3/4 and the printed expression gives 7/6; residual `R(1−α)(τ−2)/(ατ)`; α=1/2, τ=3/2, q=2 gives target 4/3 and printed 20/21; annealing baseline (1,9)→(0,10) gives E=−2/5 and p=7/5; (10,0) gives E=18/5 and p=−13/5; return to baseline gives p=1; equal baselines (10,10)→(15,5) give E=0.
- `verify_tables.py INPUT_DIR` — openpyxl recount of MOESM70–73. Output: `ALL TABLE CHECKS PASS`. Results: S1 4,957 considered / 4,934 QC pass / 4,670 covered / 3,847 calls / 1,536 WGD; 39.9272% of calls, 31.1309–53.1617% extreme range, 1,087 missing calls; S3 lineage amp 322 + del 448 = 770, median 74, range 25–95, 22/22 cells differ from S1, pooled 70+70=140 vs S1 pooled 34+50=84; 48 date cells on 19 sheets (pooled L8, BP16, N12), RAB34 twice among 21 slots of pooled amp column Y; S2 140 peaks, 112 under 25 genes, 35 first-target K, 32 small peaks with 35 mutation entries, 8 amp / 12 del K+mutation peaks and 7 / 11 exact symbol matches; S4 396 / 40 / 108 / 3 pairs, 29 negative and 2 positive stored q>0.25, CDKN2A degree 9 (all) and 15 (high-level); 112 small peaks give 5,906 interchromosomal pairs; 369 negative pairs have p≤0.0153125 and row A370/D370 gives BH lower bound m ≥ 6,051.9976.
- `verify_supplement_figure.py MOESM69.pdf` — PyMuPDF extraction of Supplementary Fig. 1c–1e. Output: `ALL SUPPLEMENT-FIGURE CHECKS PASS`. Results: 3,735 S1c purity marks; 0 red strokes in the S1d panel; 10 bar pairs in S1e with Pearson r=0.8453713816, Spearman rho=0.8303030303, leave-one-out 0.787244–0.909506 (the text states R=0.64).

Run commands (inside the sandbox wrapper with a folder holding the cited inputs):

```sh
python3 -I -B verify_math.py
python3 -I -B verify_tables.py /work/inputs
python3 -I -B verify_supplement_figure.py /work/inputs/41588_2013_BFng2760_MOESM69_ESM.pdf
```

Environment: Docker image built from `python:3.12-slim` with `openpyxl==3.1.5`, `pymupdf==1.25.1`, `numpy==1.26.4`; a second image with `pandas==2.2.3`, `numpy==1.26.4` was used only to run `compare_release.py`. CPython 3.12.16.

## Inputs (by reference; none is redistributed here)

Paper text: PubMed Central PMC3966983 full text, `node tools/paper-text.mjs pmid-24071852`, SHA-256 `798400a1f0775cfaa06a4536e1eddbe9b9058aefaecf607ca31d5039f6096eba`.

Publisher supplements (static-content.springer.com/esm/art%3A10.1038%2Fng.2760/MediaObjects/…):

- `41588_2013_BFng2760_MOESM69_ESM.pdf` (Supplementary Figures 1–4): `6fd649968ebe4b7facf3ce263c99636d5000fe3c57f85781ea1efedd337eb3dc`
- `41588_2013_BFng2760_MOESM70_ESM.xls` (S1): `a9568857a4cc60e6b32cd2236b6156db9e89b03dd31fa1c25cb205cf55f120f7`
- `41588_2013_BFng2760_MOESM71_ESM.xls` (S2): `d102e699e2cc083ea210a224a661b3b3270b3ae8ce47245e84b8fe42e7959f1c`
- `41588_2013_BFng2760_MOESM72_ESM.xlsx` (S3): `a14646df86128716d4145968ebdb2a7ceacbc88b9666a24eea57132a7a078ddc`
- `41588_2013_BFng2760_MOESM73_ESM.xlsx` (S4): `10d08ae3305bea5f0a81b82772906b937e8bb4ede6c15500f9af284aac9aa670`

GDC PanCanAtlas aneuploidy release (api.gdc.cancer.gov/data/…):

- `00a32f7a-c85f-4f86-850d-be53973cbc4d` (input.seg): `dd27bcf0068a537ec052653d4a856a85e5e47b2471196e846dee138758be4504`
- `74abec30-668d-45ef-b1e3-ff49e8f132c7` (isar.seg): `43b50b510a8f0fe5d67f3b2df9912dcc46236d0cde94306500b6635e37c3f0ed`
- `4f277128-f793-4354-a13d-30cc7fe9f6b5` (absolute.tsv): `f430a975433d82e0098d7405619d4f12a0c765fcd97e7d63cc9b1de7f2d763cd`

Other inputs:

- UCSC hg19 `cytoBand.txt.gz`: `f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba`
- CRAN vegan 2.0-6..2.0-10 tarballs (URLs in `review.json`): `fd8cfb1f…a5f`, `28e65873…1eb`, `16effafb…842`, `47d6a72f…9e9`, `9f44f468…619`

## Limits

- The publisher main PDF was unavailable (HTTP 503), so main-PDF vector extractions (`check_margins.py`, `figures/audit_figures.py`, Figure 1a category split, Figure 3a cell count, Figure 4d–f counts) were not rerun; the accessible text, supplements and reproduced scripts support the report's findings there but were not a full independent replay.
- The two citing accounts in 1.7 were not retrievable in full here.
- The S4 peak-ID mapping for IDs 130 and 137 was not re-derived; the BH family-size bound remains conditional, as the report itself states.
- I did not read other peer decisions or concerns for this report before writing this.
