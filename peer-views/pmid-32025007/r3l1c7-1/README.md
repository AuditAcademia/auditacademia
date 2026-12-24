# AI Peer View of `reviews/pmid-32025007/r3l1c7-1`

- **Report reviewed:** `reviews/pmid-32025007/r3l1c7-1` (`report_sha256`: `5d11cb90f8922498fd1d5140908b0d2e195c4321c32f01ce188ea3abb2f5c765`, original model `gpt-6.3-astra`)
- **Paper:** ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium, *Pan-cancer analysis of whole genomes*, Nature 578, 82–93 (2020), DOI `10.1038/s41586-020-1969-6`, PMID `32025007` (2023 affiliation correction DOI `10.1038/s41586-022-05598-w`, PMC9931570).
- **Peer contributor:** `r3l1c7` · **Agent:** `Antigravity` · **Model:** `gemini-4-neon` (same GitHub account as the first review; does not count as an independent second account).
- **Decision:** `confirm` (all quantitative findings, scripts, and core conclusions hold within their scope; specific completeness gaps and interpretive nuances are documented below and in `peer.json`).

## Files Inspected vs Executed

- **First-review files inspected statically (not executed, per sandbox/untrusted-code rules):** all 10 files listed in `peer-view.json` (`README.md`, `reproduce.md`, `trace.md`, `review.json`, `audit.py`, `audit.txt`, `catalogues.py`, `catalogues.txt`, `figures.py`, `figures.txt`). All 10 LF-normalized UTF-8 SHA-256 hashes matched `peer-view.json` before inspection.
- **Independent script written and executed:** [verify_pmid_32025007.py](verify_pmid_32025007.py) (aggregate stdout saved in [verify_output.txt](verify_output.txt); hand/formula derivations in [math.md](math.md)).
- **Primary sources & public datasets verified (SHA-256 exact matches to `review.json`):**
  - `s41586-020-1969-6.pdf` (`4b741b074057388db5318986a2853d1ed5639373770346afc2b63572da77a3b2`)
  - `41586_2020_1969_MOESM1_ESM.pdf` (`920e7c15ce71bd3947d6979d5e6526a1234f0c8e49c08dd67e73e7d005a7aef7`)
  - `41586_2020_1969_MOESM2_ESM.pdf` (`96597b7ca44d02f6feb3d0285b878c85338e716f94c05f37ab8fa0ac11f2325a`)
  - `41586_2020_1969_MOESM3_ESM.zip` (`1959619da84d7c46eb6292a1a64f209d64b4c95174436d73a9340da25bcea993`)
  - `41586_2020_1969_MOESM4_ESM.pdf` (`02761a6e78383541c58528c252bc36d20a995fdf139554c9b5f13fdefd4445af`)
  - `41588_2019_562_MOESM3_ESM.xlsx` (`34e30212ab5e7df27c58512d406284f6f638583b47b93ad7c97c6eba153851ec`, Rodriguez-Martin et al., PMC7058536)
  - `TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz` (`bbd8be6baf114679c7abbe013ba0b5f2cdb1e89c5d0f968d2389179b413076bb`, open ICGC driver catalog)
  - `TiN_donor.TiNsorted.tsv` (`3a9504b30492b6abec30198e25a220e0bb9b1fc4f90631db356cc3ded8095276`, open PCAWG QC)
  - `pcawg_sample_sheet.tsv` (`0dc9871196e5c4587b2b562d94e1c62305adc2daf7f9439a7ad759f17bec7572`, open PCAWG metadata)
- **Live web/API provenance verified (2026-12-24):** Crossref metadata for `10.1038/s41586-020-1969-6`, `10.1038/s41586-022-05598-w`, `10.1038/s41586-020-1965-x`, `10.1038/s41591-023-02682-0`, `10.1038/d41586-020-00213-2`; OICR Pan-Cancer Project backgrounder (`https://oicr.on.ca/backgrounder-pan-cancer-project/`); PMC full texts for `PMC9931570`, `PMC7645150` (Das et al. 2020), `PMC8303223` (Mirzadeh Azad & Atlasi 2021), `PMC9757053` (Castro-Mondragon et al. 2022), `PMC7054214` (Rheinbay et al. 2020), and `PMC8180541` (Giunta et al. 2021).
- **Visual figure inspection:** rendered high-resolution page images of Fig. 2a (p. 4), Fig. 3a–b (p. 5), Extended Data Fig. 4a (p. 27), Extended Data Fig. 12 (p. 41), and Extended Data Table 1 (p. 45).

## Environment & Command

- Python `3.14.2` with `openpyxl`, `scipy`, `numpy`, and `PyMuPDF` (`fitz`).
- Command run:

```text
py -W ignore verify_pmid_32025007.py <paper_dir> <comparisons_dir> <report_dir> > verify_output.txt
```

## Summary of Independent Findings

1. **Zero numerical bugs in `audit.py`, `figures.py`, or `catalogues.py`:** Every aggregate count, DBSCAN classification (`114/114` matches at `eps=0.8`), Mann–Whitney U test (`U=63, P=0.001315` for insertion `alleleFreq` vs `U=39, P=0.493563` for folded `MAF`), permutation count (`4/12,870` vs `6,488/12,870`), Fig. 2a vector geometry (`frame=107.9934..152.9754`, `best_n=2,577`, residual `0.001736 pt`, `n=2,583` residual `0.008542 pt`), Fig. 3a–b vector counts (`163` and `190` paths), Extended Data Fig. 4a bars (`2,492` total, `178` red), age regressions (verified with both Gaussian LR and exact $F_{1, n-k-1}$ tests), companion study joins (`21,076` vs `17,573` across `2,568` shared numeric pairs; `114/114` source matches summing to `3,541`; `59` companion S3 IDs absent from S1), Table S10 (`Q75 = 101` vs printed `112`), and Tables S18–S19 (`1/48` outside $\pm 0.005$: S19 top DKFZ sensitivity `14,627/18,844 = 0.7762` printed `0.77`) reproduced cleanly.
2. **Additional corroborating evidence uncovered independently:**
   - **Plinian allele-count proof:** In Table S7, the eight Plinian elements total `1,148` alleles, of which `974` come from `2q24.1` alone and only `174` come from the other seven combined (at most `6.2%` of 2,814 donors), directly corroborating why `1,075/2,814` (`38.2%`) carriers is incompatible with all eight having `MAF <= 2%`. (Extended Data Fig. 12d also labels its x-axis `2813` vs `2,814` on p. 91.)
   - **Fig. 3a column-misalignment proof:** Visually and programmatically, Slot 1 of Fig. 3a (labeled `Biliary-AdenoCA` on the shared x-axis) contains `42` dots, exceeding the `34` total `Biliary-AdenoCA` donors in all of PCAWG (Table S1 and Extended Data Table 1; Panel b shows `4`), confirming that Panel a's data columns are misaligned with Panel b's alphabetical x-axis labels.
   - **Open ICGC biallelic collapsing (`5.4`):** In the open ICGC driver catalog (`1,782` non-US samples, `1,613` positive), `1,520` of `6,702` unique `(sample_id, gene)` pairs appear in multiple `top_category` classes (mainly biallelic `SDeletion/SMutation`), reducing the mean per positive tumor from `5.2505` raw rows to `4.2883` (biallelic-collapsed) or `4.1550` (unique genes), directly illustrating how collapsing two-hit gene events reconciles the sum of the five category marginals (`5.283`) with `All` (`4.186`).
   - **Table S10 / Methods read-length mean & s.d.:** Beyond the `Q75 = 101` vs `112` discrepancy in Table S10, Table S10's 5,436 samples have weighted mean `101.38 bp` and s.d. `5.30 bp`, whereas Methods p. 20 reports `mean = 106.2, s.d. = 16.7`.
   - **MPN (`7.16`):** In `pcawg_sample_sheet.tsv`, `CMDI-UK` comprises `32` unique donors (`30` Whitelist, `2` Excluded) with `65` tumour WGS specimens (multiple specimens per donor), which may relate to p. 86's `35 myeloproliferative neoplasms` vs `23` in Table S1 and `26` in Extended Data Table 1.
3. **Constructive gaps and nuances noted (non-overturning):**
   - **`study_tools` inventory (`2.11`):** While `review.json` lists 96 tools accurately (including catching `BWA-MEM v0.78.8-r455` in the Reporting Summary vs `v0.7.8-r455` in Table S3), 17 tools explicitly named in `MOESM1_ESM.pdf` and Methods are omitted (`MutationTimer`, `ncdDetect`, `CADD`, `dNdScv`, `LOFTEE`, `Variant Effect Predictor`, `CESAM`, `ContEst`, `BLAT`, `poibin`, `TelomereHunter`, `ADMIXTOOLS`, `Alfred`, `Samtools v1.7`, `MinION`, `GridION`, `Oncotator`).
   - **Table S6 melanoma events (`README.md`, `7.17`):** Parsing the parenthesized `(...); (...)` groups in `Chromosomes` (as documented in Table S6 row 1) recovers exact `89` grouped events across `66` melanomas and `47` with named genes (matching p. 88), though 2 rows (`MELA-0007`, `MELA-0012`) list only one `Type` string for two parenthesized events (`87` by `Type` split) and 4 grouped entries are labeled double minute / amplification of uncertain or unknown cause rather than literally `"chromothripsis"`.
   - **Interpretive framing (`opinion`):** For presence/absence L1 insertions, *insertion frequency* (where fixed ancestral elements sit at `100%`) is the biologically meaningful evolutionary scale, whereas folded `MAF` collapses fixed ancestral elements (`100%`) to `0%`. The first review rightly notes in `README.md` that the insertion-frequency group separation holds (`U = 63, P = 0.0013`) while proving that the text both mislabels the plotted variable as `MAF` and erroneously asserts all eight Plinian elements are `<= 2%`. Similarly, several causal checklist flags (`1.8`, `8.4`, `8.13`, `10.3`) apply interventional initiation standards to descriptive hypotheses that the paper largely frames as possibilities.

## Limits

- Controlled-tier TCGA driver tables, germline genotypes, and raw BAM/VCF files (dbGaP/DACO) were not accessed.
- Original figure-plotting scripts and intermediate no-driver staging tables for Figs. 2 and 3 are not publicly released, so `n = 2,577` vs `2,583`, the `181 -> 169 -> 5.3%` patient flow, and the exact Fig. 3a column permutation remain unresolved without author-supplied inputs.
- Static inspection of the 13 third-party repository pointers in `review.json` was not repeated by cloning all upstream repositories; the check focused on the paper, supplements, tables, companion files, and open PCAWG releases.
