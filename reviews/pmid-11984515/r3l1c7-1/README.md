# t(11;18) correlates strongly with 12-month nonresponse, but sampling bias, zero-power EUS staging, and two multi-year remissions undercut the claim of autonomous non-response requiring upfront chemo/radiotherapy

T(11;18) Is a Marker for All Stage Gastric MALT Lymphomas That Will Not Respond to *H. pylori* Eradication
[PMID 11984515](https://pubmed.ncbi.nlm.nih.gov/11984515/) · [doi:10.1053/gast.2002.33047](https://doi.org/10.1053/gast.2002.33047)

## What holds

In this retrospectively recruited, non-responder-enriched multicenter series of 111 patients with *H. pylori*-positive gastric MALT lymphoma (48 complete remission [CR], 63 nonresponsive [NR]; 90 stage IE, 21 stage >=IIE), diagnostic biopsy RT-PCR detection of `t(11;18)(q21;q21)` (`API2-MALT1`) is strongly enriched in NR compared with CR cases:

| Comparison | `t(11;18)+` | `t(11;18)-` | Recomputed Fisher OR | Two-sided Fisher *p* |
|---|---:|---:|---:|---:|
| Overall (`n = 111`): NR vs CR | 42 / 2 | 21 / 46 | 46.00 | 2.46e-12 |
| Stage IE (`n = 90`): NR vs CR | 26 / 1 | 17 / 46 | 70.35 | 4.33e-10 |
| Stage >=IIE (`n = 21`): NR vs CR | 16 / 1 | 4 / 0 | 0.00 | 1.00 |
| 89 FFPE-only sensitivity (excluding 22 frozen cases matching Ref. 25) | 33 / 2 | 18 / 36 | 33.00 | 3.36e-09 |

Clinical stage (>=IIE vs IE) also strongly separated NR from CR even inside this biased sample (`20/21 [95.2%]` vs `43/90 [47.8%]`, Fisher OR = 21.86, *p* = 4.26e-5). FFPE RT-PCR matched frozen RT-PCR on `20/20` positive and `10/10` negative paired validation specimens and showed virtually identical positivity across the cohort (`35/89 [39.3%]` vs `9/22 [40.9%]`, Fisher *p* = 1.00).

## Key flags from the audit

1. **Outcome-biased recruitment invalidates prevalence, PPV, and the dismissal of Stage IE staging (pp. 1286-1287, 1289).**
   Methods (p. 1287) explicitly notes that patient selection was biased toward non-responders (`63 NR` vs `48 CR`, `47.8%` NR in stage IE vs ~25% cited clinically on pp. 1286, 1291), yet the Abstract omits this selection bias and Results (p. 1289) tests `43/90 (48%)` against 50% (1-sample binomial *p* = 0.75, reported *P* > 0.05) to declare that staging failed to predict stage IE response. Re-weighting stage IE sensitivity (`26/43 = 60.5%`) and false-positive rate (`1/47 = 2.13%`, exact 95% CI `0.05%-11.29%`) to realistic clinical NR prevalences substantially lowers both implied prevalence and PPV:

   | Assumed clinical stage IE NR prevalence | Implied `t(11;18)+` prevalence | Point-estimate PPV `P(NR \| t+)` | Implied CR rate among `t(11;18)+` | PPV at upper 95% CI of FPR (11.29%) |
   |---|---:|---:|---:|---:|
   | Biased sample (47.8% NR) | 30.0% | 96.3% | 3.7% | — |
   | 25% NR (75% CR, paper's cited rate) | 16.7% | 90.5% | 9.5% | 64.1% (up to 35.9% CR) |
   | 20% NR (80% CR) | 13.8% | 87.7% | 12.3% | 57.2% (up to 42.8% CR) |
   | 15% NR (85% CR) | 10.9% | 83.4% | 16.6% | 48.6% (up to 51.4% CR) |

2. **Zero-power EUS staging test and 29% missing EUS (p. 1287, Table 2 p. 1289).**
   Only `64/90 (71.1%)` stage IE patients had EUS (`26` lacked EUS, leaving occult perigastric nodal involvement or deeper wall invasion unexcluded). Only **5 patients** were stage IE2 (`3 CR, 2 NR`) versus `59` IE1 (`29 CR, 30 NR`). Against an NR-enriched `30/59` IE1 baseline, even `5/5 (100%)` NR in IE2 gives two-sided Fisher *p* = 0.058 (> 0.05; Yates chi-square *p* = 0.099), meaning the EUS IE1 vs IE2 comparison had 0% Fisher power.

3. **Two multi-year remissions among `t(11;18)+` cases and Abstract/Results mismatch (pp. 1286, 1289-1290).**
   - Stage IE `t(11;18)+` CR case (p. 1290): achieved endoscopic, histologic, and RT-PCR-negative CR at **25 months** and remained in remission for **56 months** before clonal relapse without *H. pylori* reinfection.
   - Stage IIE `t(11;18)+` CR case (p. 1290): achieved CR at **9 months** and **maintained remission for 32 months**; although Abstract (p. 1286) and Results (p. 1289) flatly call this a relapse, p. 1290 states that after positive follow-up RT-PCR, histology re-review showed only *"a small crushed fragment of lymphoid tissue suspicious of tumor relapse."*

4. **Asymmetric time windows and unseparated composite NR endpoint (p. 1287, Table 2 p. 1289).**
   NR combined clinical progression with absence of histologic regression at 12 months, without reporting the two components separately. In Table 2, second-line therapy in stage IE NR started as early as **5 months** (`range 5-75 mo`), while CR occurred up to **26 months** (`range 1-26 mo`). No survival or harm data were reported to support the recommendation of upfront chemotherapy or radiotherapy (p. 1291).

5. **Internal arithmetic, denominator, and assay-table discrepancies (pp. 1288, 1290-1291).**
   - Stage >=IIE `t(11;18)` positivity on p. 1290 is printed as `16 of 20 [80%]`, omitting the 1 stage IIE CR case (who was `t(11;18)+`, Fig. 3). The actual stage >=IIE total is **`17/21 (80.95%)`**, used in the immediately following Ig-C2 paragraph (`14 + 3 = 17`). Within NR alone, stage >=IIE (`16/20`) vs stage IE (`26/43`) is non-significant (Fisher *p* = 0.158).
   - Fig. 2B prints `31/44 (70.45%)` as `71%`; MALT1 exon 9 is numbered `1150` in Fig. 1 and `1151` in Fig. 2B.
   - Table 1 frozen product sizes (`669; 730; 1006; 1279`) satisfy `1279 - 1006 = 273` (`E5-E3`) and `1006 - 669 = 337` (`E9-E5`), so `E7+E8` should be `1006 - 309 = 697 bp`, not `730 bp` (+33 bp offset); Table 1 paraffin `p-AS3` parentheses `(133; 197; 230)` omit the major `376 bp` (`409 - 33`) `delta-E7` band described on p. 1291.
   - Subtracting Stage IE sex (`50 M, 40 F`, Table 2) from total (`67 M, 44 F`, p. 1289) yields `17 M, 4 F (81.0% male)` in Stage >=IIE vs `55.6%` in Stage IE (Fisher *p* = 0.046).

6. **Untested mechanistic claims and undisclosed discovery-cohort match (pp. 1287, 1289-1293).**
   - No fusion protein, NF-kappaB activity, or clonal cell fraction was measured (`13/44` positive PCR bands were weak, p. 1289); the sole internal mechanistic test (Ig-C2 domain potency vs stage >=IIE) was non-significant (`14/33` vs `3/11`, Fisher *p* = 0.49, reported *P* > 0.05 on p. 1291) yet cited as supportive on p. 1292.
   - The 22 frozen-tissue patients (`9/22 = 41%` positive) match Ref. 25 (Liu et al., *Lancet* Jan 6, 2001;357:39-40, misdated `2000` on p. 1293: `10 CR [0+]`, `12 NR [9+]`, `9/22 = 41%`) exactly without stating whether the discovery series was included inside the 111-patient "validation" cohort.

## Repeat the check

Tested with Python 3.10.11 and SciPy (`scipy.stats`). The script reads only transcribed counts from the article and makes no network requests.

```sh
python -I audit.py
```

Compare standard output with [results.txt](results.txt). To verify the local PDF SHA-256 against the Zenodo open-access copy (`fde439286853f93010996a2628591cfc0447d3c609444b416c9641871c4ab0ca`), pass the PDF path as an argument:

```sh
python -I audit.py path/to/article.pdf
```

All source URLs and SHA-256 digests are listed in [review.json](review.json).

## Limits

Individual patient data (per-center response/marker counts, overlap with Refs. 11, 12, 25, and 30, separation of progression vs stable residuals inside the 63 NR cases, `t(11;18)` status of the 3 focal high-grade NR cases, and SDs/medians for skewed follow-up intervals) are not published and could not be checked.
