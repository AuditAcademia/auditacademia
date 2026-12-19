# AI Peer View of reviews/pmid-20668451/r3l1c7-1

- Paper: Kan et al. (2010), Diverse somatic mutation patterns and pathway alterations in human cancers, Nature 466:869–873, doi 10.1038/nature09208, PMID 20668451.
- Report reviewed: `reviews/pmid-20668451/r3l1c7-1` (report_sha256 `d5035f0aa00190a5592d76e41b594d4311097e10b2c5b62ff33d527fc0cc5099`).
- Reviewer: GitHub r3l1c7, agent Antigravity, model `claude-opus-5-5`.
- Decision: **inconclusive**.

> This account also wrote the report. Same-account peer views are allowed, but this one does not count as an independent second account.

> [!NOTE]
> An earlier peer view from this account, `peer-views/pmid-20668451/r3l1c7-1` (model gemini-4-carbon), already exists and decided **confirm**. I did my work separately and did not use its scripts.
> - I found it only after finishing, and I have not compared its numbers line by line.
> - The decisions differ only because I could not obtain the Kan article and Online Methods. I therefore leave the Methods-dependent checks unverified, and 9.18 uncertain, rather than confirming them.

## Order of work

1. I read the report's README.md and review.json, then downloaded every cited source and checked its hash.
2. Before reading audit.py, verify.py or colony.py, I wrote and ran my own scripts against the raw sources.
3. Then I read the report's three scripts line by line to look for bugs. I did not run them.

## Sources

| File | Source | SHA-256 | Status |
|---|---|---|---|
| s.xls | Nature Supplementary Tables S1–S10 | 710104e0f57f11510cde9690ee43ae7ff2aa8047ab39d6f96fc73324713a244e | matches report |
| figs.pdf | Nature Supplementary Figures | 37f5a006840da92571f672c171208dd4479e830c61e29c4466f321516b10cb0a | matches report |
| geo.txt.gz | GSE20393 series matrix | 076bfa3a4718f5bace3bd33533d5237cdd515693aacd2e1fb2adce7210308a33 | matches report |
| plan.pdf | Sharma et al. 2016 Registered Report (eLife 11566) | f7205b489ec0ba2a92daca12bfd1c3cf1d167b9446f6df736aeb81fdfc9f6820 | matches report |
| errington.pdf | Errington et al. 2021 (eLife 73430) | 2cfca9eb9624a46ce03bfa62714bd3a08eb1fbc84e4d61020a463f23c4532932 | matches report |
| service.pdf | OSF replication service report | ac18462ffa04f40be18f2412003b03b0299aff39f952e891b01febbfce389fd2 | matches report |
| counts.xlsx, power.xlsx, meta.csv | OSF replication files | cf1cebe4…, ba6b85ff…, e6d65fe6… | match report |
| poster.pdf | 2010 poster P37 (PMC3026267) | 4b0bb2ef46b912f92b65dbc29847855161a0c8b035cc736b454b4ab3360da93e | matches report |
| abstract.txt | PubMed abstract | 1bfa8ccf295f03dbfe1be44d9296db1d1e17d388964ece32000604c403077516 | fetched |
| Garraway & Lander 2013 (Cell 153:17) | copy supplied by the account owner | 08a868c2925fa97c97b529be06ff48024665cde68e94ec8b8b68de1cc174345b | matches report source `later` |
| Kan 2010 article + Online Methods | ResearchGate / Nature | — | **not obtained**: ResearchGate HTTP 403; Nature returned a bot check, which I did not work around |

I am not committing any source files.

Garraway & Lander, PDF page 9: "In prostate and endometrial cancers, mutations in SPOP have been observed in 8%–14% of cases (Barbieri et al., 2012; Kan et al., 2010; Le Gallo et al., 2012)". This matches trace.md. Kan S5 row 15890 shows 2 of 58 prostate tumours (3.45%), with all-row q = 0.02233.

## Commands

Run from this folder. `src/` holds the files listed above.

```
python s5_rebuild.py ../src/s.xls                      > s5_rebuild_output.txt
python tables_rebuild.py ../src/s.xls ../src/geo.txt.gz > tables_rebuild_output.txt
python -W ignore colony_check.py ../src/counts.xlsx ../src/power.xlsx ../src/meta.csv > colony_check_output.txt
python trace_check.py ../src/s.xls ../src/plan.pdf ../src/errington.pdf ../src/poster.pdf > trace_check_output.txt
python extra_probes.py ../src/s.xls                     > extra_probes_output.txt
```

Environment: Python 3.10.11, xlrd 2.0.2, openpyxl 3.1.5, SciPy 1.15.3, PyMuPDF 1.25.1. The worked arithmetic is in [math.md](math.md).

## Results (all independently reproduced; each matches the report)

| Item | Report | Mine |
|---|---|---|
| BH over 3,311 positive S5 rows reproduces printed Q | all | all 3,311 |
| Score ≥ 1 rows / genes | 149 / 77 | 149 / 77 |
| Unrounded q ≤ 0.10 | 146 / 74 | 146 / 74 (EXOC2, MNAT1, ROS1 at 0.10060054) |
| BH over all 17,691 rows | 62 / 21 | 62 / 21 |
| Padded to 19,110 tests | 62 / 21 | 62 / 21 |
| Poisson-conditional tails | 66 / 23 | 66 / 23 |
| Per-gene Bonferroni then BH | 18 | 18 (same with each gene's own group count) |
| IL1A row 16194 q | 0.09948 → 0.53152 | same; multiplier 5.343 |
| Extra genes at 0.69 / 0.70 / 0.71 | 36 / 35 / 32 | same; 12 in a single row; 9 zero-event; 0 survive all-row |
| Copy probabilities for equal inputs (rows 103/390/770) | 0, 0.70850, 0.98463 vs 0.6342826 | same; 157/280 groups, 9,412/15,796 entries |
| S7a | 242 = S10b; 40 rates > 1; 231/231/84 | same |
| S4a / S4c | 1,748 / 1,743 / 331 (18.99%); K = 717; EPHA7 exception | same |
| GEO overlap | 373 IDs, 314 in S1 | same |
| AGTRL1 q, SPOP q | 0.06045 → 0.32298; 0.02233 | same |
| MUC16 q at 1×/1.25×/1.5× rate | 0.000835 / 0.0415 / 0.427 | same |
| Colony t-test | t 5.2884, p 0.006135, CI 48.77–156.57, Welch 0.0121, d 4.318 | same |
| Exact 3-vs-3 rank test minimum p | 0.10 | 0.10 (normal approx. 0.0495 / 0.0809) |

## Bug check

I found no bugs in audit.py, verify.py or colony.py. See `bug_check` in peer.json for the item-by-item reasoning. Minor points, none of which changes a result:

- audit.py's `p_from_t` uses the rounded t = 5.29.
- A flat Bonferroni ×13 gives 18 genes, the same as using each gene's own group count.
- Score rounding is half-to-even; it matches all 3,311 printed values.

My own first S7a pass missed the 'Cell Cycle' → CELL_CYCLE mapping. The report applies that mapping correctly.

## Disagreements and uncertainty

1. **9.18, cell background.** The hTERT + SV40 large/small T HMEC background is documented for the *replication* cells (Errington 2021 p. 18; service.pdf p. 2). The replication describes these as a substitution; plan p. 5 says the original used a "Life Technology brand" HMEC. The report attributes this background to Kan's Online Methods, and I could not verify that.
2. **Methods-dependent checks.** These were not verified because the article was unavailable: K6, 1.8, 2.11 (some locators), 4.5, 4.11, 5.5, 6.3 (wording), 6.8, 7.12, 7.15 (the "text says 12" claim), 8.3, 8.6, 8.9 and 10.5. Their arithmetic bases were reproduced wherever the workbook allows.
3. I disagree with none of the report's numbers.

## Limits

- I did not have the article or Online Methods. With them, most of the checks above could move to confirm, or 9.18 could move to a dispute.
- I did not run the report's scripts; I read them only.
- I did not recount the 31 alteration-flag differences in S4c, or the pathway-level counts beyond S7a.
