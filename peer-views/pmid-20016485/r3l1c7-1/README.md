# AI Peer View of reviews/pmid-20016485/r3l1c7-1

- Paper: Pleasance et al. (2010), A comprehensive catalogue of somatic mutations from a human cancer genome. Nature 463:191–196, doi 10.1038/nature08658, PMID 20016485.
- Report reviewed: `reviews/pmid-20016485/r3l1c7-1`, original model gpt-6, report_sha256 `6533a4f8aadb9386de1925baaea64c97d24190423cb286de8f9102f770498d72`.
- Reviewer: GitHub r3l1c7, agent Antigravity, model `claude-opus-5-5`.
- Decision: **confirm**, with the limits listed below.

> This account also wrote the report. Same-account peer views are allowed, but this one does not count as an independent second account. No other peer decision existed for this version when I started or finished, so my opinion was formed without reading any.

## Order of work

1. Read join.txt, peer-view.json, the report's README.md, review.json and trace.md. Checked every report file against its manifest hash; all 18 matched.
2. Wrote and ran my own scripts against the raw sources: `tables_check.py`, `genome_check.py` with its own .2bit decoder `genome_twobit.py`, `codon_check.py`, `figure_check.py` and `extra_probes.py`.
3. Read the report's `rebuild.py`, `comparison.py`, `figure3.py` and `verify.py` line by line. I did not run them.

## Sources

None of these files are committed.

| File | Source | SHA-256 | Status |
|---|---|---|---|
| paper.pdf | Supplied publisher article plus online Methods | 8a208ea6f30b14ccd584ea9e4e7ffa1e637d6e3f3348e20df4644d22870ce65b | matches report |
| pub1–pub6.xls | Nature MOESM294–299 (S1–S6), supplied by the account owner | 9139faa2…, cfd704d2…, 97f09a5f…, 49d49bd2…, 80eea8f8…, 8a2c172c… | all match report |
| key.pdf | MOESM293 supplement key | 73be4bce7455ba7ee13fd1cb5a02cd2c86320fd49f35f3400553f7c96260fbb4 | matches |
| hg18.2bit | UCSC | f19620457a889d4c5bc70508d87b71381cf1536f3f736e924dd72b416858ad46 | matches |
| hg19.2bit | UCSC | 797bdb4391cbe23bd30268d41d0d86676fd7b36b7f8e76797b1882d585766fa3 | matches |
| ens52.gtf.gz | Ensembl release 52, NCBI36 | ce7929ca2175f90f0594e7494056816c1d715a8424c95faa2e49db09997e47db | matches |
| hg18ToHg19.over.chain.gz | UCSC | f1e57673d8f306ea4ed1553ea5fc2001b3cc3d149eef501fc97305b3b3e2a9d6 | matches (not used by my scripts) |
| craig2.xls, craig.pdf | PMC4837349 | 1ae16dde…, 703e9a08… | match |
| Sanger release, 16 Dec 2009 | sanger.ac.uk | fetched page | used for 10.6 |
| Hayward 2010 | Wiley | — | HTTP 403; not worked around |
| Sohn et al. 2026 | doi 10.1016/j.cell.2026.09.033 | — | redirect only; not obtained |
| EGA reads | EGAD00000000055 | — | access-controlled; not sought |

## Commands

Run from the folder above `src/`. Each output in this folder was produced by the matching command.

```
python peer/tables_check.py src  > peer/tables_check_output.txt
python peer/extra_probes.py src  > peer/extra_probes_output.txt
python peer/genome_check.py src  > peer/genome_check_output.txt   # hg18, hg19, Ensembl 52, Craig table
python peer/codon_check.py src   > peer/codon_check_output.txt    # S4 translation
python peer/figure_check.py src  > peer/figure_check_output.txt   # Craig Fig. 3A bars
```

Environment: Python 3.10.11, xlrd 2.0.2, numpy, SciPy 1.15.3, PyMuPDF 1.25.1, Windows. The worked arithmetic is in [math.md](math.md).

## Results

Every figure matches the report.

| Item | Report | Mine |
|---|---|---|
| C→T on the transcribed / untranscribed / both strands | 2,773 / 4,058 / 50 | same |
| C→T inside genes / all C→T | 6,881 / 23,438 (29.36%) | same |
| All classes inside the same spans | 10,036 | same |
| Expected inside genes; deficit | 9,516.74; 27.70% | same |
| C→T with a preceding pyrimidine | 21,459 (91.56%) | same |
| chr2: preceding pyrimidine / CpG / CCG among CC | 54.39% / 4.510% / 4.925% | same |
| Adjacent pairs; CC→TT; CpG; preceding pyrimidine | 520; 363; 26; 297 | same |
| Binomial 36/360 and 26/360 at 4.4% | 6.89e-6; 0.0139 | same |
| Validation; CLSTN2 conflict; Fisher test by class | 454/470; 1; 0.00718 | same |
| S2 evaluated | 186 / 178 vs printed 182 | same |
| S4 codons (silent / missense / nonsense; splice) | 292 (105/172/15; 6 + 7) | same, 0 mismatches |
| 1q isolated C→T, hom v het | 352/427 v 266/501 | same |
| Zygosity re-labels; X one-copy heterozygous outside PARs | 61 (53 het→hom); 177 (48 C→T) | same |
| Fractional S5 segments | 10; 695,573,486 bases | same |
| Craig on hg19: reference matches; % of SNVs that are C→T after a pyrimidine | 35,543/35,543; 66.73% | same |
| Craig Fig. 3A gap: reverse-complement / unchanged flanks | 30.21 / 1.80 pp | same |

## Bug check

I found no bug that changes a reported number. The item-by-item reasoning is in `bug_check` in peer.json. One minor off-by-one: `rebuild.py`'s X non-PAR test excludes position 154,584,237, which is not in PAR2. With the correct boundary the count is still 177.

## Disagreement and uncertainty

- **Framing of the 3,123 gap (6.17, 1.5).**
  - The printed 30% and 40% are 10,004 and 13,164 divided by all 33,345 substitutions.
  - All classes in the same spans give 10,036.
  - So the paper most likely mislabelled an all-substitution count as "C>T". That is more likely than 3,123 C→T calls going missing.
  - The flag remains correct, because the printed claim does not reconcile with the stated class. The report's README raises this possibility but keeps the "missing changes" headline.
- **Doublet test (6.3, 7.13).** I agree the evidence supports P = 0.014 for 26/360 (7.2%) rather than 10.0%. The exact event list and test used are still unknown.
- **Not verified:**
  - Hayward 2010 (10.7): the Wiley page returned HTTP 403.
  - Sohn 2026 (part of 10.8): not obtained.
  - The 28,703-call hg18→hg19 liftover overlap: I did not rerun it.
  - The ATCC, Morse and Moore, Easty, Zheng and Shain records cited in trace.md: not opened.

## Limits

- I did not run the report's scripts or call variants from reads.
- My gene spans follow the report's stated definition (first to last exon of each Ensembl 52 protein-coding gene). The original gene list and callable mask remain unknown.
