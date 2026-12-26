# Zhang lists eight changes in H. pylori-positive gastric tumors. Two pass the study’s adjusted cutoff.

Distinct genomic profile in h. pylori‐associated gastric cancer
[PMID 33751865](https://pubmed.ncbi.nlm.nih.gov/33751865/)

Start with one comparison. Zhang and colleagues found **seven tumors with an AKT3 mutation among 200 with H. pylori DNA alone**. Six of 1,017 tumors in the genomically stable group carried one. The proportions are 3.5% and 0.59%. Fisher’s exact test gives P = .002072. A reader would be right to notice the gap.

The paper also looked for differences in many other genes. Section 2.5 sets a second threshold for that search. The adjusted P must be below .20. The authors’ own Table S2 puts AKT3 at **.3191**. None of the other mutations does better.

## Which findings pass?

These are the eight increases named in the abstract. I used the counts in Table S2 for this table. The second number in each pair counts the event among the 1,017 genomically stable tumors. The published adjusted column is the authors’ calculation.

| Event | H. pylori / stable counts | Raw P | Adjusted P | Below .20 |
|---|---:|---:|---:|---|
| AKT3 mutation | 7 / 6 | .002072 | .3191 | No |
| EPAS1 mutation | 5 / 5 | .01418 | .6995 | No |
| MLH1 mutation | 5 / 6 | .02259 | .6995 | No |
| BTK mutation | 6 / 10 | .03452 | .7352 | No |
| NFE2L2 gain | 7 / 6 | .002072 | .0601 | Yes |
| TERC gain | 18 / 43 | .007557 | .1096 | Yes |
| MCL1 gain | 29 / 94 | .02897 | .2406 | No |
| TOP1 gain | 11 / 24 | .03318 | .2406 | No |

The same raw counts for AKT3 and NFE2L2 make this easy to see. The first adjusted-to-raw ratios are consistent with roughly 154 mutation tests and 29 copy-number tests under the Benjamini–Hochberg method. For the latter, filling 25 unlisted probabilities with ones recovers all four displayed adjustments to rounding. That demonstration does not establish the method or the unseen values. In particular, the same exercise cannot recover every adjustment for mutations.

**The authors show the distinction in Figure 4C–D.** They mark only NFE2L2 and TERC. Their abstract and §3.4 call the wider set enriched. A reader can recover all 18 nominal probabilities in S1 and S2 using two-sided Fisher tests. Calling the eight results nominal resolves part of the problem. It matters because [Salvatori et al.](https://doi.org/10.3390/cancers18020331) repeat all eight with the significance language in 2026, including the transposed gene name BKT.

## Count tumors again

File 001 has 11,032 rows. I counted each sample once for a given gene. Files 002 and 003 correctly summarize all 13 and 39 variant categories. File 004 reproduces the 191 selected rows cell for cell. The 191 rows cover 173 sample–gene combinations in 145 samples. The reported predominance of single events is 157/173 on that unit. Table 2 labels the fifth category as five in-frame deletions. The file has four, and five splice acceptors.

Five of the 13 mutation comparisons in file 005 differ from counts of distinct IDs in file 001. The discrepancies concern TP53 in both comparisons, plus ARID1A, POLE and EPAS1 against the stable group. In the H. pylori group TP53 has **95 rows, 93 IDs and 94 reported cases**. Neither a simple row count nor a simple unique count returns 94. Figure 5A measures close to 94 and 559, which favors the summary over the file for those bars. Different exports or filters could account for this. In C2068 a date replaces the gene symbol SEPT9. The adjacent transcript identifies it. The row is in the MSI group and cannot explain the discrepancies above.

Only four H. pylori tumors carry EPAS1 in this file, at Excel rows 480, 536, 648 and 870. With five stable tumors that makes nine, below either published recurrence threshold. Keeping it anyway gives P = .04524. The full mutation screen against the stable group gives no adjusted hits with either rule.

| Required carriers across the two groups | Genes tested | Lowest adjusted P |
|---|---:|---:|
| Ten or more, §3.4 | 155 | .3212 |
| More than ten, §2.5 | 140 | .2901 |
| All genes represented in the file | 404 | .8373 |

These are new Fisher and Benjamini–Hochberg calculations. All denominators come from Figure 1. The file has only 1,525 unique IDs. Every sample was required to have a mutation **or** a copy-number event. A tumor can therefore legitimately have no mutation row. Only the full table of calls can distinguish true zeros from missing data.

## What happened to TP53?

| Group | IDs with TP53 / group size | Rate | Restricted to samples with any listed mutation |
|---|---:|---:|---:|
| H. pylori alone | 93/200 | 46.5% | 93/150 = 62.0% |
| EBV including both signals | 11/47 | 23.4% | 11/45 = 24.4% |
| Neither signal, stable only | 554/1,017 | 54.5% | 554/895 = 61.9% |
| Neither signal, all subtypes | 881/1,456 | 60.5% | 881/1,330 = 66.2% |

Zhang’s comparison to EBV holds. Even assigning TP53 to both EBV tumors without a listed mutation would leave that group below the observed H. pylori rate. Two other differences from EBV, fewer PIK3CA and ARID1A mutations, pass a sensitivity check across all 404 genes. PTEN has a separate labeling problem. Its adjusted .06636 passes .20 but lacks a star. Exactly ten carriers qualify under one rule and fail the other.

The comparison with tumors with neither microbial signal goes the other way for TP53. The full groups give P = .000222 and adjusted P = .0548 across 247 genes. Reclassifying the ten dual positives as H. pylori-positive instead gives a lower recorded TP53 rate for every possible allocation of their mutations. Selecting only samples with a mutation row changes the question and gives P = .318 against the pooled group. It reduces the stable-group gap to one tenth of a percentage point. This restriction is a sensitivity check because it selects on the outcome of profiling.

In Figure 5B, MCL1 gain is about 14.5% in the H. pylori group and 9.2% in the stable group. Including the two other groups with neither signal gives about 16.1%, based on bar lengths. The observed excess depends on which tumors count. The study assigns microbial categories **before** instability categories. Under the printed 85.5% low-instability and 95% microsatellite-stable margins, between 161 and 171 of the 200 meet both conditions. It is possible for all seven AKT3 cases to lie outside that overlap. It is equally possible for all seven to lie inside. No patient-level table resolves the allocation.

## Read the axes and the pies

Figure 4 labels its vertical axes as negative base-10 logarithms. Every red dashed guide is near 3. The negative natural log of .05 is 2.996, the negative base-10 log is 1.301. For AKT3 the dot measures 6.181 compared with 6.179 and 2.684 respectively. Fifteen labeled dots agree with the natural log within .04 axis units. The ordering and nominal threshold crossings survive because the points and guides use the same transform.

In Figure 3 the six printed fractions for chromosomally unstable tumors sum to 1.0187, beyond the .0012 total rounding allowance. Two adjacent slices read .0661. Counting the green pixels at three radii and nine center positions gives roughly 4.5–5.2% for signature 13. Taking the other five labels literally leaves 4.74%. Image estimates cannot reconstruct signature fits. In contrast, the three mismatch repair labels in MSI tumors add to 52.16%, agreeing with the text.

## Before and after publication

[Wang et al. at AACR in 2020](https://doi.org/10.1158/1538-7445.AM2020-5439) reported 1,759 tumors. The six counts add to 1,703, the journal total. In both abstracts, 37 is the EBV-only count but the paired percentage uses 47 including ten dual positives. The earlier report describes no significant age difference, while Table 1 gives P = .0003. Whether the 56 reflect exclusions, a different data cut or a reporting issue requires a crosswalk.

[Zhou et al. in 2022](https://doi.org/10.1155/2022/1498053) cite this study for cohort details and start with 1,703 tumors. They set aside 15 without ages and use four categories. All 11 mutation totals in their Supplementary Table 2 exceed the corresponding distinct-sample counts in Zhang’s file. For PKHD1 the later 148 exceeds even the 128 prior rows. Zhou names MuTect2 where Zhang names MuTect, and the variant filters or classes may differ. A simple deletion of 15 records cannot explain the changes under identical definitions. Shared individuals and changed calls need a documented mapping.

The forward check compared 16 available full texts with the original, including 15 with direct XML links. Other citing works may exist beyond this dated search. The association between microbial signals and tumor measurements is the supported result. Bulk tissue, unmeasured inflammation and a single sampling time leave cellular location, sequence of events and cause unresolved.

The independent [base R check](crosscheck.R) reads the transcript prefix from column D of file 001, uses separate transcriptions of the summary counts and repeats all nine mutation screens. Run `Rscript --vanilla crosscheck.R hpplus` and compare the numbers with [its output](crosscheck-results.txt).

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [hpplus/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/PMC7982637.1.pdf)
- [hpplus/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/PMC7982637.1.xml)
- [hpplus/CAM4-10-2461-s005.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/CAM4-10-2461-s005.docx)
- [hpplus/CAM4-10-2461-s004.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/CAM4-10-2461-s004.xlsx)
- [hpplus/CAM4-10-2461-s001.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/CAM4-10-2461-s001.xlsx)
- [hpplus/CAM4-10-2461-s002.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/CAM4-10-2461-s002.xlsx)
- [hpplus/CAM4-10-2461-s003.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC7982637.1/CAM4-10-2461-s003.xlsx)
- [hpcr1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13490447.1/PMC13490447.1.xml)
- [hpcr2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12838761.1/PMC12838761.1.xml)
- [hpcr3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12145415.1/PMC12145415.1.xml)
- [hpcr4/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12155810.1/PMC12155810.1.xml)
- [hpcr5/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11756206.1/PMC11756206.1.xml)
- [hpcr6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11309923.1/PMC11309923.1.xml)
- [hpcr7/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11069556.1/PMC11069556.1.xml)
- [hpcr8/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11137637.1/PMC11137637.1.xml)
- [hpcr9/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10613026.1/PMC10613026.1.xml)
- [hpcr10/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9889637.1/PMC9889637.1.xml)
- [hpcr11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9825990.1/PMC9825990.1.xml)
- [hpcr12/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9445310.1/PMC9445310.1.xml)
- [hpcr13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9636498.1/PMC9636498.1.xml)
- [hpcr14/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/PMC9054482.1.xml)
- [hpcr15/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8855595.1/PMC8855595.1.xml)
- [hpcr16/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12833737.1/PMC12833737.1.xml)
- [hpcr14/1498053.f1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC9054482.1/1498053.f1.docx)
- [hpplus/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=25220842,23129495,30207593,22331676,26808342,14320675,25079317,11556297,19382179,30854333,6145023,27222587,18782353,20676134,23243425,20601685,12824425,23315928,21602883,16616344,22006292,24786892)
- [hpplus/aacr.json](https://api.crossref.org/works/10.1158/1538-7445.AM2020-5439)

Tested with Python 3.10.11, openpyxl 3.1.5, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1.

```sh
python -I audit.py hpplus hpcr1 hpcr2 hpcr3 hpcr4 hpcr5 hpcr6 hpcr7 hpcr8 hpcr9 hpcr10 hpcr11 hpcr12 hpcr13 hpcr14 hpcr15 hpcr16
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
