# Viljoen’s age chart shows 15 tumors with high bacterial readings. The reported rates imply about 10.

Quantitative Profiling of Colorectal Cancer-Associated Bacteria Reveals Associations between Fusobacterium spp., Enterotoxigenic Bacteroides fragilis (ETBF) and Clinicopathological Features of Colorectal Cancer
[PMID 25751261](https://pubmed.ncbi.nlm.nih.gov/25751261/)

## Count the high group first

The age panel of Figure 5 labels 7, 30 and 15 tumors. Table S1 has 52 fresh tumors with an age and a numerical Fusobacterium reading. Pool the 101 readings above one across tissues, take the third quartile on the plotted scale and apply that split to the 52. It recovers all three sizes and all nine box hinges and medians within half a pixel. Other cutoffs in the same gap give the same split. The author calculation file was unavailable.

| Age | Lowest | Middle | High | High share |
| --- | ---: | ---: | ---: | ---: |
| Under 60 | 0 | 12 | 9 | 42.9% |
| 60 or older | 7 | 18 | 6 | 19.4% |

The high-group difference is 23.5 percentage points with a 95% score interval of −1.5 to 46.5 points. Removing the one person aged 60 gives 6/30 in the older group. Neither definition produces 31% versus 11%. Counting every positive value, including one, in the quartile calculation gives 6, 30 and 16 instead.

| Which question? | Raw two-sided or omnibus P |
| --- | ---: |
| Do bacterial levels differ below and above the age split? | .00897 |
| Do the fractions in the high category differ? | .1173 |
| Do ages differ across the three plotted categories? | .1547 |
| Do ranks of continuous age and bacterial load track each other? | .1299 |

Only the first comparison gives clear nominal evidence. Its P value could rise to the reported adjusted .03. The full multiplicity calculation is missing. The printed older comparison of 19 people in the mixed ancestry category over age 70 poses a separate problem. S1 gives three over 70, six aged at least 70 and one missing age in that category.

## Which tumors entered the genetic comparison?

The original 55 tumors include 7 with high microsatellite instability, 25 stable or low, and 23 without a result. The text calls 23 the number tested. Table 3 labels 23 missing and S1 confirms 32 results. S1 classifies the 18 archival tumors as 17 high and one stable. The text describes all 18 as high. The two cohorts also use different methods of assigning instability.

The authors explicitly set negative archival readings to missing because sample quality was uncertain. They report a cross-format correlation of .94 after dropping one outlier from a comparison involving just four people. No fully reported set of paired measurements accompanies that check. All 11 numerical additions to Figure 5 are positive and high-instability. The reference group retains fresh zeros and has no archival comparison. The reconstruction matches the two boxes to within half a pixel.

| Treatment of Fusobacterium data | High instability | Stable or low | Raw rank P |
| --- | ---: | ---: | ---: |
| As plotted | 18 | 25 | .0235 |
| Fresh only | 7 | 25 | .0792 |
| Positive values only on both sides | 18 | 23 | .0519 |
| Omit positive values below listed limits | 14 | 24 | .0232 |
| Set positive values below listed limits to zero | 18 | 25 | .3485 |
| Assume zero for all seven absent archive results | 24 | 26 | .5332 |
| Assign half the estimated limit to those seven | 24 | 26 | .0351 |

The last rows are sensitivity tests. The study explains why missing readings cannot reliably be assigned a value. Splitting into a high category also changes the question. Fresh tumors give 5/7 versus 6/25 above the reconstructed cutoff (Fisher .0318). Pooling gives 9/18 versus 6/25 (.109). A different P across subsets does not establish a difference in underlying effects.

Four of eight hereditary tumors do cross the cutoff. Only six of eight have confirmed high instability in S1. Within that stratum the split is 4/6 hereditary and 5/12 sporadic. Of eight hereditary cases, five have a negative MLH1 methylation entry and three have none. No time ordering of inflammation, bacterial signal, genetic change or cancer follows.

## Two numbers fit each other’s brackets

Tumor ETBF positives by stage are 0/6, 1/18, 9/21 and 3/3. Stage II versus III gives .01055 and II versus IV gives .00301. Both the figure and prose give .003 then .01. The ordering of the probabilities looks transposed. That explanation is a hypothesis. The four-stage exact test gives .000583. Late versus early gives a 45.8 point difference (95% score interval 21.3 to 64.7). Dropping stage IV gives P = .00294. A separate conditional check fixes site and recorded preoperative treatment strata and sums the possible numbers of late positives. Of 45 complete cases, ten late tumors were positive against 6.875 expected (two-sided P = .0103).

The corresponding adjacent-sample association is more sensitive to that conditioning (44 cases, P = .413). In the 24 late pairs, ten have both tissues positive and only two are tumor-only. Among 23 early pairs one has both positive and none are tumor-only. Just five pairs differ by tissue in total. Comparing their directions gives P = .40. A stage gradient within tumors by itself does not establish preferential appearance in tumors.

## Check the pictures and the tissue labels

All 212 visible colored bars in Figure 2 have matching sorted S1 heights within 1.34 pixels at 19 pixels per log unit. Readings equal to one disappear at zero on this scale. This tests the distributions, without identifying patient order. Table 4 still reports 58/71 and 48/59 for Fusobacterium where strictly positive numeric counts give 59/65 and 47/56 across both cohorts. Other marker counts mostly reconstruct. The paired direction survives a sign test and different choices of scale.

For Figure 5 the script uses tick marks to recover 27 lines spanning nine boxes. Every calculated hinge and median lands within .6 pixels. The adjacent inflammation association gives P = .0131 before multiplicity correction (paper FDR .07). The sex panel gives .01 in the figure versus .05 in the text. I obtain .0646 on raw values and .0889 with the log convention. The same figure's caption and its reported FDR .2 disagree on significance.

Cariño cites this study in a statement about healthy individuals. In 2025 Xia directly includes the 15/53 neighboring mucosa readings under healthy controls, although every one is linked to a cancer patient. Rebuilding all 13 rows gives OR 2.54 (1.63–3.98). Removing just this row reproduces Table 4 at 2.82 (1.80–4.40). This checks a single omission. It does not certify the other control groups. Singh later cites Viljoen in grouped statements on enrichment and outcomes. Viljoen supplies tissue and stage data. Survival requires separate evidence.

Run `Rscript --vanilla crosscheck.R b20/pone.0119462.s001.docx` for a separate base R 4.6.1 read of the original two tables and key tests. Compare with `crosscheck-results.txt`. Both scripts report aggregate results only.

## Two citations to one nodal comparison

Viljoen cites references 5 and 45 for prior nodal evidence. Reference 5 starts with Warren in the PDF, but the DOI and PubMed record identify Castellarin as first author. Reference 45, Tahara, cites the same Castellarin paper for the nodal association. The Tahara series provides separate molecular comparisons. I did not find a second nodal estimate there. This is a shared source, with no circular citation required.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [b20/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/PMC4353626.1.pdf)
- [b20/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/PMC4353626.1.xml)
- [b20/pone.0119462.s001.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/pone.0119462.s001.docx)
- [b20/pone.0119462.s002.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/pone.0119462.s002.docx)
- [b20/pone.0119462.s003.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/pone.0119462.s003.docx)
- [metaet/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/PMC11926129.1.pdf)
- [metaet/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11926129.1/PMC11926129.1.xml)
- [viln3/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10754502.1/PMC10754502.1.xml)
- [limet1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833458.1/PMC13833458.1.xml)
- [b20/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=17826171,20122996,17208515,14880846,22009989,23335968,22009990,19226366,20846456,21960713,18624900,16842574,9679033,12557145,17053159,23954158,12057927,15825073,10753212,14742316,23781066,23846483,23457644,20534522,19436735,15236175,17028128,22903521,23954159,19701202,22563018,11895869,19047172,11389088,17942460,11844828,22708584,1861999,12541287,15848151,23460914,20862302,20139183,16333309,24385213,10530453,23457644,23893919,10940275,11788556,17379706,24334760,23537317,22235026,21830275,19418671,5476799,8854959,17278092,22312515,22368298,17545526,17260015,16423994,10922385,15340259,22684223,22565205,12820718,24777677,23768555)
- [p49/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC3546075.1/PMC3546075.1.xml)
- [cc18/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4396185.1/PMC4396185.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, pandas 2.2.3, scipy 1.15.3, PyMuPDF 1.25.1, beautifulsoup4 4.14.3, lxml 5.3.0.

```sh
python -I audit.py b20 metaet viln3 limet1 p49 cc18
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
