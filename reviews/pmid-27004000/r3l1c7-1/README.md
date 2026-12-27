# Li’s reported medians require at least 102 patients. The study enrolled 101.

Association of Fusobacterium nucleatum infection with colorectal cancer in Chinese patients
[PMID 27004000](https://pubmed.ncbi.nlm.nih.gov/27004000/)

## One more patient than there is room for

Take the medians in Table 1 at face value. For an even group, at least half its observations lie on each side of its median, counting equality. For an odd group include the middle observation on each side. Here are two partitions of the same 101 patients.

| Partition | Group | Size | Reported median | What it requires |
| --- | --- | ---: | ---: | --- |
| Tumor depth | T1 or T2 | 25 | 1,029.20 | at least 13 at or below 1,029.20 |
| Tumor depth | T3 or T4 | 76 | 837.89 | at least 38 at or below 837.89 |
| Location | Rectum | 59 | 1,045.11 | at least 30 at or above 1,045.11 |
| Location | Colon | 42 | 6,844.72 | at least 21 at or above 6,844.72 |

This requires 51 observations at most 1,029.20 and 51 at least 1,045.11. No person can be in both sets. Rounding the four values to hundredths cannot bridge the gap. The contradiction survives a common change of units. If the authors used different subsets, weights or measurements, those details would change the check. It needs neither the graph nor a particular theory of cancer.

## What the graph contains

Page 3230 has 101 filled rectangles, each with a matching outline. I used the eight labeled axis ticks to read the tips on a logarithmic scale. The script checks the same geometry with PyMuPDF and pdfplumber. The publisher’s separate JPEG independently puts the central bar near 23. The output gives every approximate ratio in order. The horizontal positions are ranks, with no key linking them to pathology.

* The 51st ratio is about **23.03**. Moving it a whole PDF point either way gives about 20.56–25.80. The smallest of all 16 printed subgroup medians is 212.87.
* The plotted arithmetic mean is about **896** and the sample SD about **2,384**. The ten largest bars contribute about 80% of the sum. A central value of 896 would be a poor description of the typical patient.
* The authors report 13 decreases and no node-positive patient among them. All 13 must be among the 49 with N0 disease. Across nine common quantile rules the 25th percentile lies between order positions 12 and 13. It must be below one. Table 1 prints 37.25.
* If the abstract’s tissue readings supply the paired ratio in Methods, the upper tumor quartile and lower normal quartile give a separate constraint. Allowing rounding and nine common conventions, at least 75 tumor readings are ≤ .2765 and at least 76 normal readings are ≥ .0225. The sets overlap in at least 50 people. Those ratios must be ≤ 12.289. Only 38 bars qualify, or at most 40 if every tip shifts one point in the helpful direction. This argument never divides one median by another.

## Could the centers be averages?

I tested this explanation **after** seeing the discrepancies. First use the table as printed. The weighted age average is 895.1468. The nodal groups give 895.1409. Those two comparisons need no changes beyond treating centers as means. Their P values reproduce to three decimals under a pooled t test using the graph SD.

For two groups of sizes a and b, let B = ab × (difference in means)² / 101 and S = 100 × (overall SD)². The pooled t squared is 99B/(S − B). This identity lets us test the mean interpretation without inventing individual labels. The paper specifies Wilcoxon comparisons.

| Partition | Weighted mean as printed | Diagnostic change to test | New weighted mean | P under pooled t | Printed P |
| --- | ---: | --- | ---: | ---: | ---: |
| Sex | 3,907.40 | divide 7,348.74 by ten | 895.1451 | .53935 | .539 |
| Age | 895.15 | none | 895.1468 | .37476 | .375 |
| Site | 3,456.83 | divide 6,844.72 by ten | 895.1417 | .45646 | .456 |
| Grade | 788.48 | exchange group sizes 59 and 42 | 895.1429 | .18937 | .412 |
| Depth | 885.24 | try 1,069.20 in place of 1,029.20 | 895.1450 | .67607 | .676 |
| Nodes | 895.14 | none | 895.1409 | .00469 | .005 |

These are compatibility tests. I used the common average to look for candidate edits. Even with the edits, grade misses and the separate four-group Dukes comparison gives a weighted mean of 996.05 and an ANOVA P near .898 versus .368. The proposed reading leaves the quartile columns unexplained. A saved output table with labels and units could confirm or disprove the explanation. The script interprets the T3/T4 lower quartile printed with a comma as 196.36. The median contradiction does not use it.

## Can a different assignment of the same ratios change the rank test?

Yes. I constructed a single ordered series of 101 hypothetical values, each within **0.089 PDF point** of the corresponding bar tip. The script lists the rank sets and checks the constraints explicitly. It breaks ties within plotting precision, then solves linear equations for group totals with a first-order variance constraint on the upper tail. These are witnesses to what is possible, with no patient identities or claimed reconstruction of actual stage labels.

Each hypothetical assignment has 52/88 versus 0/13 involved nodes, and its N0 and N1/N2 arithmetic means round to 212.87 and 1,538.05. The same pooled t test gives .00468. The quartiles cannot be preserved for the reason above.

| Sum of N0 ranks | N0 median | Node-positive median | Exact two-sided Mann–Whitney P |
| ---: | ---: | ---: | ---: |
| 1,321 | 3.52 | 140.90 | about 10⁻²⁰ |
| 2,088 | 21.51 | 109.71 | .00495 |
| 2,499 | 37.14 | 12.97 | 1.000 |

The middle example shows that the reported rank probability remains possible after putting aside the broken summaries. The other examples show why the figure alone cannot verify it. A single de-identified column mapping ranks to node status would settle most of this question.

## What remains and what travelled

The two-sided sign test for 88/101 gives 7.52 × 10⁻¹⁵. With untied nonzero paired differences even assigning the largest absolute differences to all 13 decreases gives a signed-rank P below .000003. The binary comparison gives Fisher P = .0000322, with a 59.1 percentage point difference and a Newcombe 95% interval of 34.0 to 68.8 points. The script also tests exchanges of patient labels at fixed margins. These are stress tests.

The 22 people with the highest first readings supplied the microscopy comparison. The paper gives medians of six and two in that subset. Neither a cell-level infection frequency nor an independent estimate for all 101 follows. I could not repeat the paired image test without its readings.

Hussan’s Table 1 keeps the comparison with matched tissue. Wang’s 2022 discussion describes 87.1% as an infection rate alongside Mima’s 13% detection rate. Mima counted 76 detectable tumors out of 598. An increase relative to a neighboring sample and a detectable signal in a tumor are different endpoints. Chen repeats the 52 and zero counts. Ranjbar and Ran describe a nodal association. Singh cites Li while discussing prior evidence and reports a different direction for total bacterial burden. That comparison differs in organism coverage and denominator.

Run `Rscript --vanilla crosscheck.R` for an independent calculation from the printed summary values, the second reader’s plot SD and the proposed rank sums. Compare [R results](crosscheck-results.txt). The full Python analysis separately checks the actual bars, proposed values and all three synthetic allocations.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [li32/article.pdf](https://www.f6publishing.com/forms/main/DownLoadFile.aspx?Type=Digital&TypeId=1&id=10.3748%2fwjg.v22.i11.3227&FilePath=88AD02F00A757A40758AEED9CE00B248C5A2CB5F5A0C924793CF66ED77FAE756D5D8E3EAE1FB053847FAE927B19B4EC480F18E05104DB9CE)
- [li32/liw.html](https://bpgweb.azurewebsites.net/1007-9327/full/v22/i11/3227.htm)
- [li32/table.html](https://bpgweb.azurewebsites.net/1007-9327/tables/v22/i11/3227.htm)
- [li32/f1.jpg](https://f6publishing.blob.core.windows.net/eadcdeb1-a9ee-47b6-9e69-e8bee23a529d/WJG-22-3227-g001.jpg)
- [li32/f2.jpg](https://f6publishing.blob.core.windows.net/eadcdeb1-a9ee-47b6-9e69-e8bee23a529d/WJG-22-3227-g002.jpg)
- [li32/reference1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=21296855,19442169,24450771,16404738,25576662,24599709,22009989,1615269,19679682,23954159,22113306,18647333,19926616,22972297,20664075,24921207,24972311,22009990,20740058,23335968,26311717,25703934,22761885,15164016,16611553,19114111,23954158,24385213,26181352,25569450,25751261,23965959,24216997,25051912,24876728,21036793,23307060)
- [b20/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4353626.1/PMC4353626.1.xml)
- [mimat/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC4537376.1/PMC4537376.1.xml)
- [lipast6/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5752723.1/PMC5752723.1.xml)
- [fnps11/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6775385.1/PMC6775385.1.xml)
- [c19pub16/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8025348.1/PMC8025348.1.xml)
- [fnpdown13/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9672069.1/PMC9672069.1.xml)
- [limet2/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12657517.1/PMC12657517.1.xml)
- [limet1/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833458.1/PMC13833458.1.xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, statsmodels 0.15.0, PyMuPDF 1.25.1, pdfplumber 0.11.4, Pillow 12.0.0, beautifulsoup4 4.14.3, lxml 5.3.0.

```sh
python -I audit.py li32 fnps11 fnpdown13 mimat c19pub16 limet2 limet1 b20 lipast6
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
