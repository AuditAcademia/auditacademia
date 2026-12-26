# Masuda reports 46 shared mutations. The table gives 41 and the tree shows 42.

Genomic landscape of epithelium with low-grade atypia on gastric cancer after Helicobacter pylori eradiation therapy
[PMID 31197475](https://pubmed.ncbi.nlm.nih.gov/31197475/)

Ten patients had a surface layer of cells with low-grade atypia (ELA) over an early gastric cancer. All ten had already received treatment for Helicobacter pylori. I compared what was detected in each tissue. A match requires the same patient, chromosome, position and two alleles.

## Which number is shared?

|Source|Cancer entries|Entries shared with ELA|
|---|---:|---:|
|Results on mutation profiling|42|No total in this paragraph|
|Figure 3 bars, nearest integer|44|Not shown separately|
|Table S4, matched by coordinates|46|41|
|Figure 4, approximate branch lengths|47|42|
|Results on shared mutations|No separate total in this paragraph|46|

There are 119 tissue entries in Table S4. Columns 9 through 11 are headed Count, Coverage and MAF. In all 119 rows the tenth number divided by the eleventh gives the ninth within 0.0005. For example, 91 divided by 283 gives 0.322 to three places. I used that relation for the allele fractions. The final column independently agrees with all matches and absences in the printed list.

The 46 cancer calls consist of 41 shared and five seen only there. The 70 surface calls comprise 41 shared with cancer, three with normal mucosa and 26 unique. The three normal calls are all shared with surface tissue. These observations collapse to 75 distinct patient and variant combinations. Within one tissue the same gene can have several variants.

The first Results count of 42 is made up of 8, 10 and 24 in categories I, II and III. The corresponding counts in Table S4 are 8, 11 and 27. The ELA counts agree at 10, 22 and 38. The second represents 31.4% of 70. I treated I and II as protein-changing according to the authors’ categories. I did not independently reannotate the variants.

## How much evidence links the samples?

I shuffled intact surface profiles among patients. The script counts assignments by recording which profiles have been used and how many overlaps have accumulated. All ten factorial assignments are represented. Only two assignments reach 41 cancer matches. The two patients with no cancer calls can exchange their surface profiles. Removing all sites with the same alleles in more than one patient leaves 40 matches and the same two best assignments. For categories I and II, there are 18 matches and six best assignments. None of these 18 occurs in a different person's tumor and surface comparison.

The normal comparison is informative too. Two people have normal and surface matches and both also have a cancer match. Six people have only cancer matches. There are no normal-only matches. The remaining two have neither. The exact paired test for a match to either tissue gives P = 0.03125, rising to 0.0625 if case 2 is omitted. This test uses people and gives no extra weight to the tumor with 27 calls. Tumors also offered more opportunities for a match.

The assignment exercise checks whether the correspondence is patient-specific. It assumes exchangeable patient labels as a reference, which does not describe all sources of similarity within a person. Shared precursors, mixtures of tissue, shared technical effects and undetected inherited variants could all give patient-specific matches. A low tail probability cannot distinguish those explanations.

## One person supplies 26 of 41 comparisons

For each shared variant I subtracted the tumor fraction from the surface fraction. I then averaged these differences in two ways.

|Variants|Mean per variant|Mean giving each informative person equal weight|Patients with a higher surface mean|
|---|---:|---:|---:|
|All 41 shared|+9.57 points|−5.00 points|3 of 8|
|18 in categories I and II|+7.32 points|−5.02 points|2 of 7|

Every shared variant in case 2 has a higher fraction at the surface. Omitting that case alone reverses the variant-weighted sign in both rows. The patient-weighted signs stay negative after each individual omission. The patient-level two-sided signed-rank P values are 0.313 and 0.297. Neither establishes a population difference. A high surface fraction in some cases argues against a simple explanation involving only a tiny amount of tumor material. The data do not quantify how much tissue mixing occurred.

For the 18 plotted lines Figure S1 reports P = 0.11. The stated signed-rank test gives 0.142 using the count ratios, 0.132 using exact tied midranks on the three-decimal differences and 0.127 using the nearest whole percentages read from the plot. A paired t test gives about 0.106 on the printed fractions, which rounds to 0.11. This is one numerical match. The original statistical commands would settle which test was used.

For the separate comparison of mutation counts, the medians and paired t test for all ten are 2 and 4 with P = 0.08494. Omitting the all-zero case gives 2 and 5 with P = 0.08441. This reproduces both the reported medians and the displayed P, without establishing the intended rule.

## Inspect all four supplementary tables and the plots

Table S1 describes ten mucosal lesions. Table S2 has 90 exon names and 35 fusion-panel names. Twelve appear on both lists. The 113 distinct names refer to this file only. In S3 all 12 centers labelled Mean are within 0.01 of the corresponding medians. None is that close to its mean. For example, tumor depth averages 336.5 and has median 355. The printed value is 355.

Figure 3 is on PDF page 6. I read the green bar heights from a baseline near row 305 with approximately 292 pixels for 40 calls. Only the second tumor misses the table total, giving 25 versus 27. The lower panel has 37 genes and 30 tissue columns. I measured each central patch and accepted any category present in S4 when a gene had multiple calls. Nine cells differ on presence, and two more on category. For case 9 the only tumor entry in S4 is APC. The figure places the red mark on TP53 in both tumor and ELA. The script also checks the stars against nonempty COSMIC cells. A filled annotation field does not establish how stars were selected.

Figure 4 is on page 7. The one-mutation reference spans about 20 pixels. I read the colored interiors of the 20 branches, allowed for the border and repeated at three horizontal offsets. Of 60 branch-by-category counts, 59 agree. The shared gray block for case 5 has a 35-pixel core, like two units. One-unit gray cores measure about 14 to 15 pixels. The table has only one such variant in that branch. This is why I keep the graphic and the coordinate count separate.

In Figure S1, I sampled each legend color, then tested the line between each possible pair of fractions. The score counts how often that color appears within two pixels at each of 226 horizontal positions. I assigned each pair exactly once, maximizing the total score. Neither genes nor case labels entered the calculation. All 18 labels agree on gene and none agrees on case. Legend labels 2, 3, 4, 5, 6, 7 and 10 correspond to Table S4 cases 3, 4, 2, 6, 5, 1 and 9. The same assignment holds for the count ratios and three search widths. A consistent renumbering would explain this pattern. It is insufficient evidence of a specimen swap.

## What can be inferred about origin?

If each tissue were a single tip on a rooted tree, with a change gained only once and never lost, the descendants of any two changes would be nested or disjoint. In both cases 8 and 9, one change joins the surface to cancer while a different change joins it to normal mucosa. Those two pairs overlap without either containing the other. Figure 4 draws separate branches converging on the surface sample. Mixed cell populations, losses, repeated changes and undetected variants complicate a single-lineage interpretation.

The [2020 correction](https://pubmed.ncbi.nlm.nih.gov/32307597/) addresses the spelling of eradication in the title and keywords. The downloaded article retains the earlier spelling. [Ito and colleagues](https://doi.org/10.5009/gnl19418) refer to the original series. [Yamada and colleagues](https://doi.org/10.1159/000521875) found staining differences in another set of lesions. Their Figure 5 discussion gives 11 surface-negative specimens among 14 tumor-positive ones. The script varies the reverse discordance across the other seven instead of assuming how all seven stained. Staining concerns cellular state. Neither study tracked cells through treatment.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [gastng/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/PMC6759680.1.pdf)
- [gastng/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/PMC6759680.1.xml)
- [gastng/535_2019_1596_MOESM1_ESM.tiff](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/535_2019_1596_MOESM1_ESM.tiff)
- [gastng/535_2019_1596_MOESM2_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/535_2019_1596_MOESM2_ESM.docx)
- [gastng/535_2019_1596_MOESM3_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/535_2019_1596_MOESM3_ESM.docx)
- [gastng/535_2019_1596_MOESM4_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/535_2019_1596_MOESM4_ESM.docx)
- [gastng/535_2019_1596_MOESM5_ESM.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC6759680.1/535_2019_1596_MOESM5_ESM.docx)
- [gastng/kitamura.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=24766284&retmode=xml)

Tested with Python 3.10.11, python-docx 1.1.2, pandas 2.2.3, numpy 1.26.4, scipy 1.15.3, Pillow 12.0.0, PyMuPDF 1.25.1.

```sh
python -I audit.py gastng
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
