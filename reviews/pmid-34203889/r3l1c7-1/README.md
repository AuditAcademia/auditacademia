# Kiesewetter’s 86% includes 16 patients without a listed NF-κB pathway mutation.

Genetic Characterization and Clinical Features of Helicobacter pylori Negative Gastric Mucosa-Associated Lymphoid Tissue Lymphoma
[PMID 34203889](https://pubmed.ncbi.nlm.nih.gov/34203889/)

How can 30 patients have a pathway mutation if only 28 show any sequence change in the entire panel? The paper provides the answer in its abstract. It combines mutations and chromosome rearrangements. Its Discussion uses the same percentage to describe patients with mutations. The distinction matters when a later paper connects those changes to the response of nine people.

## Start with the two assays

The authors classified 57 gastric MALT lymphomas as negative for H. pylori. Of 39 samples that passed the initial quality criteria, 35 yielded sequencing results. Supplementary Table 1 has 67 entries for 28 people and 28 genes. A total of 62 cells in Figure 3 have a mutation color, and five carry a star for a second mutation. Reading all 980 cells agrees with every patient and gene count. All 28 bars in Figure 1 agree. Figure 2 shows the expected positions and marker colors for the four illustrated genes, with one elevated marker representing two observations.

|Finding in 35 cases|People|How to count|
|---|---:|---|
|Sequence mutation in a listed NF-κB pathway gene|14|Union of patient labels for the eight genes named in Results|
|MALT1 rearrangement|11|None of the 11 have a listed pathway mutation|
|IGH rearrangement|9|Four of the nine also have a pathway mutation|
|Either kind of rearrangement or a pathway mutation|30|14 + 11 + 9 − 4|

Including KLHL6 from the broader NF-κB and B-cell group leaves 14 because its only patient is already represented. The four overlaps are 4, 25, 32 and 33. The sequencing list gives 40%. The combined figure is 85.7%. Counting all 57 patients, the available records document 34 with either rearrangement and another ten who have a pathway mutation without a positive rearrangement mark. That gives at least 44/57 with a documented finding. Sequencing is missing for 22. The true frequency in all 57 cannot be recovered this way.

There is a second counting distinction. TNFAIP3 has four frameshift deletion records in three people, 25, 27 and 8. Sample 27 has two. Counting all mutation types yields the reported eight TNFAIP3 patients. One annotation for sample 18 repeats part of the gene name. Its separate gene column, position and figure all identify the entry.

Only MALT1-negative cases were eligible for the IGH test. Six of the 35 eligible samples lacked material. The 12 positive IGH results therefore represent 12/29 tested. Table 1’s 12/51 counts the 22 MALT1 positives as already classified. Similarly, 9/32 in the sequenced group corresponds to 9/21 eligible tests if three are missing. A positive finding at one locus does not identify its partner. A blank IGH cell can mean a negative test, a skipped test or insufficient material.

## Three variants, one pair

I grouped exact variant identifiers with the gene, including the listed coordinate and allele change. There are 64 distinct variants. Only three occur more than once. Every one appears in samples 9 and 28.

|Variant as labeled in S1|Both IDs|Other IDs|
|---|---|---|
|TNFAIP3 p.C590X|9 and 28|None|
|NOTCH2 p.Q1520fs|9 and 28|None|
|MAP3K14 p.84_86del|9 and 28|None|

Of 595 pairs of samples, 594 share no exact variant. This pair shares three. The two lists differ in other respects. Sample 9 also has one CREBBP entry. Sample 28 also has two CXCR5 entries.

I tried two exploratory calculations because a model that ignores the observed pattern of affected genes makes this look much more surprising. Both hold fixed the three variants that repeat and require two different samples for each repeated label.

* Keep the observed number of mutation slots per patient, but let the repeated labels occupy any available slots. A dynamic count assigns each of the three labels to at most one slot per person. It gives 38,412 allocations with the same pair among 8,120,638,752 possible allocations, about 0.00000473.
* Also keep every patient’s affected genes. The NOTCH2 pair is forced. The MAP3K14 label can land on three pairs of slots. The nine TNFAIP3 entries allow 36 pairs less the within-patient pair for ID 27. One of the 35 is the pair in question. Conditional on the model, the frequency becomes 1/(3 × 35) = 0.00952.

These are reference calculations chosen after seeing the pattern. They assume exchangeable labels under each constraint. Recurrent biology, correlated changes, sample relationships and handling or recording effects are all outside that model. Neither number gives the probability of a mix-up. Establishing independence would require the original specimen key and identity checks. Both samples remain in the primary count.

## Which findings depend on the pair?

MALT1-positive patients have zero of 11 with a listed pathway mutation. The others have 14 of 24. Fisher’s two-sided probability using tables as unlikely as the observed one is 0.000897. Doubling the smaller one-sided probability gives 0.00169, which rounds to 0.002 as printed. Omitting one member of the pair gives 0/11 versus 13/23 and P = 0.00178. Even removing both gives P = 0.00207.

For the combined rearrangement analysis the paper gives P = 0.04 for MAP3K14 and P = 0.07 for TNFAIP3. Figure 3 shows 20 positives and 15 unmarked for both rearrangements. Table 1 implies three missing classifications. I tried all 455 ways to label three of the 15 as unresolved. Exactly 112 reproduce both P values to two decimal places under complete-case Fisher tests. That count describes arithmetic possibilities, without assigning probabilities to the missing cases.

|Analysis of MAP3K14|Positive for a rearrangement|Comparator|Two-sided Fisher P|
|---|---:|---:|---:|
|All unmarked cells counted negative|0/20|3/15|0.06952|
|Complete cases reproducing the labels|0/20|3/12|0.04435|
|Omit 9 or 28 from that comparison|0/20|2/11|0.11828|

In the 112 compatible allocations, one person with TNFAIP3 is missing a complete classification, giving 2/20 versus 5/12 and P = 0.07346. The clinical table does not identify the actual allocation.

## Who had the second infection test?

The Methods describe histology plus at least one other negative test. Results say 52/57 had two or more methods and the other five had histology alone. The four additional test counts add to 58 overall, because people can have more than one test. In the 35 sequenced patients they add to 17 + 15 + 1 + 0 = 33. No more than 33 distinct people can be covered. At least two and at most five sequenced patients therefore had histology alone under these margins.

Even if all five were sequenced and all five counted among the 30, the combined fraction among remaining patients would still be 25/30. That sensitivity check says nothing about prior infection, a test missed at diagnosis, other microbes or inflammatory activity. The paper has no directly comparable H. pylori positive group.

The sequenced column in Table 1 has another small denominator error. One high-risk patient out of 35 gives 2.9%. The row prints 1/57, which would give 1.8%. Similarly, 29/35 with high coverage is 82.86%, printed as 82%.

## The stage comparison

Table 1 lists 22 stage I, seven stage II and six stage IV among 35. The genetic comparison uses 30 localized and five disseminated. In all 57, the table has 13 stage IV cases. The only split reproducing 58% versus 33% MALT1 with 22 positives and Fisher P rounding to 0.18 is 7/12 versus 15/45. Both differences are consistent with using a definition other than stage IV. The case mapping is absent.

CXCR5 gives 1/30 versus 2/5, Fisher P = 0.04736. If one patient moves to make the table split of 29 and six, P becomes 0.06952 if that person lacks the marker or 0.00306 if they carry it. The latter would also need to be the one positive in the first group. A Bonferroni correction for only the three named stage comparisons already gives 0.142 for the original CXCR5 result. The paper describes a broader search. The abstract says no significant correlation, while Results identify this nominal one.

## Two response rates and two kinds of events

Table 2 gives 41/55 responses in treated patients, or 74.5%. Systemic recipients account for 37/44 (84.1%) and the eradication group for 2/9 (22.2%). The other two responses followed radiotherapy and antiviral therapy. The text attaches 29% to 16/41 complete remissions. Table 2 uses the denominator that yields 29%, namely 16/55. The Discussion’s 75% fits all treated patients. Both responses among the nine were partial.

The Table 2 footnote includes one azithromycin recipient under systemic treatment. That can reflect the intended purpose of treatment. Moving this person to the other group as a sensitivity check, with either outcome, still gives Fisher P below 0.002. The observed comparison of 37/44 versus 2/9 gives P = 0.000601 and a 61.9 percentage point difference, with 95% Newcombe limits of 26.7 and 79.7 points. The treatment choice was observational.

The reported 43% versus 77% relapse proportions have nearest counts of 19/44 versus 7/9. Seven ninths is 77.8%, which rounds to 78%. Fisher P is 0.07641. Pearson gives 0.05854 or 0.12707 with continuity correction. The paper reports 0.76. The precise relapse endpoint and command are unavailable.

Figure 4B has eight steps in the eradication curve after an early censor, each about one eighth of the height. Relapse, progression and a survival endpoint that counts death need not agree. The last green step falls about 234 pixels from time zero. Figure 5 shows one death about 235 pixels from its origin on a similar time scale. The paper describes a death unrelated to lymphoma. The alignment suggests a reason to check event definitions. It cannot match two events to a patient. The overall survival step implies about 97.2% alive at five years.

## Can the survival test itself be recovered?

I digitized Figure 4 at its native 1,272 × 410 resolution. The script shows intensity-weighted centers on the longer plateaux. It records manually read levels for short and overlapping steps. For each event rank it enumerates integers still at risk in the systemic group and estimates the number of events from the pooled drop. A proposed step must fit the pooled and corresponding treatment curve to half a pixel. The two observed watch-and-wait times precede the first event. The two remaining treatments extend beyond the last event. I treated those four times as censorings. The very close early systemic drops are grouped into two double steps. I allow the systemic risk count to fall between steps without requiring every censor tick to be individually resolvable.

At each step I multiply survival by one minus the number of events divided by the number at risk. For the log-rank test, let p be the fraction of patients at risk in the eradication group among the two treatments, n the total at risk and d the events. I accumulate observed minus d × p for that group and add d × p × (1 − p) × (n − d)/(n − 1) to the variance. The squared sum of differences divided by the variance gives the chi-square statistic on one degree of freedom.

For the closest reading of event order and the location of one early censor, 6,312 compatible risk histories all yield P values that round to 0.004. One fit gives 0.003725, matching a separate calculation with the R survival package. Changing the order of the nearly coincident steps and moving the early tick to the other side of the adjacent event gives four scenarios in total. Across them, fitted P values range from 0.00308 to 0.00389. All recover 18 systemic and eight eradication events. Median times read about 66.3, 82.7 and 19.1 months overall, systemic and eradication, within about 0.2 month of the text. These are conditional fits to printed curves. They cannot distinguish patients, establish the raw event codes, or adjust treatment selection.

Run `Rscript --vanilla crosscheck.R` for the separate calculation. Its times are artificial ranks constructed from one feasible risk history. See [the R output](crosscheck-results.txt).

## What was carried forward?

I inspected ten citing full texts. [Rodríguez-Sevilla and Salar](https://doi.org/10.3390/cancers14010176) give the 40% mutation result and the 86% total. [Raderer and colleagues](https://doi.org/10.1177/17588359231183565) refer to 86% with alterations. Their summary gives a MALT1 percentage from all 57. The 86% calculation needs the sequenced subgroup’s 11 MALT1 cases and nine IGH cases. The two reviews share authors with the original study.

[Alderuccio and Lossos](https://doi.org/10.1080/17474086.2023.2206557) name MALT1::IGH at reference 46. Testing the loci separately, with IGH restricted to MALT1 negatives, does not demonstrate that specific fusion. The original authors discuss other partners as more likely.

[Kuo and colleagues](https://doi.org/10.3390/cancers14041005) ask whether the findings explain why none of the nine antibiotic recipients reached complete remission. Of the nine, eight were sequenced. The published margins allow zero to eight of those eight to have a pathway mutation. At least three and at most eight could have the broader composite. There is no comparison of complete responders within this group because there were none. [Kuo’s earlier 25-person study](https://doi.org/10.1038/s41598-017-14102-8) supplies a different comparison with eight complete and one partial response. Its marker and clinical findings cannot identify the nine here.

[Lv and colleagues](https://doi.org/10.14309/ctg.0000000000000781) cite two studies when discussing prompt treatment, often radiotherapy. This series has one first-line radiotherapy recipient. The other cited paper, [Kim et al.](https://doi.org/10.3389/fonc.2021.681689), lists 84 initial radiotherapy recipients across stages. Neither table randomly compares immediate and deferred radiation among similarly staged, infection-negative patients.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [gaslym/article.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC8232676.1/PMC8232676.1.pdf)
- [gaslym/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8232676.1/PMC8232676.1.xml)
- [gaslym/cancers-13-02993-s001.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC8232676.1/cancers-13-02993-s001.zip)
- [lykuo/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC5662601.1/PMC5662601.1.xml)
- [lykim/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8551628.1/PMC8551628.1.xml)
- [lygen/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8750177.1/PMC8750177.1.xml)
- [lyapp/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10302523.1/PMC10302523.1.xml)
- [lyprog/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10183153.1/PMC10183153.1.xml)
- [lystatus/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8869919.1/PMC8869919.1.xml)
- [lygi/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC8773811.1/PMC8773811.1.xml)
- [lymeta/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12020693.1/PMC12020693.1.xml)
- [lyclin/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10417821.1/PMC10417821.1.xml)
- [lyroad/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9126526.1/PMC9126526.1.xml)
- [lysync/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9724545.1/PMC9724545.1.xml)
- [lyeb/article.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC9912516.1/PMC9912516.1.xml)
- [gaslym/hel.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=33400830&retmode=xml)
- [gaslym/ly2026abs.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=43194682&retmode=xml)

Tested with Python 3.10.11, numpy 1.26.4, scipy 1.15.3, PyMuPDF 1.25.1.

```sh
python -I audit.py gaslym lykuo lykim lygen lyapp lyprog lystatus lygi lymeta lyclin lyroad lysync lyeb
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
