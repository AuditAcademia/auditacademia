# Amado’s chart says it excludes missing assessments. Its 12 percentages include them.

Wild-type KRAS is required for panitumumab efficacy in patients with metastatic colorectal cancer
[PMID 18316791](https://pubmed.ncbi.nlm.nih.gov/18316791/)

## The three denominators

Figure 4B shows patients assigned panitumumab without any of the seven assayed mutations. The paper gives 21 partial responses. They make up 16.94% of 124 assigned, 19.44% of 108 with assessable response and 20.79% of 101 visible target-lesion bars. All 21 grey bars are present. A patient can have a best response classification without a measurable change in target lesions. A zero-height bar can also be invisible.

I enumerated all integer triples of partial responses, stable disease and progression summing to the assessed total. The labels use nearest whole percentages. In panels A to D the only solutions using all assayed patients are (0,10,59), (21,42,45), (0,8,60) and (0,14,89). There is no solution in any panel using the assessed denominator. The text of Methods agrees with the numbers. The caption does not. The script counts native PDF rectangles twice, once by operator and once by position and fill. It finds 62, 101, 60 and 97. The five visible control decreases among 157 bars differ from the text’s six among 178, both about 3%. The latter denominator also exceeds the 171 controls with assessable best response. The underlying lists could differ.

## How much does it change?

Zero recorded responses among 84 treated mutation-positive patients gives an exact two-sided binomial 95% upper limit of 4.30% under full-group coding. For 69 assessable patients that becomes 5.21%. Neither calculation recovers unknown outcomes. For their response fraction to reach 21/124 while treating the other group’s missing cases as nonresponses would require all 15 unknowns to be responders. That is an extreme bound.

For the negative test group the gap in recorded response or stable disease is 63/124 minus 14/119. Even giving all 16 missing controls a favorable outcome leaves 25.60 points. This sensitivity is a reclassification exercise, not an estimate of what happened. The tests in the script condition on the margins and sum tables at least as improbable as observed. They do not replace the study’s sequential tests.

## What the progression curves establish

All 104 numbers at risk in Figure 2 agree with Figure 15 of the European assessment. I subtracted the two log hazard ratios, estimating independent standard errors from the two printed 95% intervals. The two-sided P is about 0.000201. Even taking the largest possible ratio 0.995/0.445 under nearest rounding, the mutation-positive log half-width is at least log(1.355/0.995) and the other at least log(0.585/0.345)/2 if both are symmetric around their own log estimates. Combining these minima in quadrature gives P at least 0.0001037 under that particular independent Wald calculation. A joint fit, a different variance estimate, interval convention or numerical reporting rule would change the comparison. I cannot certify or reject the reported adjusted P below 0.0001 without that output. Either way the group difference is clear at 0.05.

Moving scan dates leaves 115 and 114 events in the negative group but changes its median gap from five to eight weeks. JCO p. 1628 gives a sensitivity HR of 0.44, the European document p. 64 gives 0.49. The release should identify methods for tied times and whether the interval-censoring models were the same. The design power illustration assumes every assayed participant has an event and equates a weighted average of log effects with the marginal log effect. It demonstrates approximate scale only.

## Follow the records

Figure 1 shows 90 controls without a detected mutation switching to panitumumab. Figure A1, the text and later follow-up support 91. The death counts 85+25 and 73+22 in switchers and other controls recover the full 110 and 95 in Figure 5. Canada’s p. 51 interval for 20/91 fits exact limits, while the upper 4.3% for zero responses among positive switchers fits 0/84 or 0/83 and would be 4.7% for 0/77 by this method. Ask for the actual interval method and denominator.

The earlier US review and the Japanese submission were read as scans. Entered values come from US PDF pp. 13, 17 and 18 and Japan pp. 111–113. The latter’s control progression fields duplicate the survival fields. Two subgroups add to 209 progression events and 205 deaths. An 85-week subgroup maximum cannot fit a 25-week overall maximum using the same definition and population. These are separate records of the underlying trial.

For Kim’s 2016 trial the later supplement prints 24/26 beside 96%. Starting with 26, I allowed any number of censors before each of 19 visible jumps and all possible ties. With a conventional product-limit curve spanning the full plotted height, only 25 events fit at each indicated vertical tolerance. This depends on the PDF accurately showing every jump and reaching zero. It does not change the original trial’s endpoint or refit the later model.

Use the published material IDs and their hashes. Save pdf as article.pdf, registry as NCT00113763.json, ema as EMA-Vectibix-scientific-discussion.pdf, canada as HC-Vectibix-63326.pdf, has as HAS-Vectibix-2010.pdf, japan as PMDA-Vectibix-K101_2.pdf and kimtwo as bjc2016309x2.pdf. The remaining materials support manual checks. Run Rscript --vanilla crosscheck.R for a separate calculation of the central counts, uncertainty and bounds.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [amado08/article.pdf](https://air.unimi.it/bitstream/2434/349676/2/2008%20Amado%20et%20al%20J%20Clin%20Oncol.pdf)
- [amado08/Amado-JCO-2008-Figure-A1.jpeg](https://web.archive.org/web/20190624161218/https://ascopubs.org/na101/home/literatum/publisher/asco/journals/content/jco/2008/jco.2006.09.26.issue-10/jco.2007.14.7116/20161107/images/medium/zlj01008698100a1.jpeg)
- [amado08/NCT00113763.json](https://clinicaltrials.gov/api/v2/studies/NCT00113763)
- [amado08/NCT00113776.json](https://clinicaltrials.gov/api/v2/studies/NCT00113776)
- [amado08/abstract-17470858.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17470858&retmode=xml)
- [amado08/EMA-Vectibix-scientific-discussion.pdf](https://www.ema.europa.eu/en/documents/scientific-discussion/vectibix-epar-scientific-discussion_en.pdf)
- [amado08/FDA-2006-125147-StatR.pdf](https://web.archive.org/web/20170217031132/http://www.accessdata.fda.gov/drugsatfda_docs/nda/2006/125147s0000_StatR.pdf)
- [amado08/PMC3669517.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC3669517.1/PMC3669517.1.pdf)
- [amado08/PMC2360255.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC2360255.1/PMC2360255.1.pdf)
- [amado08/PMDA-Vectibix-K101_2.pdf](https://www.pmda.go.jp/drugs/2010/P201000024/400256000_22200AMX00307_K101_2.pdf)
- [amado08/HAS-Vectibix-2008-fr.pdf](https://www.has-sante.fr/upload/docs/application/pdf/ct-5342_vectibix_.pdf)
- [amado08/HAS-Vectibix-2010.pdf](https://www.has-sante.fr/upload/docs/application/pdf/2010-11/vectibix_ct_5342.pdf)
- [amado08/HC-Vectibix-63326.pdf](https://pdf.hres.ca/dpd_pm/00063326.PDF)
- [amado08/PMC5104888.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC5104888.1/PMC5104888.1.pdf)
- [amado08/NCT01412957.json](https://clinicaltrials.gov/api/v2/studies/NCT01412957)
- [amado08/bjc2016309x1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC5104888.1/bjc2016309x1.pdf)
- [amado08/bjc2016309x2.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC5104888.1/bjc2016309x2.pdf)
- [amado08/PMC5557867.1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC5557867.1/PMC5557867.1.pdf)
- [amado08/abstract-18316790.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=18316790&retmode=xml)
- [amado08/abstract-18838696.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=18838696&retmode=xml)
- [amado08/abstract-37315390.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=37315390&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, scipy 1.15.3.

```sh
python -I audit.py amado08
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
