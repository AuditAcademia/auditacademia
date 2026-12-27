# Five responders had an EGFR change. Four had a documented scan response.

EGFR mutations in lung cancer: correlation with clinical response to gefitinib therapy
[PMID 15118125](https://pubmed.ncbi.nlm.nih.gov/15118125/)

## Read the tables in this order

* **Page 1499 and Table S3.** The fifth responder was classified by symptoms. The extra in vitro row is a cell line. One responder also received chemotherapy. The supplement does not identify whether those two descriptions refer to the same patient. Removing either one or both still leaves an exact P of 0.02857. Treating both as progressors would answer a different question and is not supported by the history.
* **Note 20.** The clinical comparison conditions on known outcomes. The separate US tissue series describes marker prevalence. The IDEAL study measures response to a drug. Treating any two of these rates as interchangeable changes both the question and the calculation.
* **Table S2.** The sixteen listed positives identify the numerator. Negative records are not printed. The two possible sets of numerators use the total of 45 women unless a denominator change is stated. The sensitivity calculation conditions on assay positives in Japanese adenocarcinoma, other Japanese, US adenocarcinoma and other US cases. It fixes the first female total at 14 and enumerates every feasible allocation of the other 31. The four margins have positive totals of 14, 1, 1 and 0. Sum their independent hypergeometric counts under within-stratum exchangeability. The upper tail is directional. The R check also sums probabilities no greater than that of the observed total. These are scenarios, not a reconstruction of an unpublished analysis.
* **Figure 3B.** Read the four growth concentrations from the labels below the blots. The two values above the range support lower bounds only. See Figure 3A for the corresponding viability curves. The later line record comes from Table 3 of the PLOS study and need not describe the original vial.
* **Independent evidence.** The Lynch comparison uses printed positive response classes only. Two of five Paez classes counted with multiplicity have a compatible entry in Lynch. This is an upper bound on possible matches under unchanged complete reporting, not proof of any overlap. No individual linkage was attempted. The denominator for clinical response in IPASS is the number assigned within each measured group.
* **Follow the citation.** Check Rosell PDF p. 7 against Paez p. 1498. For Rosell’s own series, read the eight change entries on PDF p. 9 including the footnoted case and the separate stable case on p. 11. The alternative tables condition on the stated totals and on explicit classification assumptions. They are not corrections to patient records.

## Second calculation

Run `Rscript --vanilla crosscheck.R` with base R. Compare with `crosscheck-results.txt`. This uses direct counts and a separate convolution of conditional probabilities. The main script's integer enumeration verifies Fisher tails independently. The diagnostic about the IPASS PDF layer layout is suppressed during text extraction. Every extracted arm total and response count is checked against the printed rows. Source records and hashes distinguish original materials from later sources.

The [Dana-Farber announcement](https://www.eurekalert.org/news-releases/652560) is used only for its indexed headline and opening description. The publisher report supplies the clinical data.

## Repeat the check

Save the public files under the names below. The material list in [review.json](review.json) includes SHA-256 digests for every downloaded input.

- [paez04/article.pdf](https://sellerslab.org/wp-content/uploads/2020/07/Paez2004.pdf)
- [paez04/1099314s.pdf](https://web.archive.org/web/20050911022312/http://www.sciencemag.org/cgi/data/1099314/DC1/1)
- [paez04/lynch.pdf](https://cmgm-new.stanford.edu/biochem/biochem230/papers2005/week5/2129.pdf)
- [paez04/follow-1.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15118073&retmode=xml)
- [paez04/abstract-12748244.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=12748244&retmode=xml)
- [paez04/bang.pdf](https://atdd-frm.umin.jp/slide/10/bang.pdf)
- [paez04/rosell.pdf](https://mhlw-grants.niph.go.jp/system/files/2005/057051/200500498A/200500498A0008.pdf)
- [paez04/protocol.pdf](https://cdn.clinicaltrials.gov/large-docs/62/NCT01667562/Prot_SAP_000.pdf)
- [paez04/PMC2642732.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2642732.1/PMC2642732.1.xml)
- [paez04/abstract-15492241.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15492241&retmode=xml)
- [paez04/ipass.pdf](https://web.archive.org/web/20150908204453/http://www.nejm.org/doi/suppl/10.1056/NEJMoa0810699/suppl_file/nejm_mok_947sa1.pdf)
- [paez04/abstract-21670455.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21670455&retmode=xml)
- [paez04/abstract-33734432.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=33734432&retmode=xml)
- [paez04/abstract-36076157.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=36076157&retmode=xml)
- [paez04/abstract-15178790.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15178790&retmode=xml)
- [paez04/abstract-15731572.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15731572&retmode=xml)

Tested with Python 3.10.11, PyMuPDF 1.25.1, numpy 1.26.4, scipy 1.15.3.

```sh
python -I audit.py paez04
```

Compare standard output with [results.txt](results.txt). The independent script reads local files and makes no network requests.
