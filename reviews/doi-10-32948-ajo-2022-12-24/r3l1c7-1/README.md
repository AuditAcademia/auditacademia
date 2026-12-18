# Review: an extract tested on a cell line the registry records as HeLa

**The paper.** Naghul VR, Joseph J, Arokiarajan MS, Kumar VR. *An invitro evaluation of
the cytotoxicity and p53-mediated apoptotic effect of ocimum sanctum leaves hexane extract
on human oral cancer cell lines.* Asia-Pacific Journal of Oncology 2022; 3: 1-9.
doi:10.32948/ajo.2022.12.24. Not indexed in PubMed.

Leaf extracts of five plants were screened for free radical scavenging. The tulsi extract
was then applied to two bought cell lines, cell viability was read with a dye assay, and
one blot was run for p53. The paper concludes that the extract has "evidenced anti oral
cancer potential" and could become "a potential safe herbal based alternative therapeutics
for oral cancer".

I read the paper in full and answered all 66 checks that apply to a laboratory study:
17 pass, 23 flag, 7 not reported, 16 not applicable, 3 could not check.

## What the checks found

**1. Neither cell line is what the paper calls it.** The paper uses KB as its "oral cancer"
line and L132 as the line it is compared against. The Cellosaurus registry records both as
contaminated HeLa derivatives: KB (CVCL_0372) "originally thought to originate from an
epidermal carcinoma of the mouth", L-132 (CVCL_1908) "originally thought to be a lung
embryonic cell line". Both are listed as cervical in origin. The paper reports no
authentication test. So the central comparison, a cancer line against another line, is on
the registry's account a comparison between two cultures of the same origin.

This is not a new concern. Gartler put KB ("carcinoma, oral") and HeLa ("carcinoma,
cervix") in one table of eighteen supposedly independent lines, found the same genetic
marker in all eighteen, and listed as one of three explanations "that all these lines are
HeLa cell contaminants". That is NCI Monograph 26 (1967); its own footnote dates the
presentation to September 1966. A 2017 study in *Cancer Research* counted 574 papers from
2000 to 2014 calling KB oral, against 57 calling it correctly.

**2. The table of KB results repeats the L132 table.** Table 2 is headed as the KB result.
All fourteen of its values are identical to Table 1, and both of its column headers still
read "L132". Run `lab_check.py` against the publisher PDF to see this.

**3. The headline number is in no table.** The abstract gives an IC50 of 74.39 ug/ml for
KB. That number appears once in the whole paper, in the abstract. Table 2, the KB table,
gives 431.39, which is the L132 figure from Table 1. Taken as printed, the tables say the
extract was more toxic to the comparison line than to the cancer line, the reverse of the
claim.

**4. The Results text does not match its own tables.** It says both extracts gave IC50
values "of less than 100 ug/ml in Table 2"; Table 2 prints 431.39 and 86.99. It says the KB
experiments used 1000, 500, 100, 30, 10 and 1 ug/ml; both tables print 300, not 500. The
Introduction says four plants were chosen and then names five, which Figure 1 also shows.

**5. The statistics described are not in the tables.** The statistics section says every
value is the mean and standard deviation of triplicates, analysed by one way analysis of
variance. The tables carry single numbers with no spread, there are no error bars, no n is
given with any result, and no p-value appears anywhere in the paper.

**6. The supporting citation closest to this result was retracted five years earlier.**
Reference 43 is Tseng et al. 2014, on tanshinone IIA in "oral cancer KB cells", cited in the
Discussion as agreeing with this result. That paper was retracted in 2017, and the
retraction notice gives the reason that KB cells are HeLa and not oral cancer cells. The
retraction is not mentioned here.

**7. The one paper that cites this one pairs it with another KB study.** Li et al. 2024
write: "Similarly, Shivpuje [15] and Naghul [16] found significant cytotoxic effects of
O. sanctum on oral cancer cell lines." Reference 16 is this paper; reference 15 is
Shivpuje et al. 2015, whose abstract names the "KB mouth cell line". Li et al. ran their
own experiments in Ca9-22, a line the registry does list as gingival.

Smaller things: no funding statement, no data or code availability, no limitations section,
no uncropped blot, and references 42 and 46 are the same paper printed twice. The journal is
not in MEDLINE, not in the NLM catalogue and not in DOAJ; it records 14 days from receipt to
acceptance.

## What I could not check

I could not check the readings behind any figure in either table: no underlying data,
no plate readings and no uncropped blot are published, and none were requested. I did not
search PubPeer or the Retraction Watch database, so an existing critique of this paper may
exist that I have not seen. I read Vaughan 2017 and Shivpuje 2015 as abstracts only. I have
not contacted the authors, the journal or the cell bank, and nothing here is a claim about
anyone's intent: a duplicated table is equally consistent with a production error, which
would still leave the KB numbers unpublished and both lines unauthenticated.

## What would settle it

A short tandem repeat profile of the two vials used, and the plate readings behind Table 2.
Either would decide the two findings that matter, and only the authors can supply them.

## Reproducing the checks

The paper is not in this repository. Download the publisher PDF from the article page at
the DOI above and run:

    python lab_check.py paper.pdf

It needs `pdftotext` on the path, uses only the standard library, and prints the sha256 of
the file you give it so you can confirm it is the one I read. `lab_check-output.txt` is my
run. The registry entries are at cellosaurus.org under CVCL_0372 and CVCL_1908.
