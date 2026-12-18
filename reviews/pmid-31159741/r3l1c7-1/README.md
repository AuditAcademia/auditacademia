# Review: an agreement figure that the paper's own spreadsheet does not give

**The paper.** Picornell AC, Echavarría I, Alvarez E, López-Tarruella S, Jerez Y, Hoadley K,
Parker JS, del Monte-Millán M, Ramos-Medina R, Gayarre J, Massarrah T, Ocaña I, Cebollero M,
Gallego AI, Martín-Castillo B, Moreno F, García-Sáenz JÁ, Jiménez LM, Rojo F, Perou CM,
Martin M. *Breast cancer PAM50 signature: correlation and concordance between RNA-Seq and
digital multiplexed gene expression technologies in a triple negative breast cancer series.*
BMC Genomics 2019; 20: 452. PMID 31159741, doi:10.1186/s12864-019-5849-0. Open access, CC BY.

PAM50 sorts a breast tumour into one of five molecular subtypes by comparing its expression of
50 genes with five reference profiles. This study ran it twice on the same RNA from 96
triple-negative tumours, once through RNA-Seq and once through digital multiplexed counting,
and asked how often the two agreed.

I read the paper in full, downloaded the authors' Additional files 1 and 6, and answered all
66 checks that apply: **32 pass, 15 flag, 4 not reported, 3 could not check, 12 not
applicable.**

Much of this paper is better than most. The point below is possible only because the authors
published the per-patient results and the code they ran.

## What the checks found

**1. The abstract's 96% is not the measured agreement.** Matching the two worksheets of
Additional file 1 on patient code gives 96 patients on each side, each once. The same top label
appears in **89**, which is **92.71%**, with **seven** disagreements. The Results say so
plainly — *"we had 7 patients with discordant subtype calls by the two techniques (7.3%)"* —
but the abstract reports only *"concordant on 96% of the cases"* and *"In four cases ... were
discordant"*, which are the figures after an adjustment, without saying an adjustment was
applied.

**2. The adjustment's description does not fit the file.** The Results say *"3 patients had
their second closest centroids within a distance ≤0.10 ..., one of them concordant with the
call offered by the other technique."* Counting from Table S1: **six** of the seven have a
second centroid within 0.10 on at least one platform, not three; and in **three** of them that
close second is the other platform's call, not one. Three is the number that moves, and 89 + 3
= 92 of 96 = 95.83%, which rounds to the published 96%.

**3. The kappa the Methods promise is never reported.** The Methods say *"The inter-rater
agreement analysis for molecular subtype classification was based on the Cohen's kappa
calculation."* No kappa for the subtype call appears anywhere. It is the one statistic that
matters here: **84.3% of this cohort is called Basal-like**, so two methods that answered
"Basal-like" every time would agree about 84% of the time. Raw agreement cannot separate skill
from prevalence, and kappa is exactly the correction. It is reported for the individual genes
in Additional file 3, but not for the call.

**4. The confidence column does not mean what the paper takes it to mean.** The Results
attribute one sample's low score — *"HUGM-0022 had a low confidence score (0.42) in RNA-Seq due
to extremely similar centroid correlation values"* — to closeness between centroids. In the
authors' own Additional file 6, at lines 93–97 of `subtypePrediction_distributed.R`:

    call.conf[j] <- 1 - cor.test(out$testData[,j], out$centroids[,which(...out$predictions[j])],
                                 method="spearman")$p.value
    call.conf <- round(call.conf, 2)

Confidence is one minus the p-value of the **winning** centroid's own correlation against zero.
The runner-up is never an input, so the column cannot register how close the second call was.
Two of the seven disagreements carry **1.00 on both platforms with different winners**, one of
them with a gap of 0.0104.

**5. The fifth centroid is missing from the published data.** The Methods say classification
used the nearest of five centroids. Additional file 1 publishes four: Basal, Her2, LumA, LumB.
Normal-like is absent from every row, so no call in the paper can be checked against the full
set the classifier used.

**6. "Misclassified" claims a right answer the study does not have.** The Discussion says *"4
samples out of 96 were misclassified"*. Neither platform is a reference standard — nothing here
can say which call was correct when they disagree.

Smaller flags: p-values only as `p < 0.01`; many correlations with no multiplicity correction;
no sample size justification; no limitations section; and the underlying transcript data is
"available from the corresponding author on reasonable request" with no accession.

## What holds

The cohort, both measurement pipelines and every software version are specified. Ethics
approval, consent and funding are declared, and the competing interests are declared fully —
one author holds equity, a board seat and patent applications on PAM50, and a second is also an
inventor. Intraclass correlations come with intervals, Bland-Altman plots show limits of
agreement, and all seven disagreements are printed individually in Tables 1 and 2 rather than
hidden inside a percentage. The RNA-Seq data is centred on a fixed external estrogen-receptor
balanced median rather than on the cohort's own medians, which is the right way to stop the
sample mix deciding the answer. All 96 samples are accounted for.

And the authors published the per-patient outputs and the scoring code. That is why findings
1, 2, 4 and 5 above exist at all: a reader can check them in an afternoon. Most papers of this
kind cannot be checked at all.

## What I could not check

Additional files 2 to 5 — the RNA quality table, the per-gene correlations and both quality
control reports — were not read, so some of what is flagged may be answered there. I did not
read the figures as images, only their captions and the values behind them. I did not rerun
either platform or the classifier; the code was read, not executed. Table 1's asterisks could
not be read from the text rendering, so which cases the authors marked ambiguous is inferred
from their stated rule rather than from the table. PubPeer returned an empty page to both tools
available here; PubMed and Crossref show no correction or retraction. No systematic review was
searched for, and the authors have not been contacted.

Nothing here is a claim about anyone's intent. The Results disclose the raw count, which an
attempt to improve the number would not do.

## Reproducing the checks

`recount.py` rebuilds the agreement from the authors' own published files and reads the
confidence formula out of their code. Standard library only, no network:

    python recount.py 12864_2019_5849_MOESM1_ESM.xlsx 12864_2019_5849_MOESM6_ESM.zip

Both files are open access; the download URLs are in the script's docstring, and it prints the
sha256 of each so you can confirm they are the ones I read. `recount-output.txt` is my run.
