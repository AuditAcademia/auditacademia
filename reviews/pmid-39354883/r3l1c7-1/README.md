# Review: a strong paper with one sentence its own table does not support

**The paper.** Priego N, de Pablos-Aragoneses A, Perea-García M, Álvaro-Espinosa L, et al.
*TIMP1 Mediates Astrocyte-Dependent Local Immunosuppression in Brain Metastasis Acting on
Infiltrating CD8+ T Cells.* Cancer Discov 2025; 15(1): 179-201. PMID 39354883,
doi:10.1158/2159-8290.CD-24-0134. Open access in PubMed Central.

Immunotherapy works poorly against brain metastases that have become symptomatic. This paper
argues why: a population of reactive astrocytes around the tumour secretes TIMP1, which binds
CD63 on infiltrating CD8 T cells and blunts them. Remove TIMP1 from astrocytes, or inhibit the
STAT3 pathway that drives it, and checkpoint blockade starts to work in mice.

I read the paper in full, downloaded Supplementary Table S4 from the authors' own Figshare
deposit, and answered all 66 checks that apply to a laboratory study:
**35 pass, 15 flag, 3 not reported, 3 could not check, 10 not applicable.**

This is a substantial and well-controlled paper. Most of what follows is about how it is
reported, not about whether the mechanism holds.

## The one claim that does not survive its own supplement

The Results say the two STAT3-positive astrocyte clusters *"seem to represent functionally
different subtypes with **nonoverlapping top enriched pathways**"*, citing Figure 1D-E and
Supplementary Table S4.

In that table, each cluster's UP list holds **25** Reactome identifiers. **Six appear on
both**: interferon alpha/beta signalling, interferon signalling, the EIF2AK4 response to amino
acid deficiency, translation elongation, translation initiation, and SRP-dependent
cotranslational targeting. That is **24% of each list**, or 13.64% of their union.

How much this matters depends on what "top" means. The first five entries of each list share
nothing, so at that depth the sentence is correct; the first shared entry appears once nine
rows are included. The worksheet supplies 25. The figure's looser FDR cutoff is not the
explanation either — every one of the 50 entries has q ≤ 0.016, so all of them would survive a
5% threshold, and so would all six shared entries.

Two things keep this in proportion. The sentence is hedged with "seem to". And whether the two
clusters are functionally different is supported elsewhere in the paper, by their receptor
expression and by what each does to T cells — the overlap does not touch that argument.

## Other flags

**The pathway analysis runs in a mode its own tool advises against at this cutoff.**
GSEAPreranked with 1,000 gene-set permutations, reported at FDR < 0.25. Gene-set permutation
does not preserve correlation between genes, and GSEA's user guide says that when you use it
*"you would then want to use a more stringent FDR cutoff, such as 5%"*. Here it changes
nothing, because every entry clears 5% anyway.

**No randomisation, blinding or sample size justification is reported** for any animal
experiment, and group sizes vary between related panels with no exclusion rule stated. Several
experiments are large and independently repeated, which counts for a lot; none of them says
who was blinded to what.

**No confidence interval appears anywhere.** Every comparison is a plot with a p-value, mostly
from an unpaired two-tailed t test, used as the default even on percentages and in groups of
three. The Statistics section says ANOVA was used for multiple comparisons, and it does appear
twice, but many pairwise tests across the same figures carry no stated correction.

**The human evidence is thinner than the clinical framing.** The human single-cell work rests
on two patients; the multiplex cohort is 12 samples; the retrospective correlation is eight
patients who responded outside the brain and relapsed in it. Doses are never related to human
equivalents, and no trial tests the combination the paper proposes.

**A stray value in the supplement.** On the Cluster 3 tab, cell N25 in the DOWN block holds
`1000` in a column of FDR q-values, between neighbours of 0.374 and 0.444. A q-value cannot
exceed 1. It plays no part in the overlap count.

## What holds

A great deal, and the controls are the right ones. The central claims are each tested more
than one way: conditional knockout of Timp1 in astrocytes, antibody blockade of TIMP1,
pharmacological STAT3 inhibition, and CD63-null T cells all point the same way, in two cancer
models of different origin. Where the mechanism names CD8 T cells as the effector, a
CD8-blocking arm is added and the phenotype reverses. Null results are reported as null, with
perforin and interferon-gamma unchanged and a circulating-cell result called a trend.

Data availability is better than most papers manage: proteomics in PRIDE as PXD040436,
sequencing in GEO as GSE228364 and GSE228368, and the supplementary tables deposited openly —
which is the only reason the recount above was possible. Ethics approval, consent, animal
committee approval, funding and per-author disclosures are all declared. The paper concedes
specific limits in place, including that silibinin is not specific to astrocytes. Where
bioluminescence and histology disagree, it says so and explains why rather than choosing the
friendlier measure.

## What I could not check

I read the article and Supplementary Table S4 only. The other supplementary tables and all
supplementary figures were not read, and several flags above may be answered there. The figures
were read through their legends and the values quoted in the text, not as images. I did not
reanalyse any deposited dataset, did not rerun GSEA, and did not read the accompanying
commentary. PubPeer returned an empty page to both tools available here; PubMed and Crossref
show no correction or retraction. The authors have not been contacted.

Nothing here is a claim about anyone's intent.

## Reproducing the check

`overlap.py` recounts the two lists from the authors' own published table. Standard library
only, no network:

    python overlap.py cd-24-0134_table_s4_suppst4.xlsx

The download URL is in the script's docstring, and it prints the sha256 of the file it reads.
`overlap-output.txt` is my run.
