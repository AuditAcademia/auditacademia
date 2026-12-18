# Review: a benchmark whose own numbers mostly hold, and two that do not

**The paper.** Wu AJ, Perera A, Kularatnarajah L, Korsakova A, Pitt JJ. *Mutational signature
assignment heterogeneity is widespread and can be addressed by ensemble approaches.*
Brief Bioinform 2023; 24(6): bbad331. PMID 37742051, doi:10.1093/bib/bbad331. Open access
under CC BY 4.0.

Mutational signatures are patterns of DNA damage read off a tumour's genome. One of them,
SBS3, is used as a marker of homologous recombination deficiency, which can make a tumour
eligible for PARP inhibitor therapy. This study ran five published tools over the same public
tumour catalogues and asked how much they agree. The answer is: often not much, and least of
all for SBS3.

I read the paper in full and answered all 62 checks that apply to a computational reanalysis:
**29 pass, 14 flag, 2 not reported, 6 could not check, 11 not applicable.**

This is mostly a paper that holds up. Its central finding is well made, its arithmetic is
sound where it can be checked, its code is public, and its language is careful. Two things
do not hold.

## What does not hold

**1. The abstract and the Results give different ranges for the same two statistics.**
The abstract says tools varied "qualitatively (Jaccard index = 0.38–0.83) and quantitatively
(Kendall tau-b = 0.18–0.76)". The Results say overlap "ranged from partial (J = 0.45) to high
(J = 0.86)" and that correlation "varied drastically (mean tau-b = 0.35–0.83)". Both passages
describe the same thing: variation between tools after uniformly applying Refit. **No endpoint
of either range agrees**, and nothing says they are different analyses.

They do not differ randomly. Both abstract ranges sit below the Results' ranges at each end,
so agreement between tools reads as worse in the abstract than in the body. Most readers see
only the abstract.

**2. The reference set is named by a version that does not hold the number of signatures
reported.** The Methods say "we assigned COSMIC v3 SBS96 signatures (n = 78)". The GRCh37
whole-genome COSMIC v3 file holds **67**; the release that holds 78 is **v3.2**. Elsewhere the
paper refers to COSMIC **v3.3**, which holds 79. For a paper whose subject is the lack of
standardisation, and every count in which depends on which signatures were in the fit, the
reference release should be unambiguous.

Both are the kind of thing a copy-edit would catch, and the likeliest explanation for each is
a slip rather than an error in the analysis. Neither can be resolved from the paper.

## Smaller flags

No confidence interval appears for any agreement statistic. P-values are given as thresholds
rather than exact values, and one is printed as `P = 0.0`, which no test produces. Ten tool
pairs are compared across 37 cancer types and every signature, with no correction for multiple
comparisons. Two choices that drive the results — the 5% activity threshold, and the rule that
Refit must always keep SBS1 and SBS5 — are stated in a table note and explained only in the
supplement. Correlation is the paper's main instrument and no scatter plot of the paired
activities behind any correlation is shown. There is no competing-interests statement in the
open-access version, and the authors built, benchmarked and host the tool the paper recommends.

## What holds

The arithmetic checks out wherever the paper prints enough to check it: 47 and 30 make the 77
bi-allelic cases, 560 less 77 gives the 483 reported, 28 of 95 is the "~29%" stated, and
19.7% and 37.9% of 198 tumours are 39 and 75 samples, a ratio of 1.92 which supports "nearly
doubled". Denominators are stated everywhere. Every sample is accounted for, including the 17
excluded as invalid with the rule given. The statistical tests fit the data, including the
choice of Kendall tau-b for activities full of ties and zeros. Code and synthetic data are
public on GitHub. The ensemble is tested rather than fitted: the voting rules have no learned
parameters, the synthetic benchmark has known truth, and leave-one-out results are reported.
The language is measured and survives being read literally.

The central result is also what the mathematics predicts. SBS3 sits close to SBS5 and SBS40 in
the 96-channel space, so the share attributed to it is weakly determined, and the paper's
finding that flatter signatures disagree more is what that structure implies.

## What I could not check

I read the figures only through their captions, not as images, so four checks about axes,
baselines and whether individual points are plotted could not be judged, and the confusion
matrix behind the predictive values in Figure 5 could not be rebuilt. The supplementary
methods, figures and tables were not read, and some of what is flagged above may be answered
there. PubPeer returned an empty page to both tools available here, so an existing comment
thread would not have been seen; PubMed and Crossref show no correction or retraction. I did
not search for a systematic review, did not rerun any of the five tools, and have not
contacted the authors.

Nothing here is a claim about anyone's intent.

## Reproducing the checks

`wu_check.py` redoes every count from figures printed in the paper. It needs no data and no
network:

    python wu_check.py

To check the COSMIC signature counts too, pass the public SigProfilerAssignment wheel:

    python wu_check.py sigprofilerassignment-1.1.6-py3-none-any.whl

The script prints the sha256 of the wheel it reads, and reads it as a zip archive without
executing any code in it. `wu_check-output.txt` is my run.
