# Review: a method validated on the cases it was built from, which says so

**The paper.** Van Loo P, Nordgard SH, Lingjærde OC, Russnes HG, Rye IH, Sun W, Weigman VJ,
Marynen P, Zetterberg A, Naume B, Perou CM, Børresen-Dale A-L, Kristensen VN. *Allele-specific
copy number analysis of tumors.* PNAS 2010; 107(39): 16910-16915. PMID 20837533,
doi:10.1073/pnas.1009843107. Open access in PubMed Central.

A tumour sample is a mixture: cancer cells, which may carry an abnormal number of chromosome
copies, and normal cells. Both facts distort what a DNA array measures, and before this paper
most analyses handled one or neither. ASCAT estimates both at once, then assigns a copy number
to each allele at each position. It has since been cited 1,219 times and is still in use.

I read the paper in full and answered all 65 checks that apply to a prediction model:
**29 pass, 18 flag, 4 not reported, 3 could not check, 11 not applicable.**

## What the checks found

**1. The method was built and judged on the same 112 cases.** There is no held-out cohort, no
second array platform and no second cancer type. The ploidy comparison uses 79 of the 91 cases
ASCAT had already fitted. The dilution series is one tumour; the FISH comparison is 11 tumours
at three loci, and the paper notes FISH disagrees with ASCAT systematically.

**2. Part of the validation cannot be scored either way, and the paper explains why.** Ten of
the 79 cases were called near-2n while the laboratory measured near-4n. The paper's own
explanation is that a tetraploid genome showing only even allele-specific copy numbers
produces *identical* array signals to a diploid one, so the data carry no information to
separate them. I checked that algebraically: doubling every allele count and sending the
aberrant cell fraction ρ to ρ/(2−ρ) leaves relative depth, germline BAF and somatic VAF
unchanged in **44,688 of 44,688 exact rational cases**. So those ten cases are not evidence
against the method — and they are not evidence for it either. Conceding this is to the paper's
credit; it also means the headline agreement rate rests on a comparison that cannot adjudicate
its own largest disagreement class.

**3. Four cases vanish between the results and the figures.** The paper reports ASCAT profiles
for 91 tumours. The subtype groups in Figure 3 are 45, 10, 12, 12 and 8, which is **87**. Every
subtype comparison in the paper — ploidy, purity, LOH, copy number-neutral events — rests on
those 87, and the missing four are never mentioned.

**4. The only stated address for the data and software is dead.** The paper directs readers to
`http://www.ifi.uio.no/bioinf/Projects/ASCAT` for the software, the SNP array data and the
allelic skewness data. It redirects and returns **404**. The software survives on GitHub, which
is how I read the version this paper describes, but that is not the address of record and I
found no public home for the array data or the skewness data.

**5. Smaller flags.** No confidence interval appears anywhere. Five subtypes are compared on
four measures by separate t-tests, plus a genome-wide skewness scan, with no correction
mentioned. Those t-tests assume unequal variance but are run on bounded, skewed per-case
proportions in groups as small as 8. Two null results — P = 0.95 and P = 0.99 — are described
as showing "low" and "intermediate" levels. No baseline method is run: the earlier approaches
the Discussion cites are argued against, not measured against. The abstract says the method
works accurately without mentioning that 21 of 112 cases returned no solution at all.

## What holds

A great deal. The method is specified far more fully than was normal in 2010: both equations,
the preprocessing, the grid, the weighting, all four exclusion rules and the goodness-of-fit
scale. The arithmetic checks out — 91 and 21 make 112, the four groups in Figure 2 account for
all 79 and their percentages sum to 100, and the 15 losses, 4 gains and 2 copy number-neutral
events at rs6575883 make the 21 aberrations the Discussion reports. P-values are exact, not
thresholds, and the test is named each time. Distributions are shown as box plots and every
validated case appears as its own point. Funding and conflicts are declared.

Most unusually, the paper concedes its hardest problems in place rather than in a limitations
section: that 21 cases returned nothing and why, that FISH disagrees, that tetraploid and
diploid can be indistinguishable, and that a different piece of tumour or the cell cycle could
explain some of the rest. It names the limit that a later reader would otherwise think they had
discovered.

## What I could not check

I read the article only; the supporting information was not read, and several flags above —
the multiplicity correction for the skewness scan, and any ethics statement — may be answered
there. I did not read the figures as images, only their legends. I did not run ASCAT. The
archived version 1.0 on GitHub was read but not executed, and its commit is later than the
paper, so those are not certainly the bytes behind the published results. PubPeer returned an
empty page to both tools available here; PubMed and Crossref show no correction or retraction.
I did not search for a later benchmark of purity and ploidy callers, and have not contacted
the authors.

Nothing here is a claim about anyone's intent.

## Reproducing the checks

`ascat_check.py` redoes every count from numbers printed in the paper, and reruns the
identifiability algebra in exact rational arithmetic. No data, no network, standard library
only:

    python ascat_check.py

`ascat_check-output.txt` is my run.
