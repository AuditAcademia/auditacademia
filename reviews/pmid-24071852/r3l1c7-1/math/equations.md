# Two checks on the published copy-number methods

[Zack et al., Nature Genetics (2013)](https://doi.org/10.1038/ng.2760) print both equations on page 9 of the ten-page article PDF. The last ISAR equality fails under the paper’s own definitions. The acceptance expression for a chromosome swap can exceed one or fall below zero. Neither observation establishes what the original software computed.

## The printed ISAR expression can change the neutral value

In “Impurity-corrected GISTIC,” left column, let $\alpha$ be purity, $\tau$ the mean copy number in cancer cells, $q$ their copy number at a locus and $D$ the mixture mean. Assume $0<\alpha\leq 1$ and $\tau>0$. The first three equations agree.

$$
D=\alpha\tau+2(1-\alpha),\quad R=\frac{\alpha q+2(1-\alpha)}{D},\quad q=\frac{DR-2(1-\alpha)}{\alpha}.
$$

Dividing both terms in $q$ by $\tau$ gives the intended ratio $C$. The final printed expression $P$ loses the factor $D/\tau$ on its first term.

$$
C=\frac{DR-2(1-\alpha)}{\alpha\tau},\quad P=\frac{R}{\alpha}-\frac{2(1-\alpha)}{\alpha\tau},\quad P-C=\frac{R(1-\alpha)(\tau-2)}{\alpha\tau}.
$$

With $\alpha=1/2$ and $\tau=4$, the mixed mean is 3. The three-copy example crosses the neutral ratio of one.

| $q$ | Observed $R$ | Intended $C$ | Printed $P$ |
|---:|---:|---:|---:|
| 2 | 2/3 | 1/2 | 5/6 |
| 3 | 5/6 | 3/4 | 7/6 |
| 4 | 1 | 1 | 3/2 |
| 5 | 7/6 | 5/4 | 11/6 |

For positive $R$ and mixed samples, the residual has the sign of $\tau-2$. It vanishes at purity one or ploidy two. A relative loss crosses above one exactly when $D/\tau<R<1$. Subtracting a sample-wide offset would leave a slope ratio of $\tau/D$ between $P$ and $C$. A changed definition of $R$ in the last line could absorb that factor, but the paper gives no such change. Computing $q$ from the preceding line and dividing by $\tau$ would avoid the error entirely.

The article reports mean ploidy 3.31 after one genome doubling (p. 1135). The worked value of four is illustrative. Page 9 says samples without ABSOLUTE calls retained $R$. Neither the plotted distributions nor this algebra identifies downstream calls.

## A lower bound from two unpaired plots

Figure 1a (p. 1135) shows separate purity and ploidy distributions for 3,847 samples in ten lineages. Evaluate $P$ at the reference input $R=1$. At noninteger ploidy this need not correspond to a real locus. For a limit $h>1$, $P>h$ exactly when $\tau>2$ and

$$
\alpha < \frac{\tau-2}{h\tau-2}.
$$

Within a lineage of size $n$, sort ploidies high to low. For each $k$ with $\tau_k>2$, count the purities $L_k$ strictly below the cutoff at $\tau_k$. Every one of the top $k$ ploidies crosses the limit with any of those $L_k$ purities. At least $k+L_k-n$ pairs must overlap. The largest such bound, or zero if none is positive, is the **exact minimum** $b$. To attain it, set aside the $b$ highest ploidies and the $b$ lowest purities. Pair the rest high to high. At rank $k>b$, at least $k-b$ purities meet or exceed its cutoff by the definition of $b$. Thus none of the remaining pairs crosses. Pair the set-aside values arbitrarily.

Sum these minima across lineages, separately for each limit. Set the open-ended 5+ row to five, increase every purity by $s$ up to one and decrease every ploidy by $s$. The shifts test sensitivity. They have no assigned coverage probability.

| $s$ | Axis >1.10 | Axis >1.30 | Tick endpoints >1.10 | Tick endpoints >1.30 | Piecewise >1.10 | Piecewise >1.30 |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 579 | 57 | 553 | 54 | 559 | 57 |
| 0.02 | 483 | 34 | 462 | 30 | 467 | 34 |
| 0.03 | 443 | 23 | 422 | 21 | 429 | 23 |
| 0.05 | 382 | 3 | 369 | 2 | 371 | 3 |

For example, at $s=0.02$ and $h=1.30$ the primary calibration gives $137+170-292=15$ in LUAD and $142+138-261=19$ in LUSC. These 34 crossings are forced under that calibration. The limits refer to raw ratios, so these counts cannot be interpreted as numbers of false GISTIC calls.

The primary calibration uses the purity axis endpoints and its midpoint, with ploidy units from the 1 and 2 ticks. The top purity tick is 0.25 PDF points below the axis top. The alternatives use straight lines between outer tick positions or linear interpolation between adjacent ticks on both axes. The script groups purity dots by the ten contiguous drawing runs, since dots at adjacent edges can trade horizontal order. Each count matches the corresponding ploidy panel. No within-sample identity is inferred.

## The chromosome-swap expression can fall outside the probability range

“Correlation analysis” runs from bottom left to top right on PDF p. 9. Here $A$ and $D$ count amplified and deleted markers per sample $j$. Superscript 0 indicates baseline and $t+1$ the proposed state. The authors describe slowly increasing temperature factors. They give no numerical schedule.

$$
E=T_{\rm amp}\sum_j\frac{A_j^{t+1}-A_j^0}{A_j^0+1}
+T_{\rm del}\sum_j\frac{D_j^{t+1}-D_j^0}{D_j^0+1},\qquad p=1-E.
$$

Take two samples of one lineage with unchanged deletion counts and two chromosomes carrying $(1,0)$ and $(0,9)$ amplified markers. Baseline totals are $(1,9)$. A proposal can start at baseline after an identity permutation. The table uses illustrative $T_{\rm amp}=1$.

| Proposed swap | Proposed totals | $E$ | Printed $p$ |
|---|---:|---:|---:|
| First chromosome from baseline | (0, 10) | −2/5 | 7/5 |
| Second chromosome from baseline | (10, 0) | 18/5 | −13/5 |
| Reverse the first swap | (1, 9) | 0 | 1 |

For baseline counts $x<y$, transferring $k>0$ markers from the first sample to the second changes the signed amplification sum by $k[1/(y+1)-1/(x+1)]<0$. From baseline, with unchanged deletions, this gives $p>1$ for every positive amplification factor. From other states the change alone cannot determine $p$. An opposing deletion term can cancel it. The rule scores deviations from baseline, so returning to baseline has $p=1$. A one-way effect on the actual chain has not been established.

Even clamping the value to the unit interval leaves equal baselines blind to redistribution. Moving from $(10,10)$ to $(15,5)$ gives $5/11-5/11=0$. Alternative losses or acceptance rules require additional assumptions.

Main Fig. 4c and Supplementary Fig. 4c,d (supplement PDF p. 7) show close aggregate distributions. Such agreement is compatible with an effective implementation and cannot establish preservation for each sample. The legend on supplement p. 8 describes the plots labeled e and f under c and d. Neither PDF supplies another equation. Verification requires the actual acceptance rule, temperature schedule, stopping condition and final per-sample deviations. Page 9 links these permutations to controlled SCNA correlations and SCNA associations with genome doubling. The mutation analysis uses a separate procedure.

## Reproduction

Run in this directory with Python 3.10 or newer. The first script uses only the standard library. The second uses PyMuPDF 1.25.1 and checks the input PDF’s SHA-256 digest. The supplied article stays local.

~~~sh
python check_equations.py
python check_margins.py /path/to/pan-cancer.pdf margin_checks.csv
~~~

[Exact examples](equation_checks.txt) include checks on 1,560 synthetic ISAR inputs and 5,000 chromosome proposals. [Aggregate bounds](margin_checks.csv) include the counts and rounded cutoffs giving each positive bound. The script uses exact fractions after extracting the PDF coordinates. It checks every minimum by evaluating the printed ratio on a constructed assignment and tests the method against exhaustive permutations of a small example.
