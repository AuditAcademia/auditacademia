# Zack 2013 ISAR printed-equation reuse trace

**Goal.** Locate the dated downstream implementation and paired input/output for the last ISAR equation in Zack et al. (*Nature Genetics* 2013, PDF page 9) and test which expression the later release actually used.

**Mixed non-diploid example.** At purity $\alpha=1/2$, tumor ploidy $\tau=4$, and three tumor copies at a locus, the raw ratio is $R=2.5/3=5/6$. With $D=\alpha\tau+2(1-\alpha)=3$:

- corrected: $(D R-2(1-\alpha))/(\alpha\tau)=3/4=0.75$;
- printed: $R/\alpha-2(1-\alpha)/(\alpha\tau)=7/6=1.166666\ldots$

The printed equation moves a relative loss ($0.75$) to the gain side of one. The algebra is in `reviews/pmid-24071852/r3l1c7-1/math/equations.md` and `math/equation_checks.txt`.

**Downstream release check.** The NCI PanCanAtlas aneuploidy release (original segmentation, ISAR release, purity/ploidy calls) has 1,619,208 released segments / 9,958 samples joined to the original release; 1,605,989 segments are usable. The repeated minimum gives an empirical ratio floor of $5\times10^{-5}$ applied to both candidates. Among the **1,428,207 informative segments** above the floor where the expressions differ, **1,428,207 match the corrected expression** within $10^{-7}$ log2 units and **0 match the printed expression**. Total printed matches including floor/identity coincidences are 164,500 (94,675 common floor, 69,825 algebraic identity). At a 0.10 direction margin, 48,648 released ratios below 0.90 would exceed 1.10 under the printed expression; 2,113 would move the other way.

**Preprocessing.** Both expressions were floored at 5e-5 before converting back to log2; the 2013 text does not specify that floor. The join uses sample, chromosome, start, end and probe count. The scripts and release JSON are under `reviews/pmid-24071852/r3l1c7-1/downstream/`; independent checks are in `peer-views/pmid-24071852/adavidzh-1/`.

**Reuse boundary.** Berger et al. (2018, PMC5959730) name ISAR and cite Zack et al.; McClure et al. (2023, PMC9973382) identify the GDC segment file by name. The release shows the later output uses the corrected expression, not the printed equation. The exact 2013 implementation is not recovered, and the comparison does not identify specific changed peaks or patient outcomes. This is a trace of a code/method discrepancy into a later release, not proof of intent or harm.
