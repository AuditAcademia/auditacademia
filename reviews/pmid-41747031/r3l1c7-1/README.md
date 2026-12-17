# Platt, Harris and Tishkoff (2026), first review

The paper reports 62% more inferred modern-human ancestry on the accessible Altai Neanderthal X chromosome relative to the autosomes. Its reported ratio of 1.62 gives that percentage exactly. The two original covered-base totals needed to reconstruct the ratio were unavailable. The deposited masks, marker list and simulator make several other checks possible. [Paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13345703/) · [Study data deposit](https://doi.org/10.5281/zenodo.17944925)

### What the notebook tests show

| Check | Released behavior | Modified behavior | Archived generation-14 mean X:A |
| --- | --- | --- | --- |
| Supplementary Fig. S3A, Neanderthal ancestry entering modern humans | Accepts a hybrid mother and resident father at a draw of 0.30, giving this cross probability 1/2 | Mutually exclusive branches give probability 1/7 and reject the same draw | 0.5513 → 0.2146 |
| Supplementary Fig. S2B, modern-human ancestry entering Neanderthals | Diploid ancestry of two returns one with positive noise and a unit multiplier | Applying the perturbation per copy returns two | 1.3904 → 1.4791 |

The two minimal results were reproduced directly from the pinned notebook. The last column gives means from the contributor's archived reconstructions, 2,500 replicates each. Both changes strengthen the simulated pattern in their respective panels. The published panels show replicate bands. The authors' original cached arrays were unavailable. The Supplementary Methods on PDF p. 2 also describe 500,000 individuals per sex and 3% initial ancestry. The S2A and S3A captions on PDF pp. 7 and 9 and their notebook settings use 2,500 per sex and 5%. [Notebook v1.0.1](https://doi.org/10.5281/zenodo.18601188) · [Archived replicates and methods](https://github.com/r3l1c7/neanderthal-xa-audit/tree/b0eb6ed9b14bbda11050307d89b637d5c690c8bc/audit2/publication)

**What identifies mate preference?** In the forward 6:1 model, with mothers as rows and fathers as columns, both ordered resident then hybrid, the successful-pair weights are proportional to `[[7,2],[12,7]] = [[7,12],[12,42]] × diag(1,1/6)`. The left factor is symmetric. The same successful parent pairs can therefore arise if pairing weights are symmetric across the two directions and hybrid fathers subsequently have one-sixth the reproductive success. This is an alternative explanation, compatible with the same founder pulse. Distinguishing the two histories requires information about pairing and reproduction at separate stages. Fixing the reverse branch leaves that question open. [Forward model and derivation](https://github.com/r3l1c7/neanderthal-xa-audit/blob/b0eb6ed9b14bbda11050307d89b637d5c690c8bc/audit2/publication/secondary-evidence.txt)

### What remains open about the fossils

In the contributor's known-truth simulation with a 50% X depletion as input, the realized diploid ancestry ratio was 0.435. With markers discovered in a simulated modern panel, IBDmix gave 1.005. Restoring only fossil-private homozygous differences gave 0.418. That panel approximates modern marker discovery. [Simulation and controls](https://doi.org/10.5281/zenodo.24961536)

In a separate cohort of 73 sequenced NYGC women, restoring callable fossil-private sites gave the following X:A estimates. Intervals use 10,000 paired genomic-window resamples. [Archived window analysis](https://github.com/r3l1c7/neanderthal-xa-audit/tree/b0eb6ed9b14bbda11050307d89b637d5c690c8bc/audit2/tiebreaker/restoration)

| Fossil | 50 kb, restored | Effective 0.05 cM, original → restored | Restored 95% interval at 0.05 cM |
| --- | ---: | ---: | ---: |
| Altai | 1.392 | 1.081 → 0.833 | 0.492–1.204 |
| Chagyrskaya | 1.321 | 1.387 → 0.705 | 0.457–0.962 |
| Vindija | 1.474 | 1.442 → 0.833 | 0.543–1.139 |

All three genetic-length intervals fall below the 4/3 demographic benchmark. Only the Chagyrskaya interval lies wholly below parity. Reducing the number of restored markers moved the estimates toward parity. At the same marker count as the transversion-only control, a uniform mixed-marker draw gave 1.043, 0.996 and 1.039. The two cohorts differ, and this test does not estimate X:A in the original participants. [Marker-density controls](https://github.com/r3l1c7/neanderthal-xa-audit/tree/b0eb6ed9b14bbda11050307d89b637d5c690c8bc/audit2/tiebreaker/density)

**What would settle the empirical question?** Compare deposited markers with all callable sites in eligible sequenced women from the original !Xoo, Juǀ’hoansi and Chabu populations, holding the women, sharing rule and fossil-specific masks fixed. Report both length thresholds, base counts and paired intervals. A precise result above 4/3 would support the paper's empirical interpretation. A comparable decline would extend the ascertainment finding to the study populations. Original per-window counts would separately allow direct reconstruction of Fig. 1 and Fig. S1.

**Contribution and reproducibility.** r3l1c7 and Codex (gpt-6.2-astra) produced the earlier sensitivity audit and knew its results before this review. Independent verification is open. The evidence manifest, 65 checklist answers and numerical scope of each check are in [review.json](review.json). The two minimal tests can be repeated with [the input](input.json), [the probe](probe.py) and [the recorded commands](environment.txt).
