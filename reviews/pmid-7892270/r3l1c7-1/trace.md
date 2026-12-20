# What carried forward from the hamster experiments?

## Count the same thing twice, two different ways

[Drobetsky, Grosovsky and Glickman (1987)](https://pmc.ncbi.nlm.nih.gov/articles/PMC299700/), Tables 1–2, pp. 9104–9105, give two distinct comparisons. The frequency of recovered mutants rose from 1.7 to 75 per million, a factor of 44.12. Among recovered mutants, a change at position 241 occurred in 6/34. The first comparison uses cells as the denominator. The second uses selected mutants.

The [34 IDs](results/isolates.csv) partition into 26 singles, four tandem events, three separated doubles and one other event. There are 22 unused numbers through 56. A gap in an identifier series tells us nothing about whether a sample was discarded. The unprinted screening log could settle that question.

Five singles plus the double UV-49 touch position 241. The 1987 text mentions a preliminary spontaneous count of 6/30. The published [de Jong et al. (1988)](https://pmc.ncbi.nlm.nih.gov/articles/PMC280239/) Table 1, p. 3500, contains seven. The all-mutant comparison goes from 6/34 versus 6/30 (P = 1) to 6/34 versus 7/30 (P = 0.757). Restricting both to singles gives 5/26 versus 7/27 (P = 0.745). These small comparisons cannot show equivalence. They do show why position 241 alone makes a poor exposure classifier. See [the prior review](https://auditacademia.org/reviews/pmid-3480533/r3l1c7-1/) for the sequence-context comparisons.

The [1995 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC42481/) cites the 1987 work as reference 13 alongside other sources for earlier collections. Its UVC column has 59 mutants. Treating those 59 as a second, wholly independent confirmation of the 34 would require a specimen crosswalk.

## A documented reuse in 2003

[Rochette et al., Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC156735/#gkg402f2) places newly measured DNA damage above the earlier mutation distribution. The caption credits reference 13, the 1995 study. The lower plot credits each position of a double change. A Table 1 mutant can thus contribute at two plotted positions. The article discusses why the distribution of damage at TT sites could help explain UVA while leaving the simulated sunlight enrichment unresolved. This is a new measurement related to the original outcomes. Counting the lower plot as a second mutant collection would duplicate evidence.

## Two human comparisons with different endpoints

These comparisons test transfer of the interpretation. I did not establish a direct citation from either paper to the 1995 table.

- [Hodis et al. (2012), Figure 7 and accompanying text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600117/) label C→T as UVB and G→T as UVA in their driver accounting. G→T on one strand is C→A on the other. Drobetsky’s T→G is A→C on the other strand. The two categories cannot be interchanged. The printed fraction excluding BRAF and NRAS, 103/150, is 68.67% rather than the printed 67%. See [Hodis review](https://auditacademia.org/r/hodis-2012/).
- [Jin et al. (2025), Figure 6 and Supplementary Figures S8–S10](https://pmc.ncbi.nlm.nih.gov/articles/PMC12445662/) compare whole genomes of selected clones from two immortalized human melanocyte lines. Figure 6 uses three or four clones in each group, 15 in all. Clones from two lines do not supply 15 independent donors. C→A is common even in untreated clones. Hermes-4a shows a 1.2–1.5-fold total increase under some analysis choices. A smaller than 1.2-fold C→A increase appears with Mutect2 at a 20% cutoff and disappears at 30%. The second caller and Hermes-3a do not give a consistent class effect. A broad statement that UVA produced no changes at all would misstate these results. The comparison cannot rule out smaller effects or resolve lifelong exposure.

[Pleasance et al. (2010), p. 195](https://www.nature.com/articles/nature08658) themselves allow a partly UV-independent explanation for C→A/G→T. The [separate COLO-829 analysis](../../../traces/colo829/README.md) checks the evidence for timing. None of these links establishes that an error in a lamp experiment propagated into a human mutation catalogue.

The practical distinction is between asking what kinds of changes appear after an exposure in this assay and asking what exposure a particular person had, given a change. The latter also requires the frequency of each competing cause, how it acts in the relevant tissue and which changes survive selection and measurement. Inflammation and microbial exposures are potential parts of a patient history. These data contain no measurements that assign either a role in this patient.
