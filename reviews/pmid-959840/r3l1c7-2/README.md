# One enzyme band in each of 27 tumors. How many cells started them?

**Peter C. Nowell, The Clonal Evolution of Tumor Cell Populations, Science 194 (1976), 23–28.** [Read the original](https://bpb-us-w1.wpmucdn.com/sites.usc.edu/dist/5/476/files/2019/12/Nowell1976.pdf) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/959840/) · [Arithmetic](math.md) · [Follow the citations](trace.md) · [How chromosome errors were counted](rates.md)

If two neighboring cells look identical to a test, what would their descendants have to do for that test to count them as two? This problem matters on the first page of Nowell’s paper. The investigators he cites worked out how often two starting cells could give the same result as one.

## Who says so?

Nowell was a pathologist at the University of Pennsylvania. He acknowledges partial US Public Health Service support (note 43). He combined studies of chromosomes, enzyme forms and antibody production with observations of progression in patients and experimental tumors. The 1976 paper offers a hypothesis and a diagram. There is no new patient cohort, fitted trend line or pooled estimate for all cancers.

Read the first and last pages together. On p. 23 Nowell interprets the active X chromosome as pointing to a single precursor. He also allows a few contributing cells, hereditary and viral exceptions, and many cells initially affected in the same tissue. The summary on p. 28 describes a proposal. How far do the actual measurements take it?

## What got counted?

In [reference 4, Linder and Gartler, Table 1](https://courses.washington.edu/gs466/readings/gartler.pdf#page=2), five women could express either form A or form B of the enzyme G6PD in different cells. The investigators measured enzyme activity in pieces of uterine muscle and in benign fibroids.

| Material | A alone | B alone | Both detected | Total |
| --- | ---: | ---: | ---: | ---: |
| Normal muscle samples | 0 | 1 | 85 | 86 |
| Fibroids | 17 | 10 | 0 | 27 |

All five women had some A-only and some B-only fibroids. The difference from normal pieces is striking. A minority form contributing less than about 5% of the enzyme activity could escape detection. That limit concerns activity. It need not equal the percentage of cells.

**The important calculation is on [page 69](https://courses.washington.edu/gs466/readings/gartler.pdf#page=3).** Adjacent cells often belong to the same patch of tissue and carry the same active X. Under the authors’ patch model, two adjacent starters would yield a single form with probability about 0.96. Treating the tumors as independent gives

    0.96 × 0.96 × … (27 factors) = 0.33214

So even with **two** starters each time, about one run in three would look this uniform. The investigators themselves said they could not exclude two. The 33% describes the chance of the observation given a model. It cannot tell us the probability that the tumors had two founders. The 27 tumors also came from just five people.

If the two cells instead drew forms independently with equal chances, the same run would occur about once in 134 million. The data stayed put. The assumption about **where the cells came from** did all that work. [The calculations](math.md) also show why the source’s example with seven cells depends on their layout.

This qualification applies to the enzyme argument. A rare shared chromosome rearrangement can carry much more information about ancestry. Even a well established common ancestor of the cells still present leaves open what happened to cells that disappeared before sampling.

## Where did the extra denominator go?

On p. 25 Nowell asks for a stronger conclusion than seeing more abnormal cells. He suggests that each division itself has become more error prone, allowing selection of increasingly aggressive descendants. He expressly considers the extra divisions in growing tissue.

Suppose one population undergoes 1,000 divisions with an error probability of 1% and another undergoes 10,000 with a probability of 0.1%. Both average ten new errors. A tissue sample adds further uncertainty. Some descendants die, some expand and only a subset of cells yield a readable chromosome spread. Each process changes the number we see.

Reference 21 groups five works. Their settings include [primary and transplanted mouse tumors](https://doi.org/10.1093/jnci/31.5.1239), [hybrid cell variants](https://pubmed.ncbi.nlm.nih.gov/4834408/) and patients at diagnosis. [Lawler and colleagues](https://pubmed.ncbi.nlm.nih.gov/1060174/) attempted chromosome banding in 93 cases of acute leukemia at diagnosis and described difficulties seeing the bands. This is evidence about the chromosomes visible then. The Science article gives no combined counts of new errors and observed divisions in comparable tumor and normal populations. I checked the bibliographic records for the two laboratory studies and the clinical abstract. I did not reconstruct every experiment in reference 21.

**Correction.** My earlier account of [Lengauer et al. (1997)](https://pubmed.ncbi.nlm.nih.gov/9121588/) made their rate sound like a direct count of errors at division. The same authors’ [Figure 1c in 1998](https://www.nature.com/articles/25292/figures/1) describes an established rectal cancer cell line, SW837, grown as a clone for 25 generations. They counted fluorescent signals for chromosomes 3 and 12 in the descendants. The reported rate above 0.01 per chromosome per generation is an inference from cultured material. I could verify the example and the abstract, but could not recover the original rate calculation.

This matters because descendants can disappear or outgrow their neighbors. [Thompson and Compton](https://pmc.ncbi.nlm.nih.gov/articles/PMC2265570/#fig3) compared recently separated daughter cells and later colonies. The population with more immediate errors in one comparison retained fewer deviations in culture. In a [2019 organoid study](https://www.nature.com/articles/s41588-019-0399-6/figures/1), I count 2,775 filmed divisions in Figure 1c. These later studies strengthen the evidence for ongoing errors in some cultures. They leave open when the rate changed in patients. [Compare the measurements, including original patient tissue](rates.md).

The distinction matters to the debate on the same page. Nowell answers an objection about variants appearing faster than expected by appealing to increased instability. That answer needs an independent estimate of the increased rate. Inferring it from the excess of variants and then using it to explain the same excess would be circular. Independent observations of division errors can break that circle.

## Did the explanation get built into the definition?

On p. 24 the model defines the first neoplastic change partly by the growth advantage it confers. Finding that its first successful cell has an advantage follows from that definition. The real test comes later. Could an independently measured trait predict which branch expands, ahead of observing the winner?

Three observations would help separate the explanations.

- **Lineage.** Track distinguishable ancestors across early and late regions, including the surrounding normal patches. Several independent lineages contributing early would weaken an exact one-founder account even if one eventually dominated.
- **Timing.** Compare new errors per division before and after the change in behavior. Nowell himself describes a reverse sequence on p. 26. Rapid growth can impair local circulation. Nutrient shortage may then increase division errors. Both directions could operate.
- **Selection.** Compare the subsequent expansion of branches with and without the proposed advantage in comparable surroundings. A growing branch may have benefited from location, a change in immune pressure, chance survival or another linked trait. A marker identifying that branch need not have caused its success.

Nowell’s note 1 includes heritable changes in regulation in his broad use of “mutant”. Calling every change in the model a demonstrated DNA sequence mutation would make the claim stronger than the one he wrote.

## What did the diagram leave out?

Figure 1 already has a losing branch. Follow the arrows. The surviving path goes from 46 to 47 to 49 to 98 to 97 chromosomes. The cell marked 48 is on a side branch. The large jump is a doubling. Nowell calls the numbers illustrative and discusses doubling and loss on p. 26. There is no measured time scale from which to calculate a speed of progression.

The argument is vulnerable elsewhere. A single diagram places invasion, spread and drug resistance alongside an increasingly altered chromosome pattern. The drawing supplies no count of how often those events occurred in that order. Nowell cites some serial observations, including rat sarcomas, and explicitly acknowledges on p. 25 that most chromosome studies captured a single time point and correlation alone cannot establish cause.

## Could the tissue change the result?

The article includes infection, immune pressure, nutrition and treatment in Table 1. It offers no joint measurement of local inflammation, microbial exposure and lineage history in the fibroids. Two later comparisons put boundaries on the inference.

- In [localized gastric MALT lymphoma](https://pubmed.ncbi.nlm.nih.gov/11250988/), 77 of 97 patients reached complete endoscopic and histological remission after clearance of H. pylori. In a subset with a detectable clone at diagnosis and adequate molecular follow-up, 20 of 44 still showed a related molecular band after remission. The clinical finding and the lineage marker can come apart.
- In [mice recovering from colitis](https://pubmed.ncbi.nlm.nih.gov/37652012/), epithelial repair involved extensive expansion of a few progenitors. Tissue repair can generate a pattern of shared ancestry. These mice do not establish an inflammatory origin for human fibroids.

Such observations give tissue conditions a role worth measuring. They do not assign the cause of a specific tumor to infection, inflammation or a mutation.

## My judgment

**The evidence supports common ancestry in many sampled populations and selection as a plausible explanation for some changes.** The enzyme result cannot resolve one versus a few founders. A general increase in new errors per division preceding and enabling progression needs separate evidence. The paper does not estimate how often that full chain occurs.

In [his retrospective](https://garfield.library.upenn.edu/classics1988/A1988N002000002.pdf), Nowell described “little firm evidence” for the mechanisms he had proposed to explain increased instability. He continued to support the broader model. That distinction matters.

A [later study citing Nowell](https://www.nature.com/articles/s41586-025-09930-y#ref-CR10) found evidence consistent with multiple early lineages in hereditary colorectal polyps. I checked all 123 sample records. Two cutoff descriptions change four polyp classifications across two assays. The evidence for multiple lineages survives. [See the rows and denominators](trace.md).

## Reproduce the checks

Run `python check.py` with Python 3.10 or later for the historical tables, figure and sensitivity examples. For the citation trace, save [the count file](https://raw.githubusercontent.com/cancersysbio/HTAN-FAP/12cde59272c815a2cd2985e38cd5f9539f22baa6/bulk_analyses/data/clonal_count_estimation/clonal_SNVs_WES_WGS.csv) as `counts.csv` and [Supplementary Table 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09930-y/MediaObjects/41586_2025_9930_MOESM4_ESM.csv) as `meta.csv`. Keep review.json beside check.py. Run `python check.py counts.csv meta.csv`. The [archived ZIP](https://zenodo.org/records/17372231) can replace counts.csv. Both inputs yielded the same [results](results.txt). No archived software ran. The script validates the file hashes, stage, donor, availability and stored calls. It starts at published counts and makes no new calls from sequence reads.

I read critiques and the paper’s summary before checking the sources. This was a targeted, unblinded review. The accompanying checklist distinguishes findings in the 1976 synthesis from checks on earlier and later work.
