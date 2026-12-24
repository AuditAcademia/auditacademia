# Where did “per patient” come from?

[Original review](README.md) · [Inputs and calculations](reproduce.md)

The lower panel of [PCAWG Figure 2a](https://pmc.ncbi.nlm.nih.gov/articles/PMC7025898/#Fig2) divides each count by the number of tumors with a positive count in that category. Page 84 uses the much shorter phrase “per tumour”. Someone quoting just the prose could lose the restriction. Page 85 supplies the check. There were 785 noncoding point calls across the 2,583 patients in the figure caption.

| Source | What a reader encounters | What the citation shows |
| --- | --- | --- |
| [Das et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7645150/) | The discussion of PCAWG gives 91% with a driver and a mean of 4.6 per tumor. It also describes early chromothripsis in melanoma. | The Campbell et al. entry B6 points directly to the study under review. The prose leaves the positive-only denominator implicit and broadens the acral example. |
| [Mirzadeh Azad and Atlasi, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8303223/) | The review gives 785/5,913 followed by averages of 4.6, 2.6 and 1.2. | The PCAWG source cited in that discussion, reference 115, is the noncoding companion by Rheinbay et al. This is a numerical match, without evidence of a direct copy from the umbrella paper. |
| [Castro-Mondragon et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9757053/) | The introduction calls 1.2 noncoding and 2.6 coding point events averages per patient. | Reference 8 names Rheinbay et al. The comparison is background to the later analysis. We did not find that its models took these averages as inputs. |

[The companion article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7054214/) cites the umbrella study at reference 5. I could not locate the trio of driver averages in its article body. The umbrella paper’s own reference 4 gives 2,693 in the companion title. The DOI resolves to a published title giving 2,658. Follow the DOI and check the version. These records establish how the numbers are presented. They do not identify who read which version or prove a copying chain.

### What changed in public communication?

The [Ontario Institute for Cancer Research backgrounder](https://oicr.on.ca/backgrounder-pan-cancer-project/) on 5 February 2020 describes a causative genetic change in more than 95% of cancers studied. It also gives 95% in the summary. If it means the residual 5.3% without an identified event in the paper, the complement is 94.7%, which rounds to 95%. The release covers a project with several publications, so a different freeze is possible. The larger issue is the shift from a computationally inferred driver to an identified cause for a patient. The paper’s measurements cannot by themselves assign that role.

### Which retrotransposition count traveled?

[Giunta et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8180541/) repeat 19,166 and cite [Rodriguez-Martin et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7058536/) at reference 24. That is an appropriate source for the event count. Its Table 2 contains 19,166 events across a study of 2,954 samples. The difficulty arises when applying that number to the 2,583 white-listed cases in the umbrella study. [The sample join](catalogues.txt) quantifies the difference.

I found no downstream correction to the specific L1 frequency wording in this targeted search. The [formal correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC9931570/) addresses affiliations. The trace covers checked examples, not a complete census of citations.

### A citation that keeps the denominators

Among 2,583 selected PCAWG tumors, the reported 5,913 candidate driver point mutations included 785 noncoding calls. This corresponds to about 0.30 noncoding calls per tumor overall and about 1.2 among tumors with at least one. Coding calls were more frequent on both scales.
