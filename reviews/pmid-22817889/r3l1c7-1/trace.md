# From a recurrent site to a proposed drug target

[Original report](https://pmc.ncbi.nlm.nih.gov/articles/PMC3600117/) · [Calculations](README.md) · [Audit Academia trace](https://auditacademia.org/t/hodis-2012.reuse.stk19/)

## What the 2012 paper measured

Pages 253–254, Figure 2B and [the event index](results/events.csv) contain four STK19 D89N records, one P90L and one W289 stop. The stop shares a specimen with D89N. S4A lists the S5 transcript uc011dow.1 in the alternative annotations of the first five changes. It is absent from that field for the stop and an intronic record. The exact S5 inputs remain uncertain. S6 includes none of the four discovery D89N calls. S8 shows two agreeing tumor assays per positive but no matched normal genotypes for the three extension positives.

## What traveled downstream

- The [Broad Institute release](https://www.broadinstitute.org/news/new-melanoma-mutations-linked-sun) repeated six new genes and rounded the pooled RAC1 proportion to 4%. Most discovery hotspot records came from cultures derived from metastases.
- [Garraway and Lander, 2013](https://doi.org/10.1016/j.cell.2013.03.002) cite Hodis alongside other approaches to variable background rates on p. 19. Pages 20 and 24 mention RAC1 and recurrent changes in SWI/SNF components alongside another melanoma study. They do not repeat a specific ARID2 q-value or rely on a later STK19 phosphorylation experiment.
- [Yin et al., 2019](https://doi.org/10.1016/j.cell.2019.01.002) proposed an NRAS phosphorylation mechanism and drug strategy around STK19 D89N. The [publisher bibliography](https://api.crossref.org/works/10.1016/j.cell.2019.01.002) includes Hodis as bib33. Citation supports a connection. Each later experimental claim requires its own evidence.
- [Rodríguez-Martínez et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7298618/) identified a start 110 amino acids downstream and challenged the kinase interpretation. [Yin and colleagues replied](https://pubmed.ncbi.nlm.nih.gov/32531246/). A short protein cannot carry either of the two upstream substitutions. The original DNA observations still exist.
- [Alkallas et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC8832745/) explicitly identify Hodis S4A in data availability. Their pooled 1,014-melanoma analysis raises an annotation issue at STK19 in Extended Data Fig. 3b–c and finds changes in SWI/SNF components including ARID2 in Fig. 4c of the extended data. This analysis used a different method and shared some observations. Reuse of S4A does not show reuse of S11 or its p-values.
- [Selvam et al., 2023, Fig. 3b–c and f–h](https://www.nature.com/articles/s41467-023-38265-3) found increased photoproduct formation at the D89 site in melanocytes. In their separate in vitro comparison the ETS1-bound site had up to 180-fold increased lesion formation. Local damage, repair, fixation and selection are distinct. A damage measurement cannot be multiplied into the 2012 q-value.
- [Li et al., 2024, Fig. 1](https://www.nature.com/articles/s41598-024-64840-9) resolved three winged helix domains without a kinase domain in the studied structure. [Li et al., 2026, abstract](https://pubmed.ncbi.nlm.nih.gov/42069199/) report long RNA, minimal corresponding protein and RAS binding, with no evidence of phosphorylation of NRAS or KRAS at S89. The authors still observe signaling effects. The RAS residue and the disputed STK19 residue belong to different proteins.

## Counterchecks

[Mar et al., primary melanoma series](https://pubmed.ncbi.nlm.nih.gov/25043693/) report RAC1 P29S in 3.3% of 814 primaries. The zero among 15 here cannot establish a culture artifact. Figure 4 in Hodis supports altered RAC1 activity in the tested cell backgrounds. [A 2006 study of primary fibroblasts](https://doi.org/10.1038/sj.jid.5700093) found C to T changes at shared sites after either UVA or UVB. That limits wavelength attribution without measuring exposure in the melanoma cohort.

The original series lacks site-level damage and repair measurements and a matched time series. It also lacks a microbial assay or an inflammatory score linked to these lesions. A possible influence on selection by the tissue environment remains untested. The data support neither a specific microbial cause nor a unique initiating mutation. Whether any of the original five samples expressed the disputed protein form remains unknown.
