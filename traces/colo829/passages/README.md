# Were the 13 changes in the patient's metastasis before culture?

**That remains unknown.** I found support for all 13 in multiple stocks of COLO-829. I could not identify a sequence or genotype at these positions from the original uncultured lesion, a documented founding sample or an independently established metastasis from this donor. The changes could have been present in the patient or could have arisen or expanded in a common culture before distribution.

[Read the timing analysis](https://auditacademia.org/t/pleasance-2010.reuse.timing/) · [13 sites and historical counts](sites.csv) · [117 file-by-site counts](support.csv) · [Source files and culture links](selected.json)

## What was sequenced?

- [Pleasance et al.](https://www.nature.com/articles/nature08658) studied a cultured metastatic melanoma and a blood-derived line. [The archive](https://ega-archive.org/datasets/EGAD00000000055) names COLO-829 and COLO-829BL. The unidentified skin primary and the sampled metastasis are different specimens. Knowing where the metastasis came from does not mean its uncultured DNA was sequenced.
- [Craig et al., Results and supplementary SNV table](https://www.nature.com/articles/srep24607) label the melanoma preparations TGen passage 6, Illumina 11 and GSC 14. They give no passage for Pleasance. The Illumina entry prints COLO289. I read this as COLO829 in context. All 13 alleles have support in all four columns. TGen has 18–38 supporting reads per site, with a median fraction of 25%. These sites were selected using the Craig comparison, so this is a check on the underlying counts. It cannot establish an unbiased replication rate.
- [SMaHT passage 4](https://data.smaht.org/cell-cultures/e9bea9a9-f635-475f-b374-bd4119d3f345/) was harvested on 19 October 2023. [The SMaHT methods preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC12632347/) identifies ATCC lot 70024393. A separate [passage 2 record](https://data.smaht.org/cell-cultures/f167b5c0-6d6a-404b-87ab-17a809de5b81/) lists that lot and a **later** harvest on 27 March 2024. I found [mixed-cell](https://data.smaht.org/cell-culture-mixtures/e4458fce-aaaa-4409-a361-a9ab4b720b65/) RNA data for [that preparation](https://data.smaht.org/cell-samples/0b6a99b1-ec2c-4334-a5d5-a0f59d49939f/), including [STORM-seq](https://data.smaht.org/aligned-reads/cf5d3a6a-1030-4bc1-891a-73fe77542b80/). Twelve sites have noncoding annotations in S1. Failure to see them in RNA could reflect lack of expression or coverage.
- The banked stocks already have a history. A [2019 study, supplement p. 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6911065.1/41598_2019_55636_MOESM1_ESM.pdf#page=2) lists its COLO-829 ampule as passage 10 from ATCC. That number applies to that ampule alone. The passage labels cannot be ordered into a single series back to the biopsy.

## What the passage 4 DNA shows

I matched one-based position **and both alleles** across three genome builds. S1 lists eight T→G and five A→C substitutions, the same class read from complementary strands. The original group comprises shared chromosome 1q sites with median alternate fraction below 37.5% in Craig’s three additional melanoma datasets. Only S1 row 1503, a missense call in ZBTB41, carries S1’s SOMATIC validation label among these 13.

| DNA source | Files | Sites with alternate support | Alternate / total observations | Median site fraction |
| --- | ---: | ---: | ---: | ---: |
| Melanoma, Illumina | 4 | 13/13 | 1,446 / 5,989 | 23.35% |
| Melanoma, PacBio | 3 | 13/13 | 762 / 3,093 | 24.37% |
| COLO-829BL, Illumina | 1 | 0/13 | 0 / 1,499 | 0% |
| COLO-829BL, PacBio | 1 | 1/13 | 1 / 2,130 | 0% |

Each of the seven melanoma files supports each site with ≥5 fragments under the main filter. They share one culture. Four Illumina files share library PS00359. The PacBio files represent three libraries. I used one blood-line comparison file per platform. Totals count observations across files and positions, with no claim of unique molecules across files. For each platform I pooled counts by site before taking the median. A lone alternate read in the blood line cannot establish a shared variant.

**A site the reference list omits.** At [S1 row 1830](sites.csv), GRCh38 chr1:237149122 T→G, Craig reports 17/57 in the original data and 38/120 at TGen. [DeepSomatic](https://data.smaht.org/variant-calls/2f17f5a9-dbf8-40b5-945f-b2f924a1707b/) records 4/36 and a RefCall flag. In the aligned melanoma data, I counted 22/100, 24/111, 35/144 and 33/135 in Illumina files and 6/37, 25/112 and 18/95 in PacBio files. The two blood comparisons had 0/119 and 1/165. Caller depth and my fragment counts use different rules. I cannot identify the precise reason the benchmark omitted this site.

The [SMaHT benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC13781593/) contains 12 matches among 44,005 pure-line SNVs and zero among 5,372 culture-derived SNVs. I checked both text and VCF versions of its [published lists](https://github.com/parklab/SMaHT_SNV_COLO829BLT50_HAPMAP/tree/887ac642494452221018d8880316df8a092fa792/Resource). Figure 3B addresses changes emerging in subsequent blood-line cultures used for the mixture. This comparison would miss a melanoma change already present in the starting stock.

**A second site shows how filtering matters.** With mapping quality ≥30, raising the base quality threshold from 20 to 30 drops the alternate count at chr1:166576292 in SMAFIXJDBMIJ from 33/132 to 0/94. The other six melanoma files retain support. All 13 sites retain support on both platforms. The stricter filter retains 417/1,446 alternate Illumina observations and 705/762 PacBio observations. The drop is specific to the filter and data. It does not tell us that those changes arose later.

## Other leads checked

- [Parker et al.](https://doi.org/10.1371/journal.pgen.1002871) did sequence a metastasis and an early culture from a 33-year-old patient. Their COLO-829 comparison reanalyzed the Pleasance lines separately.
- [BioSample SAMN03787805](https://www.ncbi.nlm.nih.gov/biosample/SAMN03787805) uses a tumor label and leaves the tissue field missing. Its [dbSNP batch](https://www.ncbi.nlm.nih.gov/SNP/snp_viewBatch.cgi?sbid=1057273) does not establish biopsy provenance. [Gartner and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC3746936/) list COLO-829 and describe reanalysis of a published genome. The COLO-829 entries in their synonymous table, OR5H6 F218F and PPP1R3A T948T, already occur in Pleasance S4 rows 195 and 250.
- [Cellosaurus](https://www.cellosaurus.org/CVCL_1137) lists other lines from this donor. [Morse and Moore](https://pubmed.ncbi.nlm.nih.gov/8402545/) compared chromosomes in eight short-term melanoma cultures. Karyotypes cannot resolve the 13 bases. I found COLO-858 RNA and chromatin records, without a verified DNA comparison at these sites.
- I searched public SRA, BioSample, ENA, EGA, SMaHT and literature records using COLO829, COLO-829, COLO 829, CRL-1974 and CVCL_1137, and looked for records under associated line names. Catalogues can omit passage history. Material stored under unrelated identifiers or outside public archives could change the answer.

A quarter of reads is compatible with one changed copy among four. Mixtures of cell populations can also yield that fraction. A date relative to chromosome copying cannot place a change on either side of tissue collection. These counts alone cannot assign a cause to sunlight, inflammation, microbes or conditions in culture. They cannot establish that any particular substitution initiated melanoma.

The most informative evidence would be authenticated pre-culture tissue with coverage at each of the 13 positions and a matched normal. A convincing match would place that change in the patient by collection. A negative result would need adequate depth, tumor content and spatial sampling. An independently collected metastasis sharing the changes would also weigh against a COLO-829-specific origin. An earlier vial alone would move the latest possible date back to that vial.

## Recheck

1. For a short check, run `python -I check.py` in this directory. It uses only the two published CSVs and the standard library.
2. For a fresh check, use a new working directory. Copy the four Python files and two JSON manifests there. Place the 11 files linked in [inputs.json](inputs.json) under their listed names in an `inputs` directory. Run `python -I sites.py inputs`. The script checks file digests, recovers the group from S1 and Craig, maps coordinates with UCSC chain files and checks the reverse maps from hg38 to hg19 and hg18.
3. Run `python -I alignments.py` with network access. It retrieves just the indexed CRAM containers overlapping these positions, the indexes and the reference chromosome from public sources. It checks the selected bytes against [selected.json](selected.json). Keep these temporary files outside the repository.
4. Run `python -I count.py` and `python -I check.py`. The count step works offline. Compare both CSVs byte for byte. Tested with Python 3.10, xlrd 2.0.2 and requests 2.32.5 for retrieval and matching, and Python 3.12 with pysam 0.24.1 for counting.

All scripts use assertions, so leave Python optimization off. The count excludes unmapped, secondary, duplicate, QC-failed and supplementary alignments. A base must align at the specified position. Count each read name once per position per file and omit conflicting overlapping mates. The strict columns change base quality alone. No retained main-filter read had mapping quality between 30 and 49. Neither filter recreates a variant caller.
