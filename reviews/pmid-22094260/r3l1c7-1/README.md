# First Review — Škrtić et al., *Cancer Cell* 2011 (PMID 22094260)

**Paper:** Marko Škrtić et al., *"Inhibition of Mitochondrial Translation as a Therapeutic Strategy for Human Acute Myeloid Leukemia"*, *Cancer Cell* 20(5):674–688 (Published November 14, 2011; Issue November 15, 2011). DOI: `10.1016/j.ccr.2011.10.015`, PMID: `22094260`, PMCID: `PMC3221282`.

## Inputs Inspected
- **Final published Version of Record:** Cell Press *Cancer Cell* 20(5):674–688 (15-page typeset PDF, `1,993,737` bytes, ScienceDirect `pdfft md5=2b91e0e975c62ed61dddd7ca797b79e6`) and published ScienceDirect HTML (`https://www.sciencedirect.com/science/article/pii/S1535610811003989`). All page locators in `review.json` cite published journal pages `pp. 674–688`.
- **PubMed Central full-text XML:** `PMC3221282` (`sha256: ac3f11beecadbc6fea8e37cba06733e6d2f8fd9bcc77f32f0c85e078de531ba4`), cross-checked against the final published PDF; all flagged discrepancies appear verbatim in both versions.
- **Supplemental Information:** Official Elsevier Open Archive `1-s2.0-S1535610811003989-mmc1.pdf` (29 pages: Table S1, Figures S1–S6, Supplemental Experimental Procedures, Supplemental References; `sha256: df5823f20c0c6c7c68bea7e989bf70383d6daf498364d4fad634527b9869f454`).
- **Deposited yeast HIP microarray dataset:** ArrayExpress / BioStudies `E-MTAB-814`:
  - `het_damp.rawsummary` (13,890 barcode rows × 10 arrays across 5,925 yeast ORFs; `sha256: 4ef43036020b84dac34aa03296dddedf4c2a4e4882218687e09fb2083663334c`).
  - `E-MTAB-814.sdrf.txt` (`sha256: ca603cb6f15bab2e4a5c1503158e440b6efb8d42623fa78d504d6ab0f475c06c`).
- **Metadata & post-publication follow-up:** Crossref API (`10.1016/j.ccr.2011.10.015`), PubMed/PMC, ClinicalTrials.gov API v2 (`NCT01332786`), and Reed et al. 2016 (*Cancer Medicine*, PMID `27734609`), Jhas et al. 2013 (PMID `23520503`), Jitkova et al. 2014 (PMID `24871339`), Kuntz et al. 2017 (PMID `28920959`), and cryo-EM / T-cell follow-ups (PMIDs `38942792`, `40312422`).

## How to Reproduce Calculations
Download `het_damp.rawsummary` from BioStudies `E-MTAB-814` (`https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/814/E-MTAB-814/Files/het_damp.rawsummary`), then run:

```bash
python verify_skrtic_2011.py --emtab path/to/het_damp.rawsummary
```

Worked hand calculations are also provided in `math.md`.

## Key Verified Results
1. **What holds (reproduced from deposited data and confirmed independently):**
   - Recomputing median-normalized batch-matched `log2(control/drug)` fitness defects across all 5,925 ORFs in `E-MTAB-814` reproduces strong enrichment of 41 core mitochondrial large ribosomal subunit genes at 80.5 uM tigecycline (one-sided Mann-Whitney U `p = 4.68e-6`, Fisher top-100 `p = 3.76e-11`), with all 10 Figure 2C genes ranking `#6` to `#82` (median `#23.5`, 99.6th percentile), matching chloramphenicol (`p = 2.98e-17`) and linezolid (`p = 9.83e-16`) while diverging from doxorubicin (median rank `#1,304.5`).
   - Within-sentence sums (`18 + 2 = 20`; `7 + 13 = 20`, p. 675) and Figure 6F Pearson correlation p-values (`r = -0.71` -> `p = 0.0321`, `r = -0.69` -> `p = 0.0397` at `n = 9`, `df = 7`, p. 682) follow `p < 0.05`.
   - Independent 2024 cryo-EM (PMID `38942792`) confirmed tigecycline binds human 55S mitoribosomes, and multiple independent labs confirmed OXPHOS vulnerability in AML/CML stem and chemoresistant cells.
2. **Verified discrepancies in the final published Version of Record (`pp. 674–688`) and `mmc1.pdf`:**
   - **Figure 4H text reversal:** Results p. 679 states Myc-repressed p493 cells were sensitive to hypoxia, whereas Figure 4H (p. 680) shows the opposite (`+Myc` drops to ~45%/22% viability; `-Myc` stays ~118%/95%).
   - **Table S1 vs Main Text / Fig 1D:** Published p. 675 / Fig 1D (p. 676) report 20 AML patients (13 sensitive `LD50 < 5 uM`, 7 insensitive `LD50 > 10 uM`, 18 newly diagnosed + 2 relapsed/refractory), whereas Table S1 (`mmc1.pdf` p. 2) lists 28 patients (20 sensitive `LD50 < 5 uM`, 8 resistant `LD50 > 5 uM`) and omits disease status.
   - **Sample-size, dosing, and threshold mismatches:** Fig 6F (`nine patients` p. 682 & 9 plotted points vs `n = 11` caption p. 683); Fig 7A (`eight` p. 682 vs `n = 10` caption p. 684 & `mmc1.pdf` p. 25); Fig 8B (`eight` p. 683 vs `seven` caption p. 685 vs `n = 10` `mmc1.pdf` p. 28); Fig 1F (`eight` p. 675 vs `4` Control / `6` Tigecycline normal dots on p. 676, `n = 1` AML patient); Fig 7C (p. 684) / `mmc1.pdf` p. 26 (`100 mg/kg daily`) vs Results p. 682 (`twice-daily`) & Fig S5B (`100 mg/kg b.i.d.`); cytarabine `CI = 0.75–1.3` (p. 683) called additive/synergistic right after defining antagonism as `CI > 1.1`; M9-ENL1 screen `72 hr` (p. 675/Fig 1A/Fig S1A) vs `48 hr` (`mmc1.pdf` p. 17); no COI statement on p. 687 despite UHN patent `WO2011109899A1` (Sept 2011).
   - **Preclinical-to-clinical translational gap:** Mouse dosing (`50–100 mg/kg` daily/b.i.d., HED `285–1,138 mg/day`) far exceeded clinical dosing, mouse HPLC LLOQ (`10.67 uM`) sat above the `3–8 uM` active range, and the authors' Phase 1 AML trial (Reed et al. 2016, `NCT01332786`, `n = 27`, MTD `300 mg/day` IV) yielded `0/27` clinical responses and no consistent Cox-1 inhibition due to rapid clearance (`t1/2 = 9.5 h`) and `>87%` protein binding.

## Limits
- Primary mammalian experimental raw tables (flow cytometry `.fcs`, plate readings, caliper/tumor weights, and individual patient IDs across figures) and statistical/GSEA scripts were not deposited and could not be re-executed.
