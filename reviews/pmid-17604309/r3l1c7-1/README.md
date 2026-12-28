# First Review: Smits et al. (*Nucleic Acids Research* 2007; PMID 17604309)

**Paper:** P. Smits, J. A. M. Smeitink, L. P. van den Heuvel, M. A. Huynen, and T. J. G. Ettema, *"Reconstructing the evolution of the mitochondrial ribosomal proteome"*, *Nucleic Acids Research* **35**(14), 4686–4703 (29 June 2007), DOI `10.1093/nar/gkm441`, PMID `17604309`, PMCID `PMC1950548`.

**Scope:** Audited the full 18-page open-access PDF, NCBI PMC full-text XML (`PMC1950548`), Supplementary Table 4 (`SSU.xls`), Supplementary Table 5 (`LSU.xls`), Supplementary Information Word document (`Supplementary Text` and `Figure S7`), and 19 years of subsequent cryo-EM mitoribosome structures and UniProt/PubMed records (2007–2026).

---

## What Holds (Confirmed Internally and by 2014–2026 Cryo-EM Structures)

1. **Both distant bacterial-core HHsearch homologies (`Fig. 1`, p. 4691) were experimentally vindicated:** Cryo-EM structures (Amunts et al. 2015, PMID 25838379; Brown et al. 2014, PMID 25278503; Greber et al. 2014/2015, PMIDs 25271403, 25837512) confirmed human `MRPS24` (`Q96EL2`) as bacterial-core **`uS3m`** and human `MRPL47` (`Q9HD33`) as bacterial-core **`uL29m`**.
2. **Novel human MRP predictions (`pp. 4691, 4694`):** Yeast `Mrp10` → human `CHCHD1`/`MRPS37` (`Q96BP2`) is a confirmed integral 28S mt-SSU structural subunit (**`mS37`**; Koc et al. 2013, PMID 23908630; Amunts et al. 2015). Yeast `Rsm22` → human `METTL17` (`Q9H7H0`) was partially vindicated as a conserved `[4Fe-4S]`-cluster **mt-SSU biogenesis/assembly factor** (Harper et al. 2023, PMID 36482135; Ast et al. 2024, PMID 38199006), though not a permanent structural subunit. Their skepticism regarding `Ppe1` → human `PPME1` (`Q9Y570`) was 100% vindicated (`PPME1` is a nuclear/cytoplasmic PP2A methylesterase).
3. **6 of 7 "previously fungi-specific" yeast-to-human orthologies (`p. 4699`) held up:** `Mba1`/`mL45` (plus `TIMM44` fold homology), `Rsm27`/`mS33`, `Mrpl28`/`mL40`, `Mrpl44`/`mL53`, `Mrpl50`/`bL9m`, and `Mrpl40`/`uL24m`, along with the cross-subunit/cross-complex paralog pairs `MRPS10`–`MRPL48`, `MRPS30`–`MRPL37`, and `MRPL43`–`MRPS25`–`NDUFA2`.
4. **Figure 2B evolutionary spine (`54 → 68 → 69 → 73 → 80 → 81 → 81`) and `37` added proteins along the human trajectory (`p. 4695`):** `15 + 2 + 5 + 14 + 1 = 37` gains and `1 + 1 + 1 + 7 = 10` losses (`54 + 37 - 10 = 81`) reproduce exactly.

---

## Machine-Verified Internal Arithmetic, Table, & Supplement Discrepancies

1. **`Ppe1` inclusion contradiction in the `81` human MRPs (`p. 4691`, `p. 4694`, `Table 1`, `SSU.xls`):** Page 4691 states that identifying **two** novel human MRPs (`Rsm22` and `Mrp10`) extends human MRPs to **`81`**, while p. 4694 doubts a third candidate, `Ppe1` (`PPME1_HUMAN`). However, the `81` human entries in Tables 1–2 and `SSU.xls` + `LSU.xls` (`33 SSU + 48 LSU`) **already include `Ppe1`** (`SSU.xls` row 42), and Figure 2A includes `Ppe1` inside the LECA `+15` gain box (`54 - 1 + 15 = 68`). Excluding `Ppe1` leaves **`80`** human MRPs (`78` previously known + `Rsm22` + `Mrp10`), not `81`.
2. **Exact double-counting in *L. major* and *T. brucei* (`66 → 65`; `29 → 28` kinetoplastid-specific MRPs):** `SSU.xls` row 38 (`MRPS34`) and row 65 (`LmjF26.2270`, listed among the "29 kinetoplastida-specific SSU-associated MRPs") contain the **exact same proteins**: `Tb927.8.5280` (*T. brucei*) and `Q4Q8W5` (*L. major*, UniParc `UPI00005393C6`, PDB `7ANE` **`mS34`**). Only `28` unique kinetoplastid-specific proteins and `65` unique total MRPs exist in `SSU.xls` + `LSU.xls`.
3. **Exact locus double-counting in *N. crassa* (`Mrp1` & `Rsm26`):** `SSU.xls` row 46 (`Mrp1`) lists `NCU07386.1` and row 48 (`Rsm26`) lists `NCU07386.2` — two annotation versions of the single locus `NCU07386` (UniProt `Q7S2H6`, `mS42`, later confirmed by cryo-EM [Itoh et al. 2020, PMID 33056988] to form an `mS42` homodimer rather than two distinct genes).
4. **Four Figure 2A leaf-count and parsimony mismatches:**
   - **`S. cerevisiae`:** Both Tables 1–2 (`37 + 44`) and Figure 2A's own arrows (`73 - 6 + 11 + 3`) give **`81`**, not **`80`** as printed in Figure 2A and Results p. 4691.
   - **`N. crassa`:** Both Tables 1–2 (`35 + 42`, including `Mrp13`) and Figure 2A's own arrows (`73 - 6 + 11 - 1`) give **`77`**, not **`75`** as printed in Figure 2A.
   - **`D. discoideum`:** Table 1+2 equals **`59`**, matching Figure 2A's leaf label, but Figure 2A's outgoing loss box (`S11, S21, L1, L5, L18, L19, L31, L34, L35` = 9 genes) omits **`L10`** (absent in `D. discoideum` in Table 2), yielding `69 - 9 = 60 ≠ 59`.
   - **`T. nigroviridis`:** Tables 1–2 mark `S28`, `Mrp10`, and `L50` with `*` (missing due to genome incompleteness, all found in *Danio rerio*, p. 4691), yet Figure 2A counts `S28` and `Mrp10` as present while treating `L50` as an evolutionary loss (`-L50`, `81 → 80`).
5. **Abstract sharing percentages (`74%` with yeast, `43%` with *Leishmania*):** Cannot both follow under any single consistent counting rule on the 81 human MRPs: counting 1 shared `S18` gives `60/81 = 74.07%` (`74%`) and `36/81 = 44.44%` (`44%`, not `43%`); omitting `S18` linkage gives `59/81 = 72.84%` (`73%`, not `74%`) and `35/81 = 43.21%` (`43%`); counting all 3 `S18A/B/C` paralogs as shared gives `62/81 = 76.54%` and `38/81 = 46.91%`.
6. **Table, figure, accession, and citation errors:** Figure 2A's bacterial core box prints `L7` instead of `L12`; Supplementary Figure S7 (mis-cited as `Figure S8` on p. 4699; no Figures S1–S6 exist) duplicates `L24` and `L27` on Panel B's x-axis (`34` pairs instead of `33`, omitting `L29`); `LSU.xls` row 4 (`Hsa L2`) prints invalid 7-char accession `Q9Y3311` (typo for `Q9Y311`, now `Q5T653`); `SSU.xls` row 8 (`Cel S6`) is highlighted yellow (predicted proteome) with a blank cell; PDF Table 1 erroneously colors *T. nigroviridis* `S6` green ("experimentally verified" vs blue in `SSU.xls`); `SSU.xls` retains an uncleaned draft working sheet `Sheet2` (`39` `LmjF` rows, `10` dropped without explanation); and Table 1/2 footnotes mis-cite `(79,80)` instead of `(82,83)` and `(89)` instead of `(84)`.

---

## Methodological Caveats & Traced 2007–2026 Empirical Follow-Up

- **3-lineage ascertainment bias:** Querying only experimentally known MRPs from mammals, yeast, and *Leishmania* forces all unstudied AVE lineages (*A. thaliana*, *C. reinhardtii*, *P. falciparum*, *T. thermophila*) to show zero gains in Figure 2A (and *R. americana* had only mtDNA, no nuclear genome); later proteomics/cryo-EM uncovered >130 eukaryote-specific MRPs across lineages (Scaltsoyiannes et al. 2022, PMID 35408834).
- **Precursor-vs-mature core MRP length inflation (`p. 4699`, Fig. S7):** Computing lengths on unprocessed database precursors yields mean ratios of `1.85×` (human) and `1.92×` (yeast) (`1.69×`/`1.76×` by summed length), but subtracting cleaved N-terminal mitochondrial targeting sequences (~29–34 aa) reduces true mature expansion to `~1.42–1.53×` (human) and `~1.53–1.61×` (yeast).
- **Refuted stoichiometry, subunit reassignments, and non-MRP contaminants:** Cryo-EM proved all three `MRPS18A/B/C` paralogs co-exist simultaneously in every 55S mitoribosome (refuting p. 4696 single-copy heterogeneity) with `MRPS18A` (`mL66`) and `MRPS30` (`mL65`) in the **39S LSU** rather than SSU; yeast `Mrp49` is fungi-specific LSU `mL61`, not positional ortholog of human SSU `mS25`; and `4/81` human entries are not mature structural MRPs (`MRPS36` = OGDHC subunit `KGD4`, Heublein et al. 2014, PMID 25165143; `MRPL56` = IMS protease `LACTB`, Polianskyte et al. 2009 / Keckesova et al. 2017; `PPME1` = nuclear/cytoplasmic methylesterase; `METTL17` = transient assembly factor), while `5` structural MRPs (`mS38`, `mS39`, `mL62`, `mL63`, `mL64`) and `MRPS28` = `bS1m` were missed (`81 - 4 + 5 = 82` confirmed human subunits). Neither `CHCHD1` nor `METTL17` has an established monogenic OXPHOS disorder (Smits et al.'s own 2010 patient screen was negative, PMID 24137763).

---

## Reproduction

```bash
python -I audit.py /path/to/Supplementary_Table_4_SSU.xls /path/to/Supplementary_Table_5_LSU.xls
```

Full captured stdout is in [`results.txt`](results.txt).
