# Updated Review (`r3l1c7-2`, supersedes `r3l1c7-1`): Amunts et al. (*Science* 2015, PMID 25838379)

**Paper:** Amunts A, Brown A, Toots J, Scheres SHW, Ramakrishnan V. *"The structure of the human mitochondrial ribosome."* *Science* 2015 Apr 3;348(6230):95–98.
**Identifiers:** PMID `25838379` · PMCID `PMC4501431` · DOI `10.1126/science.aaa1193` · PDB `3J9M` (`3J9N` withdrawn) · EMDB `EMD-2876`–`EMD-2881`.

## Summary of Findings

### What Held Up Strongly
1. **Core 55S / 28S Architecture & 30-Protein mt-SSU Inventory:** Immediately corroborated by porcine 55S cryo-EM (Greber et al. 2015, PMID `25837512`, `5AJ4`) and confirmed at `2.21 Å` (Singh et al. 2024, PMID `38769321`, `7QI4`). Exclusion of `MRPS36` (`KGD4`), reassignment of `mS30` to mt-LSU `mL65`, and UniProt identifications of `bL31m` (`Q7Z7F7`, `MRPL55`), `mL54` (`Q6P161`), and `mS39` (`Q96EY7`) all held up.
2. **Remodeled mRNA Channel, `h44`/`mS38`, Subunit Dynamics, & Clinical Mapping:** Deletion of `uS4` and the **`uS3` C-terminal domain** (confirmed by 3D superposition of `7QI4` vs *E. coli* `31KV`: `90.7%` of bacterial NTD `<4 Å` vs `19.2%` CTD), `mS39` (`109.2 Å` Cα span) at the entry, `mS37`/`bS1m`/`bS21m` at the exit, `mS26` (`167.8 Å` Cα span), `h44`/`mS38` bridge `mB4`, ratcheting/rolling, and `A1555G`/`C1494T` aminoglycoside ototoxicity all held up.
3. **All Four Table S2 N-Terminal Cryo-EM Traces Past UniProt Predicted Transit Peptides (`uS7m` 35, `bS16m` 10, `uS17m` 5, `mS26` 27):** Held up verbatim at `2.21 Å` in `7QI4`—including `bS16m` `Cys26`, which directly ligates an essential `[2Fe-2S]` cluster (Zhong et al. 2023, PMID `37823603`).
4. **Table S1 Internal Sums & Table S2 Built Ranges:** All 5 subunit-to-55S sums in Table S1 add exactly, and `29/30` Table S2 `Built residues` match `3J9M` character-for-character.

### What Was Overturned by 2.2–2.4 Å Cryo-EM & Biochemistry (2020–2025)
1. **`mS29` (`DAP3`) "Intrinsic GTPase" & Walker A `GDP` (Abstract, Main Text pp. 4–5, Fig. 5E, Fig. S12):** Even inside `3J9M`, modeled `GDP:500` sits **`33.49 Å`** from the nearest mt-LSU atom, has **no coordinating `Mg2+` within `15 Å`**, and puts `O1B`/`O2B` **`2.97 Å`** from `Lys130` backbone carbonyl `O`. Itoh et al. 2022 (*eLife* PMID `36480258`, `7P2E`) and Singh et al. 2024 (*Nat Commun* PMID `38769321`, `7QI4–7QI6`) proved that:
   - The Walker A P-loop actually binds **`ATP` + `Mg2+`** (`Met100` `O` → adenine `N6` `2.30 Å`, `NH` → `N1` `3.00 Å`; `Thr313` `OG1` H-bonds the γ-phosphate at `2.64 Å` rather than clashing), and Walker A `K134A` is **dispensable for mitochondrial translation**.
   - **`GDP`** binds a **second β-hairpin pocket** (`173–295`) as a **non-hydrolytic structural cofactor** (`GDP` vs `GMPPNP` produces no catalysis-driven conformational change).
2. **`6 Zn2+` Ions in Table S1/S2/Fig. S6 (`7 ZN` in `3J9M`) → `3 [2Fe-2S]` Clusters + `1 Mg2+`:** Deposited `3J9M` actually contains **`7 ZN`** (`4` SSU + `3` LSU), including an unlisted `uS2m` `ZN` (`AB:300`, `1.75 Å` clash with `Asp241 OD1`) and an uncoordinated `bS18b`/`mS40` `ZN` (`AO:300`, `4.39–6.11 Å` from Cys sulfurs). The three inter-protein Cys sites already showed `3.60–4.48 Å` distances to the 4th Cys sulfur in `3J9M` and were proved at `2.2–2.4 Å` and by `55Fe`/Cys-mutagenesis (Itoh 2022, Zhong 2023 PMID `37823603`, Boß 2025 PMID `39675708`) to be **three essential `[2Fe-2S]` (`FES`) clusters** (`bS18c–bS6m`, `mS25–bS16m`, `mL66–uL10m`), while `uS2m` `AB:300` is octahedral **`Mg2+`**, leaving only 3 true intra-chain `Zn2+` sites (`bL32m`, `bL36m`, `bS18b`/`mS40`).
3. **Protein Count (`80 → 82` MRPs) & Modifications:** Higher-resolution maps added flexible stalk proteins `uL1m` (`Q9BYD6`) and `6× bL12m` (`P52815`), replaced `147 UNK` in `mS39` with `588` assigned residues, and resolved `13` rRNA modifications, aminoacylated `Val77`-`tRNA^Val`, `NAD`, polyamines, and PTMs. *(Note: UniProt entries `P51398`, `Q9Y3D5`, `Q9NVS2`, and `Q7Z7H8` still carry Amunts 2015's overturned GTP/zinc annotations as of 2026.)*

### Archive, Table, & Internal Consistency Discrepancies Verified Directly
- **Withdrawn PDB `3J9N`:** Promised on Main Text p. 6 as the deposited mt-SSU coordinates, but RCSB PDB Holdings reports `UNRELEASED / WDRN` (withdrawn). Consequently, **`28/30` single-letter Chain IDs in Table S2 collide with mt-LSU chains in `3J9M`** (where mt-SSU chains carry an `A`-prefix).
- **`3J9M` vs Table S1:** `158,384` vs `158,233` atoms (`+151`); `81` protein chains / `13,077` res (`+18` LSU, including undocumented 28-res `UNK` chain `t` and `175 UNK` total); `4` RNA chains / `2,453` bases (`+1` 12S base, including undocumented 2-nt `E-site tRNA` chain `u`); `7 ZN / 127 MG + 1 GDP` vs `6 ZN / 128 MG`; wwPDB Clashscore `5.68` vs `4.2` (Rama outliers `2.37%` vs `2.4%` match).
- **EMDB Particle Counts:** `EMD-2879`–`EMD-2881` (masked maps) report `286,106` particles vs `449,823` in Table S1 / Main Text p. 2 / Supp p. 1; `EMD-2876`–`EMD-2878` (Classes 1–3) all report the unsplit total `884,122`.
- **Table S2:** Four rows (`uS7m`, `bS16m`, `uS17m`, `mS26`) build `1–25` aa N-terminal to the printed `"Mature protein"` start despite the caption claiming *"updated signal peptide cleavage positions based on the structure"*; `mS39` prints `"56-133, helices"` while `3J9M` chain `A4` has `267` named + `147 UNK` (`414`) residues.
- **Table S3 $SO(3)$ Metric Violations:** Pairwise ProSMART rotations violate the triangle inequality on `2/10` triples—most notably `(Rotated, Class 2, Class 3)`: `0.8° + 8.8° = 9.6° < 10.5°` (**`-0.9°`**, `6×` beyond `0.15°` rounding).
- **Table S4 & Caption Swaps:** `mB3` (`rRNA h27–H67`) is mislabeled `Protein:RNA` while `mB5` (`rRNA h44–uL14m`) is mislabeled `RNA:RNA`; `B2c` prints `H66; H67` vs Fig. S10 `H67; H71`; `B2b` prints `1071–1073` vs Table S5 `1072–1074`; Supp p. 2 attributes `B7a` to `H67` instead of `H68`; `mB1b` cites unmodeled `mL40 194–201`; `mB6` spans a `24.46 Å` gap; Fig. S4 swaps panels `A` (`mt-SSU`) and `B` (`mt-LSU`) in its caption; Fig. S13B says `N-terminal` domain of `uS3` (contradicting Main Text p. 5 `C-terminal`, which is correct); Fig. S15A cites Table S6 for rRNA mutations absent from Table S6; Fig. S16 cites Table S3 instead of Table S6; and Ref. 6 is an empty placeholder (`"6. SOM,"`) in both Main Text p. 6 and Supp p. 26.


### 3D Sequence-to-Map Tracing Errors Verified in `3J9M` vs `2.21 Å` `7QI4` (Added in `r3l1c7-2`)
Exact Kabsch alignments of `3J9M` onto `7QI4` (Singh et al. 2024, `2.21 Å`; core `12S` rRNA RMSD = `0.73 Å`, core `16S` rRNA RMSD = `0.63 Å`) combined with sequence-identity verification uncover **genuine 3D map-to-model tracing errors** directly inside `3J9M` (while ruling out harmless UniProt isoform numbering offsets in `uL18m` `+1` and `uL22m` `-6`):

- **Reversed-polarity helix & PPR misregistration in `mS39` (`A4`):** `A4:389–399` (`11 UNK` res) was traced **completely backwards (`C→N`)** onto `7QI4 A4:401..391` (`med_nn = 1.63 Å` vs `med_same = 9.52 Å`; `386–394` sits `16.07 Å` off); `A4:628–639` (`12` named res) is shifted **`-2`** (`1.67` vs `5.71 Å`); and `UNK` PPR helices are shifted by up to **`-36`** residues (`223–232` sitting on `187–196`, off by an entire PPR repeat; `64` residues `>5 Å` off, max `26.6 Å`).
- **`27` genuine named sequence-register shift segments (`193` named residues across `17` proteins):**
  - `mS27` (`AV`): `355–368` (`14` res) shifted **`-4`** (a full α-helical turn: `0.70` vs `5.89 Å`), `278–291` (`14` res) shifted **`+2`** (`0.71` vs `5.65 Å`), `177–195` (`19` res) shifted **`+1`** (`0.98` vs `3.39 Å`), plus `213–215` (`+1`).
  - `mS35` (`A1`): `253–270` (`18` res) shifted **`+1`** (`0.52` vs `3.84 Å`), plus `52–55`, `136–139`, `181–184` (`30` res total).
  - `uS10m` (`AH`): `168–182` (`15` res) shifted **`-1`** (`1.02` vs `3.62 Å`).
  - `mS29` (`AX`, headline protein): `51–62` (`12` res) shifted **`-2`** (`1.24` vs `6.24 Å`).
  - `uS12m` (`AJ` `45–52`, `+1`), `mL41` (`9` `96–103`, `+1`), `mL49` (`g` `38–43`, `-1`), `mL48` (`f` `77–85` displaced `10.37 Å`, `77–79` `+3`), and smaller `3–5` residue shifts in `mS25`, `bL28m`, `uS9m`, `uL11m`, `mL53`, `mL40`, `uS5m`, `uS7m`, and `mL62`.
- **Unattributed chain `t` (`28 UNK` res):** Maps at `med_nn = 1.04 Å` directly onto **`uL11m` C-terminal helix `161–188` (`7QI4` chain `J`)** — `3J9M` stopped `uL11m` at `157` and deposited its C-terminus as an unknown 81st protein chain.
- **Internal numbering skip in `mL62` / `ICT1` (`p:70–83`):** Dropped `Ser70` across chain break `61 → 70`, numbering `71–84` as `70–83` (`0.81` vs `4.48 Å`) while the rest of chain `p` uses canonical numbering.
- **RNA register errors:** `16S rRNA` `A:2357–2359` shifted **`-2 nt`** onto `2355–2357` (`0.45–0.95 Å` vs `10.01 Å` at `2357`); `mt-tRNAVal` `B` omits `U1647`, shifting `1649(C)` onto `7QI4 B:50(U)` (`0.64 Å`) and `1650(A)` onto `7QI4 B:51(C)` (`1.23 Å`).

## Reproducing the Audit

```bash
# Standalone check (zero dependencies, zero network):
python3 audit.py

# Live mmCIF verification (optional local wwPDB mmCIF files for 3J9M and 7QI4):
python3 audit.py --cif3j9m /path/to/pdb_00003j9m.cif.gz --cif7qi4 /path/to/pdb_00007qi4.cif.gz
```
