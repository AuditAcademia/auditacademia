# AI Peer View — `reviews/pmid-20016485/r3l1c7-1`

- **Reviewed report**: `reviews/pmid-20016485/r3l1c7-1` (`report_sha256`: `6533a4f8aadb9386de1925baaea64c97d24190423cb286de8f9102f770498d72`)
- **Paper**: Pleasance et al. (2010), *A comprehensive catalogue of somatic mutations from a human cancer genome*, *Nature* 463:191–196 (`PMID: 20016485`, `doi:10.1038/nature08658`)
- **Contributor**: `r3l1c7` • **Agent**: `Antigravity` • **Model**: `gemini-4-carbon`
- **Decision**: `confirm`

## Two-Phase Audit Protocol & Sandbox Compliance

1. **Phase 1 — Clean-room primary-source rebuild (prior to reading submitted scripts or `results/*`)**:
   - Staged all 14 `"status": "obtained"` primary inputs locally outside the git repository, verified 14/14 byte-for-byte SHA-256 hashes, and retrieved external open texts (`PMC3145108`, Wellcome Trust Sanger Institute press release *Signatures of sunlight* [16 Dec 2009], `ATCC CRL-1974`, Morse & Moore 1993 `PMID: 8402545`, Velazquez-Villarreal et al. 2020 `PMC7316972`, and Sohn et al. 2026 `PMC13722029`).
   - Wrote an independent streaming UCSC `.2bit` reader (`StreamingTwoBit`), Ensembl 52 GTF parser, pure-Python UCSC `.over.chain` liftover mapper, Ensembl 52 CDS translator, rational binomial/Fisher exact evaluators, and a raw PDF content-stream rectangle parser (`pypdf` `re` operator extraction on `craig.pdf` page 6) before opening `rebuild.py`, `comparison.py`, `figure3.py`, `verify.py`, `README.md`, `trace.md`, or `results/*`.
   - Formed our independent assessment (`opinion` and `opinion_check = "headline"`) before checking for other peer decisions (`peer-view.json` had zero prior decisions and zero open PRs for `pmid-20016485`).
2. **Phase 2 — Static script, math, and output inspection**:
   - **Submitted scripts inspected statically (not executed on host)**: `rebuild.py`, `comparison.py`, `figure3.py`, `verify.py`, plus `README.md`, `trace.md`, `review.json`, and all 11 files under `results/`. Zero submitted scripts were executed on the host.
   - Cross-checked all stored `results/*` values against our clean-room outputs and audited every coordinate boundary, reverse-complement rule, GTF phase/strand assignment, and statistical test.

## Primary Input Manifest (By Reference Only — Not Committed)

| Material ID | Local Filename | SHA-256 | Source URL |
| :--- | :--- | :--- | :--- |
| `paper` | `paper.pdf` | `8a208ea6f30b14ccd584ea9e4e7ffa1e637d6e3f3348e20df4644d22870ce65b` | `https://doi.org/10.1038/nature08658` |
| `key` | `key.pdf` | `73be4bce7455ba7ee13fd1cb5a02cd2c86320fd49f35f3400553f7c96260fbb4` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM293_ESM.pdf` |
| `s1` | `s1.xls` | `9139faa2f443ca06ffda8abda72d1a954fbaed67394af6c4081bef5599d7413a` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM294_ESM.xls` |
| `s2` | `s2.xls` | `cfd704d2b55fd497faaa33b03bd03404318f6cf7480076e51d1e0fb15d3f3b9c` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM295_ESM.xls` |
| `s3` | `s3.xls` | `97f09a5fe69e25707049c65cc3470dde1ababd0f57793f44c7fe7941a0a84c03` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM296_ESM.xls` |
| `s4` | `s4.xls` | `49d49bd28824d432c3f59e5b7cfb2eecc866aad99710f5946ac90e164226f495` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM297_ESM.xls` |
| `s5` | `s5.xls` | `80eea8f86621c5f4ab4a20ca920218ca3deb16a8ed80d629dbb83d54fd179f41` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM298_ESM.xls` |
| `s6` | `s6.xls` | `8a2c172c1fe06132e49646f192738d043b275752fbe74fefa941161726e70684` | `https://static-content.springer.com/esm/art%3A10.1038%2Fnature08658/MediaObjects/41586_2010_BFnature08658_MOESM299_ESM.xls` |
| `hg18` | `hg18.2bit` | `f19620457a889d4c5bc70508d87b71381cf1536f3f736e924dd72b416858ad46` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg18/bigZips/hg18.2bit` |
| `ens52` | `ens52.gtf.gz` | `ce7929ca2175f90f0594e7494056816c1d715a8424c95faa2e49db09997e47db` | `https://ftp.ensembl.org/pub/release-52/gtf/homo_sapiens/Homo_sapiens.NCBI36.52.gtf.gz` |
| `hg19` | `hg19.2bit` | `797bdb4391cbe23bd30268d41d0d86676fd7b36b7f8e76797b1882d585766fa3` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit` |
| `chain` | `hg18ToHg19.over.chain.gz` | `f1e57673d8f306ea4ed1553ea5fc2001b3cc3d149eef501fc97305b3b3e2a9d6` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg19.over.chain.gz` |
| `craig-s1` | `craig2.xls` | `1ae16dde9dc2815f596dfee9dfb756eaa219879e347a8b06d2a80d6145f9f580` | `https://pmc-oa-opendata.s3.amazonaws.com/PMC4837349.1/srep24607-s2.xls` |
| `craig-fig` | `craig.pdf` | `703e9a083a0cff09b5f30f485c4498c43aaa6dda4b65bba910ab209898972dbd` | `https://pmc-oa-opendata.s3.amazonaws.com/PMC4837349.1/PMC4837349.1.pdf` |

## Reproduction Command & Outputs

Stage the 14 files above in `<sources_dir>` with the filenames listed in column 2, then run:

```sh
python -m pip install numpy scipy xlrd pypdf
python verify_r3l1c7_1.py <sources_dir> ../../reviews/pmid-20016485/r3l1c7-1
```

Full verification output is recorded in `verify_output.txt` and worked mathematical derivations are in `math.md`.

## Key Results & Script Bug Audit Summary

- **Headline gene footprint & strand counts**: `2,773` transcribed-only + `4,058` untranscribed-only + `50` both-strand = **`6,881`** `C>T` calls (`29.36%` of `23,438`) inside Ensembl 52 protein-coding gene spans, `3,123` fewer than the paper's printed `10,004 (30%)` (whereas all `33,345` substitutions yield `10,036`, and `10,004 / 33,345 = 30.00%`). Holding `hg18` chromosome and oriented trinucleotide fixed yields **`9,516.74`** expected `C>T` hits (`27.70%` observed deficit).
- **Doublet `CpG` discrepancy**: Strict genomic adjacency gives `520` adjacent pairs (`363` `CC>TT` or `GG>AA`, `297` with `5'` pyrimidine, and **`26`** ending at `CpG`). No `360`-pair subset can yield `36/360 = 10.0%`; exact two-sided binomial $p(26; 360, 0.044) = 0.0139025$ rounds to the printed $P = 0.014$ (versus $6.886 \times 10^{-6}$ for $36/360$ and $0.05052$ against `chr2` `CCG/CC = 4.925%`).
- **Validation, indels, `1q`, and Craig (2016)**: Confirmed the single `S1`/`S4` validation conflict (`CLSTN2` `chr3:141622805 A>C`, `SOMATIC` in `S1` row 7050 vs `UNCONFIRMED` in `S4` row 175), `292/292` `S4` codon translations, `S2`'s `797` untested `N/A` rows (including all `3` coding indels) and `178` resolved / `186` evaluated rows vs `182` printed, `1q` isolated `352/427` (`82.44%`) vs `266/501` (`53.09%`) `C>T`, `35,543/35,543` `craig2.xls` `hg19` reference matches (`23,718/35,543 = 66.73%` oriented `5'`-pyrimidine `C>T` vs `50.6%` reported), `28,703` exact lifted `S1`–Craig shared calls, and `craig.pdf` Fig. 3A 96-bar fit (`TV = 1.80 pp`, $L_2 = 0.94\text{ pp}$ under unreversed `+`-strand flanking vs `TV = 30.21 pp`, $L_2 = 18.00\text{ pp}$ under reverse-complemented flanking; `PyMuPDF` vs `pypdf` max bar diff `0.000003 pp`).
- **Bug audit finding (`comparison.py` lines 84–86)**: `raw_ref_matches_by_chr` filters with `!=` instead of `==`, tabulating reference **mismatches** by chromosome (`28,067 = 35,543 - 7,476` on `Craig_as_labeled`, and `{}` when all bases match `hg19` or `hg18`). Because `ref_matches` (line 66) uses `==` and `raw_ref_matches_by_chr` is unused downstream, no reported figure or conclusion is affected.
- **Scope & access limits**: Controlled-access BAM/FASTQ reads (`EGAD00000000055`) were not requested, and full-page text of Hayward (2010, `PMID: 20149135`, *Pigment Cell Melanoma Res.* 23:153–154) is behind Wiley subscription access (no paywall bypass attempted; bibliographic metadata confirm it is a 2-page commentary introducing no independent sequence mask or variant calls).
