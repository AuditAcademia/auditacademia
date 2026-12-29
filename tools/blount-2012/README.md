# Blount et al. (2012) — do the archived reads support the duplication?

Yes. Every one of the nine historical isolates in Supplementary Table 9 has more exact spanning reads and greater relative depth than any of the other twenty historical isolates. Three comparison isolates have weak signals. The data do not establish an exact first date, the original counting rule or the cause of the later expansion.

[Read the audit](https://auditacademia.org/t/blount-2012.reuse.replicates/) · [Download all 37 rows](../../src/static/blount-2012-reads.csv) · [Study](https://doi.org/10.1038/nature11514) · [Public sequencing project](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA188723) · [Published tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC3461117/)

The [2024 study follow-up](study_impact.md) traces the two questioned RNA libraries through the published table and figures and tests the effect of exchanging or removing them.

## Could mixing explain the duplication?

The [five-library comparison](mixing.md) finds a low-frequency signal in multiple lanes of one flow cell. It does not identify a physical donor. Removing all five libraries preserves the association and changes which positive genome is the earliest retained.

The [ZDB564 follow-up](zdb564.md) tests REL10979 against the expanded isolate lists and checks the later RNA evidence. Run `python tools/blount-2012/check_zdb564.py` from the project root to verify the aggregate comparisons.

The [RNA label check](rna_labels.md) compares both second replicates and gives the consequences of exchanging or dropping them. Recheck the totals with `python tools/blount-2012/check_rna_labels.py`.

## Were the two early isolates sequenced with later positives?

The [read provenance check](provenance.md) compares six weak reads, quality by sequencing cycle and markers across all 29 historical isolates. Two possible batch pairings emerge. The archive does not identify the source of the four reads from generation 30,000.

## What the independent check covers

This is a targeted test of the published 2,933-base duplication in a historical archive. The study supplied the hypothesis, sample names and boundaries. The test counts evidence in the public read files without using the authors’ calls as observations. It is not a blind discovery, independent resequencing, verification of sample identities, or a reconstruction of every genome.

The NCBI normalized SRA objects from SRP004752 total 10,918,837,246 bytes. All 37 runs matched the individual file sizes and MD5 digests in NCBI’s records. The CSV also gives the SHA-256 of each object. Read and base totals from NCBI SRA Toolkit 3.4.1 agreed with both the NCBI and ENA records, counting both ends of pairs. The result was 490,599,933 read ends and 17,274,712,062 bases. These are archived sequence calls. They do not include the original instrument images.

* The main comparison uses one single-end run for each of the 29 historical Table 1 isolates. These runs contributed 364,272,106 reads. The groups come from Tables 1 and 9, before comparison of the counts.
* Two extra libraries for ZDB30 and ZDB172 are tabulated separately. Paired reads, repeated starts and extra libraries are not independent biological observations.
* Six other isolates belong to Table 12 replay experiments. Their absence of exact matches to the historical junction says nothing about other rearrangements. The ancestor itself is represented by the published [REL606 reference](https://www.ncbi.nlm.nih.gov/nuccore/NC_012967.1), not by a contemporaneous control library among the 37 runs.

## Worked checks and column definitions

The CSV contains aggregate counts. The supplied scripts start at those totals or at the published tables, figures and numerical exports. They do not extract sequences or run the authors’ pipeline.

1. **Boundary evidence.** The historical junction is the end-to-start boundary of the Table 2 event. The familiar name rnk–citT describes the regulatory arrangement. An exact match spans that boundary without a mismatch anywhere in the read. The suffixes 8 and 12 indicate the minimum number of matching bases on each side. Each read counts once per definition. The central boundary string is absent from the ancestral reference in both orientations. The two control columns count corresponding matches across the unchanged outside boundaries. For a second count on the 29 single-end files, I tabulated complete matches by offset after excluding matches to the unchanged reference. It gave the same totals at both cutoffs. Neither rule was specified as the original rule in Table 9.
2. **Depth.** The focal interval and four equally long adjacent intervals each contribute a mean count of unique-reference 23-base segments in both orientations. The grid starts 15 bases into each interval at a spacing of 23. The five blocks retain 126, 126, 126, 126 and 96 distinct positions after filtering. Local ratio = focal mean divided by the unweighted average of the other four means. The separate genome-wide comparison uses 954 unique-reference positions outside the focal neighborhood, sampled at a fixed spacing of 4,600 bases starting at zero-based offset 2,300 and excluding the focal interval plus 40 kb on either side. Remote ratio = focal mean divided by that mean. The estimates share input reads and are sensitive to regional coverage differences. They are relative depth checks, not integer copy calls.
3. **Example.** For ZDB564, 10 + 9 = 19 complete matches across 14 start offsets. Thirteen pass the stricter rule. The focal mean of about 42.12 divided by the mean of 21.10, 19.56, 24.40 and 20.90 gives 1.96. Against the more distant baseline of 20.62 it gives 2.04. The coincidence between the focal mean and the published count of 42 has no numerical significance. They measure different things.
4. **Count provenance.** The two gd columns are sample-level metadata from the matching junction record in Supplementary Table 2. They are placed on the single-end rows for readability. The data do not assign those fields to a particular library. For all nine records, the two strand counts add to total_non_overlap_reads. Eight printed counts lie between total_non_overlap_reads and total_reads. ZDB172 is the exception, with 82 in Table 9 and 3,518 and 3,756 in the deposit. Its second library alone contributes 2,402 exact matches by our first rule. Different libraries and filters could explain the gap. The study does not give a reproducible reconciliation. See the candidate [count fields](https://github.com/barricklab/breseq/blob/6ebd237e1a90861d2e0a28166551ad977ca372f3/src/perl/Breseq/lib/Breseq/AlignmentCorrection.pm#L714-L828).
5. **Weak signals.** ZDB16, ZDB357 and ZDB87 have two matches each. The stricter count gives one, zero and two, respectively. All have ordinary relative coverage. A minor population, sample handling or a sequencing artifact remain unresolved. Read-name prefixes recur across multiple sample IDs and do not establish the physical sample history. Neither these counts nor absence of a match defines a frequency in the original flask.

## Code and historical sources

Run `python -I -X utf8 check_counts.py` in this directory to verify the CSV arithmetic, sample groupings, alternative thresholds, depth estimates and exclusions. The other scripts use Python 3, NumPy, SciPy, lxml and PyMuPDF. Use the typeset [article PDF](https://www.blount-lab.org/uploads/2/3/0/3/23037222/blount_et_al_2012.pdf) as final.pdf, [manuscript PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/PMC3461117.1.pdf) as PMC3461117.1.pdf, the [table archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC3461117.1/NIHMS402795-supplement-3.zip) and 23 [Dryad CSV files](https://doi.org/10.5061/dryad.8q6n4) under a common directory named source. The PDF path indices were checked with PyMuPDF 1.25.1. File hashes guard against alternative renderings in the clock check.

```
python -I -X utf8 format_audit.py source/NIHMS402795-supplement-3.zip
python -I -X utf8 recount.py source
python -I -X utf8 curve6a.py source
python -I -X utf8 clock.py source
python -I -X utf8 neighbors.py source
```

The [January 2011 source](https://github.com/barricklab/breseq/commit/6bcf466d50ccc973f0d6d1a2fc4097f6de16d9c9) names the Ara−3 paper. The [February comparison formatter](https://github.com/barricklab/breseq/blob/6ebd237e1a90861d2e0a28166551ad977ca372f3/src/perl/Breseq/lib/Breseq/Output.pm#L523-L582) has the same two named color exceptions and ten-row header interval as the deposit. All 71 header blocks match. The two source snapshots share a version label. This narrows the software family without identifying the executable. The comparison code can render multiple states blank. No frequency overrides or unknown-state rows were found among the 2,631 marked events.

The [tree helper](https://github.com/barricklab/breseq/blob/6bcf466d50ccc973f0d6d1a2fc4097f6de16d9c9/src/perl/Breseq/bin/tree_utils) contains two definitions of do_ml_timing. The later one accepts fractional dates. It exports inputs for a separate calculation. The final optimizer, original tree inputs, manual edits and plotting code remain unverified.

[Candidate PHYLIP 3.69](https://archive.debian.org/debian/pool/non-free/p/phylip/phylip_3.69.orig.tar.gz) stores a limited number of tied trees. In seq.c lines 1878–1884 the next free slot stops at the cap plus one. A warning in dnapars.c lines 1414–1417 tests for a still higher value. The study-specific helper reads one tree per input in several routines. We found no evidence the original analysis hit the cap or passed tied trees through that path. These are static observations about candidate sources.

The independent calculation uses the 710 published binary rows. It compares equal-cost trees near the published topology, then dates branches under a two-rate Poisson model. Among 70,875 local candidates, 315 share the best score of 732 and preserve all visible splits. This does not establish a global optimum. The fitted first major split spans 12,182–12,195 generations across those ties and the second spans 18,415–18,421. The date of a shared ancestor cannot date the duplication itself. Figure 1 has six visible blue points for seven C2 rows, and the point at 31,500 reads about 77 versus 75 in the table. The inset alone cannot show that an observation was excluded from the fit.

The arithmetic check on all 23 CSVs reproduces 205,734 finite log entries from positive differences and one finite log at a decimal zero if floating-point rounding leaves a residual. All 29,734 available means agree with their stored columns. That arithmetic does not settle which inputs the final figures used.
