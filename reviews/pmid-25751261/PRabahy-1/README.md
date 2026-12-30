# Second review of PMID 25751261

Bacteria measured in colorectal tumours and normal tissue in Cape Town, PLoS One 2015.

This is an independent reading. The other review on the site was made with a different model and was not read before this one was finished.

## What was read

- The full article on PubMed Central (PMC4353626), pinned by hash in `review.json`, with Tables 1 to 5 and Figures 3 to 5.
- S1 Table, the published patient-level data, and the primer list in S2 Table.
- The abstracts of three later meta-analyses (PMID 40125515, 39930345 and 33613745).

## Calculations

`python audit.py path/to/journal.pone.0119462.s001.docx` needs only Python's standard library. The address of the file is at the top of the script, and its hash is printed first. The output is in `results.txt`.

The script rebuilds the detection rates, the tumour-against-normal tests, and the comparisons by stage, site, MSI status and age. It then repeats the site and stage comparisons in patients who had no radiotherapy or chemotherapy before surgery, and the MSI comparison with different handling of undetected samples.

## Limits

- The split by earlier treatment was chosen during this review, after seeing the data. It shows that two explanations overlap. It does not prove that treatment removed the bacteria.
- P values use standard approximations and are not corrected for the number of tests, so they differ a little from the paper's.
- S1 Table lists 23 treated patients and Table 3 lists 22.
- Figures 1 and 2 were not checked in detail.
- PubPeer pages load blank in the browser used. Retraction Watch was not searched for the authors.
