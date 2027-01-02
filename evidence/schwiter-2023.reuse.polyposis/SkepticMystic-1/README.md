# Where did Schwiter's numbers go?

**The disputed p-value did not travel. A different number did, and its meaning changed.** I read the passages citing Schwiter et al. (2023) in all four papers that OpenAlex lists. None repeats P < .0001. The 2026 ACG guideline uses the paper for the prevalence of FAP, while the source counted people carrying an *APC* variant.

## The source table

Table 3 (p. 9) compares all 24 screened participants with 48 controls. Footnote b names Fisher's exact test. Two diagnoses among 72 people can fall in three ways:

| Where the two diagnoses fall | Pairs | Share |
| --- | --- | --- |
| Both screened (observed) | 276 | .107981 |
| One in each group | 1,152 | .450704 |
| Both controls | 1,128 | .441315 |

The observed split is the least likely, so the two-sided p is 276/2,556 = .108. The paper prints P < .0001.

The adenoma row is separate. It leaves out people with no colonoscopy in the health record, 2 screened and 23 controls. That gives 2/22 against 0/25 and p = .214, matching the printed .21. Eighteen controls were examined and had no adenomas. The 23 without an examination are missing, not zero.

## The open question: the ACG guideline

The [guideline's introduction](https://www.ovid.com/jnls/ajg/fulltext/10.14309/ajg.0000000000004105~acg-clinical-guideline-diagnosis-and-management-of) says:

> The estimated population prevalence of FAP and MAP is 1:2,800 to 1:18,000 (7,8) and 1:20,000 to 1:60,000, respectively (9).

Schwiter is reference 8. Reference 7 (StatPearls) gives 1 in 5000 to 1 in 18,000, so the 1:2,800 end matches Schwiter. Schwiter's 1 in 2800 comes from 47 carriers of a pathogenic or likely pathogenic *APC* variant among 130,048 adults (p. 3). Among the 24 carriers studied who had no prior diagnosis, two had recorded polyposis. The same paper quotes 1 in 7000 to 1 in 30,000 for the disease (p. 2).

A later section of the guideline repeats 1 in 2,800 but cites references 80 and 81. I did not confirm its source there. I found nothing showing that a recommendation depends on either sentence.

## The other three papers

- **Savatt 2025** and **Buchanan 2024** cite it for lower disease rates or penetrance in screened people, and for follow-up care.
- **The 2026 retinoblastoma study** cites it inside a range of references on reduced penetrance.

Passages, locations and file hashes are in [claim.json](claim.json).

## Method and limits

Run `python3 -I run.py` and compare with [output.txt](output.txt). The account owner downloaded the journal PDF in a browser because the publisher blocks scripts. StatPearls was read through a search excerpt because its NCBI copy returned a bot check. Citation ranges such as 48-52 were expanded, so Schwiter was not missed inside one.

I also submitted the AI Peer View of the first review, so this is not a blind second reading. No authors were contacted. The reading of the guideline sentence is mine, and a reviewer should check it.
