# Six tumors in July, six the following March

The tumor groups in [Scott et al.](https://doi.org/10.1016/j.ccr.2011.05.025) were scanned **254 days apart**. All six iMet arrays carry July 7, 2004 timestamps and all six iHRAS arrays carry March 18, 2005 timestamps. Even the six BioB control probe sets distinguish the groups perfectly. The contribution of processing to the discovery contrast remains unresolved. Several candidates have separate evidence of activity.

## Which outcome did each experiment test?

| Evidence | What can be recovered |
| --- | --- |
| [Discovery screen](arrays/ARRAY_METHODS.md) | All six clear twofold on at least one mapped probe. Four can cross below it when one tumor is omitted. |
| [Tissue and wound histories](lineage/README.md) | In Table S1 the biopsy and spontaneous rows give 6/8 versus 2/30. The archive lacks a key linking injury, array and individual spread. |
| [Skin repair comparisons](wounds/wound_methods.md) | Fscn1 and Ndc80 rise in all three day-seven contrasts under every single omission. The broader tumor profile shows little agreement with acute skin repair. |
| [Tables and plots](tables/methods.md) | The six-candidate count reproduces. Three of seven assessed genes meet the progression criterion. The breast comparison reclusters gene lists. |
| [Local tumors](survival/mouse_methods.md) | The melanocytes already had four alterations. Figure 3D gives five nominal results below .05, four with conditional exact tests and two after Holm. The separate ACP5 result in Figure 3B remains strong. |
| [Spontaneous spread](survival/mouse_outcomes.csv) | Only ACP5 reached this test. Melanoma mice had 2/5 versus 0/5 positive examinations. Mammary tumor mice had 8/9 versus 0/8. The latter reproduce the plotted log-rank p = .0003. |
| [Human prognosis and later citations](citations.md) | Figure 5B concerns death from melanoma. Reithmeier et al. assign a metastasis-free survival result to melanoma. Hu et al. repeat that wording without a source attached to the sentence. |

The authors discuss wound healing and limit the Summary’s direct spread claim to ACP5. The [Dana-Farber release](https://www.dana-farber.org/newsroom/news-releases/2011/early-stage-melanoma-tumors-contain-clues-to-metastatic-potential) and [Harvard Gazette](https://news.harvard.edu/gazette/story/2011/07/predicting-cancers-spread/) go further. Both describe transformation of normal melanocytes and prediction of human spread. Pages 94, 100 and 102 identify the primed cells. A [related application](https://patents.google.com/patent/US20140302042A1/en) describes how the survival groups were combined. It leaves the timing of that decision open.

## Reproduce the checks

Use a scratch copy and inspect the scripts first. Python 3.10 was used. The input digests in review.json identify the files reviewed. The paper is the paginated journal copy with the erratum. The supplements are linked from the [article archive](https://pmc.ncbi.nlm.nih.gov/articles/PMC3176328/). Supply copies named article.pdf, mmc1.pdf, mmc2.xls through mmc4.xls and mmc5.mp4 through mmc6.mp4. If filenames differ, pass all seven names after the directories.

1. Follow [the array instructions](arrays/ARRAY_METHODS.md). INPUT contains the seven paper files and ARRAY_INPUT contains the six downloaded array inputs. The independent verifier uses xlrd, PyMuPDF, numpy, ffmpeg and ffprobe. It checks all 61 frames in each video for distinct pixel digests above the lower strip. Visual inspection sampled nine frames per movie from zero through four seconds. The selected fields provide no independent replicate count.
2. Run the [table checks](tables/methods.md), [mouse analyses](survival/mouse_methods.md) and [skin comparisons](wounds/wound_methods.md) with the inputs and dependencies listed there. Compare their outputs against the adjacent CSV and JSON files. The scripts reconstruct figures under stated assumptions. Source histories would take precedence.
3. In a scratch copy of lineage run wound_check.py and tissue_sensitivity.py as described in its README. They download public GEO data if missing. The trace check retrieves two public XML articles and requires requests, beautifulsoup4 and lxml. See [trace_check.txt](trace_check.txt) and [verify.txt](verify.txt) for reference outputs. Read the cited sentences manually to check what each reference supports.

```sh
python verify.py INPUT ARRAY_INPUT
python trace_check.py
```

These are reviewer calculations. They do not recover the authors’ historical software settings, individual patient records or the exact stocks used in the cell experiments.
