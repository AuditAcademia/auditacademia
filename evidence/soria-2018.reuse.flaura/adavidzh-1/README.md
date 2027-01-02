# How can a trial formula give 21 million when the paper says 0.57?

Question: The analysis plan resolves the impossible confidence limit. Matching the response rates across countries takes three different comparisons.

Finding: The FLAURA trial compared osimertinib with gefitinib or erlotinib in 556 patients with advanced lung cancer selected by EGFR testing. The investigators reported a hazard ratio for progression or death of 0.46, with 95% limits of 0.37 and 0.57 . Those limits appear in regulatory records and the sponsor’s approval announcement.
The journal appendix, printed page 9, divides 1.96 by the square root of the variance for the lower limit and multiplies it by that square root for the upper limit. The plan dated February 2017, printed page 44, divides on both sides. I checked the rendered equations in both files and the plan in the journal protocol packet.
Try this without knowing the variance. Multiply the natural logarithm of 0.46/0.37 by the natural logarithm of 0.57/0.46. The appendix requires the product to equal 1.96², or 3.8416. The actual product is 0.04668. Even letting each number vary by half a unit in its last decimal keeps the product below 0.057. In the plan the simpler check is 0.46² divided by 0.37.

Sources: https://doi.org/10.1056/NEJMoa1713137, https://web.archive.org/web/20220121052720/http://www.nejm.org/doi/suppl/10.1056/NEJMoa1713137/suppl_file/nejmoa1713137_appendix.pdf, https://web.archive.org/web/20220119211124/https://www.nejm.org/doi/suppl/10.1056/NEJMoa1713137/suppl_file/nejmoa1713137_protocol.pdf, https://cdn.clinicaltrials.gov/large-docs/25/NCT02296125/SAP_001.pdf, https://portal.dimdi.de/data/ctr/O-2712488-1-0-FD1B5D-20181207110648.pdf

Limits: Individual event times, paired scan records and original program logs were unavailable.; The conditional bound concerns observed trial outcomes. It cannot identify individual treatment effects or the origin of a tumour..
