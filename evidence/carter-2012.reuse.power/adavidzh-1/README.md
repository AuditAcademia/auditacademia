# How did a mutation detection formula reach 117%?

Question: Seven samples give impossible probabilities. One change fixes the formula, but reproducing all 2,420 depths takes two more settings.

Finding: A probability cannot exceed 100%. Apply the formula in Carter et al. to the read depths and mutation fractions in their first supplementary table and seven samples cross that limit. The table lists required read depths. The percentages here come from applying the printed formula to those inputs.
Which later results change? Read the PureCN trace . Three of Pitt’s 387 power estimates cross the cutoff after correction. The trace also checks two studies that explicitly used PureCN for detection power and lists all 295 search records.
In specimen MFH664, the cutoff is three supporting reads. Getting three or four already gives a 93.76% chance of detection. The printed formula then adds part of the three-read outcome again.

Sources: https://pmc.ncbi.nlm.nih.gov/articles/PMC4383288/, https://bioconductor.org/packages/3.24/bioc/html/PureCN.html, https://github.com/lima1/PureCN/blob/00960df2dfe4d692a5f2445b295f9f362af58dd9/R/powerDetectSomatic.R, https://github.com/getzlab/ABSOLUTE/blob/b68368ba53129bab39c01c03e246bbaf66f86885/v1.5/Power_calc.R, https://pmc.ncbi.nlm.nih.gov/articles/PMC3428863/

Limits: Identifying the exact settings of an undocumented historical run.; Assigning a changed mutation call to a later study without its inputs and code.; Choosing the true chromosome count of MFH4 from relative signals alone..
