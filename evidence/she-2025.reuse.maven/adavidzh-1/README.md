# What changed in MAVEN, and what can we still conclude from the paper?

Question: A flat trace falls to 0.5175 in a MAVEN test. Separate checks show that two plots have exchanged labels and that ninefold compares two fractions.

Finding: Give a smoothing filter a flat line of ones. An ordinary local polynomial fit should return one in the middle. The Savitzky–Golay option in three MAVEN source snapshots returned 0.5175 with five samples on either side. Correcting one index returned 1.0000 . A centered pulse also regained its symmetry.
The team named MAVEN on page 19. The release does not identify the build or analysis settings. The software test is reproducible. Whether this affected a number in the paper remains unknown.
I rebuilt two supplied versions in isolation and replayed all 29 archived files. I then isolated individual changes using the same comparison programs. The following counts summarize the 18 nonblank general-metabolite runs. They measure sensitivity under chosen settings. The original project was unavailable.

Sources: https://doi.org/10.1128/msystems.01131-24, https://pmc.ncbi.nlm.nih.gov/articles/PMC11834443/, https://pmc-oa-opendata.s3.amazonaws.com/PMC11834443.1/msystems.01131-24-s0001.pdf, https://doi.org/10.6084/m9.figshare.27328287.v2, https://github.com/eugenemel/maven_core/blob/a6b1b92f141e0882a02392303c79e71f5bf4488a/libmaven/SavGolSmoother.cpp#L72

Limits: Treating a match to a few peak areas as proof of the entire historical workflow.; Interpreting the model percentages as measured absolute rates without information on the totals..
