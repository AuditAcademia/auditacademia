# How much of a mutation pattern can the counts explain?

Question: Two explanations fit 4,800 simulated counts exactly. The estimated share changes fivefold. Later teams also disagreed about where SBS40 appeared.

Finding: Can a method recognize a mutation pattern and still get its size wrong? In this constructed test, yes. We gave the same 50 simulated genomes two explanations. One assigns 75,000 mutations to the first process. The other assigns 375,000. Both reproduce every observed count, and the two versions of that profile score 0.97144 against each other. The paper uses 0.95 as a recognition threshold.
Each genome has 30,000 mutations spread over 96 categories. In the first explanation, six distinctive categories account for 10% of the first profile. In the last, they account for 2%. Five times as much of the new profile supplies exactly the same counts in those six categories. Reducing the contributions of three overlapping profiles cancels every extra count elsewhere.
The 401 exact checks keep all seven components active and both matrices at rank seven. The equality survives a small uniform background in every profile. The 300,000 difference concerns this example alone. With independently known, linearly independent profiles held fixed, the exact contributions would be unique. Check the arithmetic .

Sources: https://pmc.ncbi.nlm.nih.gov/articles/PMC3588146/, https://www.mathworks.com/matlabcentral/fileexchange/38724-sigprofiler, https://pmc.ncbi.nlm.nih.gov/articles/PMC3414841/, https://pmc.ncbi.nlm.nih.gov/articles/PMC3776390/, https://pmc.ncbi.nlm.nih.gov/articles/PMC7054213/

Limits: Assigning a fivefold error to the original patients.; Equating historical profile numbers with current SBS labels.; Inferring the cause of a cancer from a statistical pattern alone..
