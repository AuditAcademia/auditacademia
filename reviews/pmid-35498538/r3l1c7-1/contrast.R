# Public Fig 3 counts divided by reconstructed age-band denominators.
# The paper names this tool only for burden and instability. A diagnostic,
# not a reconstruction of its authors' commands or an allegation about R.
source("cuzickTest.R")
den <- c(308,363,537,480)
counts <- rbind(TP53=c(175,180,320,310),ARID1A=c(64,82,75,80),CDH1=c(95,74,60,30))
for (gene in rownames(counts)) {
  rates <- counts[gene,]/den
  for (side in c("two.sided","less","greater")) {
    d <- cuzickTest(rates, 1:4, alternative=side)
    cat(gene,side,sprintf("z=%+.8f P=%.9g",unname(d$statistic),d$p.value),sep=" "); cat("\n")
  }
}
