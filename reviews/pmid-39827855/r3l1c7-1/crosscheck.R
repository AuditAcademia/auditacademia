# Run with Rscript --vanilla crosscheck.R. Direct transcription from Kodama et al.
cat("Table 1 rows. Two-sided Fisher, uncorrected Pearson\n")
for (z in list(c(1,1,3,1,3,1), c(3,1,1,2,3,0), c(4,1,5,0), c(4,1,5,0),
               c(1,3,2,2,1,1), c(2,2,2,1,3,0), c(4,2,3,1), c(0,1,5,1,1,2))) {
  m <- matrix(z, nrow=2, byrow=TRUE)
  print(c(fisher.test(m)$p.value, suppressWarnings(chisq.test(m,correct=FALSE))$p.value))
}
cat("Depressed only\n")
print(fisher.test(matrix(c(1,4,3,2),nrow=2,byrow=TRUE))$p.value)
cat("Table 2 and 3 raw hotspots. Two-sided permutation by absolute departure\n")
for (x in list(c(2,1,3,3,6), c(1,1,1,1,32,9), c(1,1,8,2))) {
  y <- c(4,0,1,5,0)
  z <- rank(c(y,x))
  m <- combn(z, length(y), sum)
  print(mean(abs(m-mean(m)) >= abs(sum(z[1:5])-mean(m))-1e-9))
}
cat("Figure 2. Synthetic illustrations of separate asymptotic matches\n")
print(wilcox.test(c(0,0,1,1,1), c(2,2,2,2,7), exact=FALSE, correct=FALSE)$p.value)
print(wilcox.test(c(0,0,0,1,2), c(2,3,3,3,3,4), exact=FALSE, correct=FALSE)$p.value)
cat("Figure 3 marker, Figure 4 any call, upper 95% interval endpoint for zero in five\n")
print(c(fisher.test(matrix(c(5,0,0,5),2))$p.value,
        fisher.test(matrix(c(0,5,1,4),2))$p.value, binom.test(0,5)$conf.int[2]))
