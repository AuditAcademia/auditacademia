# Run Rscript --vanilla tukey.R. No packages required.
# Transcribed Fig-1H C6:F10 and J6:M10, order control then three contrasts.
# Unstimulated is the fifth group in the reconstructed reference distribution.
# The paper names Prism. This is an independent numerical comparison.
print(R.version.string)
X4 <- cbind(c(67.13,77.04,84.6,85.1,81.4),
            c(31.861,43.217,50.176,63.77,65.15),
            c(6.441,11.619,16.80555,22.565,25.057),
            c(.862,2.104,3.32506,6.48543,4.27))
X8 <- cbind(c(54.72,60.93,57.73,57.6,52),
            c(55.18,63.83,48.432,47.18,43.35),
            c(28.56,35.86,24.73,21.018,16.23),
            c(7.121,11.81,6.15452,6.12,2.26))
check <- function(x, printed, last_digit) {
  d <- x[,1] - x[,-1]
  t <- abs(colMeans(d)) * sqrt(nrow(d)) / apply(d,2,sd)
  q <- sqrt(2)*t
  raw <- 2*pt(-t,4)
  reported_formula <- ptukey(q,5,4,lower.tail=FALSE)
  print(cbind(q, raw, reported_formula, printed), digits=10)
  # Within one last displayed digit. One label differs by more than half a digit.
  stopifnot(all(abs(printed-reported_formula) < last_digit))
  invisible(reported_formula)
}
check(X4,c(.0094,4.033e-5,5.666e-5),c(1e-4,1e-8,1e-8))
check(X8,c(.4745,9.574e-4,3.519e-9),c(1e-4,1e-7,1e-12))
