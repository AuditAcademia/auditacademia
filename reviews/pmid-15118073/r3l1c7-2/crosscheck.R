# An independent transcription of Table 1 in Lynch et al. (2004), p. 2131.
# Run Rscript --vanilla crosscheck.R with the survival package.
# Rows follow the nine printed patients, not their time order.
library(survival)
cat(R.version.string, "survival", as.character(packageVersion("survival")), "\n")
duration <- c(15.6,14.0,9.6,13.3,14.7,7.8,4.3,11.7,33.5)
overall  <- c(18.8,14.0,12.9,21.4,14.7,7.8,4.3,17.9,33.5)
event <- c(1,0,1,0,0,0,0,1,0)
for (x in list(duration, overall)) {
  fit <- survfit(Surv(x, event)~1)
  print(data.frame(months=fit$time,risk=fit$n.risk,events=fit$n.event,
                   censored=fit$n.censor,product_limit=round(fit$surv,7)))
  cat("Median", unname(quantile(fit, probs=.5, conf.int=FALSE)), "\n")
}
for (tab in list(c(8,1,0,7), c(4,1,0,7), c(4,0,0,7))) {
  x <- matrix(tab,nrow=2,byrow=TRUE)
  print(x)
  cat("Fisher two-sided",fisher.test(x)$p.value,
      "upper",fisher.test(x,alternative="greater")$p.value,"\n")
}
# Mok et al. (2009), p. 952 and Fig 2. Recover all integer pairs that round
# to the printed percentages, with the baseline denominators in the figure.
n <- c(132,129,91,85)
pct <- c(71.2,47.3,1.1,23.5)
k <- mapply(function(nn,pp) which(round(100*(0:nn)/nn,1)==pp)-1L,n,pct)
stopifnot(identical(as.integer(k), c(94L,61L,1L,20L)))
print(data.frame(n,pct,k))
rd <- k/n
cat("Difference of unadjusted differences (percentage points)",
    100*((rd[1]-rd[2])-(rd[3]-rd[4])),"\n")
