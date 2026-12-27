# Standalone check using only R base and stats. Enter the four chart rows by column.
journal <- c(75L,76L,110L,105L)
testing <- c(81L,83L,117L,113L)
stopifnot(sum(journal)==366L,sum(testing)==394L)
print(testing-journal)
# Likelihood curvature bound. Explicitly try every possible death/progression count.
d <- seq_len(164)
can.fit <- exp(4*qnorm(.975)/sqrt(d)) <= 1.355/.725
print(range(d[can.fit]))
stopifnot(min(d[can.fit])==158L)
# O'Callaghan, p. 9. Alternate arm within month. Test being still recorded at risk.
at <- c(245,235,189,157,136,85,87,58,60,37,37,26,20,15,13,11,4,8)
sel <- c(177,161,141,111,108,64,68,44,45,30,27,23,13,12,8,8,3,5)
ps <- sapply(seq_along(at), function(i) {
  nr <- c(198,196)[2-i%%2]
  v <- c(sel[i],at[i]-sel[i])
  fisher.test(rbind(v,c(nr,89)-v))$p.value
})
print(c(ps[5],p.adjust(ps,method="holm")[5]))
stopifnot(which.min(ps)==5L)
# Enumerate all marginal censor counts with the two survival bounds.
# Discretize the printed graphics here at ~4 decimals explicitly.
for (e in c(.01,.015,.02)) {
  cr <- expand.grid(full=0:151,test=0:90)
  valid <- with(cr,full>=test & 136/(287-full)<=.50418+e &
       (136+full)/287>=.50418-e & 108/(198-test)<=.58209+e &
       (108+test)/198>=.58209-e)
  kept <- cr[valid,]
  lim <- max(kept$full-kept$test)
  print(c(e,lim,(28+lim)/89,108/198))
}
print(chisq.test(matrix(c(34,94,36,56,127,47),ncol=2))$p.value)
print(chisq.test(matrix(c(111,6,68,13),ncol=2))$p.value)
# FDA p.50 printed sequencing wild type column and Arg row, then lower table.
print(c(sum(c(4,6,6,5,0,12,10,184,1,7))-230,1+6-2))
print(c(97+7+7-113,45+185+16-245))
stopifnot(322+16+38==376)
for (v in list(c(110,105,115,114),c(117,113,124,119))) {
  print(c(sum(v),exp(weighted.mean(log(c(.4,.4,.45,.45)),v))))
}
