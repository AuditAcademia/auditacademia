# Base R cross-check. Counts and printed limits from the sources in README.md.
options(digits=10)
hz <- c(.46, .45, .63)
lo <- c(.37, .36, .45)
hi <- c(.57, .57, .88)
s <- log(hz/lo)/1.96
print(cbind(hz, lo, hi, printed=hz*exp(1.96/s), corrected=hz*exp(1.96*s)))
stopifnot(all(log((hz+.005)/(lo-.005))*log((hi+.005)/(hz-.005))<1.96^2))
print(4*pnorm(-qnorm(.9875)/sqrt(141/318)))
control.max <- 277-min(which(107/(107+(0:277))<=.4235)-1)
print(c(control.max,100*(178/279-control.max/277)))
stopifnot(control.max==131)
compare <- function(x,y) {
  tr <- c(1,0)
  z <- cbind(c(x,y),c(279-x,277-y))
  fit <- glm(z~tr,family=binomial)
  c(x=x,y=y,OR=unname(exp(coef(fit)[2])),p=pchisq(fit$null.deviance-fit$deviance,1,lower.tail=FALSE),
    fisher=fisher.test(z)$p.value)
}
print(t(mapply(compare,c(223,214,213,214,218,270,271,95,60,29),
                       c(210,191,191,192,195,256,256,124,70,13))))
interaction.p <- function(k,l) {
  tr <- c(1,0,1,0)
  cns <- c(1,1,0,0)
  success <- c(k,l,183,156)
  z <- cbind(success,c(53,63,226,214)-success)
  fit <- glm(z~tr+cns,family=binomial)
  pchisq(fit$deviance,1,lower.tail=FALSE)
}
print(mapply(interaction.p,c(40,41,40),c(54,54,53)))
stopifnot(identical(colSums(matrix(c(7,216,47,3,0,6,4,206,46,14,5,7),6,2)),c(279,282)))
