# No dependencies beyond R. Individual records are unavailable.
n <- c(84,124,100,119)
miss <- c(15,16,32,16)
shown <- rbind(c(0,12,70),c(17,34,36),c(0,8,60),c(0,12,75))
for(i in seq_along(n)){
  size <- n[i]-miss[i]
  options <- expand.grid(pr=0:size,sd=0:size)
  options$pd <- size-options$pr-options$sd
  solutions <- function(den){
    pct <- floor(100*options/den+0.5)
    options[rowSums(sweep(pct,2,shown[i,],'-')!=0)==0,]
  }
  stopifnot(nrow(solutions(n[i]))==1,nrow(solutions(size))==0)
  print(solutions(n[i]))
}
# Unadjusted descriptive tests by assigned group.
for(y in c(14,30)) print(fisher.test(rbind(c(63,61),c(y,119-y)))$p.value)
for(t in c(84,69,77)) print(binom.test(0,t)$conf.int[2])
print(binom.test(20,91)$conf.int[1:2])
print(100*c(21/124,21/108,21/101))
x <- log(c(.45,.99))
se <- log(c(.59/.34,1.36/.73))/(2*qnorm(.975))
print(2*pnorm(-diff(x)/sqrt(sum(se^2))))
min.half <- c(log(.585/.345)/2,log(1.355/.995))
print(2*pnorm(-qnorm(.975)*log(.995/.445)/sqrt(sum(min.half^2))))
# Japanese submission, pp.112-113. Rows by marker, PFS T/C then deaths T/C.
x <- rbind(c(115,114,107,110),c(76,95,79,95))
print(colSums(x))
print(100*x/rbind(rep(c(124,119),2),rep(c(84,100),2)))
print(mcnemar.test(matrix(c(58,7,17,6)-c(6,2,0,1),2),correct=FALSE)$p.value)
