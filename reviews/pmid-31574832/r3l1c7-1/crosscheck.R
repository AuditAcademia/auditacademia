# Separate calculation in R using only printed aggregate data and a possible
# event/censor distribution reconstructed from the curves. No original records.
options(digits=9)
library(survival)
p <- list(c(rep(0,15),rep(2,5),5,11,14,25,30),
          c(rep(0,36),rep(1,13),rep(2,9),5,8,10,11,11,11,11,17))
v <- list(c(rep(10,2),rep(11,4),rep(17,4),rep(18,3),24,25,25,27,28,28,28,42,42,48,48,135),
          c(rep(6,6),rep(11,6),rep(13,6),14,rep(17,6),rep(18,6),rep(19,5),
            20,20,rep(22,6),rep(23,6),rep(25,5),rep(36,6),rep(38,3),49,53))
for (x in list(v,p)) {
  cat("Invented values with these moments\n")
  print(sapply(x,function(a)c(n=length(a),mean=mean(a),sd=sd(a),total=sum(a),Q=sum(a^2))))
  print(do.call(t.test,c(x,list(var.equal=TRUE))))
  print(do.call(t.test,x))
  absdev <- lapply(x,function(a)abs(a-mean(a)))
  print(do.call(t.test,c(absdev,list(var.equal=TRUE)))$p.value)
}
for (x in list(c(14,11,36,30),c(21,4,40,26),c(17,8,22,44),c(15,10,17,49),c(10,15,30,36))) {
  mat <- matrix(x,nrow=2,byrow=TRUE)
  print(x)
  print(c(pearson=chisq.test(mat,correct=FALSE)$p.value,exact=fisher.test(mat)$p.value))
}
# Of 49 low-group censors, one at 54, 28 at 55-66 and 20 at 67+.
# The extra multiplicities are one example. Locations within each of those
# intervals leave the risk sets at death times unchanged.
hd <- c(15,18,20,20,22,24,28,34,40,54,55,67)
ld <- c(16,19,20,20,25,25,25,25,26,28,28,29,30,31,38,39,53)
hc <- c(60,61,62,64,65,68,70,60,61,62,64,65,68)
lc <- c(54,55:66,55:66,55:58,67:73,76,79,67:73,76,79,68,69)
stopifnot(length(c(hd,hc))==25,length(c(ld,lc))==66)
df <- data.frame(time=c(hd,hc,ld,lc),death=rep(c(1,0,1,0),c(12,13,17,49)),high=rep(c(1,0),c(25,66)))
cat("One possible censoring arrangement for Figure 3\n")
s <- survdiff(Surv(time,death) ~ high, data=df)
print(c(stat=s$chisq,p=pchisq(s$chisq,1,lower.tail=FALSE)))
stopifnot(round(s$chisq,3)==4.293)
for (method in c("efron","breslow")) {
  y <- coxph(Surv(time,death) ~ high, data=df,ties=method)
  cat(method,"\n")
  print(c(logHR=coef(y),se=sqrt(diag(vcov(y))),HR=exp(coef(y)),CI=exp(confint(y))))
}
print(pchisq(c(4.293,9.378),1,lower.tail=FALSE))
print(sqrt(c(1.178*8.122,1.136*5.865)))
