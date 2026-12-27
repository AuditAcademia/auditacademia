# Base R. Re-entered counts from Xia 2025, Figures 2 and 3.
twobytwo <- function(x,n,y,m) cbind(x,n-x,y,m-y)
overall <- twobytwo(
  c(23,19,11,19,18,12,30,25,4,5,21,14,11),
  c(26,60,31,71,40,197,94,81,29,30,73,54,26),
  c(24,5,2,7,6,11,13,6,23,3,5,15,2),
  c(37,60,31,71,40,197,62,25,162,30,59,53,52))
stage <- twobytwo(
  c(8,7,6,8,8,9,14,28),c(11,37,14,108,35,26,51,44),
  c(12,12,12,4,20,16,7,41),c(12,23,26,89,58,55,22,48))
odds <- function(z) {
  tab <- z + .5*apply(z==0,1,any)
  arr <- array(t(tab),dim=c(2,2,nrow(z)))
  f <- mantelhaen.test(arr,correct=FALSE)
  y <- apply(tab,1,function(r) sum(log(r)*c(1,-1,-1,1)))
  var <- rowSums(1/tab)
  w <- 1/var
  Q <- sum((y-log(f$estimate))^2/var)
  t2 <- max(0,(Q-nrow(z)+1)/(sum(w)-weighted.mean(w,w)))
  ww <- 1/(var+t2)
  fit <- weighted.mean(y,ww)
  c(MH=unname(f$estimate),lower=f$conf.int[1],upper=f$conf.int[2],
    RE=exp(fit),lo=exp(fit-qnorm(.975)/sqrt(sum(ww))),hi=exp(fit+qnorm(.975)/sqrt(sum(ww))),
    P_RE=2*pnorm(-abs(fit)*sqrt(sum(ww))),I2=100*max(0,(Q-nrow(z)+1)/Q))
}
tests <- function(z) {
  n <- z[,1]+z[,2]
  m <- z[,3]+z[,4]
  N <- n+m
  E <- z[,1]+z[,3]
  va <- rowSums(1/z)
  y <- log(z[,1]*z[,4]/(z[,2]*z[,3]))
  U <- z[,1]-n*E/N
  sd0 <- sqrt(n*m*E*(N-E)/(N*N*(N-1)))
  c(Egger=coef(summary(lm(I(y/sqrt(va))~I(1/sqrt(va)))))[1,4],
    Harbord=coef(summary(lm(I(U/sd0)~sd0)))[1,4],
    Peters=coef(summary(lm(y~I(1/N),weights=1/(1/E+1/(N-E)))))[2,4])
}
adj <- c(6,10,12)
print(rbind(full=odds(overall),separate=odds(overall[-adj,]),neighbor=odds(overall[adj,]),
            real_time=odds(overall[c(6,13),]),early=odds(stage),
            add=odds(rbind(stage,c(1,23,12,12)))))
print(rbind(full=tests(overall),separate=tests(overall[-adj,])))
print(t(sapply(seq_len(nrow(overall)),function(i) odds(overall[-i,])[4:6])))
print(t(sapply(seq_len(nrow(stage)),function(i) odds(stage[-i,])[1:3])))
print(combn(1:8,3)[,combn(rowSums(stage),3,sum)==197])
stopifnot(abs(odds(overall)["RE"]-2.54431855)<1e-7,abs(odds(stage)["MH"]-.61250401)<1e-7)

# Table 1 of Takashima et al., low plus high.
tak <- twobytwo(15+8+10+24,276+365,11+12+7+6,333+158)
print(rbind(add_tak=odds(rbind(stage,tak)),add_both=odds(rbind(stage,tak,c(1,23,12,12)))))
