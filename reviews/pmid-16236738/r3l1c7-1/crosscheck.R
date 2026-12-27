# Independent base R. T, C. Column matrix in each stratum is event, other.
exact <- function(x,n,y,m) fisher.test(matrix(c(x,y,n-x,m-y),nrow=2))$p.value
print(c(dfs=exact(133,1672,261,1679), refused=exact(9,1833,31,1843),
        brain.first=exact(33,1672,15,1679), any.B31=exact(28,864,35,872)))
print(p.adjust(c(.0001,.0001,.015,.02,.48,.002),"holm"))
cat("Tipping value among 161 pending if control missing all have no event\n")
print(min(which((133+0:161)/1833 > 261/1843))-1)
make <- function(x,n,y,m) matrix(c(x,y,n-x,m-y),2)
b31 <- make(32,1055,17,1046)
hera <- make(37,1703,32,1698)
pacs <- make(11,260,8,268)
pool <- function(x) {
  # Independent arrangement using four cell vectors and stratum totals.
  a <- sapply(x,function(t)t[1,1])
  b <- sapply(x,function(t)t[1,2])
  c0 <- sapply(x,function(t)t[2,1])
  d <- sapply(x,function(t)t[2,2])
  nt <- a+b
  nc <- c0+d
  n <- nt+nc
  e <- sum(a*nc/n)
  f <- sum(c0*nt/n)
  g <- sum((a+c0)*nt*nc/n^2 - a*c0/n)
  sigma <- sqrt(g/e/f)
  w <- 1/(b/(a*nt)+d/(c0*nc))
  r <- log(a/nt)-log(c0/nc)
  iv <- weighted.mean(r,w)
  c(MH=e/f,lo=e/f*exp(-1.96*sigma),hi=e/f*exp(1.96*sigma),
    P=2*pnorm(-abs(log(e/f))/sigma),IV=exp(iv),Piv=2*pnorm(-abs(iv)*sqrt(sum(w))))
}
n9 <- make(45,1903,21,1087)
pools <- list(printed=list(b31,n9,hera,pacs), noB31=list(n9,hera,pacs),
              neitherUS=list(hera,pacs),
              seq=list(b31,make(15,1097,21,1087),hera,pacs),
              concurrent=list(b31,make(29,973,19,971),hera,pacs),
              mixed=list(b31,make(41,2046,21,1087),hera,pacs))
p <- t(sapply(pools,pool))
print(p)
stopifnot(round(p["printed","P"],3)==.038,round(p["seq","P"],3)==.197,
          round(p["concurrent","P"],3)==.015)
eb <- function(u,v) exp(sum(u)/sum(v)+c(-1,0,1)*qnorm(.975)/sqrt(sum(v)))
print(rbind(brain=eb(-7.5,78.7),other=eb(-287.4,560.7),
 brain5=eb(c(-1.1,-5.4,.7,-1.3,.3),c(1.3,24.7,4.4,10.5,3.3)),
 other5=eb(c(-3.9,-96.2,-9.7,-42.3,-8.2),c(10.3,212.4,29.2,82.8,15.2))))
