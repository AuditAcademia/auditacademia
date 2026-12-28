# Independent base R arithmetic, no external data or packages.
options(digits=10)
f <- function(x,n,y,m) fisher.test(matrix(c(x,n-x,y,m-y),nrow=2))$p.value
cat("FDA confirmed tests\n")
print(c(f(419,553,67,553),f(297,553,15,553)))
mx <- matrix(c(527,307,3,262,471,122,0,177,408,47,0,126,63,75,0,51),nrow=4,byrow=TRUE)
den <- c(553,553,11,318)
print(round(100*sweep(mx,2,den,"/"),1))
print(t(mapply(function(x,n)round(binom.test(x,n)$conf.int*100,1),as.vector(mx),rep(den,each=4))))
print(c(f(67,553,42,553), f(67,523,42,530),f(111,553,165,553),f(41,111,100,442)))
stopifnot(all(mx[2,]==mx[3,]+mx[4,]))
risk <- list(c(543,530,518,505,487,392,162,7),c(498,442,376,334,302,255,99,7),
             c(543,532,522,513,500,405,166,7),c(499,458,417,389,362,313,130,9))
ev <- list(c(2,7,12,18,29,41,42,42),c(12,38,73,94,108,119,125,125),
           c(2,5,7,8,11,17,17,17),c(11,19,28,33,36,39,41,42))
for(i in 1:4){
  end <- risk[[i]]
  start <- c(553,head(end,-1))
  events <- diff(c(0,ev[[i]]))
  print(cbind(cumprod(end/(end+events)),cumprod((start-events)/start))[c(4,6),]*100)
}
for (i in c(1,3)) for(t in c(6,8)){
  e <- diff(c(0,(ev[[i]]+ev[[i+1]])[1:t]))
  tr <- risk[[i]][1:t]
  other <- c(553,risk[[i+1]])[1:t]
  lower <- sum(e*tr/(tr+other))
  z <- (lower-ev[[i]][t])/sqrt(sum(e)*.25)
  p <- 2*pnorm(-z)
  print(c(panel=i,horizon=t*3,expected_lower=lower,p_upper=p))
  stopifnot(p<.001)
}
print((c(356,467)-c(453,288))/553*100)
print(c(62-5-2,62)/551*100)
print(c(24-25,104-119,26+27-10,26+27-20))
print(100*c(8,33,38,22,94)/553)
