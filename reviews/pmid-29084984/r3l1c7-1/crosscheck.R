# Independent checks transcribed from Kuo 2017, Tables 1-3 and Xie 2020, Figure 1.
p <- function(x,n,y,m) fisher.test(matrix(c(x,n-x,y,m-y),2))$p.value
set <- rbind(sex=c(3,9,12,16),stage=c(0,9,3,16),surface=c(5,9,11,16),location=c(5,9,10,16),
             depth=c(6,7,9,16),fusion=c(0,9,7,16),BCL10=c(1,9,14,16),NF=c(1,9,12,16))
pv <- apply(set,1,function(t) p(t[1],t[2],t[3],t[4]))
print(cbind(raw=pv, Holm=p.adjust(pv,'holm')),digits=7)
print(c(CR=p(0,8,7,17),unknown.minus=p(0,9,7,15),unknown.plus=p(0,9,6,15),
        short=p(0,7,6,13),pooled=p(2,19,39,74),both.partial.responses=p(3,21,38,72),
        other.BCL10=p(1,9,8,9),other.NF=p(1,9,6,9)))
for (nuclear in c(14,12)) {
  # Layers are nuclear positive and nuclear negative.
  pair <- array(c(6,0,nuclear-6,1,1,0,16-nuclear-1,8),dim=c(2,2,2))
  print(mantelhaen.test(pair,exact=TRUE,alternative='greater')$p.value)
}
print(c(median=median(c(106,102,98,46,94,89,88,82,75,65,64,59,56,51,48,42,36,31,24,23,22,21,20,18,18)),
        responder=median(c(75,64,56,48,36,24,21,20,18)),
        CR=median(c(75,64,56,36,24,21,20,18))))
print(quantile(c(5,12,24,15,10,1,4,7),0.5,type=1))
ft <- function(tw,den) {
 x <- c(2,1,1,5,1,0,3,5,5,3,2,6,16,tw)
 n <- c(8,2,9,6,4,9,3,17,9,6,4,18,28,den)
 a <- asin(sqrt(x/(n+1))) + asin(sqrt((x+1)/(n+1)))
 w <- n+0.5
 q <- sum(w*(a-weighted.mean(a,w))^2)
 tau <- (q-13)/(sum(w)-weighted.mean(w,w))
 transform <- function(z) (1-sign(pi/2-z)*sqrt(1-(sin(z)+(sin(z)-1/sin(z))*mean(1/n))^2))/2
 v <- 1/(1/w+tau)
 z <- weighted.mean(a,v) + qnorm(c(.5,.025,.975))/sqrt(sum(v))
 c(fixed=transform(weighted.mean(a,w)),random=transform(z),tau.squared=tau/4)
}
print(rbind(reported=ft(9,25),CRonly=ft(8,25),observed=ft(9,24)))
stopifnot(abs(p(0,9,7,16)-0.02666944)<1e-7,abs(p(0,8,7,17)-0.05730809)<1e-7)
