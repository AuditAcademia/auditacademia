# Independent verification from printed counts using base R.
exact <- function(x,n,y,m) {
  z <- 0:(x+y)
  h <- dhyper(z,n,m,x+y)
  a <- matrix(c(x,n-x,y,m-y),2)
  both <- fisher.test(a)$p.value
  stopifnot(abs(both-sum(h[h<=h[x+1]*(1+1e-12)]))<1e-10)
  c(mass=h[x+1],right=sum(h[z>=x]),two=both,maxmass=max(h),mass_size=sum(h[h<.05]))
}
old <- rbind(exact(6,120,3,114),exact(18,120,10,114),exact(11,120,4,114))
young <- rbind(exact(112,1558,32,1594),exact(376,1558,203,1594),exact(133,1558,45,1594))
print(old)
stopifnot(all(round(old[,1],4)==c(.1771,.0557,.0464)),all(old[,3]>.05),all(young[,3]<.0001))
print(young)
tab <- rbind(c(132,1677,75,1710),c(117,1677,81,1710),c(6,1677,3,1710),
             c(0,1677,1,1710),c(9,1677,0,1710),c(29,1677,1,1710),c(113,1595,34,1540))
print(t(apply(tab,1,function(z)exact(z[1],z[2],z[3],z[4])))[,3])
print(sapply(6:9,function(i)exact(i,1694,9-i,1693)["two"]))
print(exact(82,1677,170,1710)["two"])
print(exact(29,1677,10,1710)["two"])
print(c(127+220+128,367+367,75+1107+2036+149+19))
print(c(78.175/77.45,(225/224)^2))
print(cbind(p=c(2,18,17,15,74,122)/c(1744,1682,1673,1744,1682,1673),
            t(mapply(function(k,n)binom.test(k,n)$conf.int,c(2,18,17,15,74,122),c(1744,1682,1673,1744,1682,1673))))*100)
suppressPackageStartupMessages(library(survival))
d <- data.frame(time=c(5,7,9,11,13,15,17,19,26,27,28,29,31,34,36,39),
                trt=c(0,1,0,1,0,1,1,0,1,0,1,0,1,0,0,1),event=rep(1,16))
d2 <- survSplit(Surv(time,event) ~ .,data=d,cut=24,episode="epoch")
d2$late <- as.numeric(d2$tstart>=24)
fit <- coxph(Surv(tstart,time,event) ~ trt+late+trt:late,data=d2)
print(coef(fit))
stopifnot(is.na(coef(fit)["late"]),is.finite(coef(fit)["trt:late"]))
print(exp(-.5268+.0721*c(1,1,0,0)+.4307*c(0,1,0,1)))
print(max(dhyper(0:579,1558,1594,579)))
