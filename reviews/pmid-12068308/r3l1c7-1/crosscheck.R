# Independent manual input from the published tables.
# Run with Rscript --vanilla crosscheck.R, base R only.
options(digits=9)
f <- function(a,n,b,m) fisher.test(rbind(c(a,n-a),c(b,m-b)))$p.value
count <- c(20,7,4,4,5,1,1,1,12,6,4,5,1,0)
n <- c(34,40,38,131,59,45,26,172,15,9,33,35,182,104)
print(rbind(count,n))
print(c(T=sum(count),den=sum(n),culture=sum(n[c(1,9)]),v599e=(35+22)/71))
for(ix in list(1,9,10,c(1,9,10))) {
  x <- sum(count[ix])
  y <- sum(n[ix])
  print(c(x,y,x/y,as.numeric(binom.test(x,y)$conf.int)))
}
# Every allowed completed table, independently loop over final margins.
print(c(printed=f(4,12,0,51), lines=f(3,7,0,36)))
d <- data.frame()
for(m in 51:53) for(a in 0:2) for(b in 4:6){
  n.other <- 65-m
  if (n.other>13 || b-4>n.other-12 || a>m-51) next
  d <- rbind(d,data.frame(v599n=m,v599=a,othern=n.other,other=b,p=f(a,m,b,n.other)))
}
stopifnot(nrow(d)==7)
print(d)
print(range(d$p))
print(c(ratio=12000/180,scaled=9200/138))
# Table 3, first and second readouts. Compare post hoc groups only.
print(wilcox.test(c(10,4,0,0,0,0,15,3,5),c(89,97,77),
                  alternative="less",exact=TRUE)$p.value)
for (mawi in list(8,80,NULL)) {
  y <- c(99,98,68,76,35,mawi)
  print(c(n=length(y),avg=mean(y),median=median(y),over50=sum(y>=50)))
}
print(c(wt=mean(c(92,75,62,86,51,98))))
# Curtin appendix groups including all NA assignments.
print(c(nonCSD=22/37,CSD=3/27,either=30/37,complete=f(22,37,3,27)))
print(range(outer(22:25,3:6,Vectorize(function(a,b) f(a,40,b,30)))))
