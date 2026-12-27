# Independent base R checks. Supply the printed table, hand-calibrated median
# of Figure 1 and standard deviation from the second PDF reader.
options(digits=10)
tailcount <- function(n) ceiling(n/2)
invasion <- c(25,76)
site <- c(59,42)
print(c(at_most_1029.2=sum(tailcount(invasion)),at_least_1045.11=sum(tailcount(site))))
stopifnot(sum(tailcount(invasion))+sum(tailcount(site))>101)
print(sapply(1:9,function(i) quantile(1:49,.25,type=i,names=FALSE)))
print(binom.test(88,101)$p.value)
print(2*psignrank(sum(89:101),101))
a <- matrix(c(52,36,0,13),nrow=2,byrow=TRUE)
print(fisher.test(a)$p.value)
for (q in c(96,863,1274)) print(c(U=q,exact_p=min(1,2*pwilcox(q,49,52))))
# Test one possible reading of the six pairs, not corrections to source data.
m <- c(55,52,59,42,25,49)
first <- c(1029.19,1100.68,1045.11,524.95,1069.20,212.87)
second <- c(734.874,677.03,684.472,1158.67,837.89,1538.05)
reported <- c(.539,.375,.456,.412,.676,.005)
average <- (m*first + (101-m)*second)/101
between <- m*(first-average)^2 + (101-m)*(second-average)^2
total <- 100*2384.0757^2
p <- pf(between / ((total-between)/99),1,99,lower.tail=FALSE)
print(data.frame(first,second,m,average,p,reported,match=round(p,3)==reported))
stopifnot(sum(round(p,3)==reported)==5)
cat("Middle bar from printed ticks\n")
print(10^((236-176)/44.2))
cat("Minimum overlap at the paired ratio ceiling over nine quartile conventions\n")
n <- 1:101
tmax <- sapply(1:9,function(i) floor(quantile(n,.75,type=i,names=FALSE)))
nmin <- sapply(1:9,function(i) 102-ceiling(quantile(n,.25,type=i,names=FALSE)))
print(c(min(tmax)+min(nmin)-101,.2765/.0225))
