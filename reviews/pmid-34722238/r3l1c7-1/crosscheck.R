# Independent R check of the printed margins and two competing follow-up accounts.
# The construction below is a witness to compatibility, not individual patient data.
library(survival)
event <- data.frame(t=c(12,14,21,41,44,51,51,91,95,137),
                    status=1,stage=c(3,1,3,1,1,3,1,1,1,1),
                    pos=c(0,0,0,1,1,0,1,0,0,1))
by120 <- function(x) as.numeric(summary(survfit(Surv(t,status) ~ 1, x),times=120)$surv)
cap <- function(x,n,med,uq) {
  a <- ceiling(n/2)-sum(x<=med)
  b <- floor(3*n/4)-a-sum(x<=uq)
  df <- data.frame(t=c(x,rep(med,a),rep(uq,b),rep(211,n-a-b-length(x))),
                   status=c(rep(1,length(x)),rep(0,n-length(x))))
  by120(df)
}
print(c(full=cap(event$t,1163,38,62),stage1=cap(event$t[event$stage==1],1038,39,61),
        late=cap(event$t[event$stage==3],69,42,58)))
# Published stage by infection totals less the deaths, then a possible censor schedule.
counts <- rbind(c(795,236,0),c(38,16,2),c(36,30,0))
non <- do.call(rbind,lapply(1:3, function(i)
 data.frame(stage=i, pos=rep(c(1,0,NA),times=counts[i,]),status=0,t=211)))
non$t[1] <- 1.5
non$t[2:194] <- 32
non$t[which(non$stage==3)[1:28]] <- 31
non$t[which(non$t==211)[1:351]] <- 102
x <- rbind(event,non)
stopifnot(nrow(x)==1163, median(x$t)==102)
print(table(x$stage,x$pos,useNA="ifany"))
surv <- 100*c(by120(x),sapply(split(x,x$stage),by120),sapply(split(x,x$pos),by120))
print(surv)
stopifnot(all(round(surv,1)==c(99.1,99.3,100,94.6,97.9,99.5)))
print(fisher.test(rbind(c(7,228),c(0,19),c(3,31)))$p.value)
print(fisher.test(rbind(c(6,282),c(4,869)))$p.value)
lots <- expand.grid(i=0:7,j=0:3)
odds <- with(lots, tapply(dhyper(i,239,799,7)*dhyper(j,33,36,3),i+j,sum))
print(sum(odds[odds<=odds["6"]]))
# Information bound for a single binary predictor. Assume the model-based
# inverse-Hessian variance, no weighting and the Wald confidence limits.
hmin <- 0.2275
hmax <- 0.2285
imin <- (qnorm(.975)/(log(.8115)-log(hmin)))^2
spread <- 2.4-imin
# Bound a tangent remainder on the whole [0,1] interval.
k <- function(q,h) q/(h+(1-h)*q)
bnd <- k(.4,hmax)*10 - spread*(1-hmin)/(hmin+.4*(1-hmin))^2
for (allow in c(0,1/44)) {
 expected <- bnd-allow-c(0,1)
 variance <- expected*(1-expected/c(10,9))
 print(pchisq((expected-c(4,3))^2/variance,df=1,lower.tail=FALSE))
}
# This synthetic cohort fits the percentages. Other summaries are free to vary.
print(survdiff(Surv(t,status)~pos,x)$pvalue)
print(coef(summary(coxph(Surv(t,status)~pos,x,ties="breslow"))))
