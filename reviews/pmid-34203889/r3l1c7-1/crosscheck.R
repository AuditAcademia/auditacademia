# Independent calculation from one integer reconstruction of Fig. 4.
# These are synthetic event ranks and censoring intervals, not patient-level times.
library(survival)
risk <- cbind(systemic=c(43,42,40,38,36,36,35,35,32,32,30,30,29,28,26,26,25,24,24,24,22,17,13,9),
              eradication=c(9,9,9,9,8,7,7,6,6,5,5,4,4,4,4,3,3,3,2,1,1,1,0,0))
ev <- cbind(systemic=c(1,2,2,1,0,1,0,1,0,1,0,1,1,1,0,1,1,0,0,1,1,0,1,1),
            eradication=c(0,0,0,0,1,0,1,0,1,0,1,0,0,0,1,0,0,1,1,0,0,1,0,0))
create_group <- function(index,n) {
    at <- risk[,index]
    fail <- ev[,index]
    end <- nrow(risk)
    cens <- c(n-at[1],at-fail-c(at[-1],0))
    stopifnot(all(cens>=0),sum(fail)+sum(cens)==n)
    data.frame(rank=c(rep(seq_len(end),fail),rep((0:end)+0.5,cens)),
               observed=c(rep(1,sum(fail)),rep(0,sum(cens))),
               group=colnames(risk)[index])
}
cases <- rbind(create_group(1,44),create_group(2,9))
cat("Systemic events, eradication events",colSums(ev),"\n")
model <- survdiff(Surv(rank, observed)~group,data=cases)
cat("log-rank statistic",model$chisq,"P",pchisq(model$chisq,1,lower.tail=FALSE),"\n")
stopifnot(abs(pchisq(model$chisq,1,lower.tail=FALSE)-0.00372481)<1e-8)
# Add four other treatments as censorings per the absolute PFS times in Table 2.
allcases <- rbind(cases,data.frame(rank=c(.1,.4,24.7,24.9),observed=0,group="other"))
for (df in list(allcases,subset(cases,group=="systemic"),subset(cases,group=="eradication"))) {
  km <- survfit(Surv(rank,observed)~1,data=df)
  cat("N",nrow(df),"first event rank with KM <= .5",min(km$time[km$surv<=.5]),
      "final survival",tail(km$surv,1),"\n")
}
compare <- function(a,na,b,nb) {
    P <- fisher.test(rbind(c(a,na-a),c(b,nb-b)))$p.value
    cat(a,"/",na,"vs",b,"/",nb,"two-sided Fisher P",P,"\n")
}
compare(19,44,7,9)
compare(18,44,8,9)
compare(37,44,2,9)
compare(0,11,14,24)
compare(0,20,3,12)
compare(0,20,2,11)
compare(1,30,2,5)
compare(1,29,2,6)
compare(0,29,3,6)
cat(R.version.string, "survival",as.character(packageVersion("survival")),"\n")
