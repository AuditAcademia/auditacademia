# Base R check of the clinical counts and the sex-label sensitivity.
# Text and table agree on the total with a change, not its allocation.
options(digits=10)
for (v in list(c(5,5,0,4),c(5,5,1,61),c(9,45,7,74),c(10,45,6,74),c(7,8,3,24))) {
    mat <- cbind(v[c(1,3)],v[c(2,4)]-v[c(1,3)])
    cat("counts",v, "Fisher",fisher.test(mat)$p.value,
        "uncorrected Pearson",suppressWarnings(chisq.test(mat,correct=FALSE))$p.value,"\n")
}
# df=1 chi-square survival via two Gaussian tails
cat("5 of 5 under fixed rate",2*pnorm(-sqrt(5*.896/.104)),dbinom(5,5,.104),"\n")
# Keep denominators 45,74. Stratify on site by histology.
# 14 female patients and 14 positives in 41 in the first stratum.
# Test the female-positive total using the conditional discrete distribution.
p <- dhyper(0:14,14,27,14)
for (obs in c(9,10)) {
    tails <- NULL
    for (u in 0:17) for (v in 0:29) {
        if (u+v>31) next
        w <- dhyper(0:1,u,17-u,1)
        z <- dhyper(0:1,v,29-v,1)
        if (sum(outer(w,z)[outer(0:1,0:1,'+')==obs-8])==0) next
        d <- convolve(convolve(p,rev(w),type='open'),rev(z),type='open')
        stopifnot(abs(sum(d)-1)<1e-12)
        tails <- rbind(tails,c(u,v,31-u-v,sum(d[(obs+1):17]),sum(d[d<=d[obs+1]+1e-12])))
    }
    cat("female positives",obs,"possible margins",nrow(tails),"\n")
    for (s in c(4,5)) {
        cat(if(s==4) "Upper" else "Probability ordered","range",range(tails[,s]),
            "rounding to .009",sum(round(tails[,s],3)==.009),"\n")
    }
    colnames(tails) <- c("Japan_other_F","US_adeno_F","US_other_F","upper","ordered")
    if(obs==9) print(tails[round(tails[,5],3)==.009,,drop=FALSE])
}
