# Run via the pipe in README.md. The observations are read locally and only aggregate results printed.
suppressPackageStartupMessages(library(survival))
invisible(Sys.setlocale("LC_COLLATE", "C"))
dat <- read.csv(file("stdin"), na.strings=c("NA","#N/A", "[Not Available]", "[Not Applicable]"))
d <- dat[order(dat$id),]
stopifnot(nrow(d) == 595, sum(d$os, na.rm=TRUE) == 125, sum(d$pfi, na.rm=TRUE) == 158)
d$high <- d$tbb > median(d$tbb)
pos <- which(is.na(d$pt[d$high]))
stopifnot(length(pos) == 1, pos == 50)
cat("First missing PFI time in sorted high group", pos, "\n")
out <- function(label, a) {
    lr <- survdiff(Surv(time, event) ~ high, a)
    fit <- coxph(Surv(time, event) ~ high, a, ties = "efron")
    ans <- c(nrow(a), sum(a$high), sum(a$event), sum(a$event[a$high]),
             pchisq(lr$chisq, df=1, lower.tail=FALSE), exp(coef(fit)))
    cat(label, format(ans,digits=8), "\n")
    invisible(ans)
}
cat("All, high, events, high events, log-rank P, Cox HR\n")
a <- subset(transform(d, time=pt, event=pfi), time > 0)
a49 <- a[!a$high | cumsum(a$high)<pos,]
z <- out("3A prefix", a49)
stopifnot(round(z[5],2) == 0.77, round(z[6],2) == 0.92)
z <- out("3A complete", a)
stopifnot(round(z[5],3) == 0.164, round(z[6],3) == 0.798)
for (endpoint in c("PFI","OS")) {
    s <- if (endpoint == "OS") transform(d, time=ot, event=os) else transform(d, time=pt, event=pfi)
    for (which.group in c("all","MSS","MSI-H")) {
        u <- if (which.group == "all") s else subset(s, msi == which.group)
        out(paste(endpoint, which.group, "pooled"), subset(u, time > 0))
        if (which.group == "MSI-H") {
            out(paste(endpoint, "day zero included"), u)
            out(paste(endpoint, "within MSI-H"), subset(transform(u, high=tbb>median(tbb)), time>0))
        }
    }
}
