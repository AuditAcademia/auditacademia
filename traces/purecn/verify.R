# Only run under tools/run-sandbox.mjs after inspecting the source.
d <- read.csv("input.csv", stringsAsFactors = FALSE)
for (v in c("original", "boundary", "fixed")) {
    source(paste0(v, ".R"), local=TRUE)
    a <- vapply(seq_len(nrow(d)), function(j) {
        p <- calculatePowerDetectSomatic(coverage=d$depth[j], f=d$f[j],
                                         error=d$error[j], verbose=FALSE)
        c(p$power, p$k)
    }, numeric(2))
    delta <- max(abs(a[1,] - d[[v]]))
    stopifnot(delta < 1e-9, all(a[2,] == d[[paste0("k_",v)]]))
    m <- d$label == "grid"
    stopifnot(all((a[1,m] >= .8) == (d[[v]][m] >= .8)))
    cat(v, "inputs", nrow(d), "maximum absolute difference", format(delta, digits=5),
        "grid passes", sum(a[1,m]>=.8), "\n")
}
x <- read.csv("table.csv")
for (prefix in c("historic_", "")) {
    for (v in c("original", "boundary", "fixed")) {
        source(paste0(prefix, v, ".R"), local=TRUE)
        z <- vapply(seq_len(nrow(x)), function(i) {
            calculatePowerDetectSomatic(coverage=x$coverage[i], purity=x$purity[i],
               ploidy=x$ploidy[i], cell.fraction=x$ccf[i], verbose=FALSE)$power
        }, numeric(1))
        stopifnot(length(z)==387, max(abs(x[[v]]-z)) < 1e-12)
        if (v=="original") stopifnot(max(abs(z-x$reported))<1e-12)
        if (v!="original") stopifnot(max(z)<=1+1e-12)
        cat(prefix, v, "pass 100/50/20%:", sapply(c(1,.5,.2), function(a) sum(z[x$ccf==a]>.8)),
            "max abs delta from workbook:", format(max(abs(z-x$reported)),digits=6), "\n")
    }
}
