# Run only in the read-only, network-isolated sandbox described in trace.md.
version <- commandArgs(trailingOnly = TRUE)
stopifnot(length(version) == 1, version %in% c("original","tail","boundary","fixed"))
source(paste0(version, ".R"))
source("reference.R")
cases <- read.csv("case.csv")
make_row <- function(n, f, panel, p, cfrac) {
    if (panel == "example") {
        val <- calculatePowerDetectSomatic(n, f=f, verbose=FALSE)
    } else {
        val <- calculatePowerDetectSomatic(n, purity=p, ploidy=2,
                    cell.fraction=cfrac, verbose=FALSE)
    }
    stopifnot(abs(f - val$f) < 1e-14)
    ref <- orig_PowerCalc(n, 1e-3/3, 5e-7, f)
    cat(sprintf("%s,%s,%d,%.10g,%.10g,%d,%.16g,%.16g\n",
                version,panel,n,p,f,val$k,val$power,ref))
}
message(R.version.string)
cat("version,panel,depth,purity,f,k,power,absolute\n")
for (j in seq_len(nrow(cases))) {
    make_row(cases$depth[j], cases$f[j], "example", 0, 1)
}
for (panel in c("S7b","S7c")) {
    last <- if (panel == "S7b") 35 else 350
    cfrac <- if (panel == "S7b") 1 else 0.2
    for (purity in c(0.1,0.15,0.2,0.25,0.4,0.6,1)) {
        for (n in 5:last) make_row(n, purity*cfrac/2, panel, purity, cfrac)
    }
}
