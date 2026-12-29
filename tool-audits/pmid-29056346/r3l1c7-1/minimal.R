# Pass "original" or "alternative" as the argument. Parse the two actual formulae.
src <- readLines("dndscv.R")
mode <- match.arg(commandArgs(TRUE)[1], c("original","alternative"))
for (line in c(618L,779L)) {
  f <- eval(parse(text=src[line])[[1]][[2]])
  term <- if (line==618L) "exp_syn" else "exp_unif"
  if(mode=="alternative") f <- as.formula(paste(deparse(f),"-",term))
  d <- read.delim("input.tsv")
  x <- model.matrix(f,data=d[c(as.character(f[[2]]),term,"PC1")])
  print(colnames(x))
  print(ncol(x))
  stopifnot(ncol(x)==if (mode=="original") 3 else 2,
            identical(model.offset(model.frame(f,data=d[c(as.character(f[[2]]),term,"PC1")])),log(d[[term]])))
}
