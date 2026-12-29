# Separate controls, using the package examples with default two-sided substitution tests.
.libPaths(c("Rlibs",.libPaths()))
suppressPackageStartupMessages(library(dndscv))
src <- readLines("dndscv.R")
for (term in c("exp_syn","exp_unif")) {
  old <- sprintf("offset(log(%s)) + . ",term)
  stopifnot(sum(grepl(old,src,fixed=TRUE))==1)
  src <- sub(old,paste0(old,"- ",term," "),src,fixed=TRUE)
}
e <- new.env(parent=asNamespace("dndscv"))
eval(parse(text=src),e)
compare <- function(nm,x,panel=NULL) {
  a <- dndscv(x,gene_list=panel)
  b <- e$dndscv(x,gene_list=panel)
  stopifnot(identical(a$globaldnds,b$globaldnds))
  count <- function(z) c(length(coef(z$nbreg)),length(coef(z$nbregind)),sum(z$sel_cv$qglobal_cv<.05))
  print(nm)
  print(rbind(original=count(a),alternative=count(b)))
  d <- merge(a$sel_cv[,c("gene_name","qglobal_cv")],b$sel_cv[,c("gene_name","qglobal_cv")],by="gene_name")
  print(subset(d,(qglobal_cv.x<.05)!=(qglobal_cv.y<.05)))
}
data("dataset_simbreast",package="dndscv")
compare("simbreast",mutations)
data("dataset_tcgablca",package="dndscv")
panel <- sort(unique(dndscv(mutations)$annotmuts$gene))
stopifnot(length(panel)==584)
# Deliberately outcome-selected to check a supplied example. This is NOT an assay manifest.
compare("bladder, observed genes only",mutations,panel)
