# Rerun of the authors' own analysis (hpiwowar/citation11k), then the same with one fix.
# Runs inside tools/run-sandbox.mjs: /work holds the authors' files read-only.
# The authors' chunks are executed verbatim from stats_knit_.R by chunk label.
suppressPackageStartupMessages({library(plyr); library(Hmisc); library(rms); library(polycor)})
options(scipen = 999, width = 150, warn = -1)
src <- readLines("stats_knit_.R", warn = FALSE)
lab <- grep("^## @knitr ", src)
chunk <- function(name) {
  i <- lab[sub("^## @knitr +", "", trimws(src[lab])) == name]; stopifnot(length(i) == 1)
  j <- c(lab[lab > i], length(src) + 1)[1]
  eval(parse(text = src[(i + 1):(j - 1)]), envir = globalenv())
}
say <- function(...) cat("\n### ", ..., "\n", sep = "")
P <- "factor(dataset.in.geo.or.ae).L"

say("R and package versions")
cat(R.version.string, " rms", as.character(packageVersion("rms")), " Hmisc", as.character(packageVersion("Hmisc")), "\n")
source("helpers.R"); source("preprocess_raw_data.R")
for (ch in c("calcCI", "dfAttributes", "correlation_variables", "dfCitations", "preprocessing")) chunk(ch)
d0 <- dfCitationsAttributes

say("Cohort")
cat("rows", nrow(d0), " unique pmids", length(unique(d0$pmid)), " with data", sum(d0$dataset.in.geo.or.ae.int),
    " journals", length(unique(dfCitationsAttributesRaw$pubmed_journal)), "\n")
cat("citations min/median/mean/max", min(d0$nCitedBy), median(d0$nCitedBy), round(mean(d0$nCitedBy), 2), max(d0$nCitedBy), "\n")
chunk("sortedjournals"); cat("top 12 journals share", round(sum(sorted_journals), 4), "\n")
print(round(table(d0$pubmed.year.published) / nrow(d0), 4)); print(table(d0$pubmed.year.published))

say("How the exposure is coded")
print(class(d0$dataset.in.geo.or.ae)); print(options("contrasts")); print(contrasts(factor(d0$dataset.in.geo.or.ae)))

full <- function(fit, label) {
  v <- summary(fit)$coefficients; r <- grep("dataset.in.geo.or.ae", rownames(v), value = TRUE); stopifnot(length(r) == 1)
  b <- v[r, 1]; s <- v[r, 2]
  cat(sprintf("%-46s n=%5d  coef=%.6f se=%.6f p=%.3g  exp=%.4f [%.4f, %.4f]  (%s)\n",
      label, nobs(fit), b, s, v[r, 4], exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s), r))
}
runall <- function(tag) {
  say(tag)
  chunk("regressionAll"); full(fit_w_journal, "main model (abstract)")
  chunk("RegressionAlaPrevStudy"); cat("rows in 2007-style subset:", nrow(dat.subset.previous.study), "\n")
  full(myfitprev, "2007-style, 2007 covariates")
  chunk("RegressionAlaPrevStudyMoreCovariates"); full(myfit_prev_more, "2007-style, more covariates")
  for (y in 2001:2009) {   # the formula of do_analysis() in regressionByYear, unrounded
    m <- lm(nCitedBy.log ~ rcs(pubmed.date.in.pubmed, 3) + rcs(journal.impact.factor.tr, 3) + rcs(journal.num.articles.2008.tr, 3) +
      rcs(num.authors.tr, 3) + rcs(first.author.num.prev.pmc.cites.tr, 3) + rcs(last.author.num.prev.pmc.cites.tr, 3) +
      rcs(institution.mean.norm.citation.score, 3) + factor(pubmed.is.cancer) + factor(pubmed.is.animals) + factor(dataset.in.geo.or.ae),
      subset(dfCitationsAttributes, pubmed.year.published == y))
    full(m, paste("year", y))
  }
  chunk("manualAnnotationCreatedData"); chunk("manualAnnotationCreatedRegression")
  full(annotated_merged_created, "Article S1 curated subset")
}
runall("ORIGINAL: exposure is ordered(), as published")
chunk("regressionByYear"); print(estimates_by_year)          # the authors' own yearly function, unmodified
fit_orig <- fit_w_journal; prevfit <- myfitprev
print(calcCI.exp(fit_orig, P))

# The fix: one line. 0/1 coding, as the Methods describe ("represented as 0 or 1 in the regression").
dfCitationsAttributes$dataset.in.geo.or.ae <- d0$dataset.in.geo.or.ae.int
runall("FIXED: exposure coded 0/1")
fit_fixed <- fit_w_journal
cat("\nratio of coefficients fixed/original:", tail(coef(fit_fixed)[!is.na(coef(fit_fixed))], 1) / tail(coef(fit_orig)[!is.na(coef(fit_orig))], 1), " sqrt(2)=", sqrt(2), "\n")
cat("same fitted values (max abs diff):", max(abs(fitted(fit_fixed) - fitted(fit_orig))), "\n")

say("Direct prediction check on the ORIGINAL fit, no recoding: same paper, data available vs not")
nd <- model.frame(fit_orig)[1, , drop = FALSE]
mm <- model.matrix(fit_orig); k <- which(colnames(mm) == P)
cat("values the exposure column takes in the design matrix:", sort(unique(mm[, k])), "\n")
cat("predicted log difference =", diff(sort(unique(mm[, k]))) * coef(fit_orig)[P], " ratio =", exp(diff(sort(unique(mm[, k]))) * coef(fit_orig)[P]), "\n")

say("Who is in the main model")
used <- as.integer(rownames(model.frame(fit_orig)))
inm <- rownames(d0) %in% rownames(model.frame(fit_orig))
cat("cohort", nrow(d0), " used", sum(inm), " dropped", sum(!inm), " with data among used", sum(d0$dataset.in.geo.or.ae.int[inm]), "\n")
vars <- setdiff(all.vars(formula(fit_orig)), c("pubmed_journal", "nCitedBy.log"))
print(sort(sapply(d0[vars], function(x) sum(is.na(x))), decreasing = TRUE))
cat("PLoS One rows:", sum(d0$pubmed_journal == "PLoS One"), " used:", sum(d0$pubmed_journal[inm] == "PLoS One"), "\n")
print(round(rbind(cohort = prop.table(table(d0$pubmed.year.published)), used = prop.table(table(d0$pubmed.year.published[inm]))), 3))
cat("share with data: cohort", mean(d0$dataset.in.geo.or.ae.int), " used", mean(d0$dataset.in.geo.or.ae.int[inm]), " dropped", mean(d0$dataset.in.geo.or.ae.int[!inm]), "\n")

say("Citations by group, no adjustment")
for (y in list(2001:2009, 2005)) for (g in 0:1) { v <- d0$nCitedBy[d0$pubmed.year.published %in% y & d0$dataset.in.geo.or.ae.int == g]
  cat(if (length(y) > 1) "all years" else y, if (g) "data available" else "not available", " n", length(v), " mean", round(mean(v), 1), " median", median(v), "\n") }
