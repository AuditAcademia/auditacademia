# Sensitivity of the main model. Same isolation and inputs as rerun.R. Exposure coded 0/1 throughout.
suppressPackageStartupMessages({library(plyr); library(Hmisc); library(rms)}); options(scipen=999,width=170,warn=-1)
src <- readLines("stats_knit_.R", warn=FALSE); lab <- grep("^## @knitr ", src)
chunk <- function(name){ i <- lab[sub("^## @knitr +","",trimws(src[lab]))==name]; j <- c(lab[lab>i],length(src)+1)[1]; eval(parse(text=src[(i+1):(j-1)]),envir=globalenv()) }
source("helpers.R"); source("preprocess_raw_data.R"); for (ch in c("dfAttributes","dfCitations","preprocessing","regressionAll")) chunk(ch)
d <- dfCitationsAttributes; d$x <- d$dataset.in.geo.or.ae.int; d$yr <- factor(d$pubmed.year.published)
f <- update(formula(fit_w_journal), . ~ . - factor(dataset.in.geo.or.ae) + x)
clus <- function(m, g){ X <- model.matrix(m); X <- X[,!is.na(coef(m)),drop=FALSE]; r <- if (ncol(X)>2) resid(lm.fit(X[,colnames(X)!="x"], X[,"x"])) else X[,"x"]-mean(X[,"x"]); S <- rowsum(r*resid(m), g); G <- nrow(S); n <- nrow(X); k <- ncol(X); sqrt(sum(S^2)*(G/(G-1))*((n-1)/(n-k)))/sum(r^2) }  # Frisch-Waugh form, journal clusters
out <- function(m,l,dat){ b <- coef(m)["x"]; s <- summary(m)$coef["x",2]; g <- dat[rownames(model.frame(m)),"pubmed_journal"]; c <- tryCatch(clus(m,as.character(g)),error=function(e) NA); cat(sprintf("%-66s n=%5d with data=%4d ratio %.3f [%.3f, %.3f]  journal-clustered [%.3f, %.3f]\n",l,nobs(m),sum(model.frame(m)$x),exp(b),exp(b-1.96*s),exp(b+1.96*s),exp(b-1.96*c),exp(b+1.96*c))) }
fit <- function(l, form, dat=d) out(lm(form, dat), l, dat)
fit("A main model, 0/1 coding", f)
fni <- update(f, . ~ . - rcs(institution.mean.norm.citation.score, 3))
u <- d[rownames(model.frame(lm(f,d))),]
fit("B same 4,375 papers, without institution score", fni, u)
fit("C without institution score, all complete papers", fni)
d2 <- d; d2$mi <- is.na(d2$institution.mean.norm.citation.score); d2$institution.mean.norm.citation.score[d2$mi] <- median(d$institution.mean.norm.citation.score,na.rm=TRUE)
fit("D institution score median-filled + missing indicator", update(f, . ~ . + mi), d2)
jv <- c("journal.impact.factor.tr","journal.num.articles.2008.tr","journal.cited.halflife")
d3 <- d2; for (v in c(jv,grep("^(first|last).author.(num.prev.p|year)",names(d),value=TRUE))) { d3[[paste0("m_",v)]] <- is.na(d3[[v]]); d3[[v]][is.na(d3[[v]])] <- median(d[[v]],na.rm=TRUE) }
d3$pubmed.is.animals <- addNA(factor(d3$pubmed.is.animals,ordered=FALSE)); d3$pubmed.is.plants <- addNA(factor(d3$pubmed.is.plants,ordered=FALSE))
fit("E all 10,557 papers, every gap filled + indicators", update(f, . ~ . + mi + m_first.author.num.prev.pubs.tr + m_last.author.num.prev.pubs.tr), d3)
fit("F main model + publication-year indicators", update(f, . ~ . + yr))
fit("G model C + publication-year indicators", update(fni, . ~ . + yr))
fit("H main sample: no covariates", nCitedBy.log ~ x, u); fit("I full cohort: no covariates", nCitedBy.log ~ x); fit("J full cohort: year only", nCitedBy.log ~ x+yr)
p <- glm(update(f, nCitedBy ~ .), family=quasipoisson, data=d); b <- coef(p)["x"]; s <- summary(p)$coef["x",2]; cat(sprintf("K quasi-Poisson on raw counts, main covariates: n=%d ratio %.3f [%.3f, %.3f]\n",nobs(p),exp(b),exp(b-1.96*s),exp(b+1.96*s)))
m <- lm(f,d); cat("dummies dropped as collinear:", paste(names(coef(m))[is.na(coef(m))],collapse=", "), "\n"); cat("R2",summary(m)$r.squared,"\n")
g <- lm(update(f, . ~ . + x:pubmed.date.in.pubmed), d); cat("x by date interaction p =", anova(lm(f,d),g)$"Pr(>F)"[2], "\n")
