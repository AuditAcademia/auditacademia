# R check from aggregate cells only. Pass results.txt or read it in the current folder.
args <- commandArgs(trailingOnly=TRUE)
a <- readLines(if (length(args)) args[1] else "results.txt",encoding="UTF-8")
cells <- read.table(text=grep("^CELL ",a,value=TRUE),stringsAsFactors=FALSE)
stopifnot(nrow(cells)==30L)
young <- c(1,1,0,0)
female <- c(0,1,0,1)
for (j in seq_len(nrow(cells))) {
  x <- matrix(as.numeric(cells[j,3:10]),ncol=2,byrow=TRUE)
  stopifnot(all(rowSums(x)==c(146,162,1022,358)))
  y <- glm(x ~ young+female, family=binomial)
  ci <- suppressMessages(confint(y,parm="young",level=.95))
  cat(sprintf("%s OR %.7f profile %.2f %.2f Wald P %.7g\n",
      cells[j,2],exp(coef(y)[2]),exp(ci[1]),exp(ci[2]),coef(summary(y))[2,4]))
}
N <- c(308,363,537,480)
mut <- rbind(TP53=c(175,180,320,310),ARID1A=c(64,82,75,80),CDH1=c(95,74,60,30))
pearson <- apply(mut,1,function(z) prop.test(z,N,correct=FALSE)$p.value)
score <- apply(mut,1,function(z) prop.trend.test(z,N)$p.value)
for (k in rownames(mut)) {
  cat(sprintf("%s heterogeneity %.8g Holm %.8g trend %.8g\n",k,pearson[k],p.adjust(pearson,"holm")[k],score[k]))
}

# Check heterogeneity in the observed age association using binomial likelihood.
for (j in which(cells[,2] %in% c("CDH1","FGFR2","TP53"))) {
  x <- matrix(as.numeric(cells[j,3:10]),ncol=2,byrow=TRUE)
  y <- glm(x ~ young+female, family=binomial)
  z <- glm(x ~ young*female, family=binomial)
  cat(sprintf("%s young by sex interaction, ratio M/F %.6f Wald P %.8g LR P %.8g\n",cells[j,2],
              exp(-coef(z)[4]),coef(summary(z))[4,4],pchisq(deviance(y)-deviance(z),1,lower.tail=FALSE)))
}
