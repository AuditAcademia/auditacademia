# Independent base R checks. Manual totals, grouped as in printed tables.
options(digits=9)
three <- function(x) {
    tab <- matrix(x,ncol=3,byrow=TRUE)
    suppressWarnings(unname(chisq.test(tab,correct=FALSE)$p.value))
}
samples <- list(
    c(53,2,10,31,1,6), c(42,2,8,42,1,8),
    c(13,1,1,34,1,6,17,1,4), c(21,1,3,52,2,11),
    c(30,0,4,20,0,2,17,2,6),
    c(38,21,6,14,2,5), c(31,18,5,21,5,6),
    c(18,8,3,28,12,3,6,3,5), c(16,12,7,36,11,4),
    c(31,7,5,21,16,6),
    c(91,23,16,45,3,11), c(73,20,13,63,6,14),
    c(31,9,4,62,13,9,23,4,9), c(37,13,10,88,13,15),
    c(30,0,4,51,7,7,38,18,12))
p <- matrix(sapply(samples,three),5,3)
dimnames(p) <- list(c('ER','PgR','size','age','nodes'),paste('Table',1:3))
print(p)
stopifnot(abs(p[5,3]-.00173994)<.00000001)
cat('Three binary nodal comparisons, Pearson then Fisher with fixed margins\n')
for (yes in list(c(4,14,30),c(0,7,18),c(4,7,12))) {
    tb <- cbind(yes,c(34,65,68)-yes)
    print(c(chisq.test(tb, correct=FALSE)$p.value, fisher.test(tb)$p.value))
}
cat('Original three-way partition, conditional exact test, T1, T2, T3\n')
for (idx in c(5,10,15)) print(fisher.test(matrix(samples[[idx]],nrow=3), workspace=5e6)$p.value)
cat('Two-sided exact, both node-positive groups, any, lowest and upper categories\n')
for (counts in list(c(10,37,34,52),c(2,45,23,63),c(8,39,11,75))) {
    a <- fisher.test(matrix(counts,nrow=2))
    print(c(a$p.value,as.numeric(a$conf.int)))
}
cat('Two-sided Wald checks, 1987 and 1989\n')
z <- c(.0938/.0256,.0872/.0388,-.5158/.2414,.0849/.0266,.1378/.0425,
       .0818/.0214,.1142/.0413,.0912/.0346,.0864/.0288)
print(2*pnorm(-abs(z)))
cat('Minimum model covariate spans under conventional untied information\n')
print(sqrt(4/c(29,35))/(c(.0388,.0425)+.00005))
cat('1989 percentage\n')
print(100*101/345)
