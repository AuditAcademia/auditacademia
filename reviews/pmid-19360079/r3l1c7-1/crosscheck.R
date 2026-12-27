# Independent readout from the rendered pages. Base R only.
# The input CSVs come from raster.py. No external code or network requests.
options(digits=10)
q <- as.matrix(read.csv("fig2-raster.csv", header=FALSE))
s1 <- read.csv("s1-bars.csv", header=TRUE)
target <- s1$count
stopifnot(nrow(q)==35L,ncol(q)==78L,sum(q)==228L,sum(target)==3081L)
cat("Rows in figure order (35 at top), then columns\n")
print(rowSums(q))
print(colSums(q))
cat("Candidate marks",sum(q), "mean",mean(rowSums(q)), "median",median(rowSums(q)),"\n")
print(table(colSums(q)))
cat("Number of pairs for 78 and 79 labels",choose(78,2),choose(79,2),"\n")
cat("Reported figure S1 bins as read from graphic\n")
print(target)
# Independent sample-variance calculation for each correlation. For two
# centred columns scaled to sample SD=1, s_ij = n/(n-1) mean(x_i*x_j).
# Its estimated sampling variance is n/(n-1)^2 var(x_i*x_j).
audit <- function(M) {
 n <- nrow(M)
 D <- ncol(M)
 X <- scale(M)
 r <- cor(M)
 each <- combn(seq_len(D),2)
 z <- X[,each[1,]] * X[,each[2,]]
 v <- apply(z,2,var)*n/((n-1)^2)
 lambda <- min(1,max(0,sum(v)/sum(r[lower.tri(r)]^2)))
 A <- solve((1-lambda)*r + lambda*diag(D))
 pc <- -cov2cor(A)[lower.tri(A)]
 observed <- hist(pc,breaks=(-14:33)*.002,plot=FALSE)$counts
 c(lambda=lambda,n=length(pc),small=min(pc),large=max(pc),
   equal_bins=sum(observed==target),L1=sum(abs(observed-target)),
   hit=sum(abs(pc)>.07))
}
print(audit(q))
one <- diag(nrow(q))
tests <- t(vapply(seq_len(nrow(q)), function(i) audit(cbind(q,one[,i])), audit(q)))
cat("Adding one singleton at each possible row, numbered from bottom\n")
print(cbind(label=35:1,tests))
stopifnot(identical(which(tests[,"L1"]==0),2L))
cat("Matching duplicate column positions\n")
print(which(apply(q,2,function(x) all(x==one[,2]))))
stopifnot(sum(tests[,"L1"]==0)==1L, all(tests[,"hit"]==0L))
cat("Census, known percentages and unit checks\n")
print(100*c(350,347,345,346)/22000)
print(c(350/22000,36/347,34/346))
cat("Fixed-coefficient ratio only in reference 24, Eq 1\n")
print(14/20)
