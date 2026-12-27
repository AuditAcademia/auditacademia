# Independent marginal calculations using base R.
# Douillard 2013 Table S1, manual cross-classification. Columns BRAF negative,
# positive, unknown. Rows NRAS exon 3 negative, positive, unknown.
x <- rbind(c(538, 53, 19), c(26,0,0), c(2,0,3))
print(addmargins(x))
stopifnot(sum(x)==641, x[2,2]==0, x[2,3]==0)
# Rows for the expanded RAS result under the printed classification rule.
y <- rbind(c(446,53,13), c(107,0,1), c(13,0,8))
print(addmargins(y))
print(100*c(sum(y[1:2,1:2]),440+sum(y[1:2,]),440+446+53+108)/1183)
# Protocol p.71. Approximate Schoenfeld event count in a balanced design.
print(4*(qnorm(.975)+qnorm(.90))^2/log(.714)^2)
# Compare P values for the updated combined-positive hazard and the interaction.
z <- qnorm(.975)
v <- (log(c(1.45/1.01,.94/.64))/(2*z))^2
print(2*pnorm(-log(1.21)/sqrt(v[1])))
print(2*pnorm(-log(1.21/.77)/sqrt(sum(v))))
# Confirm every count compatible with the new positive response limits.
check <- function(x,n) round(100*c(x/n,binom.test(x,n)$conf.int))
for(n in 1:57)for(x in 0:n) {
  r <- check(x,n)
  if(n<=51 && all(r==c(40,26,55)) || all(r==c(54,40,67))) print(c(x,n,r))
}
# Table 4 and later assay supplement S2.
p <- function(a,b,c,d) fisher.test(matrix(c(a,b-a,c,d-c),nrow=2))$p.value
print(c(16*p(121,268,84,275), 13*p(382,528,410,655), p(79,311,8,217)))
k <- 1:1183
mat <- outer(k,c(.4739,.3982,.1278))
counts <- round(mat)
print(cbind(k,counts)[rowSums(round(counts/k,4)==matrix(c(.4739,.3982,.1278),nrow=1183,ncol=3,byrow=TRUE))==3 & rowSums(counts)==k,,drop=FALSE])
# Limits in the 36 participants. Exact counts at two cutoffs without event times.
print(c(325,331)-c(259,253)-c(51,57))
print(c(165,190)-c(128,148)-c(35,33))
print(c(256,279)-c(204,218)-c(46,46))
