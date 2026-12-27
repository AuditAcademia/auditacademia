# Separate numerical check in base R. Rounded visual readings from Cell
# 61, p. 764, Fig. 4. The late bars show roughly 21, 36, 21, 7 and 14%.
# The composition search below uses no image or Python libraries.
cat(R.version.string, "\n")
late <- expand.grid(zero=0:14, one=0:14, two=0:14, three=0:14)
late$four <- 14-rowSums(late)
late <- as.matrix(subset(late,four>=0))
loss <- rowSums(abs(sweep(late*100/14,2,c(21,36,21,7,14))))
best <- late[loss == min(loss),,drop=FALSE]
print(best)
stopifnot(nrow(best)==1,all(best[1,] == c(3,5,3,1,2)))
print(round(100*(0:14)/14,4))
n <- 1:100
first <- min(n[sapply(n,function(i) any(100*(0:i)/i>=48.5 & 100*(0:i)/i<49.5))])
stopifnot(first==35)
cat("First denominator compatible with 49 percent",first,"\n")
cat("All four in late and carcinoma",fisher.test(matrix(c(2,12,4,49),2,byrow=TRUE))$p.value,"\n")

# Verify the exploratory tables from the Mamlouk workbook comparison
# independently of the Python code's probability calculations.
tab <- function(a,n,b,m) matrix(c(a,n-a,b,m-b),nrow=2,byrow=TRUE)
check <- function(...) fisher.test(tab(...))$p.value
print(c(resection=check(9,10,7,21),without_pT2=check(7,8,7,21),
        gene=check(8,10,6,21),paired=binom.test(7,9)$p.value))
# Exact conditional association, stratified by pathologic stage and adenoma
# grade. One pT2 stratum has no polypectomies and carries no information.
t <- array(c(tab(1,1,2,7),tab(3,4,4,6),tab(1,1,0,4),tab(2,2,1,4)),c(2,2,4))
print(mantelhaen.test(t,exact=TRUE)$p.value)
