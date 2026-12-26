# Independent base R check. Numeric cells entered directly from the PDFs.
options(digits=9,width=120)
p <- function(a,b) fisher.test(rbind(a,b))$p.value
tab <- c(S3sex=p(c(6,9),c(15,13)), S3smoke=p(c(3,12),c(14,14)), S3path=p(c(2,13),c(8,20)), S3antibiotics=p(c(6,5,4),c(11,16,1)), S3nodes=p(c(9,5,1),c(12,16,0)),
S4sex=p(c(7,5),c(8,8)), S4smoke=p(c(6,6),c(8,8)), S4path=p(c(3,9),c(5,11)), S4antibiotics=p(c(4,7,1),c(7,9,0)),
S5sex=p(c(12,11),c(4,17)), S5smoke=p(c(9,14),c(2,19)), S5stage=p(c(1,5,5,11,1),c(3,2,2,14,0)), S5antibiotics=p(c(13,7,3),c(10,8,3)))
pub <- c(.526,.101,.451,.058,.147,.718,1,1,.687,.031,.036,.318,.914)
print(cbind(tab,pub))
stopifnot(all(round(tab,3)==pub))
print(suppressWarnings(chisq.test(rbind(c(5,17),c(9,40)))$p.value))
print(chisq.test(rbind(c(8,13),c(27,21)),correct=FALSE)$p.value)
# Synthetic vectors for the t-test only. t statistics depend on n, means and SDs.
make <- function(n,mu,sd) as.numeric(scale(1:n))*sd+mu
for(v in c(TRUE,FALSE)) print(t.test(make(15,20.30,3.73),make(28,22.43,3.49),var.equal=v)$p.value)
stopifnot(abs(t.test(make(15,20.30,3.73),make(28,22.43,3.49),var.equal=TRUE)$p.value-.069679)<.00001)
print(p(c(12,0),c(28,45)))
print(c(6-1,1+3))
print(p.adjust(c(.038,.705,.815,.045),method="holm"))
print(2*mapply(pwilcox,c(22*51-734,21*51-683,21*51-732),c(22,21,21),51))
print(2*pt(-abs(.5779)*sqrt(41/(1-.5779^2)),41))
print(c(78/choose(33,2),44/choose(19,2)))
print(c(78*2/33,44*2/19))
# S8 positive highest center y=77, y=145.5 for 300 and 297.5 for 200.
print(300+(145.5-77)*100/152)
