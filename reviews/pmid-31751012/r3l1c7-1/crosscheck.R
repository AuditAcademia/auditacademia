# Independent calculation with base R. Annual risk sets only.
# At least r*(previous survival / current survival - 1) deaths in each interval.
# The sum decreases with each survival value over the specified rounding boxes.
options(digits=10)
limit <- function(rate, half) {
  l <- (rate-half)/100
  h <- (rate+half)/100
  r <- c(219,148,110)
  stopifnot(r[1]/h[1]^2 > r[2]/l[2], r[2]*l[1]/h[2]^2 > r[3]/l[3])
  floor.deaths <- sum(r*(c(1,h[1:2])/h-1))
  max.alive <- 277-ceiling(floor.deaths)
  c(deaths=floor.deaths,max.alive=max.alive, min.gap.points=100*(138/279-max.alive/277))
}
print(rbind(paper=limit(c(83,59,44),.5),release=limit(c(82.5,58.9,44.1),.05)))
# Check that a model with the stated P value and both intervals exists.
se <- .112533
beta <- log(.79908)
ci <- function(alpha) exp(beta+c(-1,1)*qnorm(1-alpha/2)*se)
print(c(ci95=ci(.05), ci9505=ci(.0495),p=2*pnorm(beta/se)))
stopifnot(round(2*pnorm(beta/se),4)==.0462, all(round(ci(.0495),4)==c(.6406,.9968)))
# Enumerate all possible joint allocations. Abbreviations refer to S2.
out <- expand.grid(ax=0:39,ay=0:39,nx=0:31,ny=0:31)
v <- subset(out, ax+ay==39 & nx+ny==31 & ax+nx==53 & ay+ny==17)
stopifnot(nrow(v)==18)
print(with(v,range(100*(173*(ax/102-ay/71)+104*(nx/72-ny/32))/277)))
print(with(v,range(100*(174*(ax/102-nx/72)+103*(ay/71-ny/32))/277)))
print(fisher.test(matrix(c(53,121,17,86),2))$p.value)
# Effects reported as severe and serious.
for(z in list(c(116,129),c(74,76),c(41,50),c(41,52))) {
  print(fisher.test(rbind(z,c(279,277)-z))$p.value)
}
# All 26 any-grade rows in journal order.
a <- c(167,164,108,106,82,66,60,55,51,50,50,45,44,42,41,39,36,36,32,31,31,28,28,28,22,19)
b <- c(162,219,95,102,60,58,50,55,39,44,32,35,27,22,32,25,29,23,12,21,16,12,69,14,35,74)
p <- mapply(function(x,y) fisher.test(matrix(c(x,279-x,y,277-y),2))$p.value,a,b)
h <- p.adjust(p,method="holm")
print(which(p<.05))
print(which(h<.05))
stopifnot(identical(which(h<.05),c(2L,23L,26L)))
