# Independent base R check. Use the transcription only, ignoring all fitted results.
lines <- readLines(commandArgs(trailingOnly = TRUE)[1], warn = FALSE)
z <- read.table(text=grep("^INPUT ", lines, value=TRUE),
                col.names=c("tag","outcome","ref","y","s","tau2"))
stopifnot(nrow(z)==62L, length(unique(z$outcome))==16L)
calc <- function(tab, v) {
    fit <- lm(y~1, weights=1/(s*s+v), data=tab)
    se <- 1/sqrt(sum(weights(fit)))
    exp(unname(coef(fit))+c(0,-1,1)*qnorm(.975)*se)
}
tau <- function(tab) {
    f <- function(v) {
        w <- 1/(tab$s^2+v)
        m <- sum(tab$y*w)/sum(w)
        sum(w*(tab$y-m)^2-log(w))+log(sum(w))
    }
    sol <- optimize(f,c(0,30),tol=1e-10)
    if(f(0)<sol$objective) 0 else sol$minimum
}
egger <- function(tab) {
    summary(lm(I(y/s)~I(1/s),data=tab))$coefficients[1,4]
}
cat("Outcome k, common OR limits, printed-variance OR limits, REML tau^2 OR limits, Egger P\n")
for (name in unique(z$outcome)) {
    a <- subset(z,outcome==name)
    v <- tau(a)
    cat(name,nrow(a),calc(a,0),calc(a,a$tau2[1]),v,calc(a,v),
        if(nrow(a)>2) egger(a) else NA,"\n")
}
a <- subset(z,outcome=="CDH1")
six <- subset(a,!ref %in% c(27,31))
cat("Egger journal six",egger(six),"\n")
ix <- match(c(8,15,30),six$ref)
six$y[ix] <- c(1.1902,-1.3824,1.1186)
six$s[ix] <- c(.3437,1.5396,.5221)
cat("Egger preprint six",egger(six),"\n")
make_row <- function(n) {
    x <- c(n,109-n,20,95)
    c(log((x[1]*x[4])/(x[2]*x[3])),sqrt(sum(1/x)))
}
for(n in c(36,46)) {
    a[a$ref==8,c("y","s")] <- as.list(make_row(n))
    cat("Cho exact count",n,"log OR/SE",make_row(n),"REML",calc(a,tau(a)),"\n")
}
stopifnot(abs(egger(six)-.1208853)<1e-6,abs(calc(a,tau(a))[1]-3.7322)<.0001)
