# The authors' own two steps on four made-up papers: ordered() from preprocess_raw_data.R, calcCI.exp() from stats_knit_.R.
# By hand: mean log citations 2.5 without data, 3.5 with data. Difference 1, so the ratio is exp(1) = 2.72.
src <- readLines("stats_knit_.R", warn = FALSE); i <- grep("^calcCI.exp", src); j <- grep("^calcCI.noexp", src); eval(parse(text = src[i:(j - 1)]))
d <- read.csv("bug-1/input.csv")
d$original <- ordered(d$data_available); d$fixed <- d$data_available
a <- lm(log_citations ~ factor(original), d); b <- lm(log_citations ~ factor(fixed), d)
cat("original\n"); print(calcCI.exp(a, "factor(original).L")); cat("fixed\n"); print(calcCI.exp(b, "factor(fixed)1"))
cat("control: both codings give the same fitted values:", all.equal(fitted(a), fitted(b)), "\n")
cat("control: exposure with no effect (log_citations 2,3,2,3)\n"); d$log_citations <- c(2, 3, 2, 3)
print(calcCI.exp(lm(log_citations ~ factor(original), d), "factor(original).L")); print(calcCI.exp(lm(log_citations ~ factor(fixed), d), "factor(fixed)1"))
