# Independent read-only Docker sandbox probe for archived MuSiC R functions
# (Smg.pm.R and MutationRelation.pm.R at genome/genome@b44b6c7d2eaabbf0ce5a47b61341a5b3130e7b92).
#
# Run ONLY inside the repository container wrapper with no network:
#   node tools/run-sandbox.mjs --dir <probe_dir> --image rocker/r-base:4.5.2 \
#       --record sandbox_env.txt -- Rscript --vanilla sandbox_probe.R
#
# Stage only: orig_Smg.pm.R, orig_MutationRelation.pm.R, fig3_indep.tsv, and sandbox_probe.R.

load_defs <- function(path, keep_names) {
  exprs <- parse(file = path)
  env <- new.env(parent = globalenv())
  for (e in exprs) {
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("=")))) {
      nm <- as.character(e[[2]])
      if (length(nm) == 1 && nm %in% keep_names) eval(e, envir = env)
    }
  }
  env
}

mr_env <- load_defs("orig_MutationRelation.pm.R", c("seq.vjoint", "matrix.sample.v1", "prob.concur"))
smg_env <- load_defs("orig_Smg.pm.R", c("gethist", "binit", "convolute_b", "mut_class_test"))

matrix_sample_fixed <- function(x) {
  pool <- colSums(x)
  freq <- sort(rowSums(x), decreasing = TRUE)
  tt <- NULL
  for (i in seq_along(freq)) {
    pooli <- mr_env$seq.vjoint(pool)
    xi <- character(0)
    for (j in seq_len(freq[i])) {
      if (length(pooli) == 0) return(matrix(2L, 1, 1))
      temp <- if (length(pooli) > 1) sample(pooli, 1) else pooli
      xi <- c(xi, temp)
      pooli <- pooli[pooli != temp]
    }
    tt <- rbind(tt, cbind(i, xi))
    pool[xi] <- pool[xi] - 1
    pool <- pool[pool > 0]
  }
  table(tt[, 1], tt[, 2])
}

run_mr_check <- function(mat, n_draws, seed, label, check_pairs = FALSE) {
  x <- mat[rowSums(mat) > 0, colSums(mat) > 0, drop = FALSE]
  exp_cols <- colSums(x)[order(colnames(x))]
  exp_rows <- sort(rowSums(x), decreasing = TRUE)

  set.seed(seed)
  bad_orig <- 0L; xor_ge297_o <- 0L; and_ge2_o <- 0L
  for (k in seq_len(n_draws)) {
    repeat {
      xi <- mr_env$matrix.sample.v1(x)
      if (max(xi) == 1) break
    }
    cs <- colSums(xi)[order(colnames(xi))]
    rs <- sort(rowSums(xi), decreasing = TRUE)
    if (!identical(as.integer(cs), as.integer(exp_cols)) || !identical(as.integer(rs), as.integer(exp_rows))) {
      bad_orig <- bad_orig + 1L
    }
    if (check_pairs) {
      if (sum(xi[, "RB1"] != xi[, "TP53"]) >= 297L) xor_ge297_o <- xor_ge297_o + 1L
      if (sum(xi[, "EMR3"] & xi[, "FAT3"]) >= 2L) and_ge2_o <- and_ge2_o + 1L
    }
  }

  set.seed(seed)
  bad_fix <- 0L; xor_ge297_f <- 0L; and_ge2_f <- 0L; attempts_f <- 0L
  for (k in seq_len(n_draws)) {
    repeat {
      attempts_f <- attempts_f + 1L
      xi <- matrix_sample_fixed(x)
      if (max(xi) == 1) break
    }
    cs <- colSums(xi)[order(colnames(xi))]
    rs <- sort(rowSums(xi), decreasing = TRUE)
    if (!identical(as.integer(cs), as.integer(exp_cols)) || !identical(as.integer(rs), as.integer(exp_rows))) {
      bad_fix <- bad_fix + 1L
    }
    if (check_pairs) {
      if (sum(xi[, "RB1"] != xi[, "TP53"]) >= 297L) xor_ge297_f <- xor_ge297_f + 1L
      if (sum(xi[, "EMR3"] & xi[, "FAT3"]) >= 2L) and_ge2_f <- and_ge2_f + 1L
    }
  }
  cat(sprintf("MR [%s seed=%d n=%d]: orig_changed=%d | fix_changed=%d (attempts=%d)",
              label, seed, n_draws, bad_orig, bad_fix, attempts_f))
  if (check_pairs) {
    cat(sprintf(" | RB1-TP53 xor>=297: orig=%d (%.4f) fix=%d (%.4f) | EMR3-FAT3 and>=2: orig=%d (%.4f) fix=%d (%.4f)",
                xor_ge297_o, xor_ge297_o / n_draws, xor_ge297_f, xor_ge297_f / n_draws,
                and_ge2_o, and_ge2_o / n_draws, and_ge2_f, and_ge2_f / n_draws))
  }
  cat("\n")
}

tiny <- matrix(c(1,1,0, 1,0,1, 1,0,0), nrow = 3, byrow = TRUE, dimnames = list(c("s1","s2","s3"), c("A","B","C")))
run_mr_check(tiny, 1000L, 20120831L, "tiny_3x3")
run_mr_check(tiny, 1000L, 20261219L, "tiny_3x3")

m_nonu <- matrix(c(1,1,0, 1,0,0, 0,0,1), nrow = 3, byrow = TRUE, dimnames = list(c("s1","s2","s3"), c("A","B","C")))
set.seed(20261219L)
bc_first <- 0L
for (k in seq_len(20000L)) {
  xi <- mr_env$matrix.sample.v1(m_nonu)
  if (xi[1, "B"] == 1 && xi[1, "C"] == 1) bc_first <- bc_first + 1L
}
cat(sprintf("MR [non-uniformity (2,1,1)]: P(row1=BC) = %d/20000 = %.5f (exact seq 1/6=0.16667 vs uniform 1/5=0.20000)\n",
            bc_first, bc_first / 20000))

df3 <- read.table("fig3_indep.tsv", header = TRUE)
m3 <- as.matrix(df3[, -1])
run_mr_check(m3, 10000L, 20120831L, "fig3", check_pairs = TRUE)
run_mr_check(m3, 10000L, 20261219L, "fig3", check_pairs = TRUE)

make_smg_df <- function(ns, ks, es) {
  classes <- c("AT_Transitions", "AT_Transversions", "CG_Transitions", "CG_Transversions",
               "CpG_Transitions", "CpG_Transversions", "Indels", "Overall")
  tot_n <- sum(ns); tot_k <- sum(ks); ov_e <- sum(ns * es) / tot_n
  data.frame(Class = classes, n = c(ns, tot_n), x = c(ks, tot_k), e = c(es, ov_e), stringsAsFactors = FALSE)
}

smg_env$skip_low_mr_genes <- 1
for (ones in c(5L, 6L, 7L)) {
  df <- make_smg_df(rep(2, 7), c(rep(1, ones), rep(0, 7 - ones)), rep(0.3333, 7))
  res <- smg_env$mut_class_test(df, xmax = 100, hmax = 25, bin = 0.001)$x
  cat(sprintf("SMG Binom(2,0.3333)x7 ones=%d: p.convol=%.10f p.lr=%.10f p.fisher=%.10f qc=%.10f\n",
              ones, res$p.convol[1], res$p.lr[1], res$p.fisher[1], res$qc[1]))
}

df_e2 <- make_smg_df(rep(1e6, 7), rep(1, 7), rep(0.9999e-6, 7))
res_e2 <- smg_env$mut_class_test(df_e2, xmax = 100, hmax = 25, bin = 0.001)$x
cat(sprintf("SMG Binom(1e6,0.9999e-6)x7 ones=7: p.convol=%.10f qc=%.10f\n", res_e2$p.convol[1], res_e2$qc[1]))

df_def <- make_smg_df(rep(1e6, 7), rep(1, 7), rep(5e-6, 7))
smg_env$skip_low_mr_genes <- 1
res_def1 <- smg_env$mut_class_test(df_def, xmax = 100, hmax = 25, bin = 0.001)$x
smg_env$skip_low_mr_genes <- 0
res_def0 <- smg_env$mut_class_test(df_def, xmax = 100, hmax = 25, bin = 0.001)$x
cat(sprintf("SMG LRT deficit (k=1 vs E=5 x7): skip=1 -> p.lr=%.8f p.convol=%.8f | skip=0 -> p.lr=%.8f p.convol=%.8f\n",
            res_def1$p.lr[1], res_def1$p.convol[1], res_def0$p.lr[1], res_def0$p.convol[1]))

smg_env$skip_low_mr_genes <- 1
df_dfbug <- make_smg_df(rep(1e6, 7), c(10, 0, 0, 0, 0, 0, 0), rep(1e-6, 7))
res_dfbug <- smg_env$mut_class_test(df_dfbug, xmax = 100, hmax = 25, bin = 0.001)$x
q_dfbug <- 2 * (sum(res_dfbug$lh1) - sum(res_dfbug$lh0))
cat(sprintf("SMG LRT df-bug probe (k=[10,0,0,0,0,0,0], E=1x7): q=%.6f | archived p.lr (df=1)=%.4e | paper chi2(df=7)=%.4e\n",
            q_dfbug, res_dfbug$p.lr[1], 1 - pchisq(q_dfbug, 7)))
