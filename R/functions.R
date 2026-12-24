# Shared functions for P1 (wheat genomic prediction).
# Every script starts with: source("R/functions.R")

suppressPackageStartupMessages({
  library(BGLR)
  library(rrBLUP)
})

# BGLR stores the four mega-environments as columns "1", "2", "4", "5".
# They are relabelled E1-E4 in that order, the order used by Crossa et al. (2010).
# Reproducing their per-environment accuracies (Step 1) confirms the mapping.
ENV_LABELS <- c("1" = "E1", "2" = "E2", "4" = "E3", "5" = "E4")

# Published predictive abilities, Crossa et al. (2010) Genetics 186:713-724, Table 3.
CROSSA_2010 <- data.frame(
  model = rep(c("pedigree_blup", "marker_blup"), each = 4),
  env   = rep(c("E1", "E2", "E3", "E4"), 2),
  r     = c(0.448, 0.417, 0.417, 0.449,
            0.480, 0.488, 0.355, 0.464)
)

#' Load the CIMMYT wheat data shipped with BGLR.
#' Returns Y (599 x 4 yield, columns E1-E4), X (599 x 1279 DArT 0/1),
#' A (599 x 599 pedigree relationship matrix) and sets (published 10-fold partition).
load_wheat <- function() {
  e <- new.env()
  data("wheat", package = "BGLR", envir = e)
  Y <- e$wheat.Y
  colnames(Y) <- unname(ENV_LABELS[colnames(Y)])
  list(Y = Y, X = e$wheat.X, A = e$wheat.A, sets = as.integer(e$wheat.sets))
}

#' Genomic relationship matrix: markers centred and scaled, G = Xs Xs' / p,
#' so the average self-relationship is about 1 (the convention in BGLR examples).
make_G <- function(X) {
  keep <- apply(X, 2, sd) > 0
  Xs <- scale(X[, keep, drop = FALSE])
  tcrossprod(Xs) / ncol(Xs)
}

#' Random k-fold assignment, reproducible from a seed. Fold sizes differ by at most one.
make_folds <- function(n, k = 10, seed = 1) {
  set.seed(seed)
  sample(rep(seq_len(k), length.out = n))
}

#' Out-of-fold predictions: for each fold, hide its phenotypes (NA), fit on the rest,
#' and keep the predictions for the hidden lines. fit_fun(y_with_NA) must return
#' predictions for all n lines.
predict_cv <- function(y, folds, fit_fun) {
  out <- rep(NA_real_, length(y))
  for (f in sort(unique(folds))) {
    test <- folds == f
    y_train <- y
    y_train[test] <- NA
    out[test] <- fit_fun(y_train)[test]
  }
  out
}

# ---------------------------------------------------------------- model fits
# Each returns predictions (intercept + genetic value) for all lines, including
# those whose phenotype is NA. rrBLUP::mixed.solve drops NA records when fitting.

#' Kernel BLUP by REML: GBLUP with K = G, pedigree BLUP with K = A.
fit_kernel_blup <- function(y_train, K) {
  m <- mixed.solve(y_train, K = K)
  as.numeric(m$beta) + as.numeric(m$u)
}

#' Marker ridge-regression BLUP: one shrunken effect per marker (equivalent to GBLUP).
fit_ridge_blup <- function(y_train, Xs) {
  m <- mixed.solve(y_train, Z = Xs)
  as.numeric(m$beta) + as.numeric(Xs %*% m$u)
}

#' BGLR writes its MCMC chains to files whose names start with `saveAt`, so `saveAt` must be a
#' file-name stem, not a folder: Windows drops a trailing separator, which would turn the folder
#' name into part of the file name. These helpers make and clear such a stem.
chain_prefix <- function(stem) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  stem
}

#' Delete the chain files written under a prefix.
clean_chain_files <- function(prefix) {
  f <- list.files(dirname(prefix), pattern = paste0("^", basename(prefix)), full.names = TRUE)
  if (length(f)) file.remove(f)
  invisible(NULL)
}

#' Any BGLR model (BayesB, BL, RKHS, combinations). ETA is a BGLR linear-predictor list.
fit_bglr <- function(y_train, ETA, nIter = 12000, burnIn = 2000) {
  prefix <- chain_prefix(tempfile("bglr_"))
  on.exit(clean_chain_files(prefix), add = TRUE)
  fm <- BGLR(y = y_train, ETA = ETA, nIter = nIter, burnIn = burnIn,
             verbose = FALSE, saveAt = prefix)
  as.numeric(fm$yHat)
}

#' Genomic heritability on the line-mean scale from a REML fit with kernel K.
#' Vu is multiplied by the mean diagonal of K so the estimate does not depend on K's scale.
reml_h2 <- function(y, K) {
  m <- mixed.solve(y, K = K)
  vg <- m$Vu * mean(diag(K))
  vg / (vg + m$Ve)
}

#' Write a data frame as a Markdown table (no extra packages needed).
md_table <- function(df, digits = 3) {
  fmt <- function(x) {
    if (!is.numeric(x)) return(as.character(x))
    d <- if (all(is.finite(x)) && all(x == round(x))) 0 else digits   # counts print without decimals
    formatC(x, format = "f", digits = d)
  }
  body <- vapply(seq_len(nrow(df)), function(i)
    paste0("| ", paste(vapply(df[i, , drop = FALSE], fmt, ""), collapse = " | "), " |"), "")
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep(" --- |", ncol(df)), collapse = "")),
    body)
}

# ---------------------------------------------------------------- Week 2 additions

#' Gaussian kernel on markers for RKHS regression: K = exp(-h * D / mean(D)),
#' where D holds squared Euclidean distances between lines' standardized marker profiles.
#' h = 1 is a common default; larger h makes similarity fall off faster with distance.
gaussian_kernel <- function(X, h = 1) {
  keep <- apply(X, 2, sd) > 0
  Xs <- scale(X[, keep, drop = FALSE])
  D <- as.matrix(dist(Xs))^2
  exp(-h * D / mean(D))
}

#' Share of the truly top `frac` lines (by observed value) that the model also ranks in its top `frac`.
top_overlap <- function(observed, predicted, frac = 0.2) {
  k <- ceiling(frac * length(observed))
  length(intersect(order(-observed)[seq_len(k)], order(-predicted)[seq_len(k)])) / k
}

#' All Week 2 metrics for one set of out-of-fold predictions.
cv_metrics <- function(observed, predicted) {
  data.frame(pearson  = cor(observed, predicted),
             spearman = cor(observed, predicted, method = "spearman"),
             top20    = top_overlap(observed, predicted, 0.2),
             mse      = mean((observed - predicted)^2))
}

#' Paired verdict for one model vs. a reference across replicates, using the rule fixed in the plan:
#' a difference counts only if its mean is at least `threshold` AND at least `min_agree` of the
#' replicates point the same way.
paired_verdict <- function(diffs, threshold = 0.02, min_agree = 5 / 6) {
  m <- mean(diffs)
  agree <- mean(sign(diffs) == sign(m))
  if (abs(m) >= threshold && agree >= min_agree) {
    if (m > 0) "better" else "worse"
  } else {
    "no meaningful difference"
  }
}

#' Simple effective sample size of an MCMC chain: n / (1 + 2 * sum of autocorrelations),
#' summing lags until the autocorrelation drops below 0.05.
ess <- function(x) {
  x <- as.numeric(x)
  if (length(x) < 10 || var(x) == 0) return(NA_real_)
  ac <- acf(x, lag.max = min(length(x) - 1, 1000), plot = FALSE)$acf[-1]
  s <- 0
  for (r in ac) {
    if (r < 0.05) break
    s <- s + r
  }
  length(x) / (1 + 2 * s)
}

#' Read simple command-line flags such as --quick, --reps=5, --iter=12000, --workers=8.
get_flag <- function(args, name, default) {
  hit <- grep(paste0("^--", name, "(=|$)"), args, value = TRUE)
  if (!length(hit)) return(default)
  if (!grepl("=", hit[1])) return(TRUE)
  val <- sub(paste0("^--", name, "="), "", hit[1])
  if (is.numeric(default)) as.numeric(val) else val
}

# ---------------------------------------------------------------- Week 3 additions
# Multi-environment models. Records are stacked environment by environment, so the long
# vector is as.vector(Y): all lines in E1, then all lines in E2, and so on.

#' Eigendecomposition of a relationship matrix, keeping the components with positive eigenvalues.
#' `rank` optionally keeps only the leading components (faster, slightly less exact).
g_evd <- function(K, rank = NULL, tol = 1e-8) {
  e <- eigen(K, symmetric = TRUE)
  pos <- which(e$values > tol)
  keep <- if (is.null(rank)) pos else pos[seq_len(min(length(pos), rank))]
  list(vectors = e$vectors[, keep, drop = FALSE], values = e$values[keep],
       rank = length(keep), variance_kept = sum(e$values[keep]) / sum(e$values[pos]))
}

#' Eigendecomposition of the main-effect kernel (all-ones matrix (x) K): one genetic value per
#' line, shared by every environment. Built from eigen(K), so no 2396 x 2396 matrix is formed.
evd_main <- function(evd, n_env) {
  list(V = kronecker(matrix(1 / sqrt(n_env), n_env, 1), evd$vectors), d = n_env * evd$values)
}

#' Eigendecomposition of an environment-specific kernel: K inside environment `e`, zero elsewhere.
evd_env <- function(evd, n_env, e) {
  list(V = kronecker(matrix(as.numeric(seq_len(n_env) == e), n_env, 1), evd$vectors), d = evd$values)
}

#' CV1 folds: whole lines are held out, so a test line has no record in any environment.
#' Returns a lines x environments matrix of fold ids.
make_cv1_folds <- function(n_lines, n_env, k = 10, seed = 1) {
  matrix(rep(make_folds(n_lines, k, seed), n_env), n_lines, n_env)
}

#' CV2 folds: individual line x environment records are held out, and every line keeps at least
#' one record in training, so multi-environment models have something to borrow.
make_cv2_folds <- function(n_lines, n_env, k = 10, seed = 1) {
  set.seed(seed)
  f <- matrix(sample(rep(seq_len(k), length.out = n_lines * n_env)), n_lines, n_env)
  for (i in seq_len(n_lines)) {
    if (length(unique(f[i, ])) == 1L) {           # all records of this line in one fold
      j <- sample.int(n_env, 1)
      f[i, j] <- sample(setdiff(seq_len(k), f[i, j]), 1)
    }
  }
  f
}

#' Out-of-fold predictions for a lines x environments matrix. Each cell is predicted exactly once.
predict_cv_matrix <- function(Y, folds, fit_fun) {
  pred <- matrix(NA_real_, nrow(Y), ncol(Y), dimnames = dimnames(Y))
  for (f in sort(unique(as.vector(folds)))) {
    test <- folds == f
    Ytrain <- Y
    Ytrain[test] <- NA
    pred[test] <- fit_fun(Ytrain)[test]
  }
  pred
}

# ---- multi-environment model fits: each takes Y with NA for held-out cells and returns
# ---- predictions for every cell, including the held-out ones.

#' Baseline: GBLUP fitted separately in each environment (no borrowing across environments).
fit_gblup_single <- function(Ytrain, K) {
  out <- Ytrain
  for (e in seq_len(ncol(Ytrain))) out[, e] <- fit_kernel_blup(Ytrain[, e], K)
  out
}

#' Across-environment GBLUP: one genetic value per line, the same in every environment
#' (G x E ignored), with environment means as fixed effects. REML, no MCMC.
fit_across_env <- function(Ytrain, K) {
  n <- nrow(Ytrain); n_env <- ncol(Ytrain)
  X <- model.matrix(~ factor(rep(seq_len(n_env), each = n)))
  Z <- kronecker(matrix(1, n_env, 1), diag(n))
  m <- mixed.solve(as.vector(Ytrain), Z = Z, K = K, X = X)
  matrix(as.numeric(X %*% m$beta) + rep(as.numeric(m$u), n_env), n, n_env, dimnames = dimnames(Ytrain))
}

#' Marker x environment model (Lopez-Cruz et al. 2015): a genetic value shared across
#' environments plus an environment-specific deviation, each with covariance proportional to K.
#' `saveAt` is a file-name stem for the MCMC chains; NULL writes to a temporary stem and clears it.
fit_mxe <- function(Ytrain, evd, nIter = 6000, burnIn = 1000, saveAt = NULL) {
  n <- nrow(Ytrain); n_env <- ncol(Ytrain)
  ETA <- c(list(list(X = model.matrix(~ factor(rep(seq_len(n_env), each = n)))[, -1, drop = FALSE],
                     model = "FIXED"),
                c(evd_main(evd, n_env), list(model = "RKHS"))),
           lapply(seq_len(n_env), function(e) c(evd_env(evd, n_env, e), list(model = "RKHS"))))
  tidy <- is.null(saveAt)
  prefix <- chain_prefix(if (tidy) tempfile("mxe_") else saveAt)
  if (tidy) on.exit(clean_chain_files(prefix), add = TRUE)
  fm <- BGLR(y = as.vector(Ytrain), ETA = ETA, nIter = nIter, burnIn = burnIn, thin = 5,
             verbose = FALSE, saveAt = prefix)
  matrix(as.numeric(fm$yHat), n, n_env, dimnames = dimnames(Ytrain))
}

#' Unstructured multi-environment GBLUP: a separate genetic variance per environment and a
#' genetic correlation for every pair of environments (BGLR's multi-trait sampler).
#' `saveAt` is a file-name stem that keeps the covariance chains for the convergence check;
#' NULL writes to a temporary stem and clears it.
fit_unstructured <- function(Ytrain, K, nIter = 6000, burnIn = 1000, saveAt = NULL) {
  tidy <- is.null(saveAt)
  prefix <- chain_prefix(if (tidy) tempfile("mt_") else saveAt)
  if (tidy) on.exit(clean_chain_files(prefix), add = TRUE)
  fm <- NULL
  invisible(utils::capture.output(                      # the sampler prints setup notes
    fm <- Multitrait(y = Ytrain, ETA = list(list(K = K, model = "RKHS", Cov = list(type = "UN"))),
                     resCov = list(type = "UN"), nIter = nIter, burnIn = burnIn, thin = 5,
                     verbose = FALSE, saveAt = prefix)))
  pred <- sweep(fm$ETAHat, 2, fm$mu, "+")
  dimnames(pred) <- dimnames(Ytrain)
  attr(pred, "Omega") <- fm$ETA[[1]]$Cov$Omega
  attr(pred, "R") <- fm$resCov$R
  pred
}

# Narrate how well the covariance parameters mixed, from the numbers actually obtained
# rather than from an assumption about them.
mix_note <- function(conv, n_iter, long_iter) {
  pick <- function(it) {
    v <- conv$min_ess[conv$model == "unstructured" & conv$iterations == it]
    v <- v[!is.na(v)]
    if (length(v)) min(v) else NA_real_
  }
  short <- pick(n_iter); long <- pick(long_iter)
  tail_txt <- sprintf(
    " Step 3 reports predictions, not covariance parameters, and those agree between the two settings.")
  if (is.na(short) || is.na(long))
    return(sprintf("- The covariance parameters mix more slowly than the predictions, which is why the reported estimates come from the %d-iteration run.%s",
                   long_iter, tail_txt))
  if (short < 100)
    sprintf("- The covariance parameters mix more slowly than the predictions: at %d iterations the smallest effective sample size is %.0f, below the threshold of 100, which is why the reported estimates come from the %d-iteration run (smallest %.0f).%s",
            n_iter, short, long_iter, long, tail_txt)
  else
    sprintf("- The covariance parameters mix more slowly than the predictions: at %d iterations the smallest effective sample size is %.0f, which clears the threshold of 100 with little margin. The reported estimates therefore come from the %d-iteration run, where the smallest is %.0f.%s",
            n_iter, short, long_iter, long, tail_txt)
}
