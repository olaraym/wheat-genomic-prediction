root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
source(file.path(root, "R", "functions.R"))

test_that("wheat data load with the expected shape and environment labels", {
  d <- load_wheat()
  expect_equal(dim(d$Y), c(599, 4))
  expect_equal(colnames(d$Y), c("E1", "E2", "E3", "E4"))
  expect_equal(dim(d$X), c(599, 1279))
  expect_equal(dim(d$A), c(599, 599))
  expect_length(d$sets, 599)
  expect_false(anyNA(d$Y))
})

test_that("folds are reproducible, complete and balanced", {
  f1 <- make_folds(599, 10, seed = 7)
  expect_identical(f1, make_folds(599, 10, seed = 7))
  expect_length(f1, 599)
  expect_setequal(unique(f1), 1:10)
  expect_lte(diff(range(table(f1))), 1)
})

test_that("G is symmetric with an average self-relationship of about 1", {
  set.seed(1)
  X <- matrix(rbinom(50 * 200, 1, 0.4), 50, 200)
  G <- make_G(X)
  expect_equal(G, t(G))
  expect_equal(mean(diag(G)), 1, tolerance = 0.05)
})

test_that("cross-validation returns one out-of-fold prediction per line", {
  set.seed(2)
  y <- rnorm(40)
  pred <- predict_cv(y, make_folds(40, 5, 1), function(yt) rep(mean(yt, na.rm = TRUE), length(yt)))
  expect_length(pred, 40)
  expect_false(anyNA(pred))
})

test_that("marker ridge BLUP and GBLUP give the same predictions", {
  d <- load_wheat()
  X <- d$X[1:200, 1:400]
  y <- d$Y[1:200, "E1"]
  y[1:20] <- NA
  Xs <- scale(X[, apply(X, 2, sd) > 0])
  p_ridge <- fit_ridge_blup(y, Xs)
  p_gblup <- fit_kernel_blup(y, tcrossprod(Xs) / ncol(Xs))
  expect_gt(cor(p_ridge[1:20], p_gblup[1:20]), 0.9999)
})

test_that("genomic heritability lies between 0 and 1", {
  d <- load_wheat()
  h2 <- reml_h2(d$Y[, "E1"], make_G(d$X))
  expect_gt(h2, 0)
  expect_lt(h2, 1)
})

# ---------------------------------------------------------------- Week 2 helpers
test_that("Gaussian kernel is symmetric with ones on the diagonal", {
  set.seed(3)
  X <- matrix(rbinom(30 * 80, 1, 0.5), 30, 80)
  K <- gaussian_kernel(X)
  expect_equal(K, t(K))
  expect_equal(unname(diag(K)), rep(1, 30))
  expect_true(all(K > 0 & K <= 1))
})

test_that("top-20% overlap is 1 for a perfect ranking and 0 for a reversed one", {
  obs <- 1:50
  expect_equal(top_overlap(obs, obs), 1)
  expect_equal(top_overlap(obs, -obs), 0)
})

test_that("cv_metrics returns the four metrics", {
  m <- cv_metrics(1:20, (1:20) + rnorm(20, sd = 0.1))
  expect_named(m, c("pearson", "spearman", "top20", "mse"))
  expect_gt(m$pearson, 0.99)
})

test_that("paired verdict follows the rule fixed in the plan", {
  expect_equal(paired_verdict(rep(0.03, 6)), "better")
  expect_equal(paired_verdict(rep(-0.03, 6)), "worse")
  expect_equal(paired_verdict(rep(0.01, 6)), "no meaningful difference")             # too small
  expect_equal(paired_verdict(c(0.08, 0.08, 0.08, -0.01, -0.01, -0.01)), "no meaningful difference")  # inconsistent
})

test_that("effective sample size is near n for independent draws and small for a sticky chain", {
  set.seed(4)
  expect_gt(ess(rnorm(2000)), 1500)
  expect_lt(ess(cumsum(rnorm(2000))), 100)
})

test_that("command-line flags are parsed", {
  a <- c("--quick", "--reps=3", "--iter=600")
  expect_true(get_flag(a, "quick", FALSE))
  expect_equal(get_flag(a, "reps", 5), 3)
  expect_equal(get_flag(a, "iter", 12000), 600)
  expect_equal(get_flag(a, "workers", 4), 4)
})

# ---------------------------------------------------------------- Week 3 helpers
small_K <- function(n = 25, p = 60, seed = 5) {
  set.seed(seed)
  make_G(matrix(rbinom(n * p, 1, 0.45), n, p))
}

test_that("g_evd keeps the positive eigenvalues and can rebuild the matrix", {
  K <- small_K()
  e <- g_evd(K)
  expect_equal(e$rank, qr(K)$rank)
  expect_equal(e$variance_kept, 1)
  expect_equal(e$vectors %*% diag(e$values) %*% t(e$vectors), K, tolerance = 1e-10)
  expect_lt(g_evd(K, rank = 5)$variance_kept, 1)
  expect_equal(g_evd(K, rank = 5)$rank, 5)
})

test_that("the main-effect kernel equals an all-ones matrix (x) K", {
  K <- small_K(); nE <- 4
  m <- evd_main(g_evd(K), nE)
  expect_equal(m$V %*% diag(m$d) %*% t(m$V), kronecker(matrix(1, nE, nE), K), tolerance = 1e-10)
  expect_equal(crossprod(m$V), diag(ncol(m$V)), tolerance = 1e-10)   # orthonormal
})

test_that("an environment-specific kernel is K inside its own environment and zero elsewhere", {
  K <- small_K(); nE <- 4; e <- 2
  m <- evd_env(g_evd(K), nE, e)
  expect_equal(m$V %*% diag(m$d) %*% t(m$V),
               kronecker(diag(as.numeric(seq_len(nE) == e)), K), tolerance = 1e-10)
  expect_equal(crossprod(m$V), diag(ncol(m$V)), tolerance = 1e-10)
})

test_that("CV1 holds out whole lines", {
  f <- make_cv1_folds(50, 4, k = 5, seed = 2)
  expect_equal(dim(f), c(50L, 4L))
  expect_true(all(apply(f, 1, function(r) length(unique(r)) == 1)))   # a line is in one fold only
  expect_setequal(unique(as.vector(f)), 1:5)
})

test_that("CV2 holds out single records and never strands a line", {
  f <- make_cv2_folds(200, 4, k = 10, seed = 3)
  expect_equal(dim(f), c(200L, 4L))
  expect_true(all(apply(f, 1, function(r) length(unique(r)) > 1)))    # every line keeps a record
  expect_lte(diff(range(table(f))), 3)                                # roughly balanced
  expect_identical(f, make_cv2_folds(200, 4, k = 10, seed = 3))       # reproducible
})

test_that("every cell is predicted exactly once, from a model that never saw it", {
  set.seed(6)
  Y <- matrix(rnorm(40 * 3), 40, 3, dimnames = list(NULL, c("E1", "E2", "E3")))
  folds <- make_cv2_folds(40, 3, k = 4, seed = 1)
  seen <- matrix(0, 40, 3)
  pred <- predict_cv_matrix(Y, folds, function(Ytrain) {
    seen <<- seen + is.na(Ytrain)
    matrix(colMeans(Ytrain, na.rm = TRUE), nrow(Ytrain), ncol(Ytrain), byrow = TRUE)
  })
  expect_false(anyNA(pred))
  expect_true(all(seen == 1))
})

test_that("across-environment GBLUP predicts lines held out everywhere", {
  d <- load_wheat()
  Y <- d$Y[1:150, ]
  K <- make_G(d$X[1:150, ])
  Ytrain <- Y
  Ytrain[1:25, ] <- NA
  pred <- fit_across_env(Ytrain, K)
  expect_equal(dim(pred), dim(Y))
  expect_false(anyNA(pred))
  # one genetic value per line: after removing the environment means, a line's row is flat
  centred <- sweep(pred, 2, colMeans(pred), "-")
  expect_equal(unname(apply(centred, 1, sd)), rep(0, nrow(Y)), tolerance = 1e-8)
})

test_that("markdown tables print counts without decimals", {
  out <- md_table(data.frame(n = c(2400L, 160L), r = c(0.5, 0.25)))
  expect_true(any(grepl("| 2400 | 0.500 |", out, fixed = TRUE)))
})

test_that("BGLR chains are written where the script looks for them", {
  # Windows drops a trailing path separator, so the chain prefix must be a file-name stem.
  set.seed(8)
  Y <- matrix(rnorm(60 * 2), 60, 2, dimnames = list(NULL, c("E1", "E2")))
  evd <- g_evd(make_G(matrix(rbinom(60 * 120, 1, 0.45), 60, 120)))
  prefix <- file.path(tempdir(), "chaintest_")
  on.exit(clean_chain_files(prefix), add = TRUE)
  invisible(fit_mxe(Y, evd, nIter = 200, burnIn = 50, saveAt = prefix))
  expect_true(file.exists(paste0(prefix, "varE.dat")))
  clean_chain_files(prefix)
  expect_false(file.exists(paste0(prefix, "varE.dat")))
})

test_that("mix_note reports the effective sample sizes it was given", {
  mk <- function(short, long) data.frame(
    model = c("unstructured", "unstructured"), iterations = c(6000L, 18000L),
    min_ess = c(short, long))
  expect_match(mix_note(mk(42, 364), 6000, 18000), "is 42, below the threshold")
  ok <- mix_note(mk(100.3, 364), 6000, 18000)
  expect_match(ok, "is 100, which clears the threshold")
  expect_false(grepl("below", ok))
  expect_match(mix_note(mk(NA, NA), 6000, 18000), "mix more slowly")
})
