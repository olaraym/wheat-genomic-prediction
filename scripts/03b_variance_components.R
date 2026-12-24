# Step 3b. Variance components, genetic correlations between environments, and MCMC checks.
#   Input:  all 599 lines x 4 environments (no cross-validation here)
#   Process: fit the unstructured multi-environment model on the full data, twice with different
#            seeds, and read its covariance chains; also check the marker x environment model
#   Output: results/03b_variance_components.md (+ csv tables, correlation heatmap)
#   Tests:  H4, that gains from borrowing are largest between genetically correlated environments
#           (needs results/03_gain_vs_single_env.csv from Step 3)
#
# The covariance parameters mix more slowly than the predictions, so the unstructured model is run
# twice: at the Step 3 setting (--iter, to check what Step 3 actually used) and for longer
# (--long-iter, whose estimates are the ones reported).
# Usage:  Rscript scripts/03b_variance_components.R [--iter=6000] [--long-iter=18000]

source("R/functions.R")
suppressPackageStartupMessages(library(ggplot2))
args    <- commandArgs(trailingOnly = TRUE)
N_ITER    <- get_flag(args, "iter", 6000)         # what Step 3 uses
LONG_ITER <- get_flag(args, "long-iter", 18000)   # for the reported covariance estimates
BURN_IN   <- round(N_ITER / 6)
THIN    <- 5
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

d <- load_wheat()
Y <- d$Y
G <- make_G(d$X)
envs <- colnames(Y)
CHAIN_DIR <- "results/_mcmc"                     # inside the repo: Windows temp paths were unreliable
dir.create(CHAIN_DIR, recursive = TRUE, showWarnings = FALSE)
CHAIN_DIR <- normalizePath(CHAIN_DIR, winslash = "/", mustWork = TRUE)

# ---------------------------------------------------------------- 1. full-data fits
run_unstructured <- function(label, nIter, seed) {
  set.seed(seed)
  prefix <- file.path(CHAIN_DIR, paste0("unstructured_", label, "_"))
  p <- fit_unstructured(Y, G, nIter, round(nIter / 6), saveAt = prefix)
  list(Omega = attr(p, "Omega"), R = attr(p, "R"), pred = p[], prefix = prefix, nIter = nIter)
}
short_a <- run_unstructured("short_a", N_ITER, 1)     # the Step 3 setting
short_b <- run_unstructured("short_b", N_ITER, 2)     # same setting, different seed
long    <- run_unstructured("long", LONG_ITER, 3)     # reported estimates

Omega <- long$Omega
Rres  <- long$R
dimnames(Omega) <- dimnames(Rres) <- list(envs, envs)
gcor <- cov2cor(Omega)

# ---------------------------------------------------------------- 2. heritability per environment
h2 <- data.frame(env = envs,
                 genetic_var = diag(Omega), residual_var = diag(Rres),
                 h2_multi_env = diag(Omega) / (diag(Omega) + diag(Rres)),
                 h2_single_env = sapply(envs, function(e) reml_h2(Y[, e], G)))
rownames(h2) <- NULL
h2$ceiling_r <- sqrt(h2$h2_multi_env)
write.csv(h2, "results/03b_heritability.csv", row.names = FALSE)

gcor_df <- data.frame(env = envs, round(gcor, 3), check.names = FALSE)
write.csv(data.frame(env = envs, gcor, check.names = FALSE), "results/03b_genetic_correlations.csv",
          row.names = FALSE)

# ---------------------------------------------------------------- 3. convergence
read_chain <- function(prefix, file, nIter = N_ITER) {
  path <- paste0(prefix, file)
  if (!file.exists(path)) {
    warning("chain file not written: ", path, "\nFiles present: ",
            paste(list.files(dirname(prefix), pattern = paste0("^", basename(prefix))), collapse = ", "))
    return(NULL)
  }
  x <- as.matrix(utils::read.table(path))
  drop_n <- floor(round(nIter / 6) / THIN)
  if (nrow(x) > drop_n) x[-seq_len(drop_n), , drop = FALSE] else x
}

#' One row of the convergence table, tolerant of a chain that was not written.
chain_row <- function(model, iterations, label, ch) {
  if (is.null(ch) || nrow(ch) < 10)
    return(data.frame(model = model, iterations = iterations, chain = label,
                      samples = if (is.null(ch)) 0L else nrow(ch),
                      min_ess = NA_real_, median_ess = NA_real_))
  e <- apply(ch, 2, ess)
  data.frame(model = model, iterations = iterations, chain = label, samples = nrow(ch),
             min_ess = min(e, na.rm = TRUE), median_ess = median(e, na.rm = TRUE))
}
conv <- list()
for (run in list(short_a, long)) {
  for (f in c("Omega_1.dat", "R.dat")) {
    conv[[length(conv) + 1]] <- chain_row("unstructured", run$nIter, sub(".dat", "", f, fixed = TRUE),
                                          read_chain(run$prefix, f, run$nIter))
  }
}
# marker x environment: residual variance chain
prefix_mxe <- file.path(CHAIN_DIR, "mxe_full_")
set.seed(7)
invisible(fit_mxe(Y, g_evd(G), N_ITER, BURN_IN, saveAt = prefix_mxe))
conv[[length(conv) + 1]] <- chain_row("m_x_e", N_ITER, "varE", read_chain(prefix_mxe, "varE.dat"))
conv <- do.call(rbind, conv)
conv$pass <- ifelse(is.na(conv$min_ess), "NOT WRITTEN", ifelse(conv$min_ess >= 100, "PASS", "CHECK"))
write.csv(conv, "results/03b_convergence.csv", row.names = FALSE)

# Does the Step 3 setting give the same answers as the long run?
off <- upper.tri(gcor)
seed_agreement  <- max(abs(cov2cor(short_a$Omega)[off] - cov2cor(short_b$Omega)[off]))
length_agreement <- max(abs(cov2cor(short_a$Omega)[off] - gcor[off]))
pred_agreement   <- cor(as.vector(short_a$pred), as.vector(long$pred))

# ---------------------------------------------------------------- 4. H4
h4 <- "Not tested: run scripts/03_multi_env_models.R first."
h4_tab <- NULL
gain_file <- "results/03_gain_vs_single_env.csv"
if (file.exists(gain_file)) {
  g <- read.csv(gain_file)
  cv2 <- aggregate(mean_gain ~ env, subset(g, scheme == "CV2"), mean)
  cv2$mean_genetic_cor_with_others <- sapply(cv2$env, function(e) mean(gcor[e, setdiff(envs, e)]))
  h4_tab <- cv2[order(-cv2$mean_genetic_cor_with_others), c("env", "mean_genetic_cor_with_others", "mean_gain")]
  r_h4 <- cor(h4_tab$mean_genetic_cor_with_others, h4_tab$mean_gain)
  h4 <- sprintf("%s: across the 4 environments, the CV2 gain and the environment's mean genetic correlation with the others correlate at r = %.2f (n = 4, so this is a description, not a test).",
                if (r_h4 > 0.5) "SUPPORTED" else if (r_h4 > 0) "WEAKLY SUPPORTED" else "NOT SUPPORTED", r_h4)
}

# ---------------------------------------------------------------- 5. figure
long <- as.data.frame(as.table(gcor))
names(long) <- c("env1", "env2", "r")
p <- ggplot(long, aes(env1, env2, fill = r)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r))) +
  scale_fill_gradient2(limits = c(-1, 1), low = "#b2182b", mid = "white", high = "#2166ac") +
  labs(x = NULL, y = NULL, title = "Genetic correlations between mega-environments (unstructured model)") +
  theme_minimal()
ggsave("results/figures/03b_genetic_correlations.png", p, width = 5.5, height = 4.5, dpi = 150)

# ---------------------------------------------------------------- 6. report
report <- c("# Step 3b: variance components and genetic correlations", "",
  sprintf("Unstructured multi-environment model on all 599 lines. Reported estimates come from a %d-iteration run; the %d-iteration setting used by Step 3 is reported alongside as a check.",
          LONG_ITER, N_ITER), "",
  "## Genomic heritability per environment", "",
  "`h2_multi_env` comes from the joint model, `h2_single_env` from a separate REML fit per environment.",
  "`ceiling_r` (square root of heritability) is roughly the best predictive ability markers could reach.", "",
  md_table(h2), "",
  "## Genetic correlations between environments", "", md_table(gcor_df), "",
  "![Genetic correlations](figures/03b_genetic_correlations.png)", "",
  "## H4: are gains largest for genetically correlated environments?", "",
  if (!is.null(h4_tab)) c(md_table(h4_tab), "") else NULL, paste("-", h4), "",
  "## MCMC convergence", "",
  "Pass: effective sample size >= 100 for every element of the chain.", "",
  md_table(conv), "",
  sprintf("- Two runs at the Step 3 setting (%d iterations, different seeds) agree on the genetic correlations to within %.3f.",
          N_ITER, seed_agreement),
  sprintf("- The Step 3 setting and the %d-iteration run agree to within %.3f, and their fitted values correlate at %.4f.",
          LONG_ITER, length_agreement, pred_agreement),
  mix_note(conv, N_ITER, LONG_ITER), "",
  if (all(conv$pass[conv$iterations == LONG_ITER | conv$model == "m_x_e"] == "PASS", na.rm = TRUE))
    "**The chains behind the reported estimates pass.**" else
    "**Some chains need attention: rerun with a larger --long-iter and compare.**")
writeLines(report, "results/03b_variance_components.md")
cat(paste(report, collapse = "\n"), "\n")
