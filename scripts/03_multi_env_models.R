# Step 3. Do multi-environment (G x E) models predict better than one model per environment?
#   Input:  standardized yield (599 lines x 4 mega-environments), marker relationship matrix G
#   Process: four models x two cross-validation schemes x several fold sets, all on identical folds
#            CV1 = whole lines held out (a new line, untested anywhere)
#            CV2 = single line x environment records held out (a line tested in other environments)
#   Output: results/03_multi_env.md (+ csv tables, predictions, two figures)
#
# Usage, from the repo folder:
#   Rscript scripts/03_multi_env_models.R --quick     # 1 fold set, short chains; projects the full run
#   Rscript scripts/03_multi_env_models.R             # full run: 3 fold sets
# Options: --reps=N (fold sets, default 3) --iter=N (MCMC, default 6000) --workers=N --rank=N
#
# Week 3 uses 3 fold sets rather than Week 2's 6: the multi-environment fits cost far more, and
# Week 2 showed the spread between fold sets is small (SD of predictive ability 0.003-0.018).
# MCMC uses 6000 iterations; scripts/03b_variance_components.R checks that this is enough.

source("R/functions.R")
suppressPackageStartupMessages({ library(future.apply); library(ggplot2) })

args    <- commandArgs(trailingOnly = TRUE)
QUICK   <- isTRUE(get_flag(args, "quick", FALSE))
N_REPS  <- if (QUICK) 1 else get_flag(args, "reps", 3)
N_ITER  <- get_flag(args, "iter", if (QUICK) 1200 else 6000)
BURN_IN <- round(N_ITER / 6)
WORKERS <- get_flag(args, "workers", max(1, min(10, parallel::detectCores() - 1)))
RANK    <- get_flag(args, "rank", NA)
TAG     <- if (QUICK) "03_quick" else "03"
REPS_FULL <- 3                                   # what the --quick projection assumes
ITER_FULL <- 6000
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

d <- load_wheat()
Y <- d$Y
G <- make_G(d$X)
EVD <- g_evd(G, rank = if (is.na(RANK)) NULL else RANK)
cat(sprintf("Kernel rank %d (%.1f%% of genetic variance)\n", EVD$rank, 100 * EVD$variance_kept))

MODELS <- c("gblup_single", "across_env", "m_x_e", "unstructured")
MCMC_MODELS <- c("m_x_e", "unstructured")        # cost scales with --iter
SCHEMES <- c("CV1", "CV2")

fit_model <- function(model, Ytrain) {
  switch(model,
    gblup_single = fit_gblup_single(Ytrain, G),
    across_env   = fit_across_env(Ytrain, G),
    m_x_e        = fit_mxe(Ytrain, EVD, N_ITER, BURN_IN),
    unstructured = fit_unstructured(Ytrain, G, N_ITER, BURN_IN))
}

SEEDS <- 2026 + seq_len(N_REPS) - 1              # 2026, 2027, 2028
fold_sets <- list()
for (s in SEEDS) {
  fold_sets[[paste0("CV1_seed_", s)]] <- list(scheme = "CV1", seed = s,
                                              folds = make_cv1_folds(nrow(Y), ncol(Y), 10, s))
  fold_sets[[paste0("CV2_seed_", s)]] <- list(scheme = "CV2", seed = s,
                                              folds = make_cv2_folds(nrow(Y), ncol(Y), 10, s))
}

tasks <- expand.grid(model = MODELS, fold_set = names(fold_sets), stringsAsFactors = FALSE)
tasks$scheme <- vapply(fold_sets[tasks$fold_set], `[[`, "", "scheme")
tasks$seed   <- vapply(fold_sets[tasks$fold_set], `[[`, 0, "seed")
tasks <- tasks[order(!tasks$model %in% MCMC_MODELS), ]      # slow tasks start first

run_task <- function(i) {
  tk <- tasks[i, ]
  folds <- fold_sets[[tk$fold_set]]$folds
  t0 <- Sys.time()
  set.seed(1000 * tk$seed + 10 * match(tk$model, MODELS) + match(tk$scheme, SCHEMES))
  pred <- predict_cv_matrix(Y, folds, function(Ytrain) fit_model(tk$model, Ytrain))
  list(pred = data.frame(scheme = tk$scheme, seed = tk$seed, model = tk$model,
                         line = rep(seq_len(nrow(Y)), ncol(Y)),
                         env = rep(colnames(Y), each = nrow(Y)),
                         observed = as.vector(Y), predicted = as.vector(pred)),
       seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

cat(sprintf("%d tasks (%d fits) on %d workers; MCMC %d iterations (burn-in %d)%s\n",
            nrow(tasks), 10 * nrow(tasks), WORKERS, N_ITER, BURN_IN, if (QUICK) "  [QUICK TRIAL]" else ""))
t_start <- Sys.time()
if (WORKERS > 1) plan(multisession, workers = WORKERS) else plan(sequential)
out <- future_lapply(seq_len(nrow(tasks)), run_task, future.seed = TRUE, future.chunk.size = 1,
                     future.packages = c("BGLR", "rrBLUP"))
plan(sequential)
elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

preds <- do.call(rbind, lapply(out, `[[`, "pred"))
tasks$seconds <- vapply(out, `[[`, 0, "seconds")
write.csv(preds, gzfile(sprintf("results/%s_predictions.csv.gz", TAG)), row.names = FALSE)

# ---------------------------------------------------------------- metrics
keys <- unique(preds[, c("scheme", "seed", "model", "env")])
reps <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]
  p <- preds[preds$scheme == k$scheme & preds$seed == k$seed &
             preds$model == k$model & preds$env == k$env, ]
  cbind(k, cv_metrics(p$observed, p$predicted))
}))
write.csv(reps, sprintf("results/%s_multi_env_replicates.csv", TAG), row.names = FALSE)

summ <- do.call(rbind, lapply(split(reps, list(reps$model, reps$scheme, reps$env), drop = TRUE), function(s)
  data.frame(scheme = s$scheme[1], env = s$env[1], model = s$model[1],
             pearson_mean = mean(s$pearson),
             pearson_sd = if (nrow(s) > 1) sd(s$pearson) else NA,
             spearman = mean(s$spearman), top20 = mean(s$top20), mse = mean(s$mse))))
summ <- summ[order(summ$scheme, summ$env, -summ$pearson_mean), ]
write.csv(summ, sprintf("results/%s_multi_env.csv", TAG), row.names = FALSE)

# Paired gains over the single-environment baseline, fold set by fold set
ref <- subset(reps, model == "gblup_single")[, c("scheme", "seed", "env", "pearson")]
names(ref)[4] <- "baseline"
cmp <- merge(subset(reps, model != "gblup_single")[, c("scheme", "seed", "env", "model", "pearson")], ref)
cmp$gain <- cmp$pearson - cmp$baseline
gains <- do.call(rbind, lapply(split(cmp, list(cmp$model, cmp$scheme, cmp$env), drop = TRUE), function(s)
  data.frame(scheme = s$scheme[1], env = s$env[1], model = s$model[1], mean_gain = mean(s$gain),
             min_gain = min(s$gain), max_gain = max(s$gain), verdict = paired_verdict(s$gain))))
gains <- gains[order(gains$model, gains$scheme, gains$env), ]
write.csv(gains, sprintf("results/%s_gain_vs_single_env.csv", TAG), row.names = FALSE)

# ---------------------------------------------------------------- hypothesis H3
by_scheme <- do.call(rbind, lapply(split(cmp, list(cmp$model, cmp$scheme), drop = TRUE), function(s)
  data.frame(model = s$model[1], scheme = s$scheme[1], mean_gain = mean(s$gain),
             envs_better = sum(tapply(s$gain, s$env, function(g) paired_verdict(g) == "better")))))
by_scheme <- by_scheme[order(by_scheme$model, by_scheme$scheme), ]
wide <- reshape(by_scheme[, c("model", "scheme", "mean_gain")], idvar = "model",
                timevar = "scheme", direction = "wide")
names(wide) <- sub("mean_gain.", "", names(wide), fixed = TRUE)
wide$cv2_minus_cv1 <- wide$CV2 - wide$CV1
h3 <- if (all(wide$cv2_minus_cv1 > 0) && max(wide$CV2) >= 0.02)
  sprintf("SUPPORTED: every multi-environment model gains more under CV2 than CV1 (by %.3f to %.3f)",
          min(wide$cv2_minus_cv1), max(wide$cv2_minus_cv1)) else
  sprintf("NOT fully supported: CV2 gain exceeds CV1 gain for %d of %d models",
          sum(wide$cv2_minus_cv1 > 0), nrow(wide))

# ---------------------------------------------------------------- figures
reps$model <- factor(reps$model, levels = MODELS)
p1 <- ggplot(reps, aes(model, pearson)) +
  stat_summary(fun = mean, geom = "col", fill = "grey80") +
  geom_point(alpha = 0.7, size = 1.3, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  facet_grid(scheme ~ env) + coord_cartesian(ylim = c(0, 0.75)) +
  labs(x = NULL, y = "predictive ability (r)",
       title = "Predictive ability by model, environment and cross-validation scheme") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(sprintf("results/figures/%s_predictive_ability.png", TAG), p1, width = 10, height = 6, dpi = 150)

cmp$model <- factor(cmp$model, levels = setdiff(MODELS, "gblup_single"))
p2 <- ggplot(cmp, aes(model, gain, colour = scheme)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(yintercept = c(-0.02, 0.02), linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.8, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6, seed = 1)) +
  facet_wrap(~env, nrow = 1) +
  labs(x = NULL, y = "gain in r over single-environment GBLUP", colour = "scheme",
       title = "Gain from borrowing across environments (dashed: +/-0.02 threshold)") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(sprintf("results/figures/%s_gain_vs_single_env.png", TAG), p2, width = 11, height = 4.4, dpi = 150)

# ---------------------------------------------------------------- timing and report
timing <- aggregate(seconds ~ model, tasks, mean)
timing$seconds_per_fit <- timing$seconds / 10
scale_iter <- ifelse(timing$model %in% MCMC_MODELS, ITER_FULL / N_ITER, 1)
proj_min <- sum(timing$seconds_per_fit * scale_iter) * 10 * length(SCHEMES) * REPS_FULL / WORKERS / 60

report <- c(sprintf("# Step 3: multi-environment (G x E) models%s",
                    if (QUICK) " (QUICK TRIAL: not for reporting)" else ""), "",
  sprintf("Fold sets: %d (seeds %s), 10-fold. MCMC: %d iterations, %d burn-in. Kernel rank %d (%.1f%% of genetic variance).",
          N_REPS, paste(SEEDS, collapse = ", "), N_ITER, BURN_IN, EVD$rank, 100 * EVD$variance_kept),
  sprintf("%d workers; run time %.1f min.", WORKERS, elapsed / 60), "",
  "- **CV1**: whole lines held out, so a test line has no record in any environment.",
  "- **CV2**: single line x environment records held out, so a test line keeps records elsewhere.",
  "- Baseline `gblup_single`: GBLUP fitted separately in each environment, on the same folds.", "",
  "## Mean predictive ability over fold sets", "", md_table(summ), "",
  "## Gain over single-environment GBLUP", "",
  "A gain counts only if |mean| >= 0.02 and the fold sets agree in sign.", "",
  md_table(gains), "",
  "## H3: does borrowing help more for partly tested lines?", "",
  md_table(wide), "", paste("-", h3), "",
  "H4 (gains largest between genetically correlated environments) is tested in `03b_variance_components.md`.", "",
  "## Time per fit on this computer", "", md_table(timing[, c("model", "seconds_per_fit")], digits = 2), "")
if (QUICK) report <- c(report, sprintf(
  "**Projected full run** (%d fold sets, %d iterations, %d workers): about %.0f minutes.",
  REPS_FULL, ITER_FULL, WORKERS, proj_min))
writeLines(report, sprintf("results/%s_multi_env.md", TAG))
cat(paste(report, collapse = "\n"), "\n")
