# Changelog

Weekly progress notes. Newest first.

## 2026-12-24 (Week 3 results)
- Ran the full Week 3 comparison: 240 fits, 74 minutes on 10 cores, plus Step 3b in 13 minutes.
- H3 supported: every joint model gains more under CV2 than CV1 (0.056 to 0.095). Averaged over environments the
  unstructured model adds 0.004 for untested lines and 0.098 for partly tested ones.
- H4 supported descriptively: CV2 gain tracks an environment's mean genetic correlation with the others (r = 0.99,
  n = 4).
- E1 is genetically negatively correlated with E2, E3 and E4 (−0.22 to −0.40), while those three correlate 0.52 to
  0.82. Across-environment GBLUP, which assumes one genetic value per line, drops to 0.05 (CV1) and −0.02 (CV2) in E1.
- Fixed: the Step 3b convergence note stated the effective sample size was below 100 regardless of the value measured.
  It now reports the number obtained and says whether it clears the threshold.

## 2026-12-24 (Week 3 code)
- Fixed: BGLR chain files are addressed by a file-name stem, not a folder. Windows drops a trailing path
  separator, so chains written to `results/_mcmc/mxe_full/` landed as `results/_mcmc/mxe_fullvarE.dat` and the
  convergence check could not find them; on Linux the same code worked. Chains from cross-validation fits were
  also being left behind in the system temp folder. A regression test now checks the files appear where the
  script reads them.
- MCMC thinning is now set explicitly (every 5th sample) rather than relying on the default.
- Added Step 3 (four models x CV1/CV2 x 3 fold sets) and Step 3b (variance components, genetic correlations,
  convergence).
- Marker x environment kernels are built analytically from one eigendecomposition of G, avoiding a 2,396 x 2,396
  matrix; unit tests check them against the matrices they represent.
- Unstructured model fitted with BGLR's multi-trait sampler, which also yields the genetic correlation matrix.
- Step 3 uses 6,000 MCMC iterations and 3 fold sets (Week 2 used 12,000 and 6): the multi-environment fits cost far
  more, and Week 2 showed the spread between fold sets is small. Step 3b checks that this is enough for predictions.
- Covariance parameters mix more slowly than predictions, so Step 3b reports estimates from a longer run and shows
  the two settings agree.
- Tests: 56 checks. Markdown tables now print counts without decimals.

## 2026-11-25 (Week 2 results)
- Full comparison on 6 fold sets (101 min on 10 workers). Laptop and Linux results identical.
- H2 supported: BayesB and Bayesian LASSO within 0.01 of GBLUP everywhere.
- H1 partly supported: GBLUP beats pedigree BLUP in E1 and E2 only.
- RKHS best: +0.04 to +0.07 over GBLUP in E1, E3, E4; matches Crossa et al. (2010) RKHS within 0.015.
- Pedigree + markers beats GBLUP in E1, E3, E4.
- All 16 MCMC chains pass the convergence check.
- Across-group prediction loses 0.19 (GBLUP) and 0.20 (pedigree) in predictive ability vs. random splits of equal size.
- Fixed: convergence check now saves chains inside the repo (Windows temp-folder issue).
- Next: Week 3, multi-environment models with CV1 and CV2.

## 2026-11-25 (Week 2 code)
- Step 1 rerun on Windows: identical to the Linux run, to three decimals.
- Added Step 2 (six single-environment models, parallel, `--quick` timing trial), Step 2b (MCMC convergence check)
  and Step 2c (prediction across the two genetic groups).
- Bayesian LASSO given twice the iterations after Step 2b showed an effective sample size of 90 (< 100) in E3 at 12,000.
- Tests: 34 checks.

## 2026-11-24 (Week 1, started early)
- Step 0 data checks: yield already standardized (mean 0, variance 1 per environment); no missing values;
  96 of 1,279 markers have MAF < 0.05 despite the documented filter; pedigree vs. marker relationships correlate at 0.27.
- Step 1 benchmark: Crossa et al. (2010) Table 3 reproduced within ±0.05 in all 8 comparisons (gate passed).
  Marker BLUP in E1 is borderline (+0.049), also on the published fold partition.
- GBLUP and marker ridge BLUP agreed in all 440 cross-validation fits.
- Next: Step 2, single-environment model comparison (BayesB, Bayesian LASSO, RKHS, pedigree + markers).
