# Genomic prediction of wheat grain yield: single- and multi-environment models

Laide A. Rasaki · December 2026 · [github.com/Olaraym/wheat-genomic-prediction](https://github.com/Olaraym/wheat-genomic-prediction)

---

## Summary

Using 599 CIMMYT wheat lines genotyped at 1,279 DArT markers and phenotyped for grain yield in four
mega-environments, this project benchmarks six single-environment prediction models and three
multi-environment models under two cross-validation designs, each scored against a single-environment
GBLUP baseline refitted on the same folds. Four findings:

1. **Markers beat pedigree, but not everywhere.** GBLUP improves on pedigree BLUP by 0.11 and 0.08 in two
   environments and matches it in the other two — exactly where marker-based heritability falls below
   pedigree-based heritability.
2. **Among single-environment models, the kernel matters more than the prior.** BayesB and Bayesian LASSO
   land within 0.01 of GBLUP in every environment, while a Gaussian-kernel RKHS model gains 0.04 to 0.07.
   For a polygenic trait, shrinking markers differently buys nothing; modelling genetic similarity
   non-linearly buys something.
3. **Multi-environment models help partly tested lines, not new ones.** Averaged over environments, the
   unstructured model adds 0.004 for a line with no record anywhere and 0.098 for a line already measured
   somewhere.
4. **One environment reverses rank against the other three**, and the model that ignores this fails
   catastrophically there — predictive ability of −0.02, worse than chance.

Each claim was tested against a decision rule fixed before the runs: a difference counts only if it exceeds
0.02 in absolute value and the independent fold sets agree in sign.

---

## 1. Question and hypotheses

**How accurately can genome-wide markers predict grain yield of untested wheat lines, and which model family
does it best?**

Four hypotheses were written down before any model was fitted ([`docs/PLAN.md`](PLAN.md)):

| | Hypothesis | Verdict |
| --- | --- | --- |
| H1 | Marker models beat pedigree BLUP in every environment | **Partly supported** |
| H2 | GBLUP and Bayesian models perform within cross-validation noise of each other | **Supported** |
| H3 | Multi-environment models improve CV2 clearly but help little in CV1 | **Supported** |
| H4 | Gains are largest between genetically correlated environments | **Supported, descriptively** |

Pre-registering the hypotheses and the decision rule matters here: with four environments, several metrics
and nine models, a study that decides what counts as a result after seeing the numbers can find almost
anything.

## 2. Data

The `wheat` dataset distributed with the R package **BGLR**, as analysed by Crossa et al. (2010):

| Object | Contents |
| --- | --- |
| Phenotypes | 599 lines × 4 mega-environments (E1–E4), grain yield, standardized to mean 0 and variance 1 within environment |
| Markers | 1,279 DArT markers, coded 0/1 |
| Pedigree | 599 × 599 additive relationship matrix |
| Folds | the published 10-fold partition, used to reproduce the original table |

Two properties of this dataset shape every interpretation below. The phenotypes arrive **already
standardized within environment**, so nothing here speaks to differences in mean yield or in genetic
variance on the original scale — only to correlation structure. And while the package documents the four
columns as agroclimatic mega-environments of CIMMYT's Global Wheat Breeding Program, **it does not say
which region each column is**. Which sowing dates, water regimes or locations distinguish E1 from the rest
is therefore not recoverable from the data as distributed. That gap is the main obstacle to interpreting
this project's most striking result (§5.2), and I have not tried to fill it by inference.

Data checks are in [`results/00_data_checks.md`](../results/00_data_checks.md). The marker-based and
pedigree-based relationship matrices correlate, but not tightly, and the marker PCA shows two groups
(253 and 346 lines) that matter later.

![Marker PCA](../results/figures/00_marker_pca.png)

## 3. Methods

### 3.1 Models

| Model | Genetic assumption | Fitted by |
| --- | --- | --- |
| Pedigree BLUP | relatedness from the pedigree | rrBLUP (REML) |
| GBLUP | relatedness from markers; all markers share one variance | rrBLUP (REML) |
| BayesB | most markers have no effect; a few have large effects | BGLR |
| Bayesian LASSO | marker effects shrunk by a double-exponential prior | BGLR |
| RKHS | genetic similarity from a Gaussian kernel, i.e. non-linear in marker distance | BGLR |
| Pedigree + markers | both relationship matrices as separate variance components | BGLR |
| Across-environment GBLUP | one genetic value per line, identical in every environment | rrBLUP (REML) |
| Marker × environment | a shared genetic value plus an environment-specific deviation (Lopez-Cruz et al. 2015) | BGLR |
| Unstructured | a genetic variance per environment and a genetic correlation for every pair | BGLR `Multitrait` |

### 3.2 Cross-validation

Single-environment models: 10-fold cross-validation, 6 independent fold sets.

Multi-environment models, both on identical folds so that every comparison is paired:

- **CV1** — whole lines held out. A test line has no record in any environment: a brand-new line.
- **CV2** — single line × environment records held out. A test line keeps records in the other
  environments, so a joint model has something to borrow. Folds are drawn so no line loses all four
  records.

Every multi-environment model is scored against a single-environment GBLUP **refitted on the same folds**,
not against the Week 2 numbers, so the comparison isolates the model and not the partition.

### 3.3 Metrics and decision rule

Predictive ability is the Pearson correlation between prediction and observed phenotype in the held-out
fold. This is **not** accuracy: accuracy relative to the unobserved true genetic value is roughly
predictive ability divided by the square root of heritability, so the ceilings in §5.1 are the honest
reference point. Spearman ρ, overlap with the truly top 20% of lines, and MSE are reported alongside,
because a model that ranks well on average need not be the one that identifies the best lines.

A difference counts as real only if its absolute mean is at least 0.02 **and** the independent fold sets
agree in sign. Anything smaller is reported as no meaningful difference rather than as a winner.

### 3.4 Computation

The marker × environment model is built from a single eigendecomposition of the 599 × 599 marker
relationship matrix; the main-effect and environment-specific kernels are assembled from its eigenvectors
directly, so the 2,396 × 2,396 matrix they stand for is never formed. A unit test checks the assembled
kernels against the explicit matrices (agreement to 1.5 × 10⁻¹⁴).

MCMC chains are accepted only at an effective sample size of 100 or more for every element
([`results/02b_convergence.md`](../results/02b_convergence.md),
[`results/03b_variance_components.md`](../results/03b_variance_components.md)).

## 4. Single-environment results

[`results/02_single_env.md`](../results/02_single_env.md)

**Validation gate.** Before any new model was fitted, the pipeline had to reproduce Crossa et al. (2010)
Table 3 within ±0.05 on the published folds. It did, for both pedigree BLUP and marker BLUP in all four
environments ([`results/01_validation.md`](../results/01_validation.md)). Everything downstream rests on
that gate.

| Model | E1 | E2 | E3 | E4 |
| --- | --- | --- | --- | --- |
| Pedigree BLUP | 0.424 | 0.409 | 0.399 | 0.441 |
| GBLUP (reference) | 0.530 | 0.493 | 0.390 | 0.454 |
| BayesB | 0.523 | 0.487 | 0.390 | 0.452 |
| Bayesian LASSO | 0.527 | 0.491 | 0.391 | 0.454 |
| **RKHS (Gaussian kernel)** | **0.598** | **0.497** | 0.431 | **0.514** |
| Pedigree + markers | 0.551 | **0.497** | **0.434** | 0.492 |

![Predictive ability by model](../results/figures/02_predictive_ability.png)

**H1 is only partly supported.** GBLUP beats pedigree BLUP in E1 (+0.106) and E2 (+0.084) but not in E3 or
E4. Step 0 anticipates this: pedigree-based heritability exceeds marker-based heritability in E3
(0.58 vs 0.42) and E4 (0.54 vs 0.43). In those environments the pedigree carries genetic signal that
1,279 DArT markers do not capture. The lesson is not that pedigrees are obsolete but that marker density
and the trait's architecture decide which information source wins, environment by environment.

**H2 is supported.** BayesB and Bayesian LASSO never differ from GBLUP by more than 0.01 — the expected
result for a highly polygenic trait, where no prior that concentrates effects on a few markers can help.
RKHS, which changes the kernel rather than the prior, gains 0.04 to 0.07 in three environments and
reproduces the published RKHS figures to within 0.015.

**Correlation and selection can disagree.** In E1, pedigree BLUP has the lowest predictive ability (0.42)
yet the highest overlap with the truly top 20% of lines (0.39, against 0.31 for GBLUP). A breeder
selecting the top decile and a statistician comparing correlations would rank these models differently.

**Prediction across genetic groups** ([`results/02c_structure.md`](../results/02c_structure.md)). Training
on one marker-PCA group and predicting the other, against random splits of the same sizes, GBLUP loses
0.19 on average and pedigree BLUP 0.20; pedigree prediction in E1 almost vanishes (0.05). Random
cross-validation therefore describes prediction for material related to the training set. Predicting a
different breeding group needs relatives of that group in training — a caveat that applies to most
published accuracy figures, this project's included.

## 5. Multi-environment results

[`results/03_multi_env.md`](../results/03_multi_env.md) — 240 model fits, 3 fold sets, 10-fold.

### 5.1 Who benefits

**CV1 — brand-new lines**

| Environment | Single-env GBLUP | Unstructured | Marker × env | Across-env GBLUP |
| --- | --- | --- | --- | --- |
| E1 | 0.530 | **0.542** | 0.503 | 0.051 |
| E2 | **0.498** | 0.494 | 0.480 | 0.420 |
| E3 | 0.394 | 0.398 | **0.407** | 0.382 |
| E4 | 0.453 | **0.455** | 0.432 | 0.328 |

**CV2 — partly tested lines**

| Environment | Single-env GBLUP | Unstructured | Marker × env | Across-env GBLUP |
| --- | --- | --- | --- | --- |
| E1 | 0.526 | **0.533** | 0.463 | −0.022 |
| E2 | 0.495 | **0.629** | 0.623 | 0.545 |
| E3 | 0.386 | **0.579** | 0.530 | 0.476 |
| E4 | 0.453 | 0.511 | **0.516** | 0.390 |

![Gain over single-environment GBLUP](../results/figures/03_gain_vs_single_env.png)

**H3 is supported.** Every joint model gains more under CV2 than under CV1, by 0.056 to 0.095. The
unstructured model shows the split most plainly: +0.004 averaged over environments under CV1, +0.098 under
CV2. The mechanism is not subtle. For a line with no record anywhere, the markers are the only information
there is, and a genetic correlation between environments has nothing to transmit. Once the line has been
measured in one environment, that measurement reaches the others in proportion to how correlated they are.

The practical reading, and the one worth carrying into a breeding programme: **fit a multi-environment
model to fill gaps in a partly tested trial, not to rank material that has never been grown.**

Under CV2 the unstructured model approaches what markers could in principle deliver — 0.629 in E2 against
a heritability ceiling of 0.684, and 0.579 in E3 against 0.664.

| Environment | Genomic heritability | Ceiling on predictive ability |
| --- | --- | --- |
| E1 | 0.516 | 0.718 |
| E2 | 0.468 | 0.684 |
| E3 | 0.441 | 0.664 |
| E4 | 0.454 | 0.674 |

### 5.2 One environment against the rest

[`results/03b_variance_components.md`](../results/03b_variance_components.md)

| | E1 | E2 | E3 | E4 |
| --- | --- | --- | --- | --- |
| **E1** | 1 | −0.219 | −0.226 | −0.399 |
| **E2** | −0.219 | 1 | 0.822 | 0.517 |
| **E3** | −0.226 | 0.822 | 1 | 0.570 |
| **E4** | −0.399 | 0.517 | 0.570 | 1 |

![Genetic correlations](../results/figures/03b_genetic_correlations.png)

E2, E3 and E4 are positively correlated (0.52 to 0.82): a line that yields well in one tends to yield well
in the others. **E1 is negatively correlated with all three.** The lines that do well there are, on
average, not the lines that do well elsewhere. This is the strongest form of genotype × environment
interaction — rank reversal, not merely a change in the spread of genetic values.

That single fact accounts for the worst number in this project. Across-environment GBLUP assigns each line
one genetic value and uses it everywhere. Where the assumption is roughly true the cost is modest; in E1 it
is wrong in the most damaging possible direction, and predictive ability collapses to 0.05 under CV1 and
−0.022 under CV2 — the model orders E1 lines slightly worse than chance. Both models that allow
environment-specific genetic effects keep E1 intact (0.53 to 0.54). A pooled analysis is not a conservative
default; where rank reversal exists, pooling is an active mistake.

**H4 is supported descriptively.** The CV2 gain and an environment's mean genetic correlation with the
others correlate at r = 0.99, and the ordering also holds among the three positively correlated
environments on their own (E3 > E2 > E4 on both measures). But n = 4, and E1 anchors much of that
correlation. This is a description of a pattern consistent with theory, not a statistical test of it.

| Environment | Mean genetic correlation with the others | Mean CV2 gain |
| --- | --- | --- |
| E3 | 0.389 | 0.143 |
| E2 | 0.373 | 0.104 |
| E4 | 0.229 | 0.020 |
| E1 | −0.281 | −0.201 |

## 6. What this does and does not show

- **One dataset, one trait, one species.** Everything here describes 599 lines of CIMMYT wheat genotyped
  with 1,279 DArT markers. Marker density is low by current standards, and the comparison between markers
  and pedigree in §4 would likely shift with modern genotyping.
- **Predictive ability, not accuracy.** The headline figures correlate predictions with phenotypes, not
  with true genetic values. §5.1 gives the heritability-derived ceilings for this reason.
- **Standardized phenotypes.** Yields are standardized within environment in the distributed data, so
  nothing here addresses mean performance or genetic variance on the original scale.
- **The cause of E1's behaviour is unidentified.** The package documents the columns as four agroclimatic
  mega-environments but does not map them to regions, so the rank reversal is established but unexplained.
  Testing whether it reflects drought, heat, disease pressure or sowing date would need CIMMYT's trial
  metadata.
- **H4 rests on four points.** A correlation computed on four environments cannot carry much weight,
  whatever its value.
- **Random cross-validation overstates prospective performance.** §4 quantifies this: predicting across
  marker-defined groups costs about 0.19. Figures from random folds, including the ones in this report,
  describe prediction for material related to the training set.
- **Not tested here:** multiple traits, dominance or epistasis beyond what the Gaussian kernel absorbs,
  training-set optimization, or any economic evaluation of selection decisions.

## 7. Reproducibility

Every result in this report regenerates from the repository with `Rscript run_all.R`. The recorded
environment is in [`results/sessionInfo.txt`](../results/sessionInfo.txt): BGLR 1.1.4, rrBLUP 4.6.3 and
ggplot2 4.0.3, under R 4.6.2 on Windows 11 and R 4.5.3 on Linux.

- All random seeds are fixed; reruns are bit-identical.
- Steps 1 and 2 were run independently on Windows 11 (R 4.6.2) and Linux (R 4.5.3) and agreed to three
  decimal places. That the two platforms also ran different R releases makes the agreement a stronger check
  than intended.
- 62 unit tests cover the kernel construction, fold generation, cross-validation bookkeeping, metric
  calculations and the MCMC chain-file handling; CI runs them on every push.
- MCMC settings are justified rather than assumed: Step 3b refits the unstructured model at three times
  the iterations used for cross-validation and shows the two settings agree on genetic correlations to
  within 0.015, with fitted values correlating at 0.9996.
- Runtime, measured on a 10-core Windows laptop: Step 1, 15 minutes; Step 3, 74 minutes; Step 3b,
  13 minutes. Steps 2 and 2c were not individually timed.

The environment record is captured automatically by Step 1 rather than maintained by hand. It reflects
whichever machine ran that step most recently, so a reader reproducing on a third platform should
regenerate it.

## 8. References

- Crossa, J., de los Campos, G., Pérez, P., Gianola, D., Burgueño, J., Araus, J. L., Makumbi, D.,
  Singh, R. P., Dreisigacker, S., Yan, J., Arief, V., Banziger, M., & Braun, H.-J. (2010). Prediction of
  genetic values of quantitative traits in plant breeding using pedigree and molecular markers.
  *Genetics*, 186(2), 713–724. <https://doi.org/10.1534/genetics.110.118521>
- Lopez-Cruz, M., Crossa, J., Bonnett, D., Dreisigacker, S., Poland, J., Jannink, J.-L., Singh, R. P.,
  Autrique, E., & de los Campos, G. (2015). Increased prediction accuracy in wheat breeding trials using a
  marker × environment interaction genomic selection model. *G3*, 5(4), 569–582.
  <https://doi.org/10.1534/g3.114.016097>
- Pérez, P., & de los Campos, G. (2014). Genome-wide regression and prediction with the BGLR statistical
  package. *Genetics*, 198(2), 483–495. <https://doi.org/10.1534/genetics.114.164442>
- Endelman, J. B. (2011). Ridge regression and other kernels for genomic selection with R package rrBLUP.
  *The Plant Genome*, 4(3), 250–255. <https://doi.org/10.3835/plantgenome2011.08.0024>

*Note on citations: the four references above are the sources the methods are drawn from, and their DOIs
should be checked against the publisher record before this report is reused anywhere citable.*

---

*AI assistance in producing this work is documented in [`AI_ASSISTANCE.md`](../AI_ASSISTANCE.md).*
