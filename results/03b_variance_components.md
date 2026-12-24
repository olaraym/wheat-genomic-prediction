# Step 3b: variance components and genetic correlations

Unstructured multi-environment model on all 599 lines. Reported estimates come from a 18000-iteration run; the 6000-iteration setting used by Step 3 is reported alongside as a check.

## Genomic heritability per environment

`h2_multi_env` comes from the joint model, `h2_single_env` from a separate REML fit per environment.
`ceiling_r` (square root of heritability) is roughly the best predictive ability markers could reach.

| env | genetic_var | residual_var | h2_multi_env | h2_single_env | ceiling_r |
| --- | --- | --- | --- | --- | --- |
| E1 | 0.568 | 0.533 | 0.516 | 0.498 | 0.718 |
| E2 | 0.508 | 0.577 | 0.468 | 0.448 | 0.684 |
| E3 | 0.494 | 0.625 | 0.441 | 0.423 | 0.664 |
| E4 | 0.497 | 0.598 | 0.454 | 0.430 | 0.674 |

## Genetic correlations between environments

| env | E1 | E2 | E3 | E4 |
| --- | --- | --- | --- | --- |
| E1 | 1 | -0.219 | -0.226 | -0.399 |
| E2 | -0.219 | 1 | 0.822 | 0.517 |
| E3 | -0.226 | 0.822 | 1 | 0.570 |
| E4 | -0.399 | 0.517 | 0.570 | 1 |

![Genetic correlations](figures/03b_genetic_correlations.png)

## H4: are gains largest for genetically correlated environments?

| env | mean_genetic_cor_with_others | mean_gain |
| --- | --- | --- |
| E3 | 0.389 | 0.143 |
| E2 | 0.373 | 0.104 |
| E4 | 0.229 | 0.020 |
| E1 | -0.281 | -0.201 |

- SUPPORTED: across the 4 environments, the CV2 gain and the environment's mean genetic correlation with the others correlate at r = 0.99 (n = 4, so this is a description, not a test).

## MCMC convergence

Pass: effective sample size >= 100 for every element of the chain.

| model | iterations | chain | samples | min_ess | median_ess | pass |
| --- | --- | --- | --- | --- | --- | --- |
| unstructured | 6000 | Omega_1 | 1000 | 100.293 | 160.115 | PASS |
| unstructured | 6000 | R | 1000 | 230.641 | 427.437 | PASS |
| unstructured | 18000 | Omega_1 | 3000 | 364.003 | 488.353 | PASS |
| unstructured | 18000 | R | 3000 | 865.921 | 1195.301 | PASS |
| m_x_e | 6000 | varE | 1000 | 412.874 | 412.874 | PASS |

- Two runs at the Step 3 setting (6000 iterations, different seeds) agree on the genetic correlations to within 0.013.
- The Step 3 setting and the 18000-iteration run agree to within 0.015, and their fitted values correlate at 0.9996.
- The covariance parameters mix more slowly than the predictions: at 6000 iterations the smallest effective sample size is 100, which clears the threshold of 100 with little margin. The reported estimates therefore come from the 18000-iteration run, where the smallest is 364. Step 3 reports predictions, not covariance parameters, and those agree between the two settings.

**The chains behind the reported estimates pass.**
