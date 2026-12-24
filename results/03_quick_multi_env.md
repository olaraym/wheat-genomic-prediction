# Step 3: multi-environment (G x E) models (QUICK TRIAL: not for reporting)

Fold sets: 1 (seeds 2026), 10-fold. MCMC: 1200 iterations, 200 burn-in. Kernel rank 598 (100.0% of genetic variance).
10 workers; run time 11.9 min.

- **CV1**: whole lines held out, so a test line has no record in any environment.
- **CV2**: single line x environment records held out, so a test line keeps records elsewhere.
- Baseline `gblup_single`: GBLUP fitted separately in each environment, on the same folds.

## Mean predictive ability over fold sets

| scheme | env | model | pearson_mean | pearson_sd | spearman | top20 | mse |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CV1 | E1 | unstructured | 0.538 | NA | 0.477 | 0.292 | 0.710 |
| CV1 | E1 | gblup_single | 0.525 | NA | 0.468 | 0.317 | 0.724 |
| CV1 | E1 | m_x_e | 0.489 | NA | 0.432 | 0.267 | 0.774 |
| CV1 | E1 | across_env | 0.037 | NA | 0.021 | 0.225 | 1.074 |
| CV1 | E2 | gblup_single | 0.504 | NA | 0.492 | 0.433 | 0.746 |
| CV1 | E2 | unstructured | 0.503 | NA | 0.496 | 0.467 | 0.746 |
| CV1 | E2 | m_x_e | 0.480 | NA | 0.472 | 0.442 | 0.769 |
| CV1 | E2 | across_env | 0.426 | NA | 0.389 | 0.350 | 0.829 |
| CV1 | E3 | m_x_e | 0.410 | NA | 0.427 | 0.392 | 0.835 |
| CV1 | E3 | unstructured | 0.407 | NA | 0.423 | 0.400 | 0.836 |
| CV1 | E3 | gblup_single | 0.401 | NA | 0.414 | 0.400 | 0.839 |
| CV1 | E3 | across_env | 0.387 | NA | 0.383 | 0.392 | 0.854 |
| CV1 | E4 | unstructured | 0.465 | NA | 0.460 | 0.558 | 0.783 |
| CV1 | E4 | gblup_single | 0.458 | NA | 0.454 | 0.525 | 0.789 |
| CV1 | E4 | m_x_e | 0.432 | NA | 0.435 | 0.508 | 0.819 |
| CV1 | E4 | across_env | 0.333 | NA | 0.340 | 0.350 | 0.888 |
| CV2 | E1 | unstructured | 0.533 | NA | 0.473 | 0.333 | 0.715 |
| CV2 | E1 | gblup_single | 0.524 | NA | 0.470 | 0.308 | 0.725 |
| CV2 | E1 | m_x_e | 0.464 | NA | 0.410 | 0.317 | 0.801 |
| CV2 | E1 | across_env | -0.026 | NA | -0.039 | 0.183 | 1.153 |
| CV2 | E2 | unstructured | 0.623 | NA | 0.624 | 0.492 | 0.620 |
| CV2 | E2 | m_x_e | 0.616 | NA | 0.602 | 0.500 | 0.632 |
| CV2 | E2 | across_env | 0.539 | NA | 0.494 | 0.442 | 0.754 |
| CV2 | E2 | gblup_single | 0.479 | NA | 0.465 | 0.408 | 0.770 |
| CV2 | E3 | unstructured | 0.580 | NA | 0.587 | 0.433 | 0.670 |
| CV2 | E3 | m_x_e | 0.533 | NA | 0.539 | 0.458 | 0.717 |
| CV2 | E3 | across_env | 0.483 | NA | 0.475 | 0.417 | 0.789 |
| CV2 | E3 | gblup_single | 0.389 | NA | 0.402 | 0.383 | 0.849 |
| CV2 | E4 | m_x_e | 0.523 | NA | 0.532 | 0.525 | 0.725 |
| CV2 | E4 | unstructured | 0.514 | NA | 0.509 | 0.583 | 0.735 |
| CV2 | E4 | gblup_single | 0.452 | NA | 0.450 | 0.517 | 0.794 |
| CV2 | E4 | across_env | 0.393 | NA | 0.411 | 0.383 | 0.848 |

## Gain over single-environment GBLUP

A gain counts only if |mean| >= 0.02 and the fold sets agree in sign.

| scheme | env | model | mean_gain | min_gain | max_gain | verdict |
| --- | --- | --- | --- | --- | --- | --- |
| CV1 | E1 | across_env | -0.487 | -0.487 | -0.487 | worse |
| CV1 | E2 | across_env | -0.078 | -0.078 | -0.078 | worse |
| CV1 | E3 | across_env | -0.014 | -0.014 | -0.014 | no meaningful difference |
| CV1 | E4 | across_env | -0.126 | -0.126 | -0.126 | worse |
| CV2 | E1 | across_env | -0.550 | -0.550 | -0.550 | worse |
| CV2 | E2 | across_env | 0.060 | 0.060 | 0.060 | better |
| CV2 | E3 | across_env | 0.094 | 0.094 | 0.094 | better |
| CV2 | E4 | across_env | -0.059 | -0.059 | -0.059 | worse |
| CV1 | E1 | m_x_e | -0.036 | -0.036 | -0.036 | worse |
| CV1 | E2 | m_x_e | -0.024 | -0.024 | -0.024 | worse |
| CV1 | E3 | m_x_e | 0.009 | 0.009 | 0.009 | no meaningful difference |
| CV1 | E4 | m_x_e | -0.026 | -0.026 | -0.026 | worse |
| CV2 | E1 | m_x_e | -0.059 | -0.059 | -0.059 | worse |
| CV2 | E2 | m_x_e | 0.138 | 0.138 | 0.138 | better |
| CV2 | E3 | m_x_e | 0.143 | 0.143 | 0.143 | better |
| CV2 | E4 | m_x_e | 0.071 | 0.071 | 0.071 | better |
| CV1 | E1 | unstructured | 0.013 | 0.013 | 0.013 | no meaningful difference |
| CV1 | E2 | unstructured | -0.001 | -0.001 | -0.001 | no meaningful difference |
| CV1 | E3 | unstructured | 0.006 | 0.006 | 0.006 | no meaningful difference |
| CV1 | E4 | unstructured | 0.007 | 0.007 | 0.007 | no meaningful difference |
| CV2 | E1 | unstructured | 0.010 | 0.010 | 0.010 | no meaningful difference |
| CV2 | E2 | unstructured | 0.145 | 0.145 | 0.145 | better |
| CV2 | E3 | unstructured | 0.191 | 0.191 | 0.191 | better |
| CV2 | E4 | unstructured | 0.062 | 0.062 | 0.062 | better |

## H3: does borrowing help more for partly tested lines?

| model | CV1 | CV2 | cv2_minus_cv1 |
| --- | --- | --- | --- |
| across_env | -0.176 | -0.114 | 0.062 |
| m_x_e | -0.019 | 0.073 | 0.092 |
| unstructured | 0.006 | 0.102 | 0.095 |

- SUPPORTED: every multi-environment model gains more under CV2 than CV1 (by 0.062 to 0.095)

H4 (gains largest between genetically correlated environments) is tested in `03b_variance_components.md`.

## Time per fit on this computer

| model | seconds_per_fit |
| --- | --- |
| across_env | 48.21 |
| gblup_single | 9.67 |
| m_x_e | 70.78 |
| unstructured | 12.82 |

**Projected full run** (3 fold sets, 6000 iterations, 10 workers): about 48 minutes.
