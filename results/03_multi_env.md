# Step 3: multi-environment (G x E) models

Fold sets: 3 (seeds 2026, 2027, 2028), 10-fold. MCMC: 6000 iterations, 1000 burn-in. Kernel rank 598 (100.0% of genetic variance).
10 workers; run time 74.4 min.

- **CV1**: whole lines held out, so a test line has no record in any environment.
- **CV2**: single line x environment records held out, so a test line keeps records elsewhere.
- Baseline `gblup_single`: GBLUP fitted separately in each environment, on the same folds.

## Mean predictive ability over fold sets

| scheme | env | model | pearson_mean | pearson_sd | spearman | top20 | mse |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CV1 | E1 | unstructured | 0.542 | 0.008 | 0.483 | 0.314 | 0.705 |
| CV1 | E1 | gblup_single | 0.530 | 0.007 | 0.478 | 0.317 | 0.718 |
| CV1 | E1 | m_x_e | 0.503 | 0.011 | 0.448 | 0.303 | 0.755 |
| CV1 | E1 | across_env | 0.051 | 0.012 | 0.038 | 0.236 | 1.065 |
| CV1 | E2 | gblup_single | 0.498 | 0.007 | 0.483 | 0.431 | 0.752 |
| CV1 | E2 | unstructured | 0.494 | 0.008 | 0.488 | 0.447 | 0.755 |
| CV1 | E2 | m_x_e | 0.480 | 0.005 | 0.468 | 0.439 | 0.769 |
| CV1 | E2 | across_env | 0.420 | 0.012 | 0.381 | 0.389 | 0.833 |
| CV1 | E3 | m_x_e | 0.407 | 0.006 | 0.425 | 0.417 | 0.838 |
| CV1 | E3 | unstructured | 0.398 | 0.005 | 0.416 | 0.369 | 0.843 |
| CV1 | E3 | gblup_single | 0.394 | 0.007 | 0.409 | 0.383 | 0.845 |
| CV1 | E3 | across_env | 0.382 | 0.011 | 0.382 | 0.394 | 0.857 |
| CV1 | E4 | unstructured | 0.455 | 0.007 | 0.450 | 0.547 | 0.793 |
| CV1 | E4 | gblup_single | 0.453 | 0.006 | 0.450 | 0.528 | 0.794 |
| CV1 | E4 | m_x_e | 0.432 | 0.005 | 0.434 | 0.503 | 0.819 |
| CV1 | E4 | across_env | 0.328 | 0.008 | 0.338 | 0.356 | 0.891 |
| CV2 | E1 | unstructured | 0.533 | 0.006 | 0.469 | 0.317 | 0.715 |
| CV2 | E1 | gblup_single | 0.526 | 0.005 | 0.473 | 0.314 | 0.722 |
| CV2 | E1 | m_x_e | 0.463 | 0.008 | 0.408 | 0.297 | 0.805 |
| CV2 | E1 | across_env | -0.022 | 0.006 | -0.040 | 0.186 | 1.150 |
| CV2 | E2 | unstructured | 0.629 | 0.005 | 0.631 | 0.503 | 0.614 |
| CV2 | E2 | m_x_e | 0.623 | 0.008 | 0.612 | 0.511 | 0.624 |
| CV2 | E2 | across_env | 0.545 | 0.005 | 0.499 | 0.447 | 0.749 |
| CV2 | E2 | gblup_single | 0.495 | 0.016 | 0.482 | 0.433 | 0.754 |
| CV2 | E3 | unstructured | 0.579 | 0.002 | 0.589 | 0.436 | 0.672 |
| CV2 | E3 | m_x_e | 0.530 | 0.007 | 0.538 | 0.447 | 0.720 |
| CV2 | E3 | across_env | 0.476 | 0.009 | 0.466 | 0.431 | 0.793 |
| CV2 | E3 | gblup_single | 0.386 | 0.004 | 0.401 | 0.394 | 0.852 |
| CV2 | E4 | m_x_e | 0.516 | 0.004 | 0.523 | 0.531 | 0.733 |
| CV2 | E4 | unstructured | 0.511 | 0.002 | 0.503 | 0.575 | 0.738 |
| CV2 | E4 | gblup_single | 0.453 | 0.001 | 0.451 | 0.528 | 0.794 |
| CV2 | E4 | across_env | 0.390 | 0.005 | 0.407 | 0.375 | 0.849 |

## Gain over single-environment GBLUP

A gain counts only if |mean| >= 0.02 and the fold sets agree in sign.

| scheme | env | model | mean_gain | min_gain | max_gain | verdict |
| --- | --- | --- | --- | --- | --- | --- |
| CV1 | E1 | across_env | -0.479 | -0.487 | -0.471 | worse |
| CV1 | E2 | across_env | -0.078 | -0.085 | -0.071 | worse |
| CV1 | E3 | across_env | -0.012 | -0.018 | -0.003 | no meaningful difference |
| CV1 | E4 | across_env | -0.125 | -0.128 | -0.121 | worse |
| CV2 | E1 | across_env | -0.548 | -0.550 | -0.547 | worse |
| CV2 | E2 | across_env | 0.050 | 0.036 | 0.060 | better |
| CV2 | E3 | across_env | 0.091 | 0.079 | 0.098 | better |
| CV2 | E4 | across_env | -0.062 | -0.068 | -0.059 | worse |
| CV1 | E1 | m_x_e | -0.027 | -0.034 | -0.020 | worse |
| CV1 | E2 | m_x_e | -0.018 | -0.020 | -0.015 | no meaningful difference |
| CV1 | E3 | m_x_e | 0.013 | 0.012 | 0.015 | no meaningful difference |
| CV1 | E4 | m_x_e | -0.021 | -0.027 | -0.013 | worse |
| CV2 | E1 | m_x_e | -0.063 | -0.066 | -0.061 | worse |
| CV2 | E2 | m_x_e | 0.128 | 0.115 | 0.136 | better |
| CV2 | E3 | m_x_e | 0.145 | 0.137 | 0.149 | better |
| CV2 | E4 | m_x_e | 0.064 | 0.060 | 0.069 | better |
| CV1 | E1 | unstructured | 0.012 | 0.011 | 0.012 | no meaningful difference |
| CV1 | E2 | unstructured | -0.003 | -0.007 | -0.000 | no meaningful difference |
| CV1 | E3 | unstructured | 0.004 | 0.002 | 0.006 | no meaningful difference |
| CV1 | E4 | unstructured | 0.002 | -0.004 | 0.006 | no meaningful difference |
| CV2 | E1 | unstructured | 0.007 | 0.004 | 0.011 | no meaningful difference |
| CV2 | E2 | unstructured | 0.134 | 0.121 | 0.144 | better |
| CV2 | E3 | unstructured | 0.194 | 0.191 | 0.198 | better |
| CV2 | E4 | unstructured | 0.059 | 0.057 | 0.061 | better |

## H3: does borrowing help more for partly tested lines?

| model | CV1 | CV2 | cv2_minus_cv1 |
| --- | --- | --- | --- |
| across_env | -0.173 | -0.118 | 0.056 |
| m_x_e | -0.013 | 0.068 | 0.082 |
| unstructured | 0.004 | 0.098 | 0.095 |

- SUPPORTED: every multi-environment model gains more under CV2 than CV1 (by 0.056 to 0.095)

H4 (gains largest between genetically correlated environments) is tested in `03b_variance_components.md`.

## Time per fit on this computer

| model | seconds_per_fit |
| --- | --- |
| across_env | 81.31 |
| gblup_single | 15.28 |
| m_x_e | 424.55 |
| unstructured | 66.43 |

