# Bootstrap over TFs (2000 resamples, TFs resampled within each dataset; paired across methods)

Estimates with 95% percentile intervals:

| Ground truth | Method | Statistic | Estimate | 95% CI | Datasets |
|---|---|---|---|---|---|
| KO | mevd_fm_h384_hubmotif | caliper_pairwin | 0.505 | [0.500, 0.509] | 5 |
| KO | mevd_fm_h384_hubmotif | adjusted_auroc | 0.504 | [0.499, 0.509] | 5 |
| KO | mevd_fm_h384_hubmotif_atacnone | caliper_pairwin | 0.504 | [0.498, 0.510] | 5 |
| KO | mevd_fm_h384_hubmotif_atacnone | adjusted_auroc | 0.505 | [0.499, 0.510] | 5 |
| KO | mevd_fm_h384_hubmotif_atacshuffle | caliper_pairwin | 0.503 | [0.497, 0.508] | 5 |
| KO | mevd_fm_h384_hubmotif_atacshuffle | adjusted_auroc | 0.503 | [0.498, 0.507] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.502 | [0.496, 0.507] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.502 | [0.496, 0.507] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | caliper_pairwin | 0.499 | [0.493, 0.504] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | adjusted_auroc | 0.499 | [0.493, 0.504] | 5 |
| KO | simple_lr_data | caliper_pairwin | 0.464 | [0.455, 0.472] | 5 |
| KO | simple_lr_data | adjusted_auroc | 0.462 | [0.454, 0.469] | 5 |
| KO | simple_lda_data | caliper_pairwin | 0.467 | [0.458, 0.474] | 5 |
| KO | simple_lda_data | adjusted_auroc | 0.465 | [0.457, 0.471] | 5 |
| KO | baseline_indegree | caliper_pairwin | 0.478 | [0.471, 0.483] | 5 |
| KO | baseline_indegree | adjusted_auroc | 0.476 | [0.470, 0.481] | 5 |
| KO | LINGER | caliper_pairwin | 0.495 | [0.490, 0.501] | 5 |
| KO | LINGER | adjusted_auroc | 0.494 | [0.490, 0.499] | 5 |

Paired differences (A - B):

| Ground truth | A | B | Statistic | A | B | A - B | 95% CI | p (two-sided) | Datasets |
|---|---|---|---|---|---|---|---|---|---|
| KO | mevd_fm_h384_hubmotif_sametf | mevd_fm_h384_hubmotif | caliper_pairwin | 0.502 | 0.505 | -0.003 | [-0.007, +0.001] | 0.107 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | mevd_fm_h384_hubmotif | adjusted_auroc | 0.502 | 0.504 | -0.003 | [-0.007, +0.001] | 0.178 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.499 | 0.502 | -0.003 | [-0.006, +0.001] | 0.154 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.499 | 0.502 | -0.003 | [-0.006, +0.001] | 0.122 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif | caliper_pairwin | 0.499 | 0.505 | -0.006 | [-0.010, -0.002] | 0.004 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif | adjusted_auroc | 0.499 | 0.504 | -0.005 | [-0.009, -0.002] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.464 | 0.502 | -0.037 | [-0.046, -0.030] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.462 | 0.502 | -0.039 | [-0.047, -0.033] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf_bpr | caliper_pairwin | 0.464 | 0.499 | -0.035 | [-0.043, -0.027] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf_bpr | adjusted_auroc | 0.462 | 0.499 | -0.037 | [-0.045, -0.030] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif | caliper_pairwin | 0.464 | 0.505 | -0.041 | [-0.050, -0.032] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif | adjusted_auroc | 0.462 | 0.504 | -0.042 | [-0.051, -0.034] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacnone | caliper_pairwin | 0.505 | 0.504 | +0.001 | [-0.003, +0.004] | 0.766 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacnone | adjusted_auroc | 0.504 | 0.505 | -0.000 | [-0.004, +0.003] | 0.807 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacshuffle | caliper_pairwin | 0.505 | 0.503 | +0.002 | [-0.001, +0.006] | 0.282 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacshuffle | adjusted_auroc | 0.504 | 0.503 | +0.001 | [-0.002, +0.004] | 0.418 | 5 |
| KO | mevd_fm_h384_hubmotif | baseline_indegree | caliper_pairwin | 0.505 | 0.478 | +0.027 | [+0.021, +0.033] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | baseline_indegree | adjusted_auroc | 0.504 | 0.476 | +0.028 | [+0.022, +0.034] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | baseline_indegree | caliper_pairwin | 0.502 | 0.478 | +0.024 | [+0.019, +0.029] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | baseline_indegree | adjusted_auroc | 0.502 | 0.476 | +0.025 | [+0.020, +0.030] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | baseline_indegree | caliper_pairwin | 0.499 | 0.478 | +0.021 | [+0.015, +0.027] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | baseline_indegree | adjusted_auroc | 0.499 | 0.476 | +0.022 | [+0.017, +0.028] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | LINGER | caliper_pairwin | 0.505 | 0.495 | +0.009 | [+0.003, +0.015] | 0.001 | 5 |
| KO | mevd_fm_h384_hubmotif | LINGER | adjusted_auroc | 0.504 | 0.494 | +0.010 | [+0.004, +0.016] | 0.002 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | LINGER | caliper_pairwin | 0.499 | 0.495 | +0.003 | [-0.004, +0.009] | 0.337 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | LINGER | adjusted_auroc | 0.499 | 0.494 | +0.004 | [-0.002, +0.010] | 0.18 | 5 |
