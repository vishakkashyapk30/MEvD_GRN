# Bootstrap over TFs (2000 resamples, TFs resampled within each dataset; paired across methods)

Estimates with 95% percentile intervals:

| Ground truth | Method | Statistic | Estimate | 95% CI | Datasets |
|---|---|---|---|---|---|
| ChIP | mevd_fm_h384_hubmotif | caliper_pairwin | 0.545 | [0.536, 0.552] | 9 |
| ChIP | mevd_fm_h384_hubmotif | adjusted_auroc | 0.536 | [0.527, 0.543] | 9 |
| ChIP | mevd_fm_h384_hubmotif_atacnone | caliper_pairwin | 0.544 | [0.535, 0.553] | 9 |
| ChIP | mevd_fm_h384_hubmotif_atacnone | adjusted_auroc | 0.535 | [0.526, 0.543] | 9 |
| ChIP | mevd_fm_h384_hubmotif_atacshuffle | caliper_pairwin | 0.545 | [0.536, 0.553] | 9 |
| ChIP | mevd_fm_h384_hubmotif_atacshuffle | adjusted_auroc | 0.535 | [0.526, 0.543] | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.565 | [0.556, 0.573] | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.554 | [0.545, 0.563] | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | caliper_pairwin | 0.578 | [0.569, 0.586] | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | adjusted_auroc | 0.567 | [0.558, 0.575] | 9 |
| ChIP | simple_lr_data | caliper_pairwin | 0.566 | [0.557, 0.574] | 9 |
| ChIP | simple_lr_data | adjusted_auroc | 0.561 | [0.552, 0.569] | 9 |
| ChIP | simple_lda_data | caliper_pairwin | 0.563 | [0.554, 0.571] | 9 |
| ChIP | simple_lda_data | adjusted_auroc | 0.557 | [0.549, 0.565] | 9 |
| ChIP | baseline_indegree | caliper_pairwin | 0.578 | [0.572, 0.584] | 9 |
| ChIP | baseline_indegree | adjusted_auroc | 0.532 | [0.526, 0.538] | 9 |
| ChIP | LINGER | caliper_pairwin | 0.512 | [0.506, 0.517] | 9 |
| ChIP | LINGER | adjusted_auroc | 0.511 | [0.506, 0.517] | 9 |
| KO | mevd_fm_h384_hubmotif | caliper_pairwin | 0.578 | [0.563, 0.595] | 5 |
| KO | mevd_fm_h384_hubmotif | adjusted_auroc | 0.583 | [0.567, 0.599] | 5 |
| KO | mevd_fm_h384_hubmotif_atacnone | caliper_pairwin | 0.581 | [0.565, 0.598] | 5 |
| KO | mevd_fm_h384_hubmotif_atacnone | adjusted_auroc | 0.583 | [0.567, 0.600] | 5 |
| KO | mevd_fm_h384_hubmotif_atacshuffle | caliper_pairwin | 0.575 | [0.560, 0.592] | 5 |
| KO | mevd_fm_h384_hubmotif_atacshuffle | adjusted_auroc | 0.580 | [0.565, 0.597] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.559 | [0.545, 0.574] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.565 | [0.551, 0.579] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | caliper_pairwin | 0.550 | [0.536, 0.567] | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | adjusted_auroc | 0.556 | [0.541, 0.573] | 5 |
| KO | simple_lr_data | caliper_pairwin | 0.390 | [0.378, 0.399] | 5 |
| KO | simple_lr_data | adjusted_auroc | 0.389 | [0.377, 0.398] | 5 |
| KO | simple_lda_data | caliper_pairwin | 0.397 | [0.386, 0.406] | 5 |
| KO | simple_lda_data | adjusted_auroc | 0.396 | [0.385, 0.404] | 5 |
| KO | baseline_indegree | caliper_pairwin | 0.486 | [0.480, 0.492] | 5 |
| KO | baseline_indegree | adjusted_auroc | 0.501 | [0.494, 0.507] | 5 |
| KO | LINGER | caliper_pairwin | 0.483 | [0.477, 0.488] | 5 |
| KO | LINGER | adjusted_auroc | 0.483 | [0.478, 0.488] | 5 |

Paired differences (A - B):

| Ground truth | A | B | Statistic | A | B | A - B | 95% CI | p (two-sided) | Datasets |
|---|---|---|---|---|---|---|---|---|---|
| ChIP | mevd_fm_h384_hubmotif_sametf | mevd_fm_h384_hubmotif | caliper_pairwin | 0.565 | 0.545 | +0.020 | [+0.014, +0.027] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf | mevd_fm_h384_hubmotif | adjusted_auroc | 0.554 | 0.536 | +0.019 | [+0.012, +0.025] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.578 | 0.565 | +0.013 | [+0.007, +0.018] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.567 | 0.554 | +0.013 | [+0.007, +0.018] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif | caliper_pairwin | 0.578 | 0.545 | +0.033 | [+0.026, +0.040] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif | adjusted_auroc | 0.567 | 0.536 | +0.031 | [+0.024, +0.038] | 0 | 9 |
| ChIP | simple_lr_data | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.566 | 0.565 | +0.001 | [-0.008, +0.011] | 0.809 | 9 |
| ChIP | simple_lr_data | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.561 | 0.554 | +0.006 | [-0.003, +0.016] | 0.179 | 9 |
| ChIP | simple_lr_data | mevd_fm_h384_hubmotif_sametf_bpr | caliper_pairwin | 0.566 | 0.578 | -0.011 | [-0.021, -0.002] | 0.022 | 9 |
| ChIP | simple_lr_data | mevd_fm_h384_hubmotif_sametf_bpr | adjusted_auroc | 0.561 | 0.567 | -0.006 | [-0.015, +0.004] | 0.198 | 9 |
| ChIP | simple_lr_data | mevd_fm_h384_hubmotif | caliper_pairwin | 0.566 | 0.545 | +0.022 | [+0.014, +0.030] | 0 | 9 |
| ChIP | simple_lr_data | mevd_fm_h384_hubmotif | adjusted_auroc | 0.561 | 0.536 | +0.025 | [+0.017, +0.033] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacnone | caliper_pairwin | 0.545 | 0.544 | +0.000 | [-0.004, +0.004] | 0.939 | 9 |
| ChIP | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacnone | adjusted_auroc | 0.536 | 0.535 | +0.001 | [-0.003, +0.005] | 0.572 | 9 |
| ChIP | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacshuffle | caliper_pairwin | 0.545 | 0.545 | +0.000 | [-0.004, +0.004] | 0.993 | 9 |
| ChIP | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacshuffle | adjusted_auroc | 0.536 | 0.535 | +0.001 | [-0.003, +0.005] | 0.7 | 9 |
| ChIP | mevd_fm_h384_hubmotif | baseline_indegree | caliper_pairwin | 0.545 | 0.578 | -0.033 | [-0.043, -0.025] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif | baseline_indegree | adjusted_auroc | 0.536 | 0.532 | +0.004 | [-0.006, +0.012] | 0.465 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf | baseline_indegree | caliper_pairwin | 0.565 | 0.578 | -0.013 | [-0.022, -0.005] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf | baseline_indegree | adjusted_auroc | 0.554 | 0.532 | +0.022 | [+0.014, +0.030] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | baseline_indegree | caliper_pairwin | 0.578 | 0.578 | -0.000 | [-0.009, +0.007] | 0.872 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | baseline_indegree | adjusted_auroc | 0.567 | 0.532 | +0.035 | [+0.027, +0.042] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif | LINGER | caliper_pairwin | 0.545 | 0.512 | +0.033 | [+0.024, +0.041] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif | LINGER | adjusted_auroc | 0.536 | 0.511 | +0.024 | [+0.016, +0.033] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | LINGER | caliper_pairwin | 0.578 | 0.512 | +0.066 | [+0.056, +0.076] | 0 | 9 |
| ChIP | mevd_fm_h384_hubmotif_sametf_bpr | LINGER | adjusted_auroc | 0.567 | 0.511 | +0.056 | [+0.046, +0.065] | 0 | 9 |
| KO | mevd_fm_h384_hubmotif_sametf | mevd_fm_h384_hubmotif | caliper_pairwin | 0.559 | 0.578 | -0.019 | [-0.028, -0.010] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | mevd_fm_h384_hubmotif | adjusted_auroc | 0.565 | 0.583 | -0.018 | [-0.027, -0.009] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.550 | 0.559 | -0.009 | [-0.019, +0.001] | 0.082 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.556 | 0.565 | -0.008 | [-0.018, +0.001] | 0.091 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif | caliper_pairwin | 0.550 | 0.578 | -0.028 | [-0.038, -0.020] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | mevd_fm_h384_hubmotif | adjusted_auroc | 0.556 | 0.583 | -0.027 | [-0.036, -0.018] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf | caliper_pairwin | 0.390 | 0.559 | -0.169 | [-0.192, -0.150] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf | adjusted_auroc | 0.389 | 0.565 | -0.175 | [-0.198, -0.156] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf_bpr | caliper_pairwin | 0.390 | 0.550 | -0.160 | [-0.184, -0.140] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif_sametf_bpr | adjusted_auroc | 0.389 | 0.556 | -0.167 | [-0.191, -0.146] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif | caliper_pairwin | 0.390 | 0.578 | -0.188 | [-0.214, -0.167] | 0 | 5 |
| KO | simple_lr_data | mevd_fm_h384_hubmotif | adjusted_auroc | 0.389 | 0.583 | -0.193 | [-0.219, -0.173] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacnone | caliper_pairwin | 0.578 | 0.581 | -0.002 | [-0.009, +0.005] | 0.546 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacnone | adjusted_auroc | 0.583 | 0.583 | -0.000 | [-0.007, +0.006] | 0.907 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacshuffle | caliper_pairwin | 0.578 | 0.575 | +0.003 | [-0.003, +0.009] | 0.297 | 5 |
| KO | mevd_fm_h384_hubmotif | mevd_fm_h384_hubmotif_atacshuffle | adjusted_auroc | 0.583 | 0.580 | +0.003 | [-0.003, +0.008] | 0.325 | 5 |
| KO | mevd_fm_h384_hubmotif | baseline_indegree | caliper_pairwin | 0.578 | 0.486 | +0.092 | [+0.075, +0.111] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | baseline_indegree | adjusted_auroc | 0.583 | 0.501 | +0.082 | [+0.065, +0.101] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | baseline_indegree | caliper_pairwin | 0.559 | 0.486 | +0.073 | [+0.058, +0.089] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf | baseline_indegree | adjusted_auroc | 0.565 | 0.501 | +0.064 | [+0.049, +0.080] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | baseline_indegree | caliper_pairwin | 0.550 | 0.486 | +0.064 | [+0.048, +0.081] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | baseline_indegree | adjusted_auroc | 0.556 | 0.501 | +0.055 | [+0.039, +0.072] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | LINGER | caliper_pairwin | 0.578 | 0.483 | +0.096 | [+0.079, +0.114] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif | LINGER | adjusted_auroc | 0.583 | 0.483 | +0.100 | [+0.084, +0.118] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | LINGER | caliper_pairwin | 0.550 | 0.483 | +0.068 | [+0.052, +0.085] | 0 | 5 |
| KO | mevd_fm_h384_hubmotif_sametf_bpr | LINGER | adjusted_auroc | 0.556 | 0.483 | +0.073 | [+0.058, +0.090] | 0 | 5 |
