# Benchmark design study: information vs precision

- backbones with full arm coverage: 31
- truth = full 16-design estimates; budget B = folds per arm
- per-cell variance model from the measured within-cell sd

| budget B | strategy | bias (HyperMPNN) | RMSE | mean 95% CI half-width | rank recovery | power |
|---|---|---|---|---|---|---|
| 31 | uniform_all | -0.0001 | 0.0131 | 0.0256 | 0.526 | 1.00 |
| 31 | random_k | -0.0005 | 0.0433 | 0.0366 | 0.492 | 0.92 |
| 31 | top_k_spread | -0.1111 | 0.1130 | 0.0404 | 0.642 | 1.00 |
| 31 | strat_prop | +0.0007 | 0.0133 | 0.0257 | 0.523 | 1.00 |
| 31 | neyman_all | +0.0001 | 0.0084 | 0.0150 | 0.635 | 1.00 |
| 31 | pilot_neyman | -0.0001 | 0.0090 | 0.0179 | 0.636 | 1.00 |
| 31 | strat_two_stage | +0.0002 | 0.0115 | 0.0226 | 0.572 | 1.00 |
| 31 | saturated_only | +0.0714 | 0.0714 | 0.0054 | 0.186 | 0.00 |
| 62 | uniform_all | +0.0003 | 0.0088 | 0.0178 | 0.600 | 1.00 |
| 62 | random_k | +0.0018 | 0.0423 | 0.0307 | 0.519 | 0.91 |
| 62 | top_k_spread | -0.1114 | 0.1124 | 0.0282 | 0.734 | 1.00 |
| 62 | strat_prop | +0.0001 | 0.0092 | 0.0179 | 0.593 | 1.00 |
| 62 | neyman_all | +0.0000 | 0.0062 | 0.0112 | 0.717 | 1.00 |
| 62 | pilot_neyman | +0.0002 | 0.0092 | 0.0181 | 0.619 | 1.00 |
| 62 | strat_two_stage | +0.0003 | 0.0082 | 0.0161 | 0.640 | 1.00 |
| 62 | saturated_only | +0.0714 | 0.0715 | 0.0039 | 0.233 | 0.00 |
| 124 | uniform_all | -0.0001 | 0.0065 | 0.0127 | 0.702 | 1.00 |
| 124 | random_k | -0.0025 | 0.0425 | 0.0275 | 0.576 | 0.93 |
| 124 | top_k_spread | -0.1114 | 0.1118 | 0.0202 | 0.826 | 1.00 |
| 124 | strat_prop | +0.0001 | 0.0067 | 0.0128 | 0.694 | 1.00 |
| 124 | neyman_all | +0.0000 | 0.0046 | 0.0084 | 0.795 | 1.00 |
| 124 | pilot_neyman | -0.0000 | 0.0053 | 0.0099 | 0.770 | 1.00 |
| 124 | strat_two_stage | -0.0001 | 0.0059 | 0.0113 | 0.742 | 1.00 |
| 124 | saturated_only | +0.0714 | 0.0714 | 0.0027 | 0.247 | 0.00 |
| 248 | uniform_all | +0.0003 | 0.0048 | 0.0091 | 0.802 | 1.00 |
| 248 | random_k | +0.0013 | 0.0416 | 0.0257 | 0.618 | 0.91 |
| 248 | top_k_spread | -0.1116 | 0.1119 | 0.0143 | 0.903 | 1.00 |
| 248 | strat_prop | +0.0002 | 0.0045 | 0.0090 | 0.778 | 1.00 |
| 248 | neyman_all | -0.0000 | 0.0033 | 0.0058 | 0.873 | 1.00 |
| 248 | pilot_neyman | -0.0001 | 0.0037 | 0.0068 | 0.852 | 1.00 |
| 248 | strat_two_stage | -0.0001 | 0.0040 | 0.0079 | 0.813 | 1.00 |
| 248 | saturated_only | +0.0713 | 0.0714 | 0.0019 | 0.325 | 0.00 |
| 496 | uniform_all | +0.0000 | 0.0032 | 0.0064 | 0.866 | 1.00 |
| 496 | random_k | -0.0003 | 0.0418 | 0.0245 | 0.655 | 0.92 |
| 496 | top_k_spread | -0.1111 | 0.1112 | 0.0099 | 0.934 | 1.00 |
| 496 | strat_prop | -0.0001 | 0.0032 | 0.0064 | 0.875 | 1.00 |
| 496 | neyman_all | -0.0000 | 0.0023 | 0.0041 | 0.927 | 1.00 |
| 496 | pilot_neyman | -0.0000 | 0.0027 | 0.0050 | 0.911 | 1.00 |
| 496 | strat_two_stage | -0.0000 | 0.0029 | 0.0057 | 0.885 | 1.00 |
| 496 | saturated_only | +0.0714 | 0.0714 | 0.0014 | 0.340 | 0.00 |

## Folds per arm required to reach a 0.0074 half-width (MDE 0.0147)

- neyman_all: 157.0
- pilot_neyman: 212.0
- random_k: not reached at B<=496
- saturated_only: not reached at B<=496
- strat_prop: 372.0
- strat_two_stage: 283.0
- top_k_spread: not reached at B<=496
- uniform_all: 373.0
