# Two-point (and one-point) probe of the achievable floor

Target = measured λ=20 cell mean of `surf_apolar` (= the floor; λ=20 is the argmin for all 35 backbones). Full sweep = 4 λ × 16 designs = 64 ESMFold refolds per backbone. A two-point probe uses λ ∈ {2,5} (32 refolds, 50%); a one-point probe uses λ=2 only (16 refolds, 25%).

## Table 2a — probe accuracy against the measured λ=20 floor

| probe | refolds/backbone (% of full) | MAE | RMSE | bias (pred−meas) | Pearson r | Spearman ρ | R² |
|---|---|---|---|---|---|---|---|
| two-point **linear** (required protocol) | 32 (50%) | 0.1685 | 0.2262 | -0.1654 | +0.677 | +0.669 | -13.536 |
| two-point **log-linear** | 32 (50%) | 0.0453 | 0.0538 | -0.0312 | +0.816 | +0.811 | +0.179 |
| one-point, k = −0.01005 (AGGREGATE_LAM) | 16 (25%) | 0.0446 | 0.0619 | +0.0091 | +0.631 | +0.662 | -0.087 |
| one-point, k from other 34 backbones (LOO) | 16 (25%) | 0.0458 | 0.0635 | +0.0091 | +0.620 | +0.645 | -0.146 |
| two-point linear, LOO-calibrated | 32 (50%) | 0.0341 | 0.0428 | +0.0001 | +0.852 | +0.837 | +0.480 |
| two-point log-linear, LOO-calibrated | 32 (50%) | 0.0231 | 0.0299 | -0.0020 | +0.865 | +0.848 | +0.746 |

## Table 2b — satisfiability pass/fail agreement

Predicted satisfiable ⇔ probe's predicted floor ≤ R; agreement = same call as the measured floor. FP = predicted satisfiable but measured not (wasted fold budget); FN = predicted unsatisfiable but measured satisfiable (lost candidate).

| probe | R=0.20 agree (TP/FP/FN) κ | R=0.15 agree (TP/FP/FN) κ | R=0.10 agree (TP/FP/FN) κ |
|---|---|---|---|
| two-point **linear** (required protocol) | 25/35 (22/10/0) κ=+0.27 | 19/35 (11/16/0) κ=+0.24 | 20/35 (4/15/0) κ=+0.20 |
| two-point **log-linear** | 28/35 (21/6/1) κ=+0.54 | 27/35 (10/7/1) κ=+0.54 | 27/35 (4/8/0) κ=+0.40 |
| one-point, k = −0.01005 (AGGREGATE_LAM) | 28/35 (17/2/5) κ=+0.59 | 27/35 (7/4/4) κ=+0.47 | 28/35 (1/4/3) κ=+0.11 |
| one-point, k from other 34 backbones (LOO) | 28/35 (17/2/5) κ=+0.59 | 27/35 (7/4/4) κ=+0.47 | 28/35 (1/4/3) κ=+0.11 |
| two-point linear, LOO-calibrated | 27/35 (17/3/5) κ=+0.53 | 30/35 (10/4/1) κ=+0.69 | 30/35 (3/4/1) κ=+0.47 |
| two-point log-linear, LOO-calibrated | 28/35 (19/4/3) κ=+0.56 | 32/35 (10/2/1) κ=+0.81 | 33/35 (3/1/1) κ=+0.72 |

## Table 2c — two-point log-linear probe vs designs per cell

Same protocol, but the two λ cell means estimated from only n of the 16 designs (mean ± sd over 200 random subsets; n=16 is the full cell).

| designs/cell | refolds/backbone | % of full sweep | MAE |
|---|---|---|---|
| 2 | 4 | 6% | 0.0994 ± 0.0782 |
| 4 | 8 | 12% | 0.0624 ± 0.0161 |
| 8 | 16 | 25% | 0.0497 ± 0.0046 |
| 16 | 32 | 50% | 0.0453 ± 0.0000 |

## One-line answer

The required linear two-point probe **fails**: it overshoots the achievable floor by 0.165 on average (MAE 0.168, agreement 19/35 at R=0.15) because the property response is multiplicative, not additive. A log-linear two-point probe at identical cost fixes most of it (MAE 0.045, R² +0.18, agreement 27/35 at R=0.15), and a LOO-calibrated log-linear version reaches MAE 0.023 with 32/35 agreement at R=0.15. The one-point probe (λ=2 + benchmark global slope) is competitive on MAE (0.045) but carries almost no per-backbone ranking signal (R² -0.09).
