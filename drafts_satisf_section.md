### 4.7 Property satisfiability: can a structure meet a requirement?

**Problem.** §4.3 measures how *far* a property moves per unit of guidance, averaged over backbones. A
developability requirement asks a different question: can this backbone be moved *far enough*? Define the
**floor** F(b) = min over λ of the 16-design cell mean (backbone b is **satisfiable** at threshold R when
F(b) ≤ R) and the **modifiability** M(b) = surf(λ=2) − surf(λ=20). Both come from the existing surface sweep
(35 backbones × 4 λ × 16 designs; no new folds); the per-cell sd is 0.051 at λ=2 and 0.020 at λ=20, so a floor is
resolved to about ±0.01.

**A 6× spread, and a hard floor.** Modifiability varies by **6.2×**: median 0.182, minimum 0.062 (2LZM), maximum
0.384 (3PGK); the median backbone gives up 49% of its surface apolarity. The floor varies less but still
substantially: median **0.173** (IQR 0.142–0.213), from 0.040 (1BDD) to 0.306 (1FKB). Satisfiability therefore
falls off sharply with the requirement (Table 5): **22/35** backbones reach a 16-design mean of surf ≤ 0.20,
**11/35** reach ≤ 0.15, and only **4/35** reach ≤ 0.10. Among the 15 arms of the λ sweep and the main run, the
λ=20 exposure-masked arm attains the lowest cell mean for **all 35** backbones, so the floors are not an artefact
of weak guidance: a tenfold increase from λ=2 to λ=20 still leaves 24 backbones above 0.15. Only the
global-penalty variant goes lower (31/35 backbones, median gain 0.016), at a foldability cost of −0.033 scTM
(§4.3); admitting it, or counting *any* of the 16 designs instead of the cell mean, raises the counts to 27/15/7
and 29/17/7 respectively.

**A log-linear two-point probe, not a linear one.** The full sweep costs 4 λ × 16 = 64 refolds per backbone. Can
the floor be predicted from a probe at λ ∈ {2, 5}, half the budget? A straight line through the two points and out
to λ=20 **fails**: it overshoots the floor by 0.165 on average (MAE 0.169) because the local λ=2→5 slope is about
twice the global one; at R=0.15 it declares 16 of 35 backbones satisfiable that are not. The response is closer to
multiplicative: a log-linear interpolation at identical cost gives MAE 0.045, r = 0.82 and 27/35 correct calls at
R=0.15. A one-point probe (λ=2 plus the benchmark slope k = −0.01005) matches that MAE at a quarter of the budget
but carries no ranking signal (R² −0.09); leave-one-out calibration of the log-linear probe reaches MAE **0.023**
with 32/35 correct calls, and eight designs per cell at two λ (16 refolds, 25%) gives MAE 0.050.

**The floor is partly predictable from the structure alone.** We asked whether F(b) is predictable *before any
model run*, from model-free features of the native structure (CA burial, contact density, radius of gyration,
exposed fraction, native exposure/hydrophobicity). A ridge regression with leave-one-out prediction reaches
**LOO R² = 0.28** from geometry alone and **0.35** with native chemistry (MAE 0.038 against a floor sd of 0.059;
permutation p = 0.003 and 0.001). A single feature, mean CA burial, already gives R² = 0.33, and the burial–floor
relation survives controlling for chain length (partial r = 0.63): densely packed structures expose positions
whose local environment still looks hydrophobic to the model. For decisions, ranking backbones by predicted floor
separates satisfiable from unsatisfiable at AUC **0.83** at R=0.15 and 0.74 at R=0.20, and the 11 most
satisfiable-looking backbones contain 7 true passes. The complement is that satisfiability is only partly a
structure property, so the structure can triage which backbones deserve a fold budget but cannot replace the
sweep for a per-backbone guarantee.

**Limitations.** The counts cover 35 backbones, one property, one guidance family and one folding oracle; the
thresholds are illustrative; "satisfiable" is a cell-mean statement, although single designs occasionally pass
where the mean does not. The predictor is a 35-point ridge evaluated by leave-one-out and the calibrated probe
borrows its calibration from other backbones, so both are optimistic for a new library.

| requirement R | cell-mean floor ≤ R | any of 16 designs ≤ R | any arm incl. global variant |
|---|---|---|---|
| 0.20 | **22/35** [16, 27] | 29/35 [24, 33] | 27/35 [22, 31] |
| 0.15 | **11/35** [6, 17] | 17/35 [11, 23] | 15/35 [9, 21] |
| 0.10 | **4/35** [1, 8] | 7/35 [3, 12] | 7/35 [3, 12] |

*Table 5. Satisfiability of a surface-apolar requirement at three thresholds (bootstrap 95% CIs over backbones).
The primary row is the exposure-masked λ sweep; the other two rows are sensitivities.*

![Figure 4](figs/satisfiability.png)

*Figure 4. (a) Modifiability versus achievable floor for the 35 backbones; (b) the two-point probe against the
measured λ=20 floor — the linear probe overshoots, the log-linear probe does not; (c) structure-only leave-one-out
prediction of the floor; (d) satisfiability counts at the three thresholds with 95% bootstrap CIs.*
