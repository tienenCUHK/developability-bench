# Reachable space of the closed-form tilt family

Evidence for the methods paper. Two questions: how many *independent properties* does the benchmark
actually expose, and how many of those directions can the tilt family reach?

## 1. The five properties are three chemistries

The guidance knobs act through a constant per-amino-acid bias, so their independent directions are set
by their 20-dimensional weight vectors. Two pairs are degenerate by construction:

| knob | singular value of the weight matrix |
|---|---|
| apolar (surface and aggregation rewards) | 13.25 |
| charge (and pI, which is a readout of it) | 2.95 |
| hydrophobicity (GRAVY) | 2.00 |

Rank **3**, not 5. The surface and aggregation rewards share one per-residue weight vector and differ
only in *position weighting* (exposed half vs 5-residue window); pI is computed from the same charge
chemistry rather than being an independent knob. Pairwise cosines: apolar vs charge 0.00, apolar vs
GRAVY 0.35, charge vs GRAVY −0.05.

## 2. The arm family reaches two effective directions

We build the empirical leakage Jacobian from the nine arms of the main run: one row per arm, one column
per measured property, entry = mean change versus ProteinMPNN, each column normalised by the
between-backbone spread of the baseline. Its SVD, with 95% bootstrap CIs over backbones (B = 2000,
33 backbones):

| component | singular value | 95% CI | variance share |
|---|---|---|---|
| 1 | **5.33** | [4.50, 6.52] | 57.9% |
| 2 | **4.50** | [3.76, 5.54] | 41.3% |
| 3 | 0.49 | [0.37, 0.76] | 0.5% |
| 4 | 0.39 | [0.25, 0.52] | 0.3% |
| 5 | 0.14 | [0.08, 0.23] | 0.0% |

Effective rank **2**: there is a nine-fold gap between the second and third singular values. The first
direction is overall hydrophobicity (weights over surf, agg, charge, pI, GRAVY: −0.20, −0.06, −0.18,
−0.13, −0.47); the second separates aggregation from hydrophobicity (−0.16, +0.15, −0.01, −0.14, +0.12).

## 3. Why this matters

- A benchmark that reports five properties and a two-dimensional family is measuring three chemistries
  with two knobs. Absolute claims about "five-axis developability" are not supported by this arm set.
- It explains the failed three-constraint experiment (`ccg_multi.py`): with an effective rank of two, a
  single constant tilt cannot satisfy three tight simultaneous bounds, which is what the controller
  observed (0/3 backbones feasible with bounds at 40% of the unconstrained drift).
- It gives the methods paper a concrete target: the unclaimed dimension is *position weighting*. Surface
  and aggregation already share a chemistry but differ in where it is applied; making the position
  profile a free variable is the obvious way to buy a third effective direction.

## Files

- `jacobian.tsv` — the 9 × 5 Jacobian.
- `spectrum.json` — singular values, CIs, effective rank, left singular vectors.
- `spectrum.md` — the tables above.
- `reachable_rank.py` — reproduction (CPU only, ~1 min, bootstrap included).
