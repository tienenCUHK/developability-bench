# Effective dimensionality of the controllable property space

- input: results/p16/designs_analyzed.tsv, 9 arms, 33 backbones
- columns normalised by the between-backbone sd of the ProteinMPNN baseline
- singular values with 95% bootstrap CIs over backbones (B=2000)

| component | singular value | 95% CI | variance share |
|---|---|---|---|
| 1 | **5.326** | [4.499, 6.518] | 57.9% |
| 2 | **4.496** | [3.762, 5.544] | 41.3% |
| 3 | **0.490** | [0.368, 0.764] | 0.5% |
| 4 | **0.387** | [0.245, 0.524] | 0.3% |
| 5 | **0.143** | [0.082, 0.225] | 0.0% |

**Effective rank: 2 of 5** (singular value above 10% of the largest).

Dominant direction (weights over surf_apolar, agg5frac, charge74, pI, gravy):
`surf_apolar=-0.20, agg5frac=-0.06, charge74=-0.18, pI=-0.13, gravy=-0.47`

Second direction:
`surf_apolar=-0.16, agg5frac=+0.15, charge74=-0.01, pI=-0.14, gravy=+0.12`

## Rank of the guidance knobs in amino-acid space

| knob | singular value |
|---|---|
| apolar (surf, agg) | 13.25 |
| charge / pI chemistry | 2.95 |
| hydrophobicity (GRAVY) | 2.00 |

**3 distinct chemistries, rank 3** (singular values 13.25, 2.95, 2.00)

| pair | cosine |
|---|---|
| apolar (surf, agg) vs charge / pI chemistry | +0.00 |
| apolar (surf, agg) vs hydrophobicity (GRAVY) | +0.35 |
| charge / pI chemistry vs hydrophobicity (GRAVY) | -0.05 |

The surface and aggregation rewards share one per-residue weight vector and differ only in position
weighting; pI is a readout of the same charge chemistry rather than an independent knob.
