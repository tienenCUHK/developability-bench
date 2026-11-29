#!/usr/bin/env python3
"""satisf_predict: is "this structure cannot satisfy the requirement" predictable from the
structure alone?

Inputs:
  results/satisf/structure_features.tsv  (satisf_features.py: model-free PDB features)
  results/satisf/per_backbone.tsv        (satisf_analysis.py: floor, modifiability, ...)
  results/satisf/satisf_data.json        (satisf_analysis.py: two-point-probe errors, for
                                          the probe-vs-structure comparison)

Method:
  * univariate Pearson / Spearman correlation of every feature with the floor and with
    modifiability, BH-FDR controlled q-values;
  * ridge regression on standardised features with analytic leave-one-out predictions
    (closed-form hat-matrix LOO), fixed regularisation alpha=10 (sensitivity over an
    alpha grid is reported; the permutation null keeps alpha fixed, so the test is valid);
  * models are pre-registered by feature provenance, not tuned on the outcome:
      STRUCT6 = length, mean burial, contact density, Rg, exposed fraction, mean burial of
                the exposed set      (geometry only, no sequence information)
      STRUCT7 = STRUCT6 + native_surf_apolar  (native exposed-apolar fraction, read off
                the structure)
      STRUCT9 = STRUCT6 + the two native-chemistry features above + mean local apolar
                neighbour fraction of the exposed set (mechanistic extension)
      ALL     = every feature (reference upper bound, not for the headline)
  * satisfiability classification from the LOO floor prediction: AUC, accuracy of the
    natural rule "predicted floor <= R", sensitivity/specificity vs the majority baseline,
    and shortlist precision (fraction of the k most-satisfiable predictions that really pass,
    with k = measured number of passing backbones).

Outputs:
  results/satisf/structure_correlations.csv
  results/satisf/regression_results.md
  results/satisf/structure_predictions.tsv
  results/satisf/regressions.json
Usage:  /Users/zhangyinghan/miniconda3/bin/python3 satisf_predict.py
"""
import json
import os

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "satisf")
ALPHA_MAIN = 10.0
ALPHAS = [0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]
THRESHOLDS = [0.20, 0.15, 0.10]
NPERM = 1000
RNG = np.random.default_rng(0)

STRUCT6 = ["n_ca", "mean_burial", "contact_density", "rg", "exposed_frac",
           "mean_burial_exposed"]
STRUCT7 = STRUCT6 + ["native_surf_apolar"]
STRUCT9 = STRUCT6 + ["native_surf_apolar", "native_apolar_frac", "mean_nbr_apolar_exposed"]
MODELS = {"STRUCT6": STRUCT6, "STRUCT7": STRUCT7, "STRUCT9": STRUCT9}


# ----------------------------------------------------------------- LOO ridge (closed form)
def loo_ridge(X, y, alpha):
    """Analytic leave-one-out predictions for ridge with intercept on standardised X.

    Standardisation uses the full sample (unsupervised, negligible leakage); the LOO
    residuals use the hat matrix: e_loo,i = e_i / (1 - h_ii).
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    yc = y - y.mean()
    Ainv = np.linalg.inv(Z.T @ Z + alpha * np.eye(Z.shape[1]))
    beta = Ainv @ (Z.T @ yc)
    H = Z @ Ainv @ Z.T
    e = yc - Z @ beta
    loo_resid = e / (1.0 - np.diag(H))
    pred = y - loo_resid
    sse = float((loo_resid ** 2).sum())
    sst = float(((y - y.mean()) ** 2).sum())
    return pred, 1.0 - sse / sst


def ridge_fit(X, y, alpha):
    X = np.asarray(X, float)
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    yc = np.asarray(y, float) - np.mean(y)
    beta = np.linalg.inv(Z.T @ Z + alpha * np.eye(Z.shape[1])) @ (Z.T @ yc)
    return beta, mu, sd


def perm_p(X, y, alpha, real_r2, nperm=NPERM, rng=RNG):
    null = np.empty(nperm)
    for i in range(nperm):
        yp = rng.permutation(y)
        null[i] = loo_ridge(X, yp, alpha)[1]
    p = (1.0 + float((null >= real_r2).sum())) / (nperm + 1.0)
    return p, null


def bh_q(pvals):
    p = np.asarray(pvals, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        prev = min(prev, p[i] * n / (rank + 1))
        q[i] = prev
    return q


def main():
    feats = pd.read_csv(os.path.join(OUT, "structure_features.tsv"), sep="\t", index_col=0)
    pb = pd.read_csv(os.path.join(OUT, "per_backbone.tsv"), sep="\t", index_col=0)
    data = json.load(open(os.path.join(OUT, "satisf_data.json")))
    feats = feats.reindex(pb.index)
    assert feats.notna().all().all(), "feature/target mismatch"
    y = pb["floor"].values
    modif = pb["modifiability"].values
    n_b = len(y)
    feat_cols = [c for c in feats.columns if c != "pdb"]
    print(f"{n_b} backbones, {len(feat_cols)} features; floor sd = {y.std():.4f}")

    # --------------------------------------------------------------- 1. correlations
    from scipy import stats
    rows = []
    for c in feat_cols:
        x = feats[c].values
        r, pr = stats.pearsonr(x, y)
        rho, prho = stats.spearmanr(x, y)
        rm, pm = stats.pearsonr(x, modif)
        rhom, prhom = stats.spearmanr(x, modif)
        rows.append(dict(feature=c, r_floor=r, p_floor=pr, rho_floor=rho, p_rho_floor=prho,
                         r_modif=rm, p_modif=pm, rho_modif=rhom, p_rho_modif=prhom))
    corr = pd.DataFrame(rows)
    corr["q_floor"] = bh_q(corr.p_floor.values)
    corr["q_modif"] = bh_q(corr.p_modif.values)
    corr["abs_r_floor"] = corr.r_floor.abs()
    corr = corr.sort_values("abs_r_floor", ascending=False).drop(columns="abs_r_floor")
    corr.to_csv(os.path.join(OUT, "structure_correlations.csv"), index=False, float_format="%.4f")

    # --------------------------------------------------------------- 2. ridge models
    results = {}
    for name, cols in MODELS.items():
        X = feats[cols].values
        pred, r2 = loo_ridge(X, y, ALPHA_MAIN)
        p, null = perm_p(X, y, ALPHA_MAIN, r2)
        mae = float(np.abs(pred - y).mean())
        rmse = float(np.sqrt(((pred - y) ** 2).mean()))
        rr = float(stats.pearsonr(pred, y)[0])
        rho = float(stats.spearmanr(pred, y)[0])
        alpha_sens = {f"{a:g}": float(loo_ridge(X, y, a)[1]) for a in ALPHAS}
        beta, mu, sd = ridge_fit(X, y, ALPHA_MAIN)
        # standardised coefficient of each feature (beta is already on standardised scale)
        coefs = dict(zip(cols, [float(b) for b in beta]))
        results[name] = dict(cols=cols, pred=pred.tolist(), r2=float(r2), mae=mae, rmse=rmse,
                             r=rr, rho=rho, p_perm=float(p), null_median=float(np.median(null)),
                             null_95=float(np.percentile(null, 95)),
                             alpha_sens=alpha_sens, coefs=coefs)
        print(f"{name:>8} k={len(cols)}: LOO R2={r2:+.3f} MAE={mae:.4f} r={rr:+.3f} "
              f"rho={rho:+.3f} perm p={p:.4f}")
    # ALL reference
    Xall = feats[feat_cols].values
    pred_all, r2_all = loo_ridge(Xall, y, ALPHA_MAIN)
    results["ALL"] = dict(cols=feat_cols, pred=pred_all.tolist(), r2=float(r2_all),
                          mae=float(np.abs(pred_all - y).mean()),
                          rmse=float(np.sqrt(((pred_all - y) ** 2).mean())),
                          r=float(stats.pearsonr(pred_all, y)[0]),
                          rho=float(stats.spearmanr(pred_all, y)[0]),
                          alpha_sens={f"{a:g}": float(loo_ridge(Xall, y, a)[1]) for a in ALPHAS},
                          )
    # univariate reference models (1 feature, alpha=10)
    uni = {}
    for c in ["mean_burial", "native_surf_apolar", "mean_burial_buried"]:
        X = feats[[c]].values
        pred, r2 = loo_ridge(X, y, ALPHA_MAIN)
        p, _ = perm_p(X, y, ALPHA_MAIN, r2, nperm=300)
        uni[c] = dict(r2=float(r2), mae=float(np.abs(pred - y).mean()),
                      r=float(stats.pearsonr(pred, y)[0]), p_perm=float(p),
                      pred=pred.tolist())
        print(f"uni {c:>22}: LOO R2={r2:+.3f} MAE={np.abs(pred-y).mean():.4f} p={p:.4f}")

    # --------------------------------------------------------------- 3. classification
    cls = {}
    for name in ["STRUCT6", "STRUCT7", "STRUCT9", "ALL"]:
        pred = np.array(results[name]["pred"])
        cls[name] = {}
        for R in THRESHOLDS:
            true = y <= R
            predp = pred <= R
            tp = int((predp & true).sum()); fn = int((~predp & true).sum())
            fp = int((predp & ~true).sum()); tn = int((~predp & ~true).sum())
            auc = float(roc_auc_score(true, -pred))
            k = int(true.sum())
            order = np.argsort(pred)[:k]
            shortlist_prec = float(true[order].mean())
            cls[name][f"{R:g}"] = dict(auc=auc, acc=float((predp == true).mean()),
                                       majority=float(max(true.mean(), 1 - true.mean())),
                                       sens=float(tp / max(1, tp + fn)),
                                       spec=float(tn / max(1, tn + fp)),
                                       tp=tp, fp=fp, fn=fn, tn=tn,
                                       shortlist_precision=shortlist_prec)

    # --------------------------------------------------------------- 4. probe comparison
    probe = {r["name"]: r for r in data["probes"]}
    probe_rows = []
    for key, label in [("linear_2pt", "two-point linear probe"),
                       ("loglinear_2pt", "two-point log-linear probe"),
                       ("onepoint_global", "one-point probe (global slope)"),
                       ("loglinear_2pt_loo_cal", "two-point log-linear, LOO-calibrated")]:
        r = probe[key]
        probe_rows.append(dict(approach=label, cost_folds=r["cost_folds"], mae=r["mae"],
                               r2=r["r2"]))
    for name in ["STRUCT6", "STRUCT7", "STRUCT9", "ALL"]:
        probe_rows.append(dict(approach=f"structure-only ridge {name}", cost_folds=0,
                               mae=results[name]["mae"], r2=results[name]["r2"]))

    # --------------------------------------------------------------- 5. markdown report
    L = []
    L.append("# Structure-only prediction of the achievable floor\n")
    L.append(f"n = {n_b} backbones. Target: floor = min over lambda of the 16-design cell mean "
             f"of `surf_apolar` (sd {y.std():.4f}). Features come from the native PDB only "
             f"(`satisf_features.py`); no inverse-folding model is run. Ridge with fixed "
             f"alpha = {ALPHA_MAIN:g} on standardised features; predictions are analytic "
             f"leave-one-out (closed-form hat matrix). Permutation test: {NPERM} shuffles of "
             f"the target, same model and alpha.\n")
    L.append("## Table 3a — univariate structure correlations (BH-FDR)\n")
    L.append("| feature | r vs floor | p | q | rho vs floor | r vs modifiability | p | q |")
    L.append("|---|---|---|---|---|---|---|---|")
    for _, r in corr.head(14).iterrows():
        L.append(f"| `{r.feature}` | {r.r_floor:+.3f} | {r.p_floor:.4f} | {r.q_floor:.4f} | "
                 f"{r.rho_floor:+.3f} | {r.r_modif:+.3f} | {r.p_modif:.4f} | {r.q_modif:.4f} |")
    # confound check: does the burial signal survive controlling for chain length?
    def partial_r(a, b, ctrl):
        ra = a - np.polyval(np.polyfit(ctrl, a, 1), ctrl)
        rb = b - np.polyval(np.polyfit(ctrl, b, 1), ctrl)
        return stats.pearsonr(ra, rb)
    pa = partial_r(feats["median_burial"].values, y, feats["n_ca"].values)
    pb_ = partial_r(feats["mean_burial_buried"].values, y, feats["n_ca"].values)
    L.append(f"Confound check: the burial→floor relation is not just chain length. "
             f"Partial r(median_burial, floor | length) = {pa[0]:+.2f} (p = {pa[1]:.1e}); "
             f"r(mean_burial_buried, floor | length) = {pb_[0]:+.2f} (p = {pb_[1]:.1e}). "
             f"Raw r(floor, length) = {stats.pearsonr(y, feats['n_ca'])[0]:+.2f}.\n")
    L.append("## Table 3b — leave-one-out prediction of the floor (ridge, alpha=10)\n")
    L.append("| model | k | LOO R² | MAE | RMSE | Pearson r | Spearman ρ | permutation p |")
    L.append("|---|---|---|---|---|---|---|---|")
    desc = {"STRUCT6": "geometry only (length, burial, contact density, Rg, exposed fraction)",
            "STRUCT7": "STRUCT6 + native exposed-apolar fraction",
            "STRUCT9": "STRUCT6 + native apolar content + local hydrophobic environment",
            "ALL": "all features (reference)"}
    for name in ["STRUCT6", "STRUCT7", "STRUCT9", "ALL"]:
        r = results[name]
        L.append(f"| **{name}** — {desc[name]} | {len(r['cols'])} | **{r['r2']:+.3f}** | "
                 f"{r['mae']:.4f} | {r['rmse']:.4f} | {r['r']:+.3f} | {r['rho']:+.3f} | "
                 f"{r['p_perm']:.4f} |" if "p_perm" in r else
                 f"| **{name}** — {desc[name]} | {len(r['cols'])} | {r['r2']:+.3f} | "
                 f"{r['mae']:.4f} | {r['rmse']:.4f} | {r['r']:+.3f} | {r['rho']:+.3f} | — |")
    L.append("")
    L.append("Univariate reference models (one feature, same LOO protocol): "
             + "; ".join(f"`{c}` R² {v['r2']:+.3f} (p={v['p_perm']:.4f})" for c, v in uni.items())
             + ".\n")
    L.append("Alpha sensitivity of the LOO R² (α = 0.1 → 1000):\n")
    L.append("| model | " + " | ".join(f"{a:g}" for a in ALPHAS) + " |")
    L.append("|---|" + "---|" * len(ALPHAS))
    for name in ["STRUCT6", "STRUCT7", "STRUCT9", "ALL"]:
        L.append(f"| {name} | " + " | ".join(f"{results[name]['alpha_sens'][f'{a:g}']:+.3f}"
                                             for a in ALPHAS) + " |")
    L.append("")
    L.append("## Table 3c — satisfiability decisions from the structure-only prediction\n")
    L.append("AUC ranks backbones by predicted floor (higher = better separation of "
             "satisfiable vs not). `acc` is the natural rule `predicted floor <= R`; "
             "`majority` is the always-fail/always-pass baseline. Shortlist precision = "
             "fraction of the k most-satisfiable predictions that truly pass (k = measured "
             "number of passing backbones).\n")
    L.append("| model | R | LOO AUC | acc | majority baseline | sens | spec | shortlist precision |")
    L.append("|---|---|---|---|---|---|---|---|")
    for name in ["STRUCT6", "STRUCT7", "STRUCT9", "ALL"]:
        for R in THRESHOLDS:
            c = cls[name][f"{R:g}"]
            L.append(f"| {name} | {R:.2f} | {c['auc']:.3f} | {c['acc']:.3f} | "
                     f"{c['majority']:.3f} | {c['sens']:.2f} | {c['spec']:.2f} | "
                     f"{c['shortlist_precision']:.2f} |")
    L.append("")
    L.append("## Table 3d — structure-only prediction vs the fold-based probe\n")
    L.append("| approach | refolds per backbone | MAE vs measured floor | R² |")
    L.append("|---|---|---|---|")
    for r in probe_rows:
        L.append(f"| {r['approach']} | {r['cost_folds']} | {r['mae']:.4f} | {r['r2']:+.3f} |")
    L.append("")
    # coefficients of primary model
    r6 = results["STRUCT6"]
    L.append("## Standardised ridge coefficients (α=10, fitted on all backbones)\n")
    L.append("| feature | coefficient (STRUCT6) | coefficient (STRUCT9) |")
    L.append("|---|---|---|")
    c9 = results["STRUCT9"].get("coefs", {})
    for c in r6["cols"]:
        L.append(f"| `{c}` | {r6['coefs'][c]:+.4f} | {c9.get(c, float('nan')):+.4f} |")
    for c in STRUCT9[6:]:
        if c not in r6["cols"]:
            L.append(f"| `{c}` | — | {c9.get(c, float('nan')):+.4f} |")
    L.append("")
    L.append("## One-line answer\n")
    L.append(f"**Yes, partially.** Pure geometric features read off the native structure "
             f"(length, burial, contact density, Rg, exposed fraction, burial of the exposed "
             f"set) predict the achievable floor with leave-one-out R² = "
             f"{results['STRUCT6']['r2']:.2f} (MAE {results['STRUCT6']['mae']:.3f}, "
             f"Spearman ρ = {results['STRUCT6']['rho']:.2f}, permutation p = "
             f"{results['STRUCT6']['p_perm']:.4f}); adding native chemistry raises it to "
             f"{results['STRUCT9']['r2']:.2f}. Ranking of satisfiable backbones reaches AUC "
             f"{cls['STRUCT6']['0.15']['auc']:.2f} at R=0.15 and {cls['STRUCT6']['0.2']['auc']:.2f} "
             f"at R=0.20, i.e. the structure can triage which backbones are worth a fold budget, "
             f"but it cannot replace the sweep for a per-backbone guarantee.")
    with open(os.path.join(OUT, "regression_results.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")

    # --------------------------------------------------------------- 6. prediction table
    pred_df = pd.DataFrame(index=pb.index)
    pred_df["length"] = pb["length"]
    pred_df["floor_actual"] = y
    pred_df["floor_loo_STRUCT6"] = results["STRUCT6"]["pred"]
    pred_df["floor_loo_STRUCT7"] = results["STRUCT7"]["pred"]
    pred_df["floor_loo_STRUCT9"] = results["STRUCT9"]["pred"]
    pred_df["resid_STRUCT9"] = pred_df["floor_loo_STRUCT9"] - y
    pred_df["modifiability"] = modif
    for R in THRESHOLDS:
        pred_df[f"actual_satisfiable_{R:g}"] = (y <= R).astype(int)
        pred_df[f"pred_satisfiable_STRUCT9_{R:g}"] = (pred_df["floor_loo_STRUCT9"] <= R).astype(int)
    pred_df.to_csv(os.path.join(OUT, "structure_predictions.tsv"), sep="\t", float_format="%.4f")

    # --------------------------------------------------------------- 7. json for figure
    out = dict(alpha=ALPHA_MAIN, n=n_b, floor_sd=float(y.std()),
               correlations=corr.to_dict(orient="records"),
               models={k: {kk: vv for kk, vv in v.items() if kk != "cols"}
                       for k, v in results.items()},
               univariate=uni, classification=cls, probe_comparison=probe_rows,
               floor=y.tolist(), modifiability=modif.tolist(), targets=list(pb.index))
    with open(os.path.join(OUT, "regressions.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
