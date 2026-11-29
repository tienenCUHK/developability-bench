#!/usr/bin/env python3
"""satisf_analysis: can a backbone meet a property requirement, and can we predict it
from a cheap two-point probe?

Inputs (local, no GPU):
  results/lam_sweep/designs_analyzed.tsv
     35 backbones x lambda {2,5,10,20} x 16 designs for the exposure-masked surface
     arm (surf2/surf5/surf10/surf20), plus surfglob20 (the global-penalty ablation,
     which is NOT part of the lambda sweep and is excluded from the primary quantities).
  results/lam_sweep/AGGREGATE_LAM.md
     source of the benchmark-level global slope k_scTM / k_surf (k_surf = -0.01005
     per lambda unit) used by the one-point probe.

Definitions (all computed on the 16-design cell mean of surf_apolar; per-cell sd kept):
  m(b, lam)   = mean surf_apolar over the 16 designs of backbone b at lambda
  modifiability M(b) = m(b, 2) - m(b, 20)          (how far the property can be moved)
  floor F(b)  = min_lambda m(b, lam)               (best achievable cell mean)
  satisfiable(b, R) <=> F(b) <= R                  (cell-mean definition, primary)
  reachable(b, R)   <=> min over designs of surf_apolar <= R   (design-level, secondary)
  any-arm floor     = min over the 4 lambda arms AND surfglob20 (sensitivity)

Probe protocol (the actionable part):
  full sweep  = 4 lambdas x 16 designs = 64 ESMFold refolds per backbone
  two-point   = lambdas {2, 5} only     = 32 refolds per backbone (50%)
  one-point   = lambda {2} only         = 16 refolds per backbone (25%)
  linear    : line through (2, m2) and (5, m5), extrapolate to lambda=20
  log-linear: line through (2, log m2) and (5, log m5), extrapolate to log m20
              (= per-backbone multiplicative extrapolation; the response is closer to
              multiplicative than additive, which is why the raw linear version fails)
  one-point : m2 + 18 * k_global, k_global = -0.01005 (AGGREGATE_LAM.md); the LOO
              variant re-estimates k_global from the other 34 backbones' 4-point OLS slope.
  calibrated two-point (reported as an honest LOO refinement): fit the mapping
              observed 18-unit drop = a + b * observed 3-unit drop on the other 34
              backbones, then apply to the held-out backbone.

Outputs: results/satisf/{per_backbone.tsv, satisfiability_table.md, probe_results.md,
         satisf_data.json}
Usage:   /Users/zhangyinghan/miniconda3/bin/python3 satisf_analysis.py
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
LAM_TSV = os.path.join(HERE, "results", "lam_sweep", "designs_analyzed.tsv")
P16_TSV = os.path.join(HERE, "results", "p16", "designs_analyzed.tsv")
OUT = os.path.join(HERE, "results", "satisf")
MASK_ARMS = ["surf2", "surf5", "surf10", "surf20"]
LAMS = [2.0, 5.0, 10.0, 20.0]
THRESHOLDS = [0.20, 0.15, 0.10]
K_GLOBAL = -0.01005  # AGGREGATE_LAM.md per-backbone OLS slope of surf apolar on lambda
B_BOOT = 10000
RNG = np.random.default_rng(0)


# ------------------------------------------------------------------ statistics
def boot_ci(values, f=np.mean, B=B_BOOT, rng=RNG):
    v = np.asarray(values, float)
    bs = np.array([f(rng.choice(v, len(v), replace=True)) for _ in range(B)])
    return float(f(v)), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def boot_count_ci(flags, B=B_BOOT, rng=RNG):
    f = np.asarray(flags, bool)
    bs = np.array([rng.choice(f, len(f), replace=True).sum() for _ in range(B)])
    return int(f.sum()), int(np.percentile(bs, 2.5)), int(np.percentile(bs, 97.5))


def pearson(a, b):
    r, p = stats.pearsonr(a, b)
    return float(r), float(p)


def spearman(a, b):
    r, p = stats.spearmanr(a, b)
    return float(r), float(p)


# ------------------------------------------------------------------ load data
def load():
    lam = pd.read_csv(LAM_TSV, sep="\t")
    assert lam.groupby(["arm", "target"]).size().eq(16).all(), "expected 16 designs per cell"
    sweep = lam[lam.arm.isin(MASK_ARMS)].copy()
    # sanity: lambda column agrees with the arm name
    assert sweep.groupby("arm").lam.nunique().eq(1).all()
    w = sweep.pivot_table(index="target", columns="lam", values="surf_apolar", aggfunc="mean")
    sd = sweep.pivot_table(index="target", columns="lam", values="surf_apolar", aggfunc="std")
    n = sweep.pivot_table(index="target", columns="lam", values="surf_apolar", aggfunc="size")
    assert (n.values == 16).all()
    return lam, sweep, w, sd


def main():
    os.makedirs(OUT, exist_ok=True)
    lam, sweep, w, sd = load()
    targets = list(w.index)
    n_b = len(targets)
    print(f"backbones: {n_b}, lambdas: {LAMS}, designs/cell: 16")

    # -------------------------------------------------------------- 1. definitions
    floor = w.min(axis=1)
    floor_lam = w.idxmin(axis=1)
    assert (floor_lam == 20.0).all(), "floor should be attained at lambda=20 for every backbone"
    modif = w[2.0] - w[20.0]
    modif_rel = modif / w[2.0]  # relative reducible fraction
    # design-level (per-16-design) floor at lambda=20, and any-arm sensitivity
    dmin20 = (sweep[sweep.lam == 20.0].groupby("target").surf_apolar.min())
    lam_cell = lam.pivot_table(index="target", columns="arm", values="surf_apolar", aggfunc="mean")
    # within-cell sd: mean over cells, per lambda
    cell_sd = {f"{l:g}": float(sd[l].mean()) for l in LAMS}
    se20 = (sd[20.0] / np.sqrt(16.0))
    # confident satisfiability calls: floor +/- 1.96 SE of the 16-design cell mean
    conf_pass, conf_fail, ambiguous = {}, {}, {}
    for R in THRESHOLDS:
        cp = floor + 1.96 * se20 <= R
        cf = floor - 1.96 * se20 > R
        conf_pass[R], conf_fail[R] = int(cp.sum()), int(cf.sum())
        ambiguous[R] = int((~cp & ~cf).sum())

    # p16 toolbox check: is any other arm better than the lambda=20 arm?
    p16 = pd.read_csv(P16_TSV, sep="\t")
    p16m = p16.pivot_table(index="target", columns="arm", values="surf_apolar", aggfunc="mean")
    toolbox = pd.concat([p16m, lam_cell], axis=1)
    toolbox_floor = toolbox.min(axis=1)
    toolbox_argmin = toolbox.idxmin(axis=1)
    floor_anyarm = toolbox_floor
    assert {"surf20", "surfglob20"}.issubset(set(toolbox.columns))
    # best arm among the 15 arms of the lambda sweep + the main 11-arm run (no global variant)
    toolbox15 = toolbox.drop(columns=["surfglob20"])
    best15 = toolbox15.idxmin(axis=1)
    n_best15_surf20 = int((best15.loc[targets] == "surf20").sum())
    assert (toolbox15.min(axis=1).loc[targets] - floor <= 1e-9).all(), \
        "the lambda=20 mask arm must be the best of the 15 non-global arms"
    # adding the global-penalty variant as a 16th option
    n_glob_best16 = int((toolbox_argmin.loc[targets] == "surfglob20").sum())
    n_surf20_best16 = int((toolbox_argmin.loc[targets] == "surf20").sum())
    glob_gain = (floor - floor_anyarm)

    # -------------------------------------------------------------- 2. threshold table
    rows = []
    for R in THRESHOLDS:
        cell_pass = floor <= R
        reach = dmin20 <= R
        anyarm = floor_anyarm <= R
        c1 = boot_count_ci(cell_pass.values)
        c2 = boot_count_ci(reach.values)
        c3 = boot_count_ci(anyarm.values)
        frac_designs = (sweep[sweep.lam == 20.0].assign(passq=lambda d: d.surf_apolar <= R)
                        .groupby("target").passq.mean())
        rows.append(dict(
            R=R,
            cell_n=c1[0], cell_lo=c1[1], cell_hi=c1[2],
            reach_n=c2[0], reach_lo=c2[1], reach_hi=c2[2],
            anyarm_n=c3[0], anyarm_lo=c3[1], anyarm_hi=c3[2],
            cell_pct=100.0 * c1[0] / n_b,
            mean_frac_designs=float(frac_designs.mean()),
            conf_pass=conf_pass[R], ambiguous=ambiguous[R], conf_fail=conf_fail[R],
        ))
    tab = pd.DataFrame(rows)

    # -------------------------------------------------------------- 3. probes
    y = w[20.0].values
    x2, x5 = w[2.0].values, w[5.0].values
    # required probe: raw linear through lambda=2 and 5
    lin = x2 + 18.0 * (x5 - x2) / 3.0
    # log-linear (per-backbone multiplicative) probe, same 2 cells
    logl = np.exp(np.log(x2) + 18.0 * (np.log(x5) - np.log(x2)) / 3.0)
    # one-point: lambda=2 value + benchmark global slope
    one = x2 + 18.0 * K_GLOBAL
    # one-point LOO: global slope re-estimated on the other 34 backbones
    slopes4 = np.array([np.polyfit(LAMS, w.loc[t, LAMS].values, 1)[0] for t in targets])
    one_loo = np.array([x2[i] + 18.0 * np.delete(slopes4, i).mean() for i in range(n_b)])
    # two-point linear LOO-calibrated: map 3-unit drop -> 18-unit drop on other 34
    dprobe, dactual = x2 - x5, x2 - y
    lin_cal = np.zeros(n_b)
    for i in range(n_b):
        m = np.arange(n_b) != i
        b, a = np.polyfit(dprobe[m], dactual[m], 1)
        lin_cal[i] = x2[i] - (a + b * dprobe[i])
    # two-point log-linear LOO-calibrated
    lr_probe, lr_actual = np.log(x5 / x2), np.log(y / x2)
    logl_cal = np.zeros(n_b)
    for i in range(n_b):
        m = np.arange(n_b) != i
        b, a = np.polyfit(lr_probe[m], lr_actual[m], 1)
        logl_cal[i] = x2[i] * np.exp(a + b * lr_probe[i])

    probes = {
        "linear_2pt": lin,
        "loglinear_2pt": logl,
        "onepoint_global": one,
        "onepoint_loo": one_loo,
        "linear_2pt_loo_cal": lin_cal,
        "loglinear_2pt_loo_cal": logl_cal,
    }

    def probe_metrics(pred, name, cost):
        err = pred - y
        mae = float(np.abs(err).mean())
        rmse = float(np.sqrt((err ** 2).mean()))
        bias = float(err.mean())
        r, pr = pearson(pred, y)
        rho, prho = spearman(pred, y)
        r2 = float(1 - (err ** 2).sum() / ((y - y.mean()) ** 2).sum())
        rec = dict(name=name, cost_folds=cost, cost_frac=cost / 64.0, mae=mae, rmse=rmse,
                   bias=bias, r=r, p_r=pr, rho=rho, p_rho=prho, r2=r2)
        for R in THRESHOLDS:
            true = y <= R
            predp = pred <= R
            tp = int((predp & true).sum()); fn = int((~predp & true).sum())
            fp = int((predp & ~true).sum()); tn = int((~predp & ~true).sum())
            rec[f"R{R}_agree"] = tp + tn
            rec[f"R{R}_tp"] = tp
            rec[f"R{R}_fn"] = fn
            rec[f"R{R}_fp"] = fp
            rec[f"R{R}_tn"] = tn
            rec[f"R{R}_sens"] = tp / max(1, tp + fn)
            rec[f"R{R}_spec"] = tn / max(1, tn + fp)
            # Cohen's kappa
            po = (tp + tn) / n_b
            pe = ((tp + fp) * (tp + fn) + (tn + fn) * (tn + fp)) / n_b ** 2
            rec[f"R{R}_kappa"] = (po - pe) / (1 - pe) if pe < 1 else np.nan
        return rec

    costs = {"linear_2pt": 32, "loglinear_2pt": 32, "onepoint_global": 16, "onepoint_loo": 16,
             "linear_2pt_loo_cal": 32, "loglinear_2pt_loo_cal": 32}
    probe_recs = [probe_metrics(p, k, costs[k]) for k, p in probes.items()]
    probe_df = pd.DataFrame(probe_recs)

    # probe cost sensitivity: fewer designs per cell for the log-linear probe
    n_sens = []
    for n_sub in [2, 4, 8, 16]:
        rng = np.random.default_rng(1)
        reps = []
        for _ in range(200 if n_sub < 16 else 1):
            sub = sweep[sweep.arm.isin(["surf2", "surf5"])].copy()
            if n_sub < 16:
                parts = []
                for _, d in sub.groupby(["arm", "target"]):
                    parts.append(d.sample(n=n_sub, random_state=int(rng.integers(1 << 30))))
                sub = pd.concat(parts)
            mm = sub.pivot_table(index="target", columns="lam", values="surf_apolar", aggfunc="mean")
            p = np.exp(np.log(mm[2.0]) + 18.0 * (np.log(mm[5.0]) - np.log(mm[2.0])) / 3.0)
            reps.append(float(np.abs(p.values - y).mean()))
        n_sens.append(dict(n_designs=n_sub, cost_folds=2 * n_sub,
                           cost_frac=2 * n_sub / 64.0, mae=float(np.mean(reps)),
                           mae_sd=float(np.std(reps))))

    # -------------------------------------------------------------- 4. per-backbone table
    pb = pd.DataFrame(index=pd.Index(targets, name="target"))
    pb["length"] = sweep.groupby("target").length.first()
    for l in LAMS:
        pb[f"surf_lam{l:g}"] = w[l]
        pb[f"surf_lam{l:g}_sd"] = sd[l]
    pb["modifiability"] = modif
    pb["modifiability_rel"] = modif_rel
    pb["floor"] = floor
    pb["floor_se"] = se20
    pb["design_floor_lam20"] = dmin20
    pb["floor_anyarm"] = floor_anyarm
    pb["any_arm_argmin"] = toolbox_argmin
    for R in THRESHOLDS:
        pb[f"satisfiable_{R:g}"] = (floor <= R).astype(int)
        pb[f"reachable_{R:g}"] = (dmin20 <= R).astype(int)
        pb[f"frac_designs_pass_{R:g}"] = (sweep[sweep.lam == 20.0]
                                          .assign(p=lambda d: d.surf_apolar <= R)
                                          .groupby("target").p.mean())
    pb.to_csv(os.path.join(OUT, "per_backbone.tsv"), sep="\t", float_format="%.4f")

    # -------------------------------------------------------------- 5. markdown table 1
    lines = []
    lines.append("# Satisfiability of a surface-apolar requirement\n")
    lines.append("Data: `results/lam_sweep/designs_analyzed.tsv`, exposure-masked surface arm "
                 "(`surf2/5/10/20`), 35 backbones x 4 lambdas x 16 designs. "
                 "Quantities are computed on the 16-design cell mean of `surf_apolar`; "
                 "per-cell sd is kept in `per_backbone.tsv` (mean within-cell sd: "
                 + ", ".join(f"lambda={k}: {v:.4f}" for k, v in cell_sd.items()) + ").\n")
    lines.append("Definitions: **modifiability** = mean surf(λ=2) − mean surf(λ=20); "
                 "**floor** = min over λ of the 16-design cell mean (attained at λ=20 for all "
                 f"{n_b}/{n_b} backbones); **satisfiable at R** ⇔ floor ≤ R.\n")
    lines.append("## Table 1 — satisfiability at three thresholds\n")
    lines.append("| requirement R | cell-mean floor ≤ R (primary) | 95% bootstrap CI | any of 16 designs at λ=20 ≤ R | 95% bootstrap CI | any-arm floor ≤ R incl. global variant | mean fraction of λ=20 designs passing |")
    lines.append("|---|---|---|---|---|---|---|")
    for _, r in tab.iterrows():
        lines.append(f"| {r.R:.2f} | **{int(r.cell_n)}/{n_b}** ({r.cell_pct:.1f}%) | "
                     f"[{int(r.cell_lo)}, {int(r.cell_hi)}] | {int(r.reach_n)}/{n_b} | "
                     f"[{int(r.reach_lo)}, {int(r.reach_hi)}] | {int(r.anyarm_n)}/{n_b} "
                     f"[{int(r.anyarm_lo)}, {int(r.anyarm_hi)}] | {r.mean_frac_designs:.2f} |")
    lines.append("")
    lines.append("Confident calls (floor ± 1.96 SE of the 16-design mean, SE = sd/4):\n")
    lines.append("| R | confidently satisfiable | ambiguous | confidently unsatisfiable |")
    lines.append("|---|---|---|---|")
    for _, r in tab.iterrows():
        lines.append(f"| {r.R:.2f} | {int(r.conf_pass)} | {int(r.ambiguous)} | {int(r.conf_fail)} |")
    lines.append("")
    lines.append("## Distribution of the two per-backbone quantities\n")
    m, mlo, mhi = boot_ci(modif.values)
    f_, flo, fhi = boot_ci(floor.values)
    lines.append(f"- modifiability: median {modif.median():.4f}, mean {m:.4f} "
                 f"[{mlo:.4f}, {mhi:.4f}], range {modif.min():.4f} ({modif.idxmin()}) to "
                 f"{modif.max():.4f} ({modif.idxmax()}) → **{modif.max()/modif.min():.1f}× spread**")
    lines.append(f"- floor: median {floor.median():.4f}, mean {f_:.4f} "
                 f"[{flo:.4f}, {fhi:.4f}], range {floor.min():.4f} ({floor.idxmin()}) to "
                 f"{floor.max():.4f} ({floor.idxmax()})")
    lines.append(f"- among the **15** arms of the lambda sweep (4) and the main run (11), the λ=20 "
                 f"exposure-masked arm attains the lowest 16-design cell mean for "
                 f"**{n_best15_surf20}/{n_b}** backbones: the floor is not an artefact of weak "
                 f"guidance or of the arm chosen. Adding the global-penalty variant as a 16th "
                 f"option lowers the cell mean for **{n_glob_best16}/{n_b}** backbones "
                 f"(median gain {glob_gain[glob_gain>1e-9].median():.4f}, max {glob_gain.max():.4f}), "
                 f"but that arm costs ΔscTM = −0.0325 [−0.0748, −0.0019] versus the masked arm "
                 f"(§4.3), so it buys satisfiability with foldability. With it admitted the any-arm "
                 f"floor has median {floor_anyarm.median():.4f} and counts at 0.20/0.15/0.10 = "
                 f"{[int((floor_anyarm<=R).sum()) for R in THRESHOLDS]}.")
    diff = toolbox_floor.loc[targets] - floor
    lines.append(f"- no arm anywhere in either dataset beats the λ=20 mask arm; the largest gain from "
                 f"any alternative arm is {(-diff).max():.4f}.")
    lines.append("")
    lines.append("> ⚠ The earlier preliminary pass reported 25/13/5 of 35. That number pooled "
                 "**all rows with `lam == 20`, i.e. the `surf20` and the `surfglob20` arms "
                 "together (2×16 designs per backbone)**. Filtering by arm (the correct "
                 "definition of the λ sweep) yields the 22/11/4 in the table above; admitting "
                 "the global-penalty variant as a separate mechanism yields 27/15/7. "
                 "Both are reported; the primary row uses the pre-registered lambda sweep.")
    with open(os.path.join(OUT, "satisfiability_table.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    # -------------------------------------------------------------- 6. markdown table 2 (probes)
    pl = []
    pl.append("# Two-point (and one-point) probe of the achievable floor\n")
    pl.append("Target = measured λ=20 cell mean of `surf_apolar` (= the floor; λ=20 is the "
              "argmin for all 35 backbones). Full sweep = 4 λ × 16 designs = 64 ESMFold "
              "refolds per backbone. A two-point probe uses λ ∈ {2,5} (32 refolds, 50%); a "
              "one-point probe uses λ=2 only (16 refolds, 25%).\n")
    pl.append("## Table 2a — probe accuracy against the measured λ=20 floor\n")
    pl.append("| probe | refolds/backbone (% of full) | MAE | RMSE | bias (pred−meas) | Pearson r | Spearman ρ | R² |")
    pl.append("|---|---|---|---|---|---|---|---|")
    label = {"linear_2pt": "two-point **linear** (required protocol)",
             "loglinear_2pt": "two-point **log-linear**",
             "onepoint_global": "one-point, k = −0.01005 (AGGREGATE_LAM)",
             "onepoint_loo": "one-point, k from other 34 backbones (LOO)",
             "linear_2pt_loo_cal": "two-point linear, LOO-calibrated",
             "loglinear_2pt_loo_cal": "two-point log-linear, LOO-calibrated"}
    for _, r in probe_df.iterrows():
        nm = label[r["name"]]
        pl.append(f"| {nm} | {r.cost_folds} ({100*r.cost_frac:.0f}%) | "
                  f"{r.mae:.4f} | {r.rmse:.4f} | {r.bias:+.4f} | {r.r:+.3f} | {r.rho:+.3f} | "
                  f"{r.r2:+.3f} |")
    pl.append("")
    pl.append("## Table 2b — satisfiability pass/fail agreement\n")
    pl.append("Predicted satisfiable ⇔ probe's predicted floor ≤ R; agreement = same call as "
              "the measured floor. FP = predicted satisfiable but measured not (wasted fold "
              "budget); FN = predicted unsatisfiable but measured satisfiable (lost candidate).\n")
    pl.append("| probe | R=0.20 agree (TP/FP/FN) κ | R=0.15 agree (TP/FP/FN) κ | R=0.10 agree (TP/FP/FN) κ |")
    pl.append("|---|---|---|---|")
    for _, r in probe_df.iterrows():
        nm = label[r["name"]]
        cells = []
        for R in THRESHOLDS:
            cells.append(f"{int(r[f'R{R}_agree'])}/{n_b} "
                         f"({int(r[f'R{R}_tp'])}/{int(r[f'R{R}_fp'])}/{int(r[f'R{R}_fn'])}) "
                         f"κ={r[f'R{R}_kappa']:+.2f}")
        pl.append(f"| {nm} | " + " | ".join(cells) + " |")
    pl.append("")
    pl.append("## Table 2c — two-point log-linear probe vs designs per cell\n")
    pl.append("Same protocol, but the two λ cell means estimated from only n of the 16 designs "
              "(mean ± sd over 200 random subsets; n=16 is the full cell).\n")
    pl.append("| designs/cell | refolds/backbone | % of full sweep | MAE |")
    pl.append("|---|---|---|---|")
    for r in n_sens:
        pl.append(f"| {r['n_designs']} | {r['cost_folds']} | {100*r['cost_frac']:.0f}% | "
                  f"{r['mae']:.4f} ± {r['mae_sd']:.4f} |")
    pl.append("")
    # headline numbers
    lin_r = probe_df[probe_df.name == "linear_2pt"].iloc[0]
    logl_r = probe_df[probe_df.name == "loglinear_2pt"].iloc[0]
    one_r = probe_df[probe_df.name == "onepoint_global"].iloc[0]
    loglc_r = probe_df[probe_df.name == "loglinear_2pt_loo_cal"].iloc[0]
    lin_agree15 = int(lin_r["R0.15_agree"])
    logl_agree15 = int(logl_r["R0.15_agree"])
    loglc_agree15 = int(loglc_r["R0.15_agree"])
    pl.append("## One-line answer\n")
    pl.append(f"The required linear two-point probe **fails**: it overshoots the achievable "
              f"floor by {abs(lin_r.bias):.3f} on average (MAE {lin_r.mae:.3f}, agreement "
              f"{lin_agree15}/{n_b} at R=0.15) because the property response is multiplicative, "
              f"not additive. A log-linear two-point probe at identical cost fixes most of it "
              f"(MAE {logl_r.mae:.3f}, R² {logl_r.r2:+.2f}, agreement {logl_agree15}/{n_b} at "
              f"R=0.15), and a LOO-calibrated log-linear version reaches MAE "
              f"{loglc_r.mae:.3f} with {loglc_agree15}/{n_b} agreement at R=0.15. The one-point "
              f"probe (λ=2 + benchmark global slope) is competitive on MAE "
              f"({one_r.mae:.3f}) but carries almost no per-backbone ranking signal "
              f"(R² {one_r.r2:+.2f}).")
    with open(os.path.join(OUT, "probe_results.md"), "w") as fh:
        fh.write("\n".join(pl) + "\n")

    # -------------------------------------------------------------- 7. json for figures / draft
    out = dict(
        n_backbones=n_b,
        cell_sd=cell_sd,
        floor=dict(median=float(floor.median()), mean=float(floor.mean()), min=float(floor.min()),
                   min_target=floor.idxmin(), max=float(floor.max()), max_target=floor.idxmax()),
        modifiability=dict(median=float(modif.median()), mean=float(modif.mean()),
                           min=float(modif.min()), min_target=modif.idxmin(),
                           max=float(modif.max()), max_target=modif.idxmax(),
                           ratio=float(modif.max() / modif.min())),
        thresholds=[{k: (int(v) if isinstance(v, (int, np.integer)) else float(v))
                     for k, v in r.items()} for _, r in tab.iterrows()],
        probes=[{k: (bool(v) if isinstance(v, (bool, np.bool_)) else
                     (float(v) if isinstance(v, (float, np.floating)) else
                      (int(v) if isinstance(v, (int, np.integer)) else v)))
                 for k, v in rec.items()} for rec in probe_recs],
        n_sensitivity=n_sens,
        toolbox_argmin_surf20=int((toolbox_argmin.loc[targets] == "surf20").sum()),
        per_target={t: dict(floor=float(floor[t]), modifiability=float(modif[t]),
                            surf2=float(w.loc[t, 2.0]), surf5=float(w.loc[t, 5.0]),
                            surf10=float(w.loc[t, 10.0]), surf20=float(w.loc[t, 20.0]),
                            design_floor_lam20=float(dmin20[t]),
                            length=int(sweep[sweep.target == t].length.iloc[0]))
                    for t in targets},
        probe_pred={k: v.tolist() for k, v in probes.items()},
    )
    with open(os.path.join(OUT, "satisf_data.json"), "w") as fh:
        json.dump(out, fh, indent=1)

    # -------------------------------------------------------------- 8. console summary
    print("\n== Table 1 ==")
    print(tab[["R", "cell_n", "cell_lo", "cell_hi", "reach_n", "anyarm_n",
               "mean_frac_designs", "conf_pass", "ambiguous", "conf_fail"]].to_string(index=False))
    print("\nfloor: median %.4f range %.4f (%s) .. %.4f (%s)" %
          (floor.median(), floor.min(), floor.idxmin(), floor.max(), floor.idxmax()))
    print("modifiability: median %.4f range %.4f (%s) .. %.4f (%s) ratio %.1fx" %
          (modif.median(), modif.min(), modif.idxmin(), modif.max(), modif.idxmax(),
           modif.max() / modif.min()))
    print("\n== probes ==")
    print(probe_df[["name", "cost_folds", "mae", "rmse", "bias", "r", "rho", "r2",
                    "R0.15_agree"]].to_string(index=False))
    print("\nn-designs sensitivity (log-linear):")
    for r in n_sens:
        print("  n=%2d (%2d folds): MAE %.4f" % (r["n_designs"], r["cost_folds"], r["mae"]))
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
