#!/usr/bin/env python3
"""satisf_plot: headline figure for the satisfiability section.

Four panels:
  (a) modifiability vs achievable floor per backbone; threshold lines at 0.20/0.15/0.10;
      shows the 6x spread in modifiability and the floor ordering.
  (b) two-point probe: predicted vs measured lambda=20 floor, raw linear (required
      protocol) and log-linear variant; identity line; MAE annotated.
  (c) structure-only ridge: leave-one-out predicted vs measured floor; identity line;
      LOO R2 annotated.
  (d) satisfiability counts at the three thresholds under the three definitions
      (cell-mean floor, any-design reachability, any-arm floor), 95% bootstrap CIs.

Inputs: results/satisf/{satisf_data.json, regressions.json, per_backbone.tsv}
Output: figs/satisfiability.png
Usage:  /Users/zhangyinghan/miniconda3/bin/python3 satisf_plot.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SAT = os.path.join(HERE, "results", "satisf")
FIG = os.path.join(HERE, "figs", "satisfiability.png")

C_PASS = "#1b7837"     # green
C_FAIL = "#999999"     # grey
C_ACC = "#2166ac"      # blue
C_WARN = "#b2182b"     # red
C_ALT = "#8c510a"      # brown


def main():
    data = json.load(open(os.path.join(SAT, "satisf_data.json")))
    reg = json.load(open(os.path.join(SAT, "regressions.json")))
    pb = pd.read_csv(os.path.join(SAT, "per_backbone.tsv"), sep="\t", index_col=0)
    targets = list(pb.index)
    floor = pb["floor"].values
    modif = pb["modifiability"].values
    thr = [r["R"] for r in data["thresholds"]]

    fig, ax = plt.subplots(2, 2, figsize=(11.0, 8.6))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.94, bottom=0.075, wspace=0.27, hspace=0.32)

    # ---------------------------------------------------------------- (a) spread + floors
    a = ax[0, 0]
    pass15 = floor <= 0.15
    a.scatter(modif[~pass15], floor[~pass15], s=34, c=C_FAIL, edgecolor="white",
              linewidth=0.5, label="floor > 0.15", zorder=3)
    a.scatter(modif[pass15], floor[pass15], s=34, c=C_PASS, edgecolor="white",
              linewidth=0.5, label="floor ≤ 0.15", zorder=4)
    for R, st in zip([0.20, 0.15, 0.10], [":", "--", "-"]):
        a.axhline(R, color="0.35", lw=0.9, ls=st, zorder=1)
        a.text(a.get_xlim()[1] if False else 0.395, R + 0.004, f"R = {R:.2f}", fontsize=7.2,
               color="0.3", ha="right")
    for t in ["2LZM", "3PGK", "1BDD", "1FKB", "1RUN"]:
        i = targets.index(t)
        a.annotate(t, (modif[i], floor[i]), fontsize=7.0, xytext=(3, 3),
                   textcoords="offset points", color="0.2")
    a.set_xlabel("modifiability  = surf(λ=2) − surf(λ=20)  (16-design mean)")
    a.set_ylabel("floor = min over λ of surf  (achievable property)")
    a.set_title(f"(a) {data['modifiability']['ratio']:.1f}× spread in modifiability; "
                f"floor spans {floor.min():.2f}–{floor.max():.2f}", fontsize=9.5)
    a.legend(fontsize=7.5, loc="upper left", frameon=False)
    a.grid(alpha=0.18, lw=0.5)

    # ---------------------------------------------------------------- (b) probe
    b = ax[0, 1]
    y = floor  # aligned with targets from per_backbone.tsv
    lin = np.array(data["probe_pred"]["linear_2pt"])
    logl = np.array(data["probe_pred"]["loglinear_2pt"])
    lp = next(r for r in data["probes"] if r["name"] == "linear_2pt")
    llp = next(r for r in data["probes"] if r["name"] == "loglinear_2pt")
    lo, hi = 0.0, 0.34
    b.plot([lo, hi], [lo, hi], color="0.4", lw=0.8, ls="--", zorder=1, label="identity")
    b.scatter(y, lin, s=26, c=C_WARN, marker="^", alpha=0.85, edgecolor="white",
              linewidth=0.4, label=f"linear probe (MAE {lp['mae']:.3f})", zorder=3)
    b.scatter(y, logl, s=26, c=C_ACC, marker="o", alpha=0.85, edgecolor="white",
              linewidth=0.4, label=f"log-linear probe (MAE {llp['mae']:.3f})", zorder=4)
    b.set_xlim(lo, hi)
    b.set_ylim(lo - 0.02, hi + 0.02)
    b.set_xlabel("measured λ=20 floor")
    b.set_ylabel("probe prediction of the floor")
    b.set_title("(b) two-point probe (λ=2,5 → λ=20), 32/64 refolds", fontsize=9.5)
    b.legend(fontsize=7.2, loc="upper left", frameon=False)
    b.grid(alpha=0.18, lw=0.5)

    # ---------------------------------------------------------------- (c) structure LOO
    c = ax[1, 0]
    pred9 = np.array(reg["models"]["STRUCT9"]["pred"])
    r9 = reg["models"]["STRUCT9"]
    r6 = reg["models"]["STRUCT6"]
    c.plot([lo, hi], [lo, hi], color="0.4", lw=0.8, ls="--", zorder=1)
    c.scatter(y, pred9, s=30, c="#5e3c99", alpha=0.9, edgecolor="white", linewidth=0.4,
              zorder=3, label=f"STRUCT9 ridge (LOO R² {r9['r2']:.2f})")
    c.set_xlim(lo, hi)
    c.set_ylim(lo, hi)
    c.set_xlabel("measured floor")
    c.set_ylabel("structure-only LOO prediction")
    c.set_title(f"(c) structure-only predictor: geometry R² {r6['r2']:.2f}, "
                f"+ native chemistry R² {r9['r2']:.2f}", fontsize=9.5)
    c.legend(fontsize=7.5, loc="upper left", frameon=False)
    c.grid(alpha=0.18, lw=0.5)
    # annotate the largest residual outliers
    resid = np.abs(pred9 - y)
    for i in np.argsort(-resid)[:3]:
        c.annotate(targets[i], (y[i], pred9[i]), fontsize=7.0, xytext=(4, -8),
                   textcoords="offset points", color="0.25")

    # ---------------------------------------------------------------- (d) counts
    d = ax[1, 1]
    x = np.arange(len(thr))
    w = 0.27
    series = [
        ("cell-mean floor (primary)", [r["cell_n"] for r in data["thresholds"]],
         [r["cell_lo"] for r in data["thresholds"]], [r["cell_hi"] for r in data["thresholds"]], C_ACC),
        ("any of 16 designs at λ=20", [r["reach_n"] for r in data["thresholds"]],
         [r["reach_lo"] for r in data["thresholds"]], [r["reach_hi"] for r in data["thresholds"]], C_PASS),
        ("any arm incl. global variant", [r["anyarm_n"] for r in data["thresholds"]],
         [r["anyarm_lo"] for r in data["thresholds"]], [r["anyarm_hi"] for r in data["thresholds"]], C_ALT),
    ]
    n_b = data["n_backbones"]
    for k, (lab, vals, los, his, col) in enumerate(series):
        vals = np.array(vals, float)
        err = np.vstack([vals - np.array(los, float), np.array(his, float) - vals])
        d.bar(x + (k - 1) * w, vals, w, color=col, alpha=0.9, label=lab, zorder=3)
        d.errorbar(x + (k - 1) * w, vals, yerr=err, fmt="none", ecolor="0.25",
                   elinewidth=0.9, capsize=2.5, zorder=4)
        for xi, v in zip(x + (k - 1) * w, vals):
            d.text(xi, v + 0.6, f"{int(v)}", ha="center", va="bottom", fontsize=7.2, color="0.15")
    d.set_xticks(x)
    d.set_xticklabels([f"R = {R:.2f}" for R in thr])
    d.set_ylabel(f"backbones satisfying the requirement (of {n_b})")
    d.set_ylim(0, n_b + 3)
    d.set_title("(d) satisfiability counts, 95% bootstrap CI", fontsize=9.5)
    d.legend(fontsize=7.0, frameon=False, loc="upper right")
    d.grid(alpha=0.18, lw=0.5, axis="y")
    d.axhline(n_b, color="0.6", lw=0.6, ls=":")

    fig.suptitle("Property satisfiability: how far can a backbone move, and can the floor "
                 "be predicted?", fontsize=11.5, y=0.985)
    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    fig.savefig(FIG, dpi=220)
    print("wrote", FIG)


if __name__ == "__main__":
    main()
