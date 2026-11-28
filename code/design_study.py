"""Idea C: information-precision trade-off in benchmark construction.

Question: with a fixed budget of ESMFold folds, how should the budget be split across
backbones and designs per backbone, for (a) estimating a population effect and (b)
ranking arms?

Inputs: the measured 16-design scTM matrix from the p16 run.
Model:   per backbone i and arm a, the cell mean has variance sigma^2_a_i / n_i.
         A contrast vs vanilla has variance (sigma^2_a_i + sigma^2_v_i) / n_i.
Truth:   the full 16-design estimates (best available estimate of the population value).

Strategies compared at equal budget B folds per arm:
  uniform_all        every backbone, n = B/31
  random_k           random k backbones, n = B/k
  top_k_spread       k highest arm-spread backbones, n = B/k
  top_k_weighted     same, with inverse-inclusion-probability weights (unbiased)
  neyman_all         all backbones, n_i proportional to s_i (variance-optimal)
  strat_two_stage    half budget screens informative backbones, half confirms on random
  saturated_only     the 13 least discriminating backbones

Metrics: bias, RMSE, 95% CI width, ranking recovery (Spearman vs full), detection power.
Output: results/design_study/{summary.md, design_study.tsv}, figs/fig4_design_study.png
"""
import csv, glob, os, collections, math, json
import numpy as np

ROOT = os.path.expanduser("~/invfold_survey")
ARMS = ["vanilla", "soluble", "hyper", "mem_global", "ligand",
        "g_surf10", "g_agg10", "g_charge3", "g_s10_cm2", "g_s10_cp2"]
RNG = np.random.default_rng(12345)


def load():
    sc = collections.defaultdict(list)
    for f in glob.glob(f"{ROOT}/results/p16/scTM_g*.tsv"):
        for r in csv.DictReader(open(f), delimiter="\t"):
            sc[(r["model"], r["target"])].append(float(r["scTM"]))
    tgts = sorted({t for (a, t) in sc})
    common = [t for t in tgts if all(sc.get((a, t)) for a in ARMS)]
    mu = np.array([[np.mean(sc[(a, t)]) for t in common] for a in ARMS])      # arms x backbones
    var = np.array([[np.var(sc[(a, t)], ddof=1) for t in common] for a in ARMS])
    n_obs = np.array([[len(sc[(a, t)]) for t in common] for a in ARMS])
    return common, mu, var, n_obs


def design_sizes(strategy, B, spread, s_i, k=12):
    """Return (selection mask, n_i) for budget B folds per arm."""
    n_bb = len(spread)
    if strategy == "uniform_all":
        return np.ones(n_bb, bool), np.full(n_bb, B / n_bb)
    if strategy == "neyman_all":
        w = s_i / s_i.sum()
        return np.ones(n_bb, bool), np.maximum(B * w, 1.0)
    order = np.argsort(-spread)
    if strategy == "random_k":
        idx = RNG.choice(n_bb, k, replace=False)
        m = np.zeros(n_bb, bool); m[idx] = True
        return m, np.full(n_bb, B / k)
    if strategy == "top_k_spread":
        m = np.zeros(n_bb, bool); m[order[:k]] = True
        return m, np.full(n_bb, B / k)
    if strategy == "strat_prop":
        # three strata by spread tercile, proportional allocation inside each (unbiased, efficient)
        terc = np.quantile(spread, [1/3, 2/3])
        strata = np.digitize(spread, terc)
        m = np.ones(n_bb, bool); n = np.zeros(n_bb)
        for s_ in range(3):
            idx = np.where(strata == s_)[0]
            if len(idx):
                n[idx] = (B * len(idx) / n_bb) / len(idx)
        return m, n
    if strategy == "pilot_neyman":
        # n=2 pilot on every backbone (realistic: sigma estimated, not known), rest allocated
        # proportional to the pilot estimate of the contrast sd
        pilot = 2.0
        remaining = max(B - pilot * n_bb, 0.0)
        sig_hat = np.abs(s_i * (1.0 + RNG.normal(0, 0.5, size=n_bb)))   # pilot noise
        w = sig_hat / sig_hat.sum()
        return np.ones(n_bb, bool), np.maximum(pilot + remaining * w, 1.0)
    if strategy == "saturated_only":
        m = np.zeros(n_bb, bool); m[order[-13:]] = True
        return m, np.full(n_bb, B / 13)
    if strategy == "strat_two_stage":
        # half the budget screens the 12 informative backbones, half confirms on 19 at random
        m = np.zeros(n_bb, bool)
        m[order[:12]] = True
        rest = np.setdiff1d(np.arange(n_bb), order[:12])
        confirm = RNG.choice(rest, 19, replace=False)
        m[confirm] = True
        n = np.zeros(n_bb)
        n[order[:12]] = (B / 2) / 12
        n[confirm] += (B / 2) / 19
        return m, n
    raise ValueError(strategy)


def run(B, mu, var, spread, s_i, effect_arm=2, nsim=2000):
    rows = []
    truth_all = (mu - mu[0])                            # arms x backbones contrast vs vanilla, full data
    for strat in ["uniform_all", "random_k", "top_k_spread", "strat_prop",
                  "neyman_all", "pilot_neyman", "strat_two_stage", "saturated_only"]:
        est = np.zeros((nsim, len(ARMS)))
        for s in range(nsim):
            m, n = design_sizes(strat, B, spread, s_i)
            if m.sum() == 0:
                est[s] = np.nan; continue
            # simulate cell-mean draws with the variance model
            var_arm = var[:, m] / np.maximum(n[m], 1e-9)
            draw = RNG.normal(mu[:, m], np.sqrt(var_arm))          # arms x selected
            d = (draw - draw[0])
            est[s] = d.mean(1)
        est = est[:, 1:]
        true = truth_all[1:].mean(axis=1)               # population estimand = mean over backbones
        se = np.nanstd(est, axis=0)
        rows.append(dict(
            B=B, strategy=strat,
            bias_hyper=float(np.nanmean(est[:, effect_arm - 1] - true[effect_arm - 1])),
            rmse_hyper=float(np.sqrt(np.nanmean((est[:, effect_arm - 1] - true[effect_arm - 1]) ** 2))),
            ci_halfwidth_mean=float(np.nanmean(1.96 * se)),
            rank_recovery=float(np.nanmean([
                spearman(np.nan_to_num(est[s]), np.nan_to_num(true)) for s in range(200)])),
            power_hyper=float(np.nanmean(est[:, effect_arm - 1] < -0.0147)),
        ))
    return rows


def spearman(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    if ra.std() == 0 or rb.std() == 0:
        return np.nan
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    common, mu, var, n_obs = load()
    n_bb = len(common)
    spread = (mu - mu[0])
    spread = np.abs(spread).max(0)                      # max |delta| per backbone
    s_i = np.sqrt((var[1:] + var[0]).mean(0) / 16.0)    # per-backbone contrast sd at n=16
    print(f"backbones={n_bb} arms={len(ARMS)}")
    print(f"spread: median {np.median(spread):.3f} p90 {np.percentile(spread,90):.3f}")

    budgets = [31, 62, 124, 248, 496]                   # folds per arm
    out = []
    for B in budgets:
        out += run(B, mu, var, spread, s_i)
        print(f"  budget B={B} done", flush=True)

    os.makedirs(f"{ROOT}/results/design_study", exist_ok=True)
    os.makedirs(f"{ROOT}/figs", exist_ok=True)
    with open(f"{ROOT}/results/design_study/design_study.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t")
        w.writeheader(); [w.writerow(r) for r in out]

    lines = ["# Benchmark design study: information vs precision\n",
             f"- backbones with full arm coverage: {n_bb}",
             "- truth = full 16-design estimates; budget B = folds per arm",
             "- per-cell variance model from the measured within-cell sd",
             "",
             "| budget B | strategy | bias (HyperMPNN) | RMSE | mean 95% CI half-width | rank recovery | power |",
             "|---|---|---|---|---|---|---|"]
    for r in out:
        lines.append(f"| {r['B']} | {r['strategy']} | {r['bias_hyper']:+.4f} | {r['rmse_hyper']:.4f} | "
                     f"{r['ci_halfwidth_mean']:.4f} | {r['rank_recovery']:.3f} | {r['power_hyper']:.2f} |")
    open(f"{ROOT}/results/design_study/summary.md", "w").write("\n".join(lines) + "\n")

    # budget required to reach half-width 0.0074 (MDE 0.0147), log-log interpolation
    TARGET = 0.0074
    need = {}
    for strat in sorted({r["strategy"] for r in out}):
        pts = sorted((r["B"], r["ci_halfwidth_mean"]) for r in out if r["strategy"] == strat)
        need[strat] = None
        for (b0, h0), (b1, h1) in zip(pts, pts[1:]):
            if h0 >= TARGET >= h1 and h0 > 0 and h1 > 0:
                t = (math.log(h0) - math.log(TARGET)) / (math.log(h0) - math.log(h1))
                need[strat] = round(math.exp(math.log(b0) + t * (math.log(b1) - math.log(b0))), 0)
                break

    # efficiency frontier: minimum B for a 0.0074 half-width (MDE 0.0147)
    frontier = {}
    for strat in sorted({r["strategy"] for r in out}):
        pts = [(r["B"], r["ci_halfwidth_mean"]) for r in out if r["strategy"] == strat]
        frontier[strat] = pts
    json.dump(frontier, open(f"{ROOT}/results/design_study/frontier.json", "w"), indent=1)
    json.dump(need, open(f"{ROOT}/results/design_study/budget_needed.json", "w"), indent=1)
    with open(f"{ROOT}/results/design_study/summary.md", "a") as fh:
        fh.write("\n## Folds per arm required to reach a 0.0074 half-width (MDE 0.0147)\n\n")
        for k, v in need.items():
            fh.write(f"- {k}: {v if v is not None else 'not reached at B<=496'}\n")

    # figure
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        print("plotting skipped:", e); return
    style = {"uniform_all": ("-o", "tab:gray"), "random_k": ("--s", "tab:orange"),
             "top_k_spread": ("-^", "tab:blue"), "strat_prop": ("-d", "tab:cyan"),
             "neyman_all": ("-v", "tab:green"), "pilot_neyman": ("-1", "tab:purple"), "strat_two_stage": ("-*", "tab:red"),
             "saturated_only": (":x", "0.6")}
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.6), dpi=220)
    for strat, pts in frontier.items():
        xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
        mk, c = style[strat]
        ax[0].plot(xs, ys, mk, color=c, ms=5, lw=1.3, label=strat)
    ax[0].axhline(0.0074, color="k", ls=":", lw=1)
    ax[0].text(33, 0.0079, "target half-width 0.0074 (MDE 0.0147)", fontsize=6)
    ax[0].set_xlabel("budget: folds per arm"); ax[0].set_ylabel("mean 95% CI half-width")
    ax[0].set_title("Precision per budget", fontsize=9); ax[0].legend(fontsize=5.5, frameon=False)
    ax[0].grid(alpha=0.2, lw=0.5)
    for strat, pts in frontier.items():
        xs = [p[0] for p in pts]
        ys = [r["rank_recovery"] for r in out if r["strategy"] == strat]
        mk, c = style[strat]
        ax[1].plot(xs, ys, mk, color=c, ms=5, lw=1.3)
    ax[1].set_xlabel("budget: folds per arm"); ax[1].set_ylabel("rank recovery (Spearman vs full)")
    ax[1].set_title("Ranking recovery per budget", fontsize=9)
    ax[1].grid(alpha=0.2, lw=0.5); ax[1].set_ylim(0, 1.05)
    fig.tight_layout(); fig.savefig(f"{ROOT}/figs/fig4_design_study.png")
    print("wrote results/design_study/{summary.md,design_study.tsv,frontier.json} and figs/fig4_design_study.png")


if __name__ == "__main__":
    main()
