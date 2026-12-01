"""Restyled paper-A figures in the figures4papers house style.

Regenerates the four figures used by the manuscript (body Figure 1 and Appendix Figures B.1-B.3)
from the archived result tables, exporting 300-dpi PNG previews and vector PDFs.

Run: /Users/zhangyinghan/miniconda3/bin/python3 paper/figs/make_figures_figstyle.py
"""
import glob
import json
import os
import statistics as st
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

SKILL = "/Users/zhangyinghan/.dsh/skills/scientific-figure-making/scripts"
sys.path.insert(0, SKILL)
from figstyle import PALETTE, FigureStyle, apply_publication_style, create_subplots  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
P = PALETTE
apply_publication_style(FigureStyle(font_size=8.5, axes_linewidth=1.6))


def style_axes(ax, grid=False):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(width=1.2, length=3)
    if grid:
        ax.grid(alpha=0.25, linewidth=0.6, zorder=0)


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"{stem}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote", stem + ".{png,pdf}")


# ── shared data loading ────────────────────────────────────────────────────
def load_p16():
    rows = [r for r in (line.rstrip("\n").split("\t") for line in
                        open(os.path.join(ROOT, "results/p16/designs_analyzed.tsv")))]
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[1:]]


ARMS = ["soluble", "hyper", "mem_global", "ligand", "g_surf10", "g_agg10",
        "g_charge3", "g_s10_cm2", "g_s10_cp2"]


def _m(vals):
    vals = [v for v in vals if v is not None]
    return st.mean(vals) if vals else None


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def paired_p16():
    """Per-backbone means for the complete-case backbones; returns dict arm -> data."""
    import collections
    rows = load_p16()
    props = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        props[r["arm"]].setdefault(r["target"], []).append(r)
    sc = collections.defaultdict(lambda: collections.defaultdict(list))
    for f in glob.glob(os.path.join(ROOT, "results/p16/scTM_*.tsv")):
        for line in open(f).read().splitlines()[1:]:
            model, target, idx, v = line.split("\t")
            sc[model][target].append(float(v))
    arms = ["vanilla"] + ARMS
    cand = sorted(sc["vanilla"])
    out = {}
    for a in arms:
        d = {"scTM": {}, "surf": {}, "charge": {}, "agg": {}}
        for t in cand:
            if t not in sc[a]:
                continue
            d["scTM"][t] = st.mean(sc[a][t])
            for key, col in (("surf", "surf_apolar"), ("charge", "charge74"), ("agg", "agg5frac")):
                vals = [_f(x[col]) for x in props[a][t]]
                m = _m(vals)
                if m is not None:
                    d[key][t] = m
        out[a] = d
    bbs = [t for t in cand if all(t in out[x]["scTM"] and t in out[x]["surf"]
                                  and t in out[x]["charge"] and t in out[x]["agg"]
                                  for x in arms)]
    out["_bbs"] = bbs
    return out


def boot(d, n=4000, seed=0):
    d = np.asarray(d, float)
    rng = np.random.default_rng(seed)
    bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)])
    return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5)


# ── body Figure 1 ──────────────────────────────────────────────────────────
def fig_property_vs_sctm():
    D = paired_p16()
    bbs = D["_bbs"]
    van = D["vanilla"]
    fig, ax = plt.subplots(figsize=(4.35, 3.2))
    ax.axhspan(-0.009, 0.009, color=P["neutral"], alpha=0.45, zorder=0, lw=0)
    ax.axhline(0, color="#555555", lw=0.8, ls=(0, (4, 3)), zorder=1)
    offsets = {"soluble": (-28, -28), "hyper": (12, 0), "mem_global": (-96, 20),
               "ligand": (12, 12), "g_charge3": (10, -20), "g_surf10": (-96, 4),
               "g_agg10": (-84, -24), "g_s10_cm2": (-26, 30), "g_s10_cp2": (-14, -50)}
    for a in ARMS:
        dsurf = [D[a]["surf"][t] - van["surf"][t] for t in bbs]
        dsc = [D[a]["scTM"][t] - van["scTM"][t] for t in bbs]
        m, lo, hi = boot(dsc)
        guided = a.startswith("g_")
        col = P["blue_main"] if guided else P["red_strong"]
        mk = "o" if guided else "s"
        ax.errorbar(np.mean(dsurf) * 100, m, yerr=[[m - lo], [hi - m]], fmt=mk, ms=4.6,
                    color=col, mfc=col if guided else "none", mec=col, capsize=2.0,
                    elinewidth=3.0 if guided else 1.1, lw=0, zorder=3)
        off = offsets[a]
        arrow = dict(arrowstyle="-", color=col, lw=0.5, shrinkA=0, shrinkB=2) \
            if (abs(off[0]) + abs(off[1])) > 34 else None
        ax.annotate(a, (np.mean(dsurf) * 100, m), textcoords="offset points",
                    xytext=off, fontsize=6.0, color=col, arrowprops=arrow)
    ax.annotate("seed floor", (-25.6, 0.034), fontsize=6.0, color="#666666")
    ax.set_xlabel(r"$\Delta$ surface apolar vs ProteinMPNN (pp)")
    ax.annotate("more developable", (-25.8, -0.140), fontsize=6.0, color="#555555")
    ax.set_ylabel(r"$\Delta$scTM vs ProteinMPNN (paired, 95% CI)")
    ax.set_xlim(-27, 6)
    ax.set_ylim(-0.155, 0.055)
    style_axes(ax)
    save(fig, "fig2_property_vs_sctm")


# ── Appendix Figure B.1: 3x3 control plane ─────────────────────────────────
def fig_control_plane():
    rows = [r for r in (line.rstrip("\n").split("\t") for line in
                        open(os.path.join(ROOT, "results/g2d_designs.tsv")))]
    head = rows[0]
    data = [dict(zip(head, r)) for r in rows[1:]]
    import collections
    cells = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in data:
        for k in ("surf_apolar", "charge74"):
            try:
                cells[r["cfg"]][k].append(float(r[k]))
            except ValueError:
                pass
    sc = collections.defaultdict(list)
    for f in glob.glob(os.path.join(ROOT, "results/g2d_scTM_*.tsv")):
        for line in open(f).read().splitlines()[1:]:
            model, target, idx, v = line.split("\t")
            sc[model].append(float(v))
    cmap = LinearSegmentedColormap.from_list("scblue", ["#DCE8F5", P["blue_main"]])
    fig, ax = plt.subplots(figsize=(3.9, 3.1))
    surf_lams = [0, 5, 10]
    chg_lams = [-2, 0, 2]
    colx, rowy = {}, {}
    for c in chg_lams:
        colx[c] = st.mean([st.mean(cells[f"2d_s{s}_c{c}"]["surf_apolar"]) for s in surf_lams])
    for s in surf_lams:
        rowy[s] = st.mean([st.mean(cells[f"2d_s{s}_c{c}"]["charge74"]) for c in chg_lams])
    for s in surf_lams:
        for c in chg_lams:
            cfg = f"2d_s{s}_c{c}"
            x, y = st.mean(cells[cfg]["surf_apolar"]), st.mean(cells[cfg]["charge74"])
            z = st.mean(sc[cfg])
            ax.plot([x], [y], "o", ms=10, mfc=cmap((z - 0.920) / 0.016), mec="#1a1a1a",
                    mew=0.8, zorder=4)
            ax.annotate(f"{z:.3f}\n({s},{c:+d})", (x, y), textcoords="offset points", xytext=(0, -13),
                        ha="center", fontsize=4.9, color="#333333", zorder=5)
    for s in surf_lams:
        ax.plot([st.mean(cells[f"2d_s{s}_c{c}"]["surf_apolar"]) for c in chg_lams],
                [st.mean(cells[f"2d_s{s}_c{c}"]["charge74"]) for c in chg_lams],
                "-", color="#888888", lw=0.8, zorder=2)
    for c in chg_lams:
        ax.plot([st.mean(cells[f"2d_s{s}_c{c}"]["surf_apolar"]) for s in surf_lams],
                [st.mean(cells[f"2d_s{s}_c{c}"]["charge74"]) for s in surf_lams],
                "--", color="#AAAAAA", lw=0.7, zorder=1)
    ax.set_xlabel("surface apolar fraction   (surface $\\lambda$: 0 $\\to$ 10)")
    ax.set_ylabel("net charge   (charge $\\lambda$: $-2$ $\\to$ $+2$)")
    ax.set_xlim(0.246, 0.420)
    ax.set_ylim(-9.2, 9.6)
    style_axes(ax, grid=True)
    save(fig, "fig1_control_plane")


# ── Appendix Figure B.2: design study ──────────────────────────────────────
def fig_design_study():
    rows = [r for r in (line.rstrip("\n").split("\t") for line in
                        open(os.path.join(ROOT, "results/design_study/design_study.tsv")))]
    head = rows[0]
    data = [dict(zip(head, r)) for r in rows[1:]]
    for r in data:
        for k in ("B", "bias_hyper", "rmse_hyper", "ci_halfwidth_mean", "rank_recovery",
                  "power_hyper"):
            r[k] = float(r[k])
    fig, axes = create_subplots(1, 3, figsize=(7.3, 2.6))
    strategies = [
        ("neyman_all", "Neyman (known $\\sigma$)", P["blue_main"], "-", "o"),
        ("pilot_neyman", "pilot Neyman", P["blue_secondary"], "-", "s"),
        ("uniform_all", "uniform", P["neutral"], "-", "d"),
        ("top_k_spread", "top-12 informative", P["red_strong"], "--", "^"),
        ("random_k", "random 12", P["red_2"], "--", "v"),
        ("saturated_only", "saturated-only", P["violet"], ":", "x"),
    ]
    panels = [("ci_halfwidth_mean", "mean 95% CI half-width", "Precision"),
              ("rank_recovery", "rank recovery", "Ranking"),
              ("bias_hyper", "bias of the HyperMPNN effect", "Bias")]
    for ax, (key, ylab, title) in zip(axes, panels):
        for strat, lab, col, ls, mk in strategies:
            pts = sorted([r for r in data if r["strategy"] == strat], key=lambda r: r["B"])
            if not pts:
                continue
            ax.plot([p["B"] for p in pts], [p[key] for p in pts], ls, color=col, marker=mk,
                    ms=3.4, lw=1.3, label=lab)
        ax.set_xscale("log")
        ax.set_xlabel("folds per arm")
        ax.set_ylabel(ylab)
        ax.set_title(title, fontsize=8.5)
        style_axes(ax, grid=True)
    axes[0].axhline(0.0074, color="#444444", ls=":", lw=0.9)
    axes[0].annotate("target", (33, 0.0095), fontsize=5.8, color="#444444")
    axes[2].axhline(0, color="#444444", lw=0.8)
    axes[0].legend(fontsize=5.0, frameon=False, loc="upper right", handlelength=1.4,
                   borderaxespad=0.1)
    for ax in axes:
        ax.yaxis.labelpad = 1.5
        ax.tick_params(axis="y", pad=1.5)
    fig.subplots_adjust(wspace=0.46)
    save(fig, "fig4_design_study")


# ── Appendix Figure B.3: leakage ───────────────────────────────────────────
def fig_leakage():
    D = paired_p16()
    bbs = D["_bbs"]
    van = D["vanilla"]
    pts = []
    for a, lab in (("soluble", "SolubleMPNN"), ("hyper", "HyperMPNN"),
                   ("mem_global", "MembraneMPNN (g)"), ("ligand", "LigandMPNN")):
        dsurf = st.mean([D[a]["surf"][t] - van["surf"][t] for t in bbs]) / van["surf"][bbs[0]] * 0
        rel = st.mean([(D[a]["surf"][t] - van["surf"][t]) / van["surf"][t] for t in bbs]) * 100
        chg = st.mean([D[a]["charge"][t] - van["charge"][t] for t in bbs])
        pts.append((lab, -rel, chg, "pub"))
    rel = st.mean([(D["g_surf10"]["surf"][t] - van["surf"][t]) / van["surf"][t] for t in bbs]) * 100
    chg = st.mean([D["g_surf10"]["charge"][t] - van["charge"][t] for t in bbs])
    pts.append(("guide surf " + r"$\lambda$10", -rel, chg, "gui"))
    rel = st.mean([(D["g_agg10"]["agg"][t] - van["agg"][t]) / van["agg"][t] for t in bbs]) * 100
    chg = st.mean([D["g_agg10"]["charge"][t] - van["charge"][t] for t in bbs])
    pts.append(("guide agg " + r"$\lambda$10", -rel, chg, "gui"))
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    ax.axhspan(-0.5, 0.5, color=P["neutral"], alpha=0.5, zorder=0, lw=0)
    ax.axhline(0, color="#555555", lw=0.8, ls=(0, (4, 3)))
    offs = {"SolubleMPNN": (14, 4), "HyperMPNN": (10, 2), "MembraneMPNN (g)": (12, 6),
            "LigandMPNN": (14, 14), "guide surf " + r"$\lambda$10": (-64, 12),
            "guide agg " + r"$\lambda$10": (-60, -16)}
    for lab, x, y, kind in pts:
        col = P["blue_main"] if kind == "gui" else P["red_strong"]
        ax.plot([x], [y], "o" if kind == "gui" else "s", ms=5.5, color=col,
                mfc=col if kind == "gui" else "none", mec=col, mew=1.3, zorder=3)
        off = offs.get(lab, (6, 4))
        arrow = dict(arrowstyle="-", color=col, lw=0.5, shrinkA=0, shrinkB=2) \
            if (abs(off[0]) + abs(off[1])) > 30 else None
        ax.annotate(lab, (x, y), textcoords="offset points", xytext=off,
                    fontsize=5.8, color=col, arrowprops=arrow)
    ax.annotate("|leak| < 0.5", (0.99, 0.965), xycoords="axes fraction", ha="right",
                fontsize=5.8, color="#666666")
    ax.set_xlabel("achieved movement in the targeted property (%)")
    ax.set_ylabel("net-charge drift (units)")
    ax.set_xlim(0, 54)
    ax.set_ylim(-3.9, 2.6)
    style_axes(ax)
    save(fig, "fig3_leakage")


if __name__ == "__main__":
    fig_property_vs_sctm()
    fig_control_plane()
    fig_design_study()
    fig_leakage()
