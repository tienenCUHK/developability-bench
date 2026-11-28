"""Constraint-aware closed-form guidance (CCG).

Target: reduce GRAVY. Constraint: keep the net-charge change against ProteinMPNN
inside a bound. The unconstrained GRAVY tilt loads positive charge (its weights are
negative on K/R), so this is the adversarial case for leakage.

Mechanism: the constrained optimum of a composition-linear reward under a
composition-linear constraint is still a constant per-amino-acid tilt, namely
    b = lam_target * w_target - mu * w_constraint
so the only new object is the scalar multiplier mu. Because the achieved property
is monotone in mu, mu is found by bisection *on the sampler itself*: a two-design
probe per iteration, six iterations, then 16 designs at the converged mu.

Arms produced per backbone:
  gravy4_unc : unconstrained GRAVY lam=4            (leaks charge)
  gravy4_ccg : same target with |d charge| <= bound (constrained)

Usage (on GPU2):
  ~/anaconda3/bin/python ccg_run.py --targets data/targets30.txt --n 16 --bound 0.5
"""
import argparse
import json
import os
import statistics as st
import subprocess
import sys

ROOT = os.path.expanduser("~/invfold_survey")
sys.path.insert(0, ROOT)
from dev_bench import descriptors, read_fasta  # noqa: E402

GUIDED = f"{ROOT}/guided_run.py"
DATA = f"{ROOT}/data"
P16 = f"{ROOT}/results/p16/designs_analyzed.tsv"
OUT = f"{ROOT}/runs/ccg"


def vanilla_reference():
    """Mean charge and GRAVY of the 16-design ProteinMPNN baseline per backbone."""
    import csv
    acc = {}
    for r in csv.DictReader(open(P16), delimiter="\t"):
        if r["arm"] != "vanilla":
            continue
        acc.setdefault(r["target"], {"q": [], "g": []})
        acc[r["target"]]["q"].append(float(r["charge74"]))
        acc[r["target"]]["g"].append(float(r["gravy"]))
    return {t: (st.mean(v["q"]), st.mean(v["g"])) for t, v in acc.items()}


def sample(tag, target, weights, n, seed=0, temp=0.1):
    pdb = f"{DATA}/{target}.pdb"
    out = f"{OUT}/{tag}/{target}"
    fa = f"{out}/seqs/{target}.fa"
    if not os.path.exists(fa):
        cmd = [sys.executable, GUIDED, "--pdb", pdb, "--weights", weights,
               "--n", str(n), "--temp", str(temp), "--seed", str(seed), "--out", out]
        r = subprocess.run(cmd, capture_output=True, text=True,
                           env={**os.environ, "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES", "0")})
        if not os.path.exists(fa):
            raise RuntimeError(f"sampling failed for {tag} {target}: {r.stderr[-300:]}")
    return [s for _, s in read_fasta(fa)]


def properties(seqs):
    q, g, sfc = [], [], []
    for s in seqs:
        d = descriptors(s)
        q.append(d["charge74"]); g.append(d["gravy"])
        if isinstance(d["surf_apolar"], (int, float)):
            sfc.append(d["surf_apolar"])
    return st.mean(q), st.mean(g), (st.mean(sfc) if sfc else float("nan"))


def _probe(target, mu, lam, n):
    seqs = sample(f"probe_{target}_mu{mu:.2f}", target, f"gravy:{lam},charge:{mu:.2f}", n)
    return properties(seqs)


def sample_adaptive(target, lam, base_q, n_total=16, batch=4, target_dq=0.0, mu0=2.0, L=None):
    """Batch-feedback controller for the constraint multiplier.

    A single pre-calibrated multiplier cannot hit a per-backbone charge bound,
    because the design-level spread of net charge is several units and a probe mean
    is therefore noisy. Instead the sampler is run in batches; after each batch the
    cumulative mean d-charge is compared with the target and mu is updated by a
    secant step. This is the closed-form tilt with a feedback law on its multiplier.
    """
    seqs_all, mus = [], []
    mu_a, f_a = 1.0, None
    mu_b, f_b = mu0, None
    gen = 0
    while len(seqs_all) < n_total:
        tag = f"ccg_b{gen}"
        seqs = sample(tag, target, f"gravy:{lam},charge:{mu_b:.2f}", min(batch, n_total - len(seqs_all)),
                      seed=gen)
        seqs_all += seqs
        mus.append(mu_b)
        Lx = L or len(seqs_all[0])
        f_b = (st.mean(descriptors(x)["charge74"] for x in seqs_all) - base_q) / Lx - target_dq
        if f_a is not None and abs(f_b - f_a) > 1e-6:
            step = -f_b * (mu_b - mu_a) / (f_b - f_a)
            step = max(-6.0, min(step, 6.0))
            mu_next = mu_b + step
        else:
            mu_next = mu_b + 40.0 * f_b          # f is now per-residue; ~0.025 per mu unit
        mu_a, f_a = mu_b, f_b
        mu_b = max(0.0, min(mu_next, 60.0))
        gen += 1
        if abs(f_b) <= 0.002 or gen >= 10:
            break
    return seqs_all, mus


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", default=f"{DATA}/targets30.txt")
    ap.add_argument("--n", type=int, default=16)
    ap.add_argument("--lam", type=float, default=4.0)
    ap.add_argument("--bound", type=float, default=0.5)
    ap.add_argument("--limit", type=int, default=0, help="debug: only first N targets")
    args = ap.parse_args()

    ref = vanilla_reference()
    targets = [l.strip() for l in open(args.targets) if l.strip()]
    if args.limit:
        targets = targets[: args.limit]
    os.makedirs(OUT, exist_ok=True)
    log = []
    for i, t in enumerate(targets, 1):
        if t not in ref:
            print(f"skip {t} (no baseline)", flush=True); continue
        base_q, base_g = ref[t]
        try:
            seqs = sample("gravy4_unc", t, f"gravy:{args.lam}", args.n)
        except Exception as e:
            print(f"skip {t}: {e}", flush=True)
            continue
        q, g, sfc = properties(seqs)
        # constrained arm: batch-feedback controller
        try:
            seqs_c, mus = sample_adaptive(t, args.lam, base_q, n_total=args.n,
                                          batch=max(2, args.n // 4), target_dq=0.0, L=len(seqs[0]))
        except Exception as e:
            print(f"skip ccg {t}: {e}", flush=True)
            continue
        qc, gc, sfcc = properties(seqs_c)
        mu = mus[-1]
        log.append(dict(target=t, L=len(seqs[0]), base_q=base_q, base_g=base_g,
                        unc_q=q, unc_g=g, ccg_q=qc, ccg_g=gc, mu=mu,
                        unc_sfc=sfc, ccg_sfc=sfcc))
        print(f"[{i}/{len(targets)}] {t} L={len(seqs[0])} mu={mu:5.2f} "
              f"dQ unc={q-base_q:+.2f} ccg={qc-base_q:+.2f} "
              f"dG unc={g-base_g:+.2f} ccg={gc-base_g:+.2f}", flush=True)

    import csv
    os.makedirs(f"{ROOT}/results/ccg", exist_ok=True)
    with open(f"{ROOT}/results/ccg/per_backbone.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(log[0].keys()), delimiter="\t")
        w.writeheader(); [w.writerow(r) for r in log]
    ok = sum(1 for r in log if abs(r["ccg_q"] - r["base_q"]) <= args.bound)
    okr = sum(1 for r in log if abs(r["ccg_q"] - r["base_q"]) / r["L"] <= 0.01)
    print(f"\nconstraint satisfied on {ok}/{len(log)} backbones at absolute bound {args.bound}")
    print(f"per-residue bound 0.01 satisfied on {okr}/{len(log)} backbones")
    print(f"mean dG: unc {st.mean(r['unc_g']-r['base_g'] for r in log):+.3f}  "
          f"ccg {st.mean(r['ccg_g']-r['base_g'] for r in log):+.3f}")
    print(f"mean dQ: unc {st.mean(r['unc_q']-r['base_q'] for r in log):+.3f}  "
          f"ccg {st.mean(r['ccg_q']-r['base_q'] for r in log):+.3f}")


if __name__ == "__main__":
    main()
