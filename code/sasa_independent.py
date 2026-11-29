"""Independent physical check of the surface-hydrophobicity result (answers the Goodhart critique).

The benchmark's "surface apolar fraction" is a sequence property measured against the *input*
backbone's Cα-burial proxy. Guidance optimises exactly that proxy, so a reviewer can ask whether the
gain survives when the metric is computed physically, on the *refolded* design.

This script re-folds a subset of designs, keeps the coordinates, and computes:
  - SASA_apolar  : Shrake-Rupley SASA summed over apolar residues / total SASA
  - surf_true    : fraction of well-exposed residues (SASA > 25 A^2) that are apolar {G,P,A,V,I,L,M,F,W,Y}
  - scTM         : TM-score of the refolded design against the input backbone
and also a variant excluding G and P from the apolar set (the review's point that exposed loops need
G/P), to see whether the conclusion depends on that choice.

Run on GPU2 with the ESMFold shims already used by dev_fold.py.
"""
import csv, glob, json, os, statistics as st, sys, time
import numpy as np

for _p in ("~/invfold_survey/shims", "~/invfold_survey/repos/einops",
           "~/invfold_survey/repos/ml_collections", "~/invfold_survey/repos/openfold",
           "~/invfold_survey/repos/esm"):
    _p = os.path.expanduser(_p)
    if _p not in sys.path:
        sys.path.insert(0, _p)
sys.path.insert(0, os.path.expanduser("~/invfold_survey"))
import torch  # noqa: E402
from sd_eval import read_ca, read_fasta  # noqa: E402
from tm import tmscore  # noqa: E402

ROOT = os.path.expanduser("~/invfold_survey")
DATA = f"{ROOT}/data"
OUT = f"{ROOT}/results/sasa_independent"
APOLAR = set("GPAVILMFYW")
APOLAR_NPG = set("PAVILMFY")
RADII = dict(N=1.55, CA=1.70, C=1.70, O=1.52)
PROBE = 1.4


def fibonacci_sphere(n=64):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], 1)


SPHERE = fibonacci_sphere()


def residue_sasa(xyz_backbone):
    """xyz_backbone: (L, 4, 3) for N, CA, C, O. Returns per-residue SASA in A^2."""
    L = xyz_backbone.shape[0]
    atoms, owner = [], []
    for i in range(L):
        for k, name in enumerate(("N", "CA", "C", "O")):
            atoms.append(xyz_backbone[i, k])
            owner.append((i, RADII[name] + PROBE))
    atoms = np.asarray(atoms); owner = np.asarray(owner)
    sasa = np.zeros(L)
    for ai in range(len(atoms)):
        r = owner[ai, 1]
        pts = atoms[ai] + r * SPHERE
        d = np.linalg.norm(pts[:, None, :] - atoms[None, :, :], axis=2)
        buried = (d < owner[None, :, 1]).any(1)
        sasa[int(owner[ai, 0])] += (r * r * 4 * np.pi / len(SPHERE)) * (~buried).sum()
    return sasa


def metrics(seq, sasa):
    tot = sasa.sum() + 1e-9
    ap = sum(sasa[i] for i, a in enumerate(seq) if a in APOLAR)
    ap2 = sum(sasa[i] for i, a in enumerate(seq) if a in APOLAR_NPG)
    exposed = [i for i in range(len(seq)) if sasa[i] > 25.0]
    surf_true = (sum(1 for i in exposed if seq[i] in APOLAR) / len(exposed)) if exposed else float("nan")
    surf_true2 = (sum(1 for i in exposed if seq[i] in APOLAR_NPG) / len(exposed)) if exposed else float("nan")
    return dict(sasa_apolar=ap / tot, surf_true=surf_true, surf_true_noGP=surf_true2,
                n_exposed=len(exposed))


def main():
    arms = sys.argv[1].split(",") if len(sys.argv) > 1 else ["vanilla", "soluble", "hyper", "g_surf10", "g_agg10"]
    root = os.environ.get("FOLD_ROOT", f"{ROOT}/runs/bench30_p16")
    n_designs = int(os.environ.get("N_DESIGNS", "8"))
    max_targets = int(os.environ.get("MAX_TARGETS", "10"))
    torch.set_grad_enabled(False)
    model = torch.hub.load if False else None
    import esm.pretrained as P
    fold = P.esmfold_v1().eval().cuda()
    targets = [l.strip() for l in open(f"{DATA}/targets30.txt") if l.strip()][:max_targets]
    os.makedirs(OUT, exist_ok=True)
    rows = []
    t0 = time.time()
    for arm in arms:
        for t in targets:
            fa = f"{root}/{arm}/{t}/seqs/{t}.fa"
            if not os.path.exists(fa):
                continue
            native_ca = read_ca(f"{DATA}/{t}.pdb")[0]
            seqs = [s for _, s in read_fasta(fa)]
            for j, s in enumerate(seqs[:n_designs]):
                try:
                    with torch.no_grad():
                        out = fold.infer([s], num_recycles=3)
                    pos = out["positions"].float().cpu().numpy()
                    while pos.ndim > 4:
                        pos = pos[0]
                    if pos.ndim == 4:
                        pos = pos[0]
                    pos = pos[: len(s)]
                    xyz = pos[:, :4, :]  # N, CA, C, O
                    ca = xyz[:, 1]
                    sc = tmscore(ca, np.asarray(native_ca)[: len(s)])
                    m = metrics(s, residue_sasa(xyz))
                    rows.append(dict(arm=arm, target=t, design=j, scTM=sc,
                                     sasa_apolar=m["sasa_apolar"], surf_true=m["surf_true"],
                                     surf_true_noGP=m["surf_true_noGP"], n_exposed=m["n_exposed"]))
                except Exception as e:
                    print("skip", arm, t, j, type(e).__name__, str(e)[:80], flush=True)
            print(f"{arm} {t} done ({len(rows)} designs, {time.time()-t0:.0f}s)", flush=True)
    if not rows:
        print("no rows"); return
    with open(f"{OUT}/per_design.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); [w.writerow(r) for r in rows]
    print(f"wrote {OUT}/per_design.tsv ({len(rows)} designs)")


if __name__ == "__main__":
    main()
