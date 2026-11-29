#!/usr/bin/env python3
"""comm_native.py -- native-sequence refold control for the community-split benchmark.

WHY: on the published CATH 4.2 single-chain test split the folded designs score much
lower scTM than on the self-chosen 35 backbones (0.66 vs 0.84).  Before reading that as
"the community split is harder for the models", we need the oracle ceiling: fold each
backbone's OWN native sequence with the same ESMFold protocol and score it against the
native backbone.  A backbone whose native sequence does not refold to its own structure
cannot fairly penalise a design; the gap between design scTM and native-refold scTM is the
part attributable to the design.

Cells: one per backbone, three sets
  CATH 4.2 single-chain test (data/comm/pdb/{t}.pdb, targets_cath_sc.txt)
  CASP15                       (data/comm/pdb/{t}.pdb, targets_casp15.txt)
  35 self-chosen reference     (data/{t}.pdb, targets30.txt)
Output: results/comm/scTM_native_{tag}.tsv  (model=native, target, idx=0, scTM)
        tag column encodes the set: native_cath / native_casp / native_self35.
Resumable; short sequences first so it is memory-safe to co-run with the main fold workers.

Usage (may share the four free GPUs with comm_fold.py):
  CUDA_VISIBLE_DEVICES=2 nohup ~/anaconda3/bin/python comm_native.py --tag n2 \
      > logs/comm_native_n2.log 2>&1 &
"""
import argparse
import glob
import os
import sys
import time
import traceback

ROOT = os.path.expanduser("~/invfold_survey")
COMM = f"{ROOT}/data/comm"
OUT = f"{ROOT}/results/comm"
LOCKS = f"{OUT}/locks_native"
DATA_COMM = f"{COMM}/pdb"
DATA_SELF = f"{ROOT}/data"

for _p in ("~/invfold_survey/shims", "~/invfold_survey/repos/einops",
           "~/invfold_survey/repos/ml_collections", "~/invfold_survey/repos/openfold",
           "~/invfold_survey/repos/esm"):
    _p = os.path.expanduser(_p)
    if _p not in sys.path:
        sys.path.insert(0, _p)
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
import torch  # noqa: E402
from tm import tmscore  # noqa: E402
from sd_eval import read_ca  # noqa: E402

CATH = [ln.strip() for ln in open(f"{COMM}/targets_cath_sc.txt") if ln.strip()]
CASP = [ln.strip() for ln in open(f"{COMM}/targets_casp15.txt") if ln.strip()]
SELF = [ln.strip() for ln in open(f"{ROOT}/data/targets30.txt") if ln.strip()]


def cells():
    """(set, target, pdb) for every backbone, short sequences first."""
    out = []
    for t in CATH:
        out.append(("native_cath", t, f"{DATA_COMM}/{t}.pdb"))
    for t in CASP:
        out.append(("native_casp", t, f"{DATA_COMM}/{t}.pdb"))
    for t in SELF:
        out.append(("native_self35", t, f"{DATA_SELF}/{t}.pdb"))
    out = [c for c in out if os.path.exists(c[2])]
    out.sort(key=lambda c: len(read_ca(c[2])[0]))
    return out


def load_done():
    done = set()
    for f in glob.glob(f"{OUT}/scTM_native_*.tsv"):
        try:
            for line in open(f):
                p = line.rstrip("\n").split("\t")
                if len(p) == 4 and p[0] != "model":
                    done.add((p[0], p[1]))
        except Exception:
            pass
    return done


def claim(key):
    path = os.path.join(LOCKS, key.replace("/", "__") + ".lock")
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        os.write(fd, f"{os.getpid()} {time.time():.0f}".encode())
        os.close(fd)
        return path
    except FileExistsError:
        try:
            if time.time() - os.path.getmtime(path) > 1800:
                os.unlink(path)
                return claim(key)
        except OSError:
            pass
        return None
    except OSError:
        return None


def release(path):
    try:
        os.unlink(path)
    except OSError:
        pass


def append(outfile, row):
    new = not os.path.exists(outfile) or os.path.getsize(outfile) == 0
    with open(outfile, "a") as f:
        if new:
            f.write("model\ttarget\tidx\tscTM\n")
        f.write(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]:.4f}\n")
        f.flush()
        os.fsync(f.fileno())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="n0")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(LOCKS, exist_ok=True)
    outfile = f"{OUT}/scTM_native_{args.tag}.tsv"

    todo = cells()
    done = load_done()
    pending = [c for c in todo if (c[0], c[1]) not in done]
    print(f"COMM_NATIVE tag={args.tag} CUDA={os.environ.get('CUDA_VISIBLE_DEVICES')} "
          f"cells={len(todo)} pending={len(pending)}", flush=True)
    if not pending:
        print("COMM_NATIVE_DONE nothing to do", flush=True)
        return

    import esm.pretrained as P
    model = P.esmfold_v1().eval().cuda()
    print("model loaded", flush=True)

    n_ok = n_fail = 0
    for st_name, tgt, pdb in pending:
        lk = claim(f"{st_name}/{tgt}")
        if lk is None:
            continue
        try:
            ref_ca, seq = read_ca(pdb)
            if len(ref_ca) == 0 or not seq:
                raise ValueError("empty backbone")
            t0 = time.time()
            with torch.no_grad():
                out = model.infer([seq], num_recycles=3)
            pos = out["positions"].float().cpu().numpy()
            while pos.ndim > 4:
                pos = pos[0]
            if pos.ndim == 4:
                pos = pos[0]
            ca = pos[:, 1, :]
            if not np.isfinite(ca).all():
                raise FloatingPointError("non-finite ESMFold coordinates")
            n = min(len(ca), len(ref_ca))
            sc = tmscore(ca[:n].astype(np.float64), ref_ca[:n], L=len(ref_ca))
            append(outfile, (st_name, tgt, 0, sc))
            print(f"{st_name:14s} {tgt:10s} L={len(ref_ca):3d} native_scTM={sc:.4f} "
                  f"sec={time.time()-t0:.0f}", flush=True)
            n_ok += 1
        except Exception as e:
            n_fail += 1
            print(f"NATIVE_FAIL {st_name}/{tgt}: {type(e).__name__}: {e}", flush=True)
            append(outfile, (st_name, tgt, 0, -1.0))
        finally:
            release(lk)
    print(f"COMM_NATIVE_END tag={args.tag} ok={n_ok} fail={n_fail}", flush=True)


if __name__ == "__main__":
    main()
