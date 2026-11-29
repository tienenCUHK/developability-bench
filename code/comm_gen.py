#!/usr/bin/env python3
"""comm_gen.py -- sample designs on the COMMUNITY backbone sets (ProteinInvBench CATH 4.2
single-chain TEST split + CASP15), using the same 4 arms / protocol as the main benchmark.

This is the community-split counterpart of p16_gen.py: same weights, same temperature
0.1, same seed 0, same CLI invocations; the only changes are (a) the backbone set
(read from data/comm/*.txt, built by comm_prepare.py from the published split files),
(b) 8 designs per (arm, backbone) instead of 16, and (c) 4 arms in phase 1.

Arms (phase 1):
  vanilla    ProteinMPNN v_48_020                 (baseline)
  soluble    SolubleMPNN v_48_020
  hyper      HyperMPNN v48_020_epoch300_hyper
  g_surf10   closed-form surface-hydrophobicity guidance, lam=10 (guided_run.py)

Idempotent: a cell whose fasta already holds the native record + N designs is skipped, so
the launcher can be re-run after an ssh drop.

Usage (one process per GPU shard, CUDA_VISIBLE_DEVICES in the free set only):
  CUDA_VISIBLE_DEVICES=0 nohup ~/anaconda3/bin/python comm_gen.py --shard 0 --nshards 4 \
      --sets cath_sc,casp15 > logs/comm_gen_g0.log 2>&1 &
"""
import argparse
import os
import subprocess
import sys
import time

ROOT = os.path.expanduser("~/invfold_survey")
PY_ = sys.executable                                   # torch env python
MPNN = f"{ROOT}/repos/ProteinMPNN/protein_mpnn_run.py"
LIG_PY = os.path.expanduser("~/anaconda3/envs/antifold/bin/python")  # needs prody
LIG = f"{ROOT}/repos/LigandMPNN/run.py"
LP = f"{ROOT}/repos/LigandMPNN/model_params"
GUIDED = f"{ROOT}/guided_run.py"
DATA = f"{ROOT}/data/comm/pdb"
RUNS = f"{ROOT}/runs/comm"

N = 8
ARMS = {
    "vanilla":  ("pmpnn", "vanilla_model_weights", 0),
    "soluble":  ("pmpnn", "soluble_model_weights", 0),
    "hyper":    ("hyper", "", 0),
    "g_surf10": ("guide", "surf:10", 0),
    # phase 1b: two more released developability MPNNs (LigandMPNN code paths)
    "mem_global": ("lig", "global_label_membrane_mpnn", 0),
    "ligand":     ("lig", "ligand_mpnn", 0),
}
ORDER = ["vanilla", "soluble", "hyper", "g_surf10", "mem_global", "ligand"]
SETS = {"cath_sc": "targets_cath_sc.txt", "casp15": "targets_casp15.txt"}


def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        elif line:
            buf.append(line)
    if name:
        recs.append((name, "".join(buf)))
    return recs


def cell_done(fa):
    if not os.path.exists(fa):
        return False
    try:
        return len(read_fasta(fa)) >= N + 1
    except Exception:
        return False


def generate(arm, target):
    kind, spec, seed = ARMS[arm]
    out = f"{RUNS}/{arm}/{target}"
    fa = f"{out}/seqs/{target}.fa"
    if cell_done(fa):
        return "skip", None
    pb = f"{DATA}/{target}.pdb"
    if not os.path.exists(pb):
        return "NOPDB", None
    os.makedirs(out, exist_ok=True)
    if kind in ("pmpnn", "hyper"):
        wdir = (f"{ROOT}/repos/HyperMPNN_weights" if kind == "hyper"
                else f"{ROOT}/repos/ProteinMPNN/{spec}")
        mname = "v48_020_epoch300_hyper" if kind == "hyper" else "v_48_020"
        cmd = [PY_, MPNN, "--pdb_path", pb, "--pdb_path_chains", "A",
               "--num_seq_per_target", str(N), "--batch_size", str(N),
               "--sampling_temp", "0.1", "--out_folder", out,
               "--model_name", mname, "--seed", str(seed),
               "--path_to_model_weights", wdir]
        r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ})
    elif kind == "lig":
        ck = {"global_label_membrane_mpnn": "global_label_membrane_mpnn_v_48_020.pt",
              "ligand_mpnn": "ligandmpnn_v_32_020_25.pt"}[spec]
        cmd = [LIG_PY, LIG, "--model_type", spec,
               "--checkpoint_" + spec, os.path.join(LP, ck),
               "--pdb_path", pb, "--out_folder", out,
               "--number_of_batches", "1", "--batch_size", str(N),
               "--temperature", "0.1", "--seed", str(seed)]
        if spec == "global_label_membrane_mpnn":
            cmd += ["--global_transmembrane_label", "0"]
        r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ})
    else:  # guided
        cmd = [PY_, GUIDED, "--pdb", pb, "--weights", spec,
               "--n", str(N), "--out", out]
        r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ})
    if cell_done(fa):
        recs = read_fasta(fa)[1:]
        L = max(len(s) for _, s in recs)
        flag = "" if L == len(read_fasta(fa)[0][1]) else f" LEN={L}"
        return "ok" + flag, r
    return "FAIL", r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=4)
    ap.add_argument("--sets", default="cath_sc,casp15")
    ap.add_argument("--arms", default="")
    ap.add_argument("--retries", type=int, default=2)
    args = ap.parse_args()
    arms = args.arms.split(",") if args.arms else ORDER
    targets = []
    for s in args.sets.split(","):
        targets += [ln.strip() for ln in open(f"{ROOT}/data/comm/{SETS[s]}") if ln.strip()]
    cells = [(a, t) for a in arms for t in targets]
    mine = [c for i, c in enumerate(cells) if i % args.nshards == args.shard]
    print(f"COMM_GEN shard={args.shard}/{args.nshards} cells={len(mine)} "
          f"sets={args.sets} arms={arms} CUDA={os.environ.get('CUDA_VISIBLE_DEVICES')}",
          flush=True)
    n_ok = n_skip = 0
    fails = []
    t00 = time.time()
    for arm, target in mine:
        last = None
        for attempt in range(1, args.retries + 1):
            t0 = time.time()
            status, r = generate(arm, target)
            dt = time.time() - t0
            if status.startswith("ok"):
                if status == "skip":
                    n_skip += 1
                else:
                    n_ok += 1
                print(f"{arm:9s} {target:10s} {status:9s} {dt:6.1f}s", flush=True)
                last = status
                break
            last = status
            err = (r.stderr or r.stdout or "").strip().splitlines()[-3:] if r is not None else []
            print(f"{arm:9s} {target:10s} {status:9s} attempt{attempt} {dt:5.1f}s :: "
                  f"{' | '.join(err)}", flush=True)
            time.sleep(1)
        if not (last or "").startswith("ok"):
            fails.append((arm, target))
    print(f"COMM_GEN_DONE shard={args.shard} ok={n_ok} skip={n_skip} "
          f"fail={len(fails)} {fails} elapsed={time.time()-t00:.0f}s", flush=True)


if __name__ == "__main__":
    main()
