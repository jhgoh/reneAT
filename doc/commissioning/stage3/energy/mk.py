#!/usr/bin/env python3
"""Build feature ntuples (python/ntuple.py, same QSUM as MC) for many runs in parallel.
Usage: mk.py OUTDIR RUN[:NFILES] ...   (NFILES: spread over the run; 0 = all)"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np


def one(args):
    out, run, nf = args
    import prd, ntuple
    fn = os.path.join(out, f"data_{run}.npz")
    if os.path.exists(fn):
        return run, "cached"
    fs = prd.run_files(run)
    if run == 4232:
        fs = [f for f in fs if prd.subrun_of(f) < 9]
    if nf and len(fs) > nf:
        fs = [fs[i] for i in np.unique(np.linspace(0, len(fs) - 1, nf).astype(int))]
    try:
        t, m = ntuple.make(fs, verbose=False)
    except Exception as e:
        return run, f"error {e}"[:200]
    ntuple.save(fn, t, m)
    return run, f"{len(t['TrgNum'])} trig, live {m['livetime']:.0f} s"


if __name__ == "__main__":
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    jobs = []
    for s in sys.argv[2:]:
        r, _, n = s.partition(":")
        jobs.append((out, int(r), int(n or 0)))
    with ProcessPoolExecutor(min(24, len(jobs))) as ex:
        for run, msg in ex.map(one, jobs):
            print(run, msg, flush=True)
