#!/usr/bin/env python3
"""Per-event pulse quantities in physics/source runs (3805-4232, PMT A clean period) for a large-signal
linearity check. Per channel: height H (above per-parity baseline), charge Q [k-10, k+100) samples around the
peak sample k, tail charge Qt [k+15, k+100) (30-200 ns after the peak), FWHM (interpolated), saturation.
Usage: ev.py OUT.npz RUN[:NFILES] ..."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np


def one(args):
    fn, run = args
    import uproot, awkward as ak, prd
    try:
        a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "EventType"])
    except Exception as e:
        return None
    out = {"run": np.full(len(a), run, np.int32), "et": ak.to_numpy(a["EventType"]).astype(np.int8)}
    for c in (0, 1):
        w = prd.waveform(a, c)
        n, ns = w.shape
        be = np.median(w[:, 10:150:2], 1); bo = np.median(w[:, 11:150:2], 1)
        par = (np.arange(ns) % 2 == 0)[None]
        ws = w - np.where(par, be[:, None], bo[:, None])
        k = np.clip(ws[:, 150:300].argmax(1) + 150, 20, ns - 101)
        idx = np.arange(n)
        H = ws[idx, k]
        j = k[:, None] + np.arange(-10, 100)[None]
        seg = ws[idx[:, None], j]
        Q = seg.sum(1); Qt = seg[:, 25:].sum(1)
        # FWHM: interpolated half-max crossings, searching outward from the peak
        h2 = H / 2
        left = seg[:, :11]                           # k-10 .. k
        right = seg[:, 10:41]                        # k .. k+30
        il = np.array([np.nonzero(r < hh)[0][-1] if (r < hh).any() else 0 for r, hh in zip(left, h2)])
        ir = np.array([np.nonzero(r < hh)[0][0] if (r < hh).any() else 30 for r, hh in zip(right, h2)])
        y0 = left[idx, il]; y1 = left[idx, np.minimum(il + 1, 10)]
        xl = il + (h2 - y0) / np.where(y1 != y0, y1 - y0, 1)
        y0 = right[idx, np.maximum(ir - 1, 0)]; y1 = right[idx, ir]
        xr = 10 + ir - 1 + (y0 - h2) / np.where(y1 != y0, y0 - y1, 1)
        out[f"H{c}"] = H.astype(np.float32); out[f"Q{c}"] = Q.astype(np.float32)
        out[f"Qt{c}"] = Qt.astype(np.float32); out[f"W{c}"] = (2 * (xr - xl)).astype(np.float32)
        out[f"S{c}"] = (w.max(1) >= 4095)
        out[f"k{c}"] = k.astype(np.int16)
    return out


def main():
    import prd
    jobs = []
    for s in sys.argv[2:]:
        run, _, nf = s.partition(":")
        run = int(run); nf = int(nf or 4)
        fs = prd.run_files(run)
        if run == 4232:
            fs = [f for f in fs if prd.subrun_of(f) < 9]
        fs = [fs[i] for i in np.unique(np.linspace(0, len(fs) - 1, nf).astype(int))]
        jobs += [(f, run) for f in fs]
    with ProcessPoolExecutor(24) as ex:
        outs = [o for o in ex.map(one, jobs) if o is not None]
    tot = {k: np.concatenate([o[k] for o in outs]) for k in outs[0]}
    np.savez(sys.argv[1], **tot)
    print(len(jobs), "files", len(tot["run"]), "events")


if __name__ == "__main__":
    main()
