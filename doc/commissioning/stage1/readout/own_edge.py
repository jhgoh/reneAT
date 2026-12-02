#!/usr/bin/env python3
"""Per-PMT own-edge-aligned mean waveform w(t)/Q versus period: dry run (before LS) and LS-era gamma sources.

For the readout response (300-600 ns after the edge, no slow scintillation in dry-run pulses) and for the early
shape (0-150 ns, ~60 ns structure: cable reflection or intrinsic response?).
Per event and PMT (EventType 1, no sample at 4095 in that channel):
- per-parity pedestal mean of [0, 100); the pulse edge must be at >= 140 samples,
- own 20 % edge: last sample below 20 % of the channel maximum before the maximum, linear interpolation,
- Q = sum over [edge-93, edge+157) (the Rtail_le / QSUM total window),
- w/Q sampled at edge + t, t = -40 ... +350 samples (linear interpolation, sub-sample shift); samples past the
  record end are not counted (per-sample counts kept).
Q bins per PMT. Groups:
- dry_big:  Y2026A LED runs 3739-3747 (1600-1750 V, operating HV A 1680 / B 1642 V), LED too dim, so the
  large pulses are random (cosmic) pulses anywhere in the 1008-sample record; fast light, no LS.
- dry_led2400: Y2026A LED runs 3701-3703 at 2400 V (LED pulses, Q ~ 1e3; LED light ~200 ns tail).
- Apr: Cs137 4001, 4003, Co60 4017 (LS era, before 4063);  May: Cs137 4185, Co60 4146.

    own_edge.py OUT.npz
"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np

GROUPS = {"dry_big": [3739, 3740, 3741, 3742, 3743, 3745, 3746, 3747], "dry_led2400": [3701, 3702, 3703],
          "Apr": [4001, 4003, 4017], "May": [4185, 4146]}
NFILES = {"dry_big": 999, "dry_led2400": 4, "Apr": 8, "May": 8}
QB = np.array([500, 1500, 3000, 6000, 12000, 24000, 50000])
T0, T1 = -40, 350
G = np.arange(T0, T1)


def one(fn):
    import uproot, awkward as ak, prd
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "EventType"])
    et = ak.to_numpy(a["EventType"])
    out = {}
    for c in (0, 1):
        w = prd.waveform(a, c); ns = w.shape[1]
        ok0 = (et == 1) & (w.max(1) < 4095)
        ev = (np.arange(ns) % 2 == 0)[None]
        x = (w - np.where(ev, w[:, 0:100:2].mean(1)[:, None], w[:, 1:100:2].mean(1)[:, None]))[ok0]
        pk = x[:, 100:].argmax(1) + 100; mx = x[np.arange(len(x)), pk]
        below = (x < 0.2 * mx[:, None]) & (np.arange(ns)[None] < pk[:, None])
        k0 = ns - 1 - np.argmax(below[:, ::-1], 1)                     # last sample below 20 % before the peak
        y0 = x[np.arange(len(x)), k0]; y1 = x[np.arange(len(x)), np.minimum(k0 + 1, ns - 1)]
        fe = k0 + np.where(y1 > y0, (0.2 * mx - y0) / np.where(y1 > y0, y1 - y0, 1), 0.0)
        ok = (k0 >= 140) & (k0 + 157 < ns) & (mx > 20)
        x, fe = x[ok], fe[ok]
        if not len(x):
            continue
        i0 = np.floor(fe).astype(int); f = (fe - i0)[:, None]
        cols = i0[:, None] + G[None]
        valid = (cols >= 0) & (cols + 1 < ns)
        cc = np.clip(cols, 0, ns - 2); r = np.arange(len(x))[:, None]
        v = (1 - f) * x[r, cc] + f * x[r, cc + 1]
        qc = i0[:, None] + np.arange(-93, 157)[None]
        Q = x[r, qc].sum(1)
        v = np.where(valid, v / Q[:, None], 0.0)
        b = np.digitize(Q, QB) - 1
        for i in range(len(QB) - 1):
            m = b == i
            if m.any():
                out[(c, i)] = (v[m].sum(0), valid[m].sum(0), int(m.sum()), float(Q[m].sum()))
    return out


def main():
    import prd
    jobs = []
    for g, runs in GROUPS.items():
        for r in runs:
            fs = prd.run_files(r); nf = min(NFILES[g], len(fs))
            jobs += [(g, fs[i]) for i in np.unique(np.linspace(0, len(fs) - 1, nf).astype(int))]
    with ProcessPoolExecutor(32) as ex:
        res = list(ex.map(one, [j[1] for j in jobs]))
    R = {}
    for (g, _), o in zip(jobs, res):
        for (c, i), (s, n, k, q) in o.items():
            t = R.setdefault((g, c, i), [0.0, 0, 0, 0.0])
            t[0] = t[0] + s; t[1] = t[1] + n; t[2] += k; t[3] += q
    out = {"t_samples": G, "QB": QB}
    for (g, c, i), (s, n, k, q) in sorted(R.items()):
        key = f"{g}_{'AB'[c]}_{i}"
        out[key + "_mean"] = s / np.maximum(n, 1); out[key + "_cnt"] = n; out[key + "_n"] = k; out[key + "_Qmean"] = q / k
        print(f"{key:18} n {k:8d}  <Q> {q / k:8.0f}", flush=True)
    np.savez(sys.argv[1], **out)


if __name__ == "__main__":
    main()
