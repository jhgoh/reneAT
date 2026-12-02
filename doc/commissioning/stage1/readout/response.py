#!/usr/bin/env python3
"""Readout response of PMT A and B after a pulse: linearity of the normalised waveform in Q, median response,
random (afterpulse-like) part, per period. LS-era source and background runs, PMT A clean period.

Per event (EventType 1, no ADC sample at 4095 in either channel):
- per-parity pedestal mean of [0, 100) (as QSUM), A+B 20 % leading edge le in [185, 196] (so le + 300 fits),
- per channel Q = sum [100, 350) (QSUM Qsum), normalised waveform w(t) / Q for t = le - 20 ... le + 299 samples.
Events binned in Q per channel; per bin: mean and median normalised waveform over (up to CAP) events.
mean - median is the random part (afterpulses, pile-up); the median is the response common to all events.
Periods: Apr (3981 Na22, 4001/4003 Cs137, 4017 Co60, 4062 Zn65, 4067 background), May (4146 Co60, 4185 Cs137,
4216 Zn65, 4099 background), Jun (4223 AmBe, 4231 Cf252; high Q from n-Gd).
Background runs supply the cosmic-muon Q range.

    response.py OUT.npz
"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np

PERIODS = {"Apr": [3981, 4001, 4003, 4017, 4062, 4067], "May": [4146, 4185, 4216, 4099], "Jun": [4223, 4231]}
NFILES = {4067: 12, 4099: 12}
QB = np.array([1e3, 2e3, 4e3, 8e3, 1.6e4, 3.2e4, 6.4e4, 1.28e5, 2.56e5, 5.12e5, 1.0e6])
PRE, POST = 20, 300
CAP = 400                       # events kept per (file, channel, Q bin) for the median


def one(args):
    fn = args
    import uproot, awkward as ak, prd
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "EventType"])
    et = ak.to_numpy(a["EventType"])
    raw = [prd.waveform(a, c) for c in (0, 1)]
    keep = (et == 1) & (raw[0].max(1) < 4095) & (raw[1].max(1) < 4095)
    xs = []
    for c in (0, 1):
        w = raw[c][keep]
        ev = (np.arange(w.shape[1]) % 2 == 0)[None]
        xs.append(w - np.where(ev, w[:, 0:100:2].mean(1)[:, None], w[:, 1:100:2].mean(1)[:, None]))
    sm = xs[0] + xs[1]; seg = sm[:, 100:350]; mx = seg.max(1)
    le = np.argmax(seg >= 0.2 * mx[:, None], 1) + 100
    ok = (le >= 185) & (le <= 196) & (mx > 30)
    out = {}
    cols = le[ok][:, None] + np.arange(-PRE, POST)[None]
    for c in (0, 1):
        x = xs[c][ok]; Q = x[:, 100:350].sum(1)
        nw = x[np.arange(len(x))[:, None], cols] / np.where(Q > 0, Q, np.nan)[:, None]
        b = np.digitize(Q, QB) - 1
        for i in range(len(QB) - 1):
            k = np.nonzero((b == i) & (Q > 0))[0]
            if not len(k):
                continue
            out[(c, i)] = {"sum": nw[k].sum(0), "n": len(k), "Q": Q[k].sum(),
                           "keep": nw[k[:CAP]].astype(np.float32)}
    return out


def main():
    import prd
    jobs = []
    for p, runs in PERIODS.items():
        for r in runs:
            fs = prd.run_files(r)
            if r == 4231 or r == 4223:
                fs = fs[:40]
            nf = NFILES.get(r, 6)
            fs = [fs[i] for i in np.unique(np.linspace(0, len(fs) - 1, nf).astype(int))]
            jobs += [(p, f) for f in fs]
    with ProcessPoolExecutor(32) as ex:
        res = list(ex.map(one, [j[1] for j in jobs]))
    R = {}
    for (p, _), o in zip(jobs, res):
        for (c, i), d in o.items():
            t = R.setdefault((p, c, i), {"sum": 0.0, "n": 0, "Q": 0.0, "keep": []})
            t["sum"] = t["sum"] + d["sum"]; t["n"] += d["n"]; t["Q"] += d["Q"]; t["keep"].append(d["keep"])
    out = {"t_samples": np.arange(-PRE, POST), "QB": QB}
    for (p, c, i), t in R.items():
        kp = np.concatenate(t["keep"])
        key = f"{p}_{'AB'[c]}_{i}"
        out[key + "_mean"] = t["sum"] / t["n"]; out[key + "_median"] = np.median(kp, 0)
        out[key + "_n"] = t["n"]; out[key + "_nmed"] = len(kp); out[key + "_Qmean"] = t["Q"] / t["n"]
        print(f"{key:10} n {t['n']:8d} (median of {len(kp):6d})  <Q> {t['Q'] / t['n']:9.0f}", flush=True)
    np.savez(sys.argv[1], **out)


if __name__ == "__main__":
    main()
