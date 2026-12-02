#!/usr/bin/env python3
"""Small pulses in the record after a large pulse (afterpulses + late light), 0.2-0.6 us after the leading edge.

Complements analysis/pmt/afterpulse_singles.py (0.3-30 us, from the pre-trigger window of later records).
Per event (EventType 1, no saturation, A+B 20 % edge le in [185, 196]): per channel, waveform minus per-parity
pedestal mean of [0, 100), then minus a running median (31 samples) so the slow baseline undershoot does not count.
Pulses = local maxima >= THR ADC (pulse.find_pulses) in time bins after le; the same search on the inverted waveform
gives noise fakes (subtracted). Reference: the same search in the pre-trigger window [12, le - 30) gives the
singles rate. Excess per p.e. of the large pulse = (counts - fakes - singles x window) / npe, npe = Qsum / SPE.
Late scintillation light is counted too, so this is afterpulse + light (an upper limit for afterpulses).

    ap_inrecord.py OUT.json RUN ...
"""
import json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np

THR = 5.0
TB = np.arange(100, 301, 25)                       # samples after le
QB = np.array([3e3, 6e3, 1.2e4, 2.4e4, 4.8e4, 1e5])
SPE = (50.2 * 0.906, 58.4 * 0.985)                 # ADC x sample per p.e. (LED gain x in-situ)


def runmed(x, k=31):
    from scipy.ndimage import median_filter
    return x - median_filter(x, size=(1, k), mode="nearest")


def one(fn):
    import uproot, awkward as ak, prd
    from pulse import find_pulses
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "EventType"])
    et = ak.to_numpy(a["EventType"]); raw = [prd.waveform(a, c) for c in (0, 1)]
    keep = (et == 1) & (raw[0].max(1) < 4095) & (raw[1].max(1) < 4095)
    xs = []
    for c in (0, 1):
        w = raw[c][keep]; ev = (np.arange(w.shape[1]) % 2 == 0)[None]
        xs.append(w - np.where(ev, w[:, 0:100:2].mean(1)[:, None], w[:, 1:100:2].mean(1)[:, None]))
    sm = xs[0] + xs[1]; seg = sm[:, 100:350]; mx = seg.max(1)
    le = np.argmax(seg >= 0.2 * mx[:, None], 1) + 100
    ok = (le >= 185) & (le <= 196) & (mx > 30)
    out = np.zeros((2, len(QB) - 1, len(TB) - 1 + 1, 3))     # [ch, Qbin, tbin(+pre), (pos, neg, npe-or-window)]
    for c in (0, 1):
        x = xs[c][ok]; L = le[ok]; Q = x[:, 100:350].sum(1); npe = Q / SPE[c]
        qb = np.digitize(Q, QB) - 1
        y = runmed(x)
        for sgn, j in ((1, 0), (-1, 1)):
            r, k, _ = find_pulses(sgn * y, THR)
            rel = k - L[r]
            ib = np.digitize(rel, TB) - 1
            for i in range(len(QB) - 1):
                sel = qb[r] == i
                h = np.bincount(ib[sel & (ib >= 0) & (ib < len(TB) - 1)], minlength=len(TB) - 1)
                out[c, i, :-1, j] += h
                pre = sel & (k >= 12) & (k < L[r] - 30)
                out[c, i, -1, j] += pre.sum()
        for i in range(len(QB) - 1):
            s = qb == i
            out[c, i, :-1, 2] += npe[s].sum()                      # sum of npe
            out[c, i, -1, 2] += (L[s] - 30 - 12).clip(0).sum()      # pre window samples
            out[c, i, 0, 2] += 0
    n = np.array([[(np.digitize(xs[c][ok][:, 100:350].sum(1), QB) - 1 == i).sum() for i in range(len(QB) - 1)] for c in (0, 1)])
    return out, n


def main():
    import prd
    files = []
    for r in sys.argv[2:]:
        fs = prd.run_files(int(r)); files += [fs[i] for i in np.unique(np.linspace(0, len(fs) - 1, 6).astype(int))]
    with ProcessPoolExecutor(32) as ex:
        res = list(ex.map(one, files))
    tot = sum(o for o, _ in res); N = sum(n for _, n in res)
    R = {"t_bins_samples_after_edge": TB.tolist(), "Q_bins": QB.tolist(), "thr_adc": THR, "runs": sys.argv[2:]}
    print("excess pulses per p.e. per 50 ns (x1e-4), bins after edge [ns]: " + " ".join(f"{2 * a}-{2 * b}" for a, b in zip(TB[:-1], TB[1:])))
    for c, p in ((0, "A"), (1, "B")):
        R[p] = {}
        for i in range(len(QB) - 1):
            pos, neg, npe = tot[c, i, :-1, 0], tot[c, i, :-1, 1], tot[c, i, 0, 2]
            win = tot[c, i, -1, 2]; sing = (tot[c, i, -1, 0] - tot[c, i, -1, 1]) / win if win > 0 else 0.0   # per sample per event
            w = np.diff(TB)
            ex = (pos - neg - sing * w * N[c, i]) / npe if npe > 0 else np.full(len(w), np.nan)
            dens = ex / w * 25                                  # per p.e. per 25 samples (50 ns)
            R[p][f"Q{i}"] = {"Q_range": QB[i:i + 2].tolist(), "n_events": int(N[c, i]), "excess_per_pe": ex.tolist(),
                             "singles_per_sample": float(sing), "total_0.2_0.6us_per_pe": float(np.nansum(ex))}
            print(f"{p} Q {QB[i]:6.0f}-{QB[i + 1]:6.0f} n {N[c, i]:7d}  " + " ".join(f"{v * 1e4:7.2f}" for v in dens)
                  + f"   sum {np.nansum(ex) * 100:.3f} %/p.e.  singles {sing / 2e-9 / 1e3:.0f} kHz")
    json.dump(R, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
