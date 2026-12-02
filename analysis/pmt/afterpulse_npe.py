#!/usr/bin/env python3
"""Afterpulse probability per p.e. versus the size (npe) of the preceding large pulse, PMT A and B.

Same method as afterpulse_singles.py (unbiased SADC-only records, pre-trigger window, time since the last large
pulse in the channel, noise fakes from the inverted waveform subtracted, flat rate from > 100 us), with the large
pulses split into npe classes. Non-saturated large pulses only. Threshold 5 ADC.
If afterpulses are proportional to the number of p.e., the probability per p.e. is the same in every class.

    afterpulse_npe.py OUT.json RUN[:NFILES] ...
"""
import json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from pulse import find_pulses

PRE0, PRE_GAP, THR = 10, 40, 5.0
NPE_C = np.array([30, 100, 300, 1000, 3000, 30000])
DT = np.logspace(-0.5, 3.5, 41)
DT_FLAT = 100.0
SPE_ADC = (0.98 / (0.488e-3 * 2e-9 / 50 * 1e12), 1.14 / (0.488e-3 * 2e-9 / 50 * 1e12))
RANGES = ((0.3, 1), (1, 5), (5, 20), (1, 20))


def one(fn):
    import uproot, awkward as ak, prd
    try:
        a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "TCBTRGTime", "EventType"])
    except Exception:
        return None
    t = prd.TCBClock().times(ak.to_numpy(a["TCBTRGTime"])) / 1e3
    et = ak.to_numpy(a["EventType"]).astype(int); n = len(t); nb = len(DT) - 1; nc = len(NPE_C) - 1
    res = {}
    for c in (0, 1):
        w = prd.waveform(a, c); ns = w.shape[1]
        w0 = w - np.median(w[:, :40], 1, keepdims=True); big0 = w0.max(1) > 100
        pos = int(np.median(w0[big0].argmax(1))) if big0.sum() > 20 else 196
        lo, hi = PRE0, pos - PRE_GAP
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
        sat = w.max(1) >= 4095
        npe = ws[:, max(0, pos - 100):min(ns, pos + 150)].sum(1) / SPE_ADC[c]
        big = sat | (npe >= NPE_C[0])
        ib = np.nonzero(big)[0]; j = np.searchsorted(ib, np.arange(n)) - 1; ok = j >= 0
        last = np.where(ok, ib[np.maximum(j, 0)], 0)
        win_c = t - (pos - 0.5 * (lo + hi)) * 2e-3
        dt = np.where(ok, win_c - t[last], np.inf)
        lnpe = np.where(ok, npe[last], 0.0); lsat = np.where(ok, sat[last], True)
        quiet = np.abs(ws[:, lo:hi]).max(1) < 200
        L = (hi - lo) * 2e-3
        m = quiet & (et == 2) & ~lsat & np.isfinite(dt)
        b = np.digitize(dt, DT) - 1; cl = np.digitize(lnpe, NPE_C) - 1
        inb = m & (b >= 0) & (b < nb) & (cl >= 0) & (cl < nc)
        idx = cl * nb + b
        h = {"L": L, "nrec": np.bincount(idx[inb], minlength=nc * nb), "npe": np.bincount(idx[inb], weights=lnpe[inb], minlength=nc * nb)}
        seg = ws[:, lo:hi]
        for sign, sg in (("pos", 1), ("neg", -1)):
            r, k, q = find_pulses(sg * seg, THR); s = inb[r]
            h[sign] = np.bincount(idx[r[s]], minlength=nc * nb)
        # flat rate from all classes (dt > DT_FLAT), any npe
        fl = quiet & (et == 2) & (dt > DT_FLAT)
        rp, _, _ = find_pulses(seg[fl], THR); rn, _, _ = find_pulses(-seg[fl], THR)
        h["flat"] = np.array([len(rp), len(rn), fl.sum()])
        res[c] = h
    return res


def main():
    import prd
    files = []
    for s in sys.argv[2:]:
        r, _, nf = s.partition(":"); fs = prd.run_files(int(r)); nf = int(nf or 20)
        files += [fs[i] for i in np.unique(np.linspace(0, len(fs) - 1, nf).astype(int))]
    with ProcessPoolExecutor(32) as ex:
        outs = [o for o in ex.map(one, files) if o]
    nb, nc = len(DT) - 1, len(NPE_C) - 1; wbin = np.diff(DT)
    R = {"npe_classes": NPE_C.tolist(), "runs": sys.argv[2:], "thr_adc": THR}
    for c, p in ((0, "A"), (1, "B")):
        L = np.mean([o[c]["L"] for o in outs])
        tot = {k: sum(o[c][k] for o in outs) for k in ("nrec", "npe", "pos", "neg", "flat")}
        rate = (tot["flat"][0] - tot["flat"][1]) / tot["flat"][2] / L
        R[p] = {"flat_rate_khz": rate * 1e3}
        print(f"PMT {p}: flat rate {rate * 1e3:.0f} kHz")
        for i in range(nc):
            sl = slice(i * nb, (i + 1) * nb)
            nrec, npe = tot["nrec"][sl], tot["npe"][sl]; net = tot["pos"][sl] - tot["neg"][sl]
            P = np.where(npe > 0, (net - rate * nrec * L) / np.maximum(npe * L, 1e-30), np.nan)
            Pe = np.where(npe > 0, np.sqrt(tot["pos"][sl] + tot["neg"][sl]) / np.maximum(npe * L, 1e-30), np.nan)
            out = {}
            for a_, b_ in RANGES:
                mm = (DT[:-1] >= a_) & (DT[1:] <= b_) & (npe > 0)
                out[f"{a_}-{b_}us"] = [float(np.nansum(P[mm] * wbin[mm])), float(np.sqrt(np.nansum((Pe[mm] * wbin[mm]) ** 2)))]
            mean_npe = float(npe.sum() / max(nrec.sum(), 1))
            R[p][f"{NPE_C[i]}-{NPE_C[i + 1]}"] = {"mean_npe": mean_npe, "n_records": int(nrec.sum()), "per_pe": out,
                                                  "density": np.nan_to_num(P).tolist()}
            print(f"  npe {NPE_C[i]:5d}-{NPE_C[i + 1]:5d} (<npe> {mean_npe:7.0f}, rec {nrec.sum():8d}): " +
                  "  ".join(f"{k} {v[0] * 100:6.3f}+-{v[1] * 100:.3f}%" for k, v in out.items()))
    json.dump(R, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
