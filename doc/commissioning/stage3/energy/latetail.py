#!/usr/bin/env python3
"""Late tail (300-560 ns after the 20 % A+B edge) per unit charge: AmBe prompt vs gammas, split by an early PSD.

Question: the AmBe low-G prompt sample has a positive mean waveform beyond 300 ns while gammas and n-H in the same
run show the baseline undershoot. Is that proton slow light, or a small-signal / pile-up effect?
Per event (same pedestal, Qsum window and A+B 20 % edge as pulseshape.py):
- late profile: sum of the waveform in 10-sample bins [le+157, le+287) divided by Qsum, per PMT;
- early PSD M = Q[le+30, le+100) / Q[le-93, le+157) (A+B), not overlapping the late window;
- pre-trigger activity: any sample in the pedestal window more than 8 ADC above the pedestal (either PMT).
Accumulated in M bins and pre-clean / all, with the tag weights of pulseshape.py (accidentals subtracted).

    latetail.py OUT.json
"""
import json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from pulseshape import feats, ambe_tags, delayed_tags, data_files, jobs_for, R_DATA
from common import load, SPE
from srcmc import INSITU

LT = np.arange(157, 288, 10)            # late bin edges [samples from edge]
MB = np.linspace(0, 0.5, 51)            # early PSD bins
PRE_THR = 8.0


def one(args):
    fn, entries, w = args
    import uproot, awkward as ak
    from qsum import QSumConfig
    cfg = QSumConfig(); entries = np.asarray(entries); w = np.asarray(w, float)
    with uproot.open(fn) as f:
        lo, hi = int(entries.min()), int(entries.max()) + 1
        arr = f["Event"].arrays(["F_Waveform_0", "F_Waveform_1"], entry_start=lo, entry_stop=hi, library="ak")
    idx = entries - lo; raw = []; q = []; act = np.zeros(len(idx), bool)
    for c in (0, 1):
        x = ak.to_numpy(arr[f"F_Waveform_{c}"])[idx].astype(float)
        pw = x[:, cfg.ped1:cfg.ped2]; even = (np.arange(x.shape[1]) % 2 == 0)[None]
        x = x - np.where(even, pw[:, 0::2].mean(1)[:, None], pw[:, 1::2].mean(1)[:, None])
        act |= x[:, cfg.ped1:cfg.ped2].max(1) > PRE_THR
        raw.append(x); q.append(x[:, cfg.sig1:cfg.sig2].sum(1))
    sm = raw[0] / q[0][:, None] + raw[1] / q[1][:, None]
    seg = sm[:, cfg.sig1:cfg.sig2]; mx = seg.max(1)
    le = np.argmax(seg >= 0.2 * mx[:, None], 1) + cfg.sig1
    ns = raw[0].shape[1]; nT = len(LT) - 1; nM = len(MB) - 1
    sw = np.zeros((2, nM)); sl = np.zeros((2, nM, 2, nT))
    for i in range(len(idx)):
        if le[i] - 93 < 0 or le[i] + LT[-1] > ns or q[0][i] <= 0 or q[1][i] <= 0:
            continue
        ab = raw[0][i] + raw[1][i]
        M = ab[le[i] + 30:le[i] + 100].sum() / ab[le[i] - 93:le[i] + 157].sum()
        m = min(max(np.searchsorted(MB, M) - 1, 0), nM - 1)
        prof = np.array([[raw[c][i, le[i] + LT[k]:le[i] + LT[k + 1]].sum() / q[c][i] for k in range(nT)] for c in (0, 1)])
        for p in ((0, 1) if not act[i] else (1,)):          # 0: pre-clean only, 1: all
            sw[p, m] += w[i]; sl[p, m] += w[i] * prof
    return sw, sl


def accumulate(jobs, pool):
    sw = 0; sl = 0
    for a, b in pool.map(one, [j for j in jobs if len(j[1])]):
        sw = sw + a; sl = sl + b
    return sw, sl


def main():
    gd = (SPE[0] * INSITU[0], SPE[1] * INSITU[1])
    out = {"late_bins": LT.tolist(), "M_bins": MB.tolist(), "pre_thr": PRE_THR, "samples": {}}
    ps = json.load(open("cache/commissioning/stage3/out/pulseshape_src.json"))
    pc = json.load(open("cache/commissioning/stage3/out/pulseshape_cs.json"))
    with ProcessPoolExecutor(32) as pool:
        def put(name, parts):
            jobs = []
            for t, files, m, w in parts:
                jobs += jobs_for(t, files, m, w)
            sw, sl = accumulate(jobs, pool)
            out["samples"][name] = {"w": sw.tolist(), "late": sl.tolist()}
            print(name, "n", sw[1].sum(), flush=True)
        t, _ = load(4223); fs = data_files(4223, t)
        s, G, a, R = feats(t, gd, R_DATA); on, off, w, dl = ambe_tags(t, s, G); c = np.abs(a) < 0.1
        for name, m in (("AmBe_prompt_low", (G > 300) & (G < 1200)), ("AmBe_prompt_44", (G > 2100) & (G < 2700))):
            put(name, [(t, fs, on & c & m, 1.0), (t, fs, off & c & m, -w)])
        don, doff = delayed_tags(t, s, dl); k = c & (G > 1050) & (G < 1400)
        put("AmBe_capture_nH", [(t, fs, don & k, 1.0), (t, fs, doff & k, -w)])
        for name, run, d in (("Cs137_4185", 4185, pc["Cs137_4185"]), ("Ge68_4226", 4226, ps["Ge68_4226"]),
                             ("Zn65_4216", 4216, ps["Zn65_4216"]), ("Co60_4146", 4146, ps["Co60_4146"])):
            t, _ = load(run); s, G, a, R = feats(t, gd, R_DATA)
            mu, sg = d["G_peak"], d["G_sigma"]
            put(name, [(t, data_files(run, t), s & (np.abs(a) < 0.1) & (G > mu - sg) & (G < mu + sg), 1.0)])
    json.dump(out, open(sys.argv[1], "w"))


if __name__ == "__main__":
    main()
