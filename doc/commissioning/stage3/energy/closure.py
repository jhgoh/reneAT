#!/usr/bin/env python3
"""Closure test of the renesim commissioning tune (per-PMT efficiency per period, kB x2 or default; renesim
tune_commissioning2026.mac) against the centre-source data of the same period.

Same ntuple, selection, background and peak fits as srcmc.py / srcab.py. Data in p.e. with the mean in-situ gain.
For N_A, N_B and S: data/MC per run (and the mean per source), and the Co60/Cs137 double ratio.

    closure.py SET   (MC ntuples mc_src_<Cs137|Co60>_<apr|may>_SET.npz in cache/commissioning/stage3/nt_mc;
                      SET kb2 = renesim cc028c1 out_tune/, kb1 = e889f26 out_tune1/)
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from common import load, sel, SPE
from srcmc import BKG, INSITU, NTMC, fit_peak

RUNS = {"apr": {"Cs137": [3917], "Co60": [3943]},
        "may": {"Cs137": [4101, 4107, 4119, 4131, 4185, 4195, 4207], "Co60": [4022, 4135, 4146, 4169]}}
LO = {"Cs137": (150, 4), "Co60": (900, 10)}


def nvars(q0, q1, g0, g1):
    nA, nB = q0 / g0, q1 / g1
    return {"A": nA, "B": nB, "S": nA + nB}


def peaks(v, lo, bw, hb=None, live=None):
    out = {}
    for k in "ABS":
        f = 1.0 if k == "S" else 0.4
        bins = np.arange(0, 4000, bw * (1 if k == "S" else 0.5)); x = 0.5 * (bins[1:] + bins[:-1])
        h = np.histogram(v[k], bins)[0].astype(float)
        if live:
            h = h / live - hb[k](bins)
        out[k] = fit_peak(x, h, f * lo)[0]
    return out


def main():
    bk = []
    for b in BKG:
        t, m = load(b); s = sel(t)
        bk.append((nvars(t["Qsum_0"][s], t["Qsum_1"][s], SPE[0] * INSITU[0], SPE[1] * INSITU[1]), float(m["livetime"])))
    hb = {k: (lambda bins, k=k: sum(np.histogram(v[k], bins)[0] / L for v, L in bk) / len(bk)) for k in "ABS"}
    res = {}
    for per, srcs in RUNS.items():
        for src, runs in srcs.items():
            lo, bw = LO[src]
            t, _ = ntuple.load(os.path.join(NTMC, f"mc_src_{src}_{per}_{sys.argv[1]}.npz")); s = sel(t)
            k = s & (t["NPEA"] > 50) & (t["NPEB"] > 50)
            g = float(np.median(np.r_[t["Qsum_0"][k] / t["NPEA"][k], t["Qsum_1"][k] / t["NPEB"][k]]))
            mc = peaks(nvars(t["Qsum_0"][s], t["Qsum_1"][s], g, g), lo, bw)
            rr = []
            for r in runs:
                t, m = load(r); s = sel(t)
                d = peaks(nvars(t["Qsum_0"][s], t["Qsum_1"][s], SPE[0] * INSITU[0], SPE[1] * INSITU[1]), lo, bw, hb,
                          float(m["livetime"]))
                rr.append([d[q] / mc[q] for q in "ABS"])
                print(f"{per} {src:6} {r}  data/MC  A {rr[-1][0]:.3f}  B {rr[-1][1]:.3f}  S {rr[-1][2]:.3f}", flush=True)
            rr = np.array(rr); res[per, src] = rr.mean(0)
            print(f"{per} {src:6} mean  A {rr[:, 0].mean():.3f}  B {rr[:, 1].mean():.3f}  S {rr[:, 2].mean():.3f}"
                  f"   (MC S {mc['S']:.0f} p.e.)\n", flush=True)
    for per in RUNS:
        dr = res[per, "Co60"] / res[per, "Cs137"]
        print(f"{per}: (Co60/Cs137)_data / (Co60/Cs137)_MC  A {dr[0]:.3f}  B {dr[1]:.3f}  S {dr[2]:.3f}")


if __name__ == "__main__":
    main()
