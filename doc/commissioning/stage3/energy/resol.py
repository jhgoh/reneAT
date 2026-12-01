#!/usr/bin/env python3
"""Peak resolution vs energy for S = N_A + N_B and G = 2 sqrt(N_A N_B), centre sources (350 mm) and neutron captures.

Data p.e. with the in-situ gain. Selection as posresp.loose (no pulse-peak cuts). Gamma sources: background-
subtracted (4067, 4099). n-H and n-Gd: Cf252 4231 (no subtraction; n-Gd above all source gammas).
Same peak fit as srcmc (Gaussian top). sigma/mu vs E is fitted with sigma/mu = sqrt(s^2/E + c^2); s/sqrt(E) is the
photostatistics-like term (p.e./MeV about 500 -> 4.5 %/sqrt(E) expected from Poisson only), c the constant term.
Also MC (renesim tune, efficiency per period, default kB; Cs137, Co60, apr/may) for the same widths.

    resol.py OUTDIR
"""
import json, os, sys
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from common import load, SPE
from srcmc import SRC, BKG, INSITU, NTMC, fit_peak
from posresp import loose

NEU = {"n-H": (4231, 2.223, 950, 10), "n-Gd": (4231, 8.0, 3300, 20)}   # n-Gd: nominal, cascade partly escapes; both spread over the volume
MCT = {"Cs137": ("Cs137", 0.662, 150, 4), "Co60": ("Co60", 2.505, 900, 10)}
CLOS = {"apr": {"Cs137": 3917, "Co60": 3943}, "may": {"Cs137": 4185, "Co60": 4146}}


def sg(t, s, g0, g1):
    nA, nB = t["Qsum_0"][s] / g0, t["Qsum_1"][s] / g1
    return {"S": nA + nB, "G": 2 * np.sqrt(nA * nB)}


def data_peak(run, lo, bw, sub=True):
    bins = np.arange(0, 5000, bw); x = 0.5 * (bins[1:] + bins[:-1]); out = {}
    t, m = load(run); v = sg(t, loose(t), SPE[0] * INSITU[0], SPE[1] * INSITU[1])
    for k in "SG":
        h = np.histogram(v[k], bins)[0] / float(m["livetime"])
        if sub:
            for b in BKG:
                tb, mb = load(b); vb = sg(tb, loose(tb), SPE[0] * INSITU[0], SPE[1] * INSITU[1])
                h = h - np.histogram(vb[k], bins)[0] / float(mb["livetime"]) / len(BKG)
        out[k] = fit_peak(x, h, lo)
    return out


def res(E, s, c):
    return np.sqrt(s ** 2 / E + c ** 2)


def main():
    od = sys.argv[1]; R = {"data": {}, "mc": {}}
    for name, (run, tags, E, lo, bw) in SRC.items():
        R["data"][name] = {"E": E, "run": run, **{k: list(v) for k, v in data_peak(run, lo, bw).items()}}
    for name, (run, E, lo, bw) in NEU.items():
        R["data"][name] = {"E": E, "run": run, **{k: list(v) for k, v in data_peak(run, lo, bw, sub=False).items()}}
    print(f"{'':7} {'E':>5} | {'S mu':>6} {'sig/mu':>6} | {'G mu':>6} {'sig/mu':>6} | G/S width")
    for n, r in R["data"].items():
        print(f"{n:7} {r['E']:5.3f} | {r['S'][0]:6.0f} {r['S'][1] / r['S'][0] * 100:5.2f}% | {r['G'][0]:6.0f} "
              f"{r['G'][1] / r['G'][0] * 100:5.2f}% | {(r['G'][1] / r['G'][0]) / (r['S'][1] / r['S'][0]):.3f}")
    for per, runs in CLOS.items():
        for src, (tag, E, lo, bw) in MCT.items():
            t, _ = ntuple.load(os.path.join(NTMC, f"mc_src_{tag}_{per}_kb1.npz")); s = loose(t)
            v = sg(t, s, 46.2, 46.2); bins = np.arange(0, 5000, bw); x = 0.5 * (bins[1:] + bins[:-1])
            mc = {k: fit_peak(x, np.histogram(v[k], bins)[0].astype(float), lo) for k in "SG"}
            d = data_peak(runs[src], lo, bw)
            R["mc"][f"{src} {per}"] = {"E": E, "mc": {k: list(w) for k, w in mc.items()}, "data": {k: list(w) for k, w in d.items()}}
            print(f"{src} {per} (run {runs[src]}): sig/mu data S {d['S'][1] / d['S'][0] * 100:.2f} G {d['G'][1] / d['G'][0] * 100:.2f} | "
                  f"MC S {mc['S'][1] / mc['S'][0] * 100:.2f} G {mc['G'][1] / mc['G'][0] * 100:.2f} %")
    fits = {}
    fig, ax = plt.subplots(figsize=(7, 5))
    for k, mk in (("S", "o"), ("G", "s")):
        names = [n for n in R["data"] if n != "n-Gd"]
        E = np.array([R["data"][n]["E"] for n in names]); y = np.array([R["data"][n][k][1] / R["data"][n][k][0] for n in names])
        good = np.array([n not in ("Cs137", "Th232", "n-H") for n in names])   # Cs137: Compton-mixed top; Th232: sum line; n-H: spread over the volume
        p, c = curve_fit(res, E[good], y[good], p0=[0.05, 0.03])
        fits[k] = {"s": float(p[0]), "c": float(abs(p[1])), "err": np.sqrt(np.diag(c)).tolist(), "used": [n for n, g in zip(names, good) if g]}
        print(f"fit {k}: s {p[0] * 100:.2f} %/sqrt(MeV)  c {abs(p[1]) * 100:.2f} %   (sources {', '.join(fits[k]['used'])})")
        ax.plot(E, y * 100, mk, label=f"data {k}")
        ee = np.linspace(0.5, 9, 100); ax.plot(ee, res(ee, *p) * 100, "-", alpha=0.6, label=f"{k}: {p[0] * 100:.1f}%/sqrt(E) + {abs(p[1]) * 100:.1f}%")
        g = R["data"]["n-Gd"]; ax.plot(g["E"], g[k][1] / g[k][0] * 100, mk, mfc="none", ms=10, label=f"n-Gd {k} (not fitted)")
    for n in R["data"]:
        ax.annotate(n, (R["data"][n]["E"], R["data"][n]["G"][1] / R["data"][n]["G"][0] * 100), fontsize=7)
    ax.set_xlabel("E [MeV] (line energy; n-Gd nominal 8)"); ax.set_ylabel("sigma / mu [%] (Gaussian top)"); ax.grid(alpha=0.3)
    ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(od, "resol.png"), dpi=110)
    R["fit"] = fits
    json.dump(R, open(os.path.join(od, "resol.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
