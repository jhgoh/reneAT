#!/usr/bin/env python3
"""Position response of the geometric mean G = 2 sqrt(N_A N_B): uniform MC and neutron-capture data.

1. Uniform electrons in the target (renesim e1/e2/e5MeV, full deposit): G/E_quench and S/E_quench vs reco a and
   vs true x (Trig_CenX). Fit G/E = c0 (1 + c2 a^2) -> reference correction E_ref = G / (1 + c2 a^2).
   Resolution (16-84 % half width / median) over the whole target for S, G and G/(1 + c2 a^2).
2. n-H (2.2 MeV) and n-Gd (~8 MeV) G peak vs a, data (Cf252 4231, AmBe 4223, 350 mm) vs thermal-neutron MC
   (target + gamma catcher, uniform). MC p.e. scaled by the May PMT efficiencies (A 0.736, B 0.899) so that
   MC and data have the same p.e. and a offset. No B compression in the MC.

Selection: EventType 1, both heights < 3800, Q > 0. No pulse-peak cuts: the A-B peak-sample cut of common.sel
removes most events at |x| > 400 mm (MC: 8 % kept) and must not be used for position studies.

    posresp.py OUTDIR
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from common import load, SPE
from srcmc import NTMC, fit_peak, INSITU

GMC = 46.2              # MC SPE charge [ADC x sample]
EFF = (0.736, 0.899)    # renesim tune, May
NRUNS = {4231: "Cf252", 4223: "AmBe"}
AB = np.array([-0.35, -0.25, -0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.35])
PK = {"nH": (950, 1500, 10), "nGd": (3300, 4700, 20)}


def loose(t, hA=1.0, hB=1.0):
    return ((t["EventType"] == 1) & (t["Height_0"] * hA < 3800) & (t["Height_1"] * hB < 3800)
            & (t["Qsum_0"] > 0) & (t["Qsum_1"] > 0))


def vars_(nA, nB):
    S = nA + nB
    return S, 2 * np.sqrt(nA * nB), (nB - nA) / S


def hw(v):
    p = np.percentile(v, [16, 50, 84]); return (p[2] - p[0]) / 2 / p[1]


def uniform():
    out = {}
    ac = 0.5 * (AB[1:] + AB[:-1])
    for tag in ("e1MeV", "e2MeV", "e5MeV"):
        t, _ = ntuple.load(os.path.join(NTMC, f"mc_{tag}.npz"))
        E0 = float(tag[1]); k = loose(t) & (np.abs(t["Edep"] - E0) < 0.02)
        S, G, a = vars_(t["Qsum_0"][k] / GMC, t["Qsum_1"][k] / GMC); Eq = t["Equench"][k]; x = t["CenX"][k]
        g = G / Eq; m = np.median(g)
        prof = [float(np.median(g[(a > AB[i]) & (a < AB[i + 1])]) / m) if ((a > AB[i]) & (a < AB[i + 1])).sum() > 50
                else np.nan for i in range(len(ac))]
        ok = np.isfinite(prof) & (np.abs(ac) < 0.3)
        c = np.polyfit(ac[ok] ** 2, np.array(prof)[ok], 1); c2 = c[0] / c[1]
        Eref = G / (1 + c2 * a ** 2)
        xb = np.arange(-650, 651, 100); xc = 0.5 * (xb[1:] + xb[:-1])
        xs = lambda v: [float(np.median(v[(x > xb[i]) & (x < xb[i + 1])]) / np.median(v)) if
                        ((x > xb[i]) & (x < xb[i + 1])).sum() > 50 else np.nan for i in range(len(xc))]
        r = {"n": int(k.sum()), "n_all": int(len(k)), "c2": float(c2), "a": ac.tolist(), "G_vs_a": prof,
             "x": xc.tolist(), "S_vs_x": xs(S / Eq), "G_vs_x": xs(g), "Eref_vs_x": xs(Eref / Eq),
             "a_vs_x": [float(np.median(a[(x > xb[i]) & (x < xb[i + 1])])) if ((x > xb[i]) & (x < xb[i + 1])).sum() > 50
                        else np.nan for i in range(len(xc))],
             "res": {"S": hw(S / Eq), "G": hw(g), "Eref": hw(Eref / Eq)},
             "res_x": {f"{lo}-{lo + 200}": {v: hw(w[q] / Eq[q]) for v, w in (("S", S), ("G", G), ("Eref", Eref))}
                       for lo in (0, 200, 400) for q in [(np.abs(x) >= lo) & (np.abs(x) < lo + 200)]}}
        out[tag] = r
        print(f"{tag}: kept {r['n']}/{r['n_all']}  c2 {c2:.2f}  res S {r['res']['S']:.3f} G {r['res']['G']:.3f} "
              f"G/(1+c2 a^2) {r['res']['Eref']:.3f}", flush=True)
        for kx, v in r["res_x"].items():
            print(f"   |x| {kx}: S {v['S']:.3f} G {v['G']:.3f} Eref {v['Eref']:.3f}")
    return out


def profile(G, a, name):
    lo, hi, bw = PK[name]; bins = np.arange(0.8 * lo, hi, bw); x = 0.5 * (bins[1:] + bins[:-1]); out = []
    for i in range(len(AB) - 1):
        q = (a > AB[i]) & (a < AB[i + 1])
        if q.sum() < 300:
            out.append(np.nan); continue
        h = np.histogram(G[q], bins)[0].astype(float)
        if h[x > lo].sum() < 200:
            out.append(np.nan); continue
        out.append(fit_peak(x, h, lo)[0])
    return out


def neutrons():
    out = {}
    for r, src in NRUNS.items():
        t, _ = load(r); s = loose(t)
        S, G, a = vars_(t["Qsum_0"][s] / (SPE[0] * INSITU[0]), t["Qsum_1"][s] / (SPE[1] * INSITU[1]))
        out[f"data {r} {src}"] = {k: profile(G, a, k) for k in PK}
    for tag in ("nthermal", "nthermal_gc"):
        t, _ = ntuple.load(os.path.join(NTMC, f"mc_{tag}.npz")); s = loose(t, *EFF)
        S, G, a = vars_(t["Qsum_0"][s] / GMC * EFF[0], t["Qsum_1"][s] / GMC * EFF[1])
        out[f"MC {tag}"] = {k: profile(G, a, k) for k in PK}
    ac = 0.5 * (AB[1:] + AB[:-1])
    print("\nG peak vs a [p.e.]   a bins: " + " ".join(f"{v:+.2f}" for v in ac))
    for k in PK:
        for n, v in out.items():
            print(f"{k:4} {n:22} " + " ".join(f"{x:5.0f}" if np.isfinite(x) else "    -" for x in v[k]))
    return out


def main():
    od = sys.argv[1]
    res = {"uniform": uniform(), "neutron": neutrons(), "a_bins": AB.tolist()}
    json.dump(res, open(os.path.join(od, "posresp.json"), "w"), indent=1)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    for tag, r in res["uniform"].items():
        ax[0].plot(r["x"], r["G_vs_x"], "o-", label=f"G {tag}"); ax[0].plot(r["x"], r["S_vs_x"], "x--", label=f"S {tag}")
        ax[1].plot(r["a"], r["G_vs_a"], "o-", label=f"{tag}  c2 {r['c2']:.2f}")
    ax[0].set_xlabel("true x [mm] (A at -910, B at +910)"); ax[0].set_ylabel("response / median (uniform e-, MC)")
    ax[1].set_xlabel("reco a = (N_B - N_A)/S"); ax[1].set_ylabel("G / E_quench / median (MC)")
    ac = 0.5 * (AB[1:] + AB[:-1])
    for n, v in res["neutron"].items():
        for k, mk in (("nH", "o-"), ("nGd", "s--")):
            y = np.array(v[k], float)
            if np.isnan(y).all():
                continue
            y = y / np.nanmedian(y[(ac > 0) & (ac < 0.15)])   # bottom of the U (data a offset ~ +0.1)
            y[np.abs(y - 1) > 0.2] = np.nan                     # failed fits (window edge)
            ax[2].plot(ac, y, mk, label=f"{k} {n}", alpha=0.8)
    ax[2].set_xlabel("reco a (data in-situ gain; MC x May efficiency)"); ax[2].set_ylabel("G peak / mean of 0 < a < 0.15")
    ax[2].set_ylim(0.85, 1.2)
    for x in ax:
        x.grid(alpha=0.3); x.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(od, "posresp.png"), dpi=110)


if __name__ == "__main__":
    main()
