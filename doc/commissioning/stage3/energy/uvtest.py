#!/usr/bin/env python3
"""TEST: what if the target end caps blocked UV? renesim baseline vs a virtual UV absorber in the 8 mm end caps
(mc_prod/reneAT_uvtest_2026-12-02: opaque below 390 or 400 nm; not measured, generic UV-filter acrylic).

Same MC tags in both: uniform e- 2 MeV and thermal neutrons in the target, Cs137 and Co60 at the centre.
Compared: light yield (truth NPE / E_quench, per PMT), U-shape c2 of G vs a (posresp), resolution, n-Gd/n-H,
Co60/Cs137 peak ratio, pulse tail fraction (Rtail).

    uvtest.py OUT.json   (ntuples mc_<tag>.npz, mc_<tag>_uv390.npz, mc_<tag>_uv400.npz in nt_mc)
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from srcmc import NTMC, fit_peak
from posresp import loose, vars_, hw, GMC

VARS = {"base": "", "uv390": "_uv390", "uv400": "_uv400"}
AC = np.array([-0.25, -0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15, 0.25])


def ld(tag, sfx):
    t, _ = ntuple.load(os.path.join(NTMC, f"mc_{tag}{sfx}.npz")); return t


def peak(v, lo, hi, bw):
    bins = np.arange(0.8 * lo, hi, bw); x = 0.5 * (bins[1:] + bins[:-1])
    return fit_peak(x, np.histogram(v, bins)[0].astype(float), lo)[0]


def electrons(sfx):
    t = ld("e2MeV", sfx); k = loose(t) & (np.abs(t["Edep"] - 2) < 0.02); Eq = t["Equench"][k]
    S, G, a = vars_(t["Qsum_0"][k] / GMC, t["Qsum_1"][k] / GMC); x = t["CenX"][k]
    ac = 0.5 * (AC[1:] + AC[:-1])
    prof = np.array([np.median((G / Eq)[(a > AC[i]) & (a < AC[i + 1])]) for i in range(len(ac))])
    c = np.polyfit(ac ** 2, prof / np.median(G / Eq), 1); c2 = c[0] / c[1]
    xb = [0, 200, 400, 600]
    gx = [float(np.median((G / Eq)[(np.abs(x) >= xb[i]) & (np.abs(x) < xb[i + 1])])) for i in range(3)]
    return {"npe_per_mev": float(np.median((t["NPEA"] + t["NPEB"])[k] / Eq)),
            "npeA": float(np.median(t["NPEA"][k] / Eq)), "npeB": float(np.median(t["NPEB"][k] / Eq)),
            "c2": float(c2), "G_vs_absx": [g / gx[0] for g in gx],
            "res_G": hw(G / Eq), "res_Eref": hw(G / (1 + c2 * a ** 2) / Eq),
            "rtail": float(np.median(np.r_[t["Rtail_0"][k], t["Rtail_1"][k]]))}


def neutrons(sfx):
    t = ld("nthermal", sfx); s = loose(t)
    S, G, a = vars_(t["Qsum_0"][s] / GMC, t["Qsum_1"][s] / GMC); c = np.abs(a) < 0.1
    h = peak(G[c], 1100, 1800, 10); gd = peak(G[c], 4000, 6000, 20)
    return {"nH_G": h, "nGd_G": gd, "Gd_over_H": gd / h}


def sources(sfx):
    out = {}
    for src, lo, bw in (("Cs137", 200, 4), ("Co60", 1100, 10)):
        t = ld(f"src_{src}", sfx); s = loose(t)
        S, G, a = vars_(t["Qsum_0"][s] / GMC, t["Qsum_1"][s] / GMC)
        out[src] = peak(S, lo, 3500, bw)
    out["Co_over_Cs"] = out["Co60"] / out["Cs137"]
    return out


def main():
    R = {}
    for v, sfx in VARS.items():
        R[v] = {"e2MeV": electrons(sfx), "n": neutrons(sfx), "src": sources(sfx)}
    json.dump(R, open(sys.argv[1], "w"), indent=1)
    b = R["base"]
    rows = [("p.e./MeV (truth, A+B)", lambda r: r["e2MeV"]["npe_per_mev"], "ratio"),
            ("  A", lambda r: r["e2MeV"]["npeA"], "ratio"), ("  B", lambda r: r["e2MeV"]["npeB"], "ratio"),
            ("U-shape c2 (G vs a)", lambda r: r["e2MeV"]["c2"], "abs"),
            ("G |x| 200-400 / 0-200", lambda r: r["e2MeV"]["G_vs_absx"][1], "abs"),
            ("G |x| 400-600 / 0-200", lambda r: r["e2MeV"]["G_vs_absx"][2], "abs"),
            ("res G 2 MeV (target)", lambda r: r["e2MeV"]["res_G"], "abs"),
            ("res G/(1+c2 a^2)", lambda r: r["e2MeV"]["res_Eref"], "abs"),
            ("Rtail median", lambda r: r["e2MeV"]["rtail"], "abs"),
            ("n-H G peak (|a|<0.1)", lambda r: r["n"]["nH_G"], "ratio"),
            ("n-Gd G peak (|a|<0.1)", lambda r: r["n"]["nGd_G"], "ratio"),
            ("n-Gd / n-H", lambda r: r["n"]["Gd_over_H"], "ratio"),
            ("Cs137 S peak", lambda r: r["src"]["Cs137"], "ratio"),
            ("Co60 S peak", lambda r: r["src"]["Co60"], "ratio"),
            ("Co60 / Cs137", lambda r: r["src"]["Co_over_Cs"], "ratio")]
    print(f"{'':26} {'base':>9} {'uv390':>9} {'uv400':>9}   (ratio to base)")
    for name, f, kind in rows:
        vals = [f(R[v]) for v in VARS]
        rat = "" if kind == "abs" else "   " + " ".join(f"{x / vals[0]:.3f}" for x in vals[1:])
        print(f"{name:26} " + " ".join(f"{x:9.4g}" for x in vals) + rat)


if __name__ == "__main__":
    main()
