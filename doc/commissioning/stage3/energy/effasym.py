#!/usr/bin/env python3
"""Relative PMT efficiency eps_B/eps_A from the centre sources, then the MC position correction on the data.

Order: gain (SPE x in-situ) -> relative efficiency -> charge asymmetry a -> position correction h(a) -> absolute scale.
1. For each centre-source run: background-subtracted a = (N_B - N_A)/S of the events in the top of the S peak
   (mu +- 1 sigma), median. Same for the renesim source MC (efficiency 1, A-B symmetric) -> the source offset in a.
   eps_B/eps_A = [(1 + a_data)/(1 - a_data)] / [(1 + a_MC)/(1 - a_MC)].
2. Data N_B / (eps_B/eps_A) -> A-B symmetric like the MC. Neutron runs (Cf252 4231, AmBe 4223): G peak vs a
   before and after, and after E_ref = G/(1 + c2 a^2) with the uniform-MC c2 (posresp).
Selection as posresp.loose (no pulse-peak cuts).

    effasym.py OUTDIR
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from common import load, SPE
from srcmc import SRC, BKG, INSITU, NTMC, fit_peak
from posresp import loose, vars_, profile, AB

C2 = 2.25           # uniform e- 2 MeV, posresp / uvtest base
EXTRA = {"Cs137 apr": (3917, "Cs137", 150, 4), "Co60 apr": (3943, "Co60", 900, 10)}
LOW = ("Cs137", "Ge68", "Zn65", "Cs137 apr")    # below the B compression; Na22/Co60/Th232 shown, not used
ABIN = np.linspace(-0.6, 0.6, 241)


def na_nb(t, s, g):
    return t["Qsum_0"][s] / g[0], t["Qsum_1"][s] / g[1]


def wmedian(x, h):
    c = np.cumsum(np.clip(h, 0, None)); return float(np.interp(0.5 * c[-1], c, x))


def a_data(run, lo, bw):
    g = (SPE[0] * INSITU[0], SPE[1] * INSITU[1]); bins = np.arange(0, 5000, bw); x = 0.5 * (bins[1:] + bins[:-1])
    runs = [(run, 1.0)] + [(b, -1.0 / len(BKG)) for b in BKG]
    d = []
    for r, w in runs:
        t, m = load(r); s = loose(t); nA, nB = na_nb(t, s, g); S, G, a = vars_(nA, nB)
        d.append((S, a, w / float(m["livetime"])))
    hS = sum(w * np.histogram(S, bins)[0] for S, a, w in d)
    mu, sg = fit_peak(x, hS, lo)
    ha = sum(w * np.histogram(a[(S > mu - sg) & (S < mu + sg)], ABIN)[0] for S, a, w in d)
    return wmedian(0.5 * (ABIN[1:] + ABIN[:-1]), ha), mu, sg


def a_mc(tags, lo, bw):
    bins = np.arange(0, 5000, bw); x = 0.5 * (bins[1:] + bins[:-1]); S_, a_ = [], []
    for tag in tags:
        t, _ = ntuple.load(os.path.join(NTMC, f"mc_{tag}.npz")); s = loose(t)
        S, G, a = vars_(*na_nb(t, s, (46.2, 46.2))); S_.append(S); a_.append(a)
    S, a = np.concatenate(S_), np.concatenate(a_)
    mu, sg = fit_peak(x, np.histogram(S, bins)[0].astype(float), lo)
    return float(np.median(a[(S > mu - sg) & (S < mu + sg)]))


def ratio(ad, am):
    return ((1 + ad) / (1 - ad)) / ((1 + am) / (1 - am))


def main():
    od = sys.argv[1]; R = {"sources": {}}
    srcs = {n: (v[0], list(v[1]), v[3], v[4]) for n, v in SRC.items() if n != "Th232"}
    srcs.update({n: (v[0], [f"src_{v[1]}"], v[2], v[3]) for n, v in EXTRA.items()})
    print(f"{'':10} {'run':>5} {'a data':>7} {'a MC':>7} {'eB/eA':>6}")
    for n, (run, tags, lo, bw) in srcs.items():
        ad, mu, sg = a_data(run, lo, bw); am = a_mc(tags, lo, bw)
        R["sources"][n] = {"run": run, "a_data": ad, "a_mc": am, "eps_ratio": ratio(ad, am), "S_peak": mu}
        print(f"{n:10} {run:5d} {ad:+7.4f} {am:+7.4f} {ratio(ad, am):6.3f}" + ("" if n in LOW else "   (not used)"))
    may = [R["sources"][n]["eps_ratio"] for n in ("Cs137", "Ge68", "Zn65") if R["sources"][n]["run"] > 4100]
    r = float(np.mean(may)); R["eps_ratio_may"] = r
    print(f"eps_B/eps_A (May, low-energy sources): {r:.3f}   renesim tune 0.899/0.736 = {0.899 / 0.736:.3f}")
    ac = 0.5 * (AB[1:] + AB[:-1]); R["a"] = ac.tolist(); R["neutron"] = {}
    for run in (4231, 4223):
        t, _ = load(run); s = loose(t); nA, nB = na_nb(t, s, (SPE[0] * INSITU[0], SPE[1] * INSITU[1]))
        out = {}
        for k, (x, y) in {"raw": (nA, nB), "sym": (nA, nB / r)}.items():
            S, G, a = vars_(x, y)
            out[k] = {p: profile(G, a, p) for p in ("nH", "nGd")}
            if k == "sym":
                out["sym_Eref"] = {p: profile(G / (1 + C2 * a ** 2), a, p) for p in ("nH", "nGd")}
        R["neutron"][run] = out
        print(f"\nrun {run}  G peak / mean(|a| < 0.05)   a: " + " ".join(f"{v:+.2f}" for v in ac))
        for k, v in out.items():
            for p in ("nH", "nGd"):
                y = np.array(v[p], float); y = y / np.nanmean(y[np.abs(ac) < 0.05])
                print(f"  {k:9} {p:4} " + " ".join(f"{q:5.3f}" if np.isfinite(q) and abs(q - 1) < 0.2 else "    -" for q in y))
    eff = (0.736, 0.899); rm = eff[1] / eff[0]
    for tag in ("nthermal", "nthermal_gc"):
        t, _ = ntuple.load(os.path.join(NTMC, f"mc_{tag}.npz")); s = loose(t, *eff)
        nA, nB = t["Qsum_0"][s] / 46.2 * eff[0], t["Qsum_1"][s] / 46.2 * eff[1]
        S, G, a = vars_(nA, nB / rm)
        out = {"sym": {p: profile(G, a, p) for p in ("nH", "nGd")},
               "sym_Eref": {p: profile(G / (1 + C2 * a ** 2), a, p) for p in ("nH", "nGd")}}
        R["neutron"][f"MC {tag}"] = out
        print(f"\nMC {tag} (x May eff, sym by {rm:.3f})")
        for k, v in out.items():
            for p in ("nH", "nGd"):
                y = np.array(v[p], float); y = y / np.nanmean(y[np.abs(ac) < 0.05])
                print(f"  {k:9} {p:4} " + " ".join(f"{q:5.3f}" if np.isfinite(q) and abs(q - 1) < 0.2 else "    -" for q in y))
    json.dump(R, open(os.path.join(od, "effasym.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
