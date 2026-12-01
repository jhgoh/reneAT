#!/usr/bin/env python3
"""Centre-source peaks per PMT (N_A, N_B separately), data vs the renesim kB / Cherenkov scan.

Same sources, selection, background and peak fit as srcmc.py. Data p.e. with the in-situ LS-era gain,
MC p.e. with its own SPE charge. For each PMT and setting: data/MC per source, mean (scale) and slope vs ln E.
Also the peak width (sigma/mu) and the PMT pulse height of the peak events (compression check).

    srcab.py OUT.json
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from common import load, sel, SPE
from srcmc import SRC, BKG, INSITU, NTMC, fit_peak

SETS = {"default": 1.0, "kb1.5": 1.5, "kb2": 2.0, "kb3": 3.0, "nocher": 1.0}
EPK = {"Th232": 3.197}   # Tl208 2.614 + 0.583 sum
LO1 = {"Th232": 650}     # per-PMT search limit [p.e.] (default 0.4 x LO of srcmc); Th232 has strong lower lines


def data_n(run):
    t, m = load(run); s = sel(t)
    n = [t[f"Qsum_{i}"][s] / (SPE[i] * INSITU[i]) for i in (0, 1)]
    return n, [t[f"Height_{i}"][s] for i in (0, 1)], float(m["livetime"])


def mc_n(tag, sfx, gain):
    t, m = ntuple.load(os.path.join(NTMC, f"mc_{tag}{sfx}.npz")); s = sel(t)
    return [t[f"Qsum_{i}"][s] / gain for i in (0, 1)], [t[f"Height_{i}"][s] for i in (0, 1)]


def mc_gain(sfx):
    t, _ = ntuple.load(os.path.join(NTMC, f"mc_src_Cs137{sfx}.npz"))
    k = sel(t) & (t["NPEA"] > 50) & (t["NPEB"] > 50)
    return float(np.median(np.r_[t["Qsum_0"][k] / t["NPEA"][k], t["Qsum_1"][k] / t["NPEB"][k]]))


def peak(x, h, lo, n, ht):
    mu, s = fit_peak(x, h, lo)
    pk = np.abs(n - mu) < s
    return {"mu": mu, "sigma": s, "h50": float(np.median(ht[pk])) if pk.any() else np.nan,
            "h99": float(np.percentile(ht[pk], 99)) if pk.any() else np.nan}


def main():
    if len(sys.argv) > 2:
        return summary(json.load(open(sys.argv[1])))
    bk = [data_n(b) for b in BKG]
    out = {}
    for name, (run, tags, E, lo, bw) in SRC.items():
        bins = np.arange(0, 2500, bw / 2); x = 0.5 * (bins[1:] + bins[:-1])
        n, ht, L = data_n(run)
        r = {"E": EPK.get(name, E), "data": {}, "mc": {}}
        for i, p in enumerate("AB"):
            h = np.histogram(n[i], bins)[0] / L - sum(np.histogram(b[0][i], bins)[0] / b[2] for b in bk) / len(bk)
            r["data"][p] = peak(x, h, LO1.get(name, 0.4 * lo), n[i], ht[i])
        for st in SETS:
            sfx = "" if st == "default" else "_" + st
            g = mc_gain(sfx); ev = [mc_n(tg, sfx, g) for tg in tags]
            r["mc"][st] = {}
            for i, p in enumerate("AB"):
                h = sum(w * np.histogram(e[0][i], bins)[0] for (tg, w), e in zip(tags.items(), ev))
                r["mc"][st][p] = peak(x, h, LO1.get(name, 0.4 * lo), np.concatenate([e[0][i] for e in ev]),
                                      np.concatenate([e[1][i] for e in ev]))
        out[name] = r
        print(name, {p: round(r["data"][p]["mu"]) for p in "AB"},
              {st: {p: round(r["mc"][st][p]["mu"]) for p in "AB"} for st in SETS}, flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    summary(out)


def summary(out):
    n = list(out); E = np.array([out[k]["E"] for k in n])
    for p in "AB":
        print(f"\n== PMT {p}: data/MC per source ({', '.join(n)}), scale, slope / ln E")
        for st in SETS:
            q = np.array([out[k]["data"][p]["mu"] / out[k]["mc"][st][p]["mu"] for k in n])
            c, cov = np.polyfit(np.log(E), q / q.mean(), 1, cov=True)
            k5 = np.array([x not in ("Na22",) for x in n])
            c5 = np.polyfit(np.log(E[k5]), q[k5] / q[k5].mean(), 1)
            print(f"{st:8} {' '.join(f'{v:.3f}' for v in q)} | {q.mean():.3f} {c[0] * 100:+5.1f} +- {np.sqrt(cov[0, 0]) * 100:.1f} %"
                  f"  (no Na22 {c5[0] * 100:+5.1f} %)")
        print(f"width sigma/mu [%] data | MC default | MC default scaled to data p.e. (x sqrt(MC/data)); height median/99% data, MC")
        for k in n:
            d = out[k]["data"][p]; m = out[k]["mc"]["default"][p]
            rd, rm = d["sigma"] / d["mu"] * 100, m["sigma"] / m["mu"] * 100
            print(f"  {k:6} {rd:5.1f} | {rm:5.1f} | {rm * np.sqrt(m['mu'] / d['mu']):5.1f}   "
                  f"h {d['h50']:5.0f}/{d['h99']:5.0f}  {m['h50']:5.0f}/{m['h99']:5.0f}")


if __name__ == "__main__":
    main()
