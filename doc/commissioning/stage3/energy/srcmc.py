#!/usr/bin/env python3
"""Centre-source peaks, data vs renesim MC (handoff_reneAT_mc_2026-12-01, default light yield and kB).

Same ntuple (python/ntuple.py) and selection (common.sel) for both. Data: background-subtracted rate (4067, 4099),
p.e. from the LED gain (A 50.2, B 58.4) and from the in-situ LS-era gain (x 0.906, x 0.985, stage3/gain).
MC: p.e. from its own SPE charge (Qsum / Trig_NPE, ~46.2 ADC x sample both PMTs), and the truth Trig_NPE.
Peak: Gaussian fit to the top of the highest-energy peak above LO (iterated over mu +- 1 sigma).

    srcmc.py OUT.json [SET]   (after mk.py for the data runs and ntuples of the MC in cache/commissioning/stage3/nt_mc/)
SET: renesim kB/Cherenkov scan setting (kb1.5, kb2, kb3, nocher; MC tags get the suffix _SET). Default: renesim defaults.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import ntuple
from common import load, feats, sel, sub, SPE

NTMC = os.path.join(os.path.dirname(__file__), "../../../../cache/commissioning/stage3/nt_mc")
INSITU = (0.906, 0.985)
BKG = [4067, 4099]
# name: (data run, MC tags with weights, energy of the fitted peak [MeV], lower search limit in S [p.e.], bin)
SRC = {"Cs137": (4185, {"src_Cs137": 1}, 0.662, 150, 4),
       "Ge68": (4226, {"src_Ga68": 1}, 1.022, 300, 6),
       "Zn65": (4062, {"src_Zn65": 1}, 1.116, 350, 6),
       "Na22": (3981, {"src_Na22": 1}, 2.297, 850, 10),
       "Co60": (4146, {"src_Co60": 1}, 2.505, 900, 10),
       "Th232": (3995, {"src_Ac228": 1, "src_Pb212": 1, "src_Bi212": 1, "src_Tl208": 0.3594}, 2.614, 1000, 10)}


def fit_peak(x, h, lo):
    sm = np.convolve(h, np.ones(5) / 5, "same")
    ok = x > lo
    mu = x[ok][sm[ok].argmax()]; s = 0.06 * mu
    for _ in range(30):
        m = (x > mu - s) & (x < mu + s) & (h > 0)
        if m.sum() < 4:
            break
        p = np.polyfit(x[m], np.log(h[m]), 2, w=np.sqrt(np.clip(h[m], 1e-9, None)))
        if p[0] >= 0:
            break
        mu2, s2 = -p[1] / (2 * p[0]), np.sqrt(-1 / (2 * p[0]))
        done = abs(mu2 - mu) < 0.05
        mu, s = mu2, s2
        if done:
            break
    return float(mu), float(s)


SET = sys.argv[2] if len(sys.argv) > 2 else ""
SFX = "_" + SET if SET else ""


def mc_feats(tag, gain):
    t, m = ntuple.load(os.path.join(NTMC, f"mc_{tag}{SFX}.npz"))
    s = sel(t)
    nA, nB = t["Qsum_0"] / gain, t["Qsum_1"] / gain
    return {"S": (nA + nB)[s], "a": ((nB - nA) / (nA + nB))[s], "St": (t["NPEA"] + t["NPEB"])[s],
            "n_primary": m.get("n_primary", 1)}


def main():
    out = {}
    tc, _ = ntuple.load(os.path.join(NTMC, f"mc_src_Cs137{SFX}.npz"))
    k = sel(tc) & (tc["NPEA"] > 50) & (tc["NPEB"] > 50)
    gmc = float(np.median(np.r_[tc["Qsum_0"][k] / tc["NPEA"][k], tc["Qsum_1"][k] / tc["NPEB"][k]]))
    print(f"MC SPE charge {gmc:.2f} ADC x sample (both PMTs); data LED gain A {SPE[0]}, B {SPE[1]}")
    print(f"{'':6} {'E':>6} | {'data S':>7} {'(LED)':>6} {'in-situ':>7} {'a':>6} | {'MC S':>6} {'truth':>6} {'a':>6} | "
          f"data/MC (in-situ)  p.e./MeV data, MC  sigma/S data, MC")
    for name, (run, tags, E, lo, bw) in SRC.items():
        bins = np.arange(0, 4000, bw); x = 0.5 * (bins[1:] + bins[:-1])
        h, _, _, _ = sub(run, BKG, "S", bins)
        mu_d, s_d = fit_peak(x, h, lo)
        # in-situ gain: rescale S per event
        corr = lambda f: {**f, "S": f["nA"] / INSITU[0] + f["nB"] / INSITU[1]}
        t, _ = load(run); f = corr(feats(t)); ss = sel(t)
        hb = 0
        for b in BKG:
            tb, mb = load(b); fb = corr(feats(tb)); hb = hb + np.histogram(fb["S"][sel(tb)], bins)[0] / float(mb["livetime"])
        _, md = load(run)
        hi = np.histogram(f["S"][ss], bins)[0] / float(md["livetime"]) - hb / len(BKG)
        mu_i, s_i = fit_peak(x, hi, lo)
        pk = np.abs(f["S"][ss] - mu_i) < s_i
        a_d = float(np.median(((f["nB"] / INSITU[1] - f["nA"] / INSITU[0]) / f["S"])[ss][pk]))
        hm = 0; ht = 0; am = []
        for tag, w in tags.items():
            g = mc_feats(tag, gmc)
            hm = hm + w * np.histogram(g["S"], bins)[0]; ht = ht + w * np.histogram(g["St"], bins)[0]
            am.append(g)
        mu_m, s_m = fit_peak(x, hm, lo); mu_t, _ = fit_peak(x, ht, lo)
        a_m = float(np.median(np.concatenate([g["a"][np.abs(g["S"] - mu_m) < s_m] for g in am])))
        out[name] = {"E": E, "data_run": run, "data_S_led": mu_d, "data_S_insitu": mu_i, "data_sigma": s_i, "data_a": a_d,
                     "mc_S": mu_m, "mc_S_truth": mu_t, "mc_sigma": s_m, "mc_a": a_m}
        print(f"{name:6} {E:6.3f} | {mu_d:7.0f} {'':6} {mu_i:7.0f} {a_d:6.3f} | {mu_m:6.0f} {mu_t:6.0f} {a_m:6.3f} | "
              f"{mu_i / mu_m:6.3f}            {mu_i / E:5.0f} {mu_m / E:5.0f}      {s_i / mu_i * 100:4.1f} {s_m / mu_m * 100:4.1f} %")
    out["mc_spe"] = gmc; out["set"] = SET or "default"
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
