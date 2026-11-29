#!/usr/bin/env python3
"""Depth (z) scan through the vertical source tube at x = 0: full-energy peak position in A, B, A+B, 2 sqrt(AB)
and the asymmetry a = (B-A)/(A+B), per depth. Background 4067+4099 (same trigger setup) subtracted.
Usage: depth.py OUT.json"""
import json, sys
import numpy as np
from common import *

BKG = (4067, 4099)
SCANS = {
    "Cs137": ({3912: 100, 3914: 200, 3916: 300, 3917: 350, 3918: 400, 3919: 500}, 0.662),
    "Co60": ({3937: 100, 3938: 150, 3939: 200, 3941: 250, 3942: 300, 3943: 350, 3946: 400, 3947: 450,
              3950: 500, 3953: 550}, 1.253),
    "Na22": ({3977: 100, 3979: 200, 3980: 300, 3981: 350, 3982: 400, 3983: 450, 3984: 500, 3985: 550}, None),
}


def peakfit(x, h, lo, hi):
    """Gaussian fit around the maximum of h in [lo, hi]: iterate the window to mu +- 1.2 sigma."""
    from scipy.optimize import curve_fit
    s = (x > lo) & (x < hi)
    i = np.nonzero(s)[0][np.argmax(h[s])]
    mu, sg = x[i], 0.1 * x[i]
    for _ in range(4):
        w = (x > mu - 1.2 * sg) & (x < mu + 1.2 * sg)
        try:
            p, _ = curve_fit(lambda z, A, m, s_: A * np.exp(-0.5 * ((z - m) / s_) ** 2), x[w], h[w], p0=[h[i], mu, sg])
        except Exception:
            return np.nan, np.nan
        mu, sg = p[1], abs(p[2])
    return mu, sg


def main():
    out = {}
    for src, (runs, E) in SCANS.items():
        out[src] = {}
        for run, z in runs.items():
            r = {"depth_mm": z}
            for key, bins, lo, hi in (("S", np.arange(0, 1500, 4), 150, 1400), ("G", np.arange(0, 1500, 4), 150, 1400),
                                      ("nA", np.arange(0, 800, 2), 60, 700), ("nB", np.arange(0, 800, 2), 80, 700)):
                h, e, _, _ = sub(run, BKG, key, bins)
                x = 0.5 * (bins[1:] + bins[:-1])
                # highest-energy prominent peak: search above 60 % of the global maximum position
                j = np.argmax(np.where(x > lo, h, 0))
                if src != "Cs137":
                    hh = np.where(x > lo, h, 0)
                    cand = np.nonzero(hh > 0.5 * hh.max())[0]
                    j = cand[-1]
                mu, sg = peakfit(x, h, x[j] * 0.85, min(hi, x[j] * 1.25))
                r[key] = [float(mu), float(sg)]
            t, m = load(run); f = feats(t); s = sel(t)
            pk = s & (np.abs(f["S"] - r["S"][0]) < 1.5 * r["S"][1])
            r["a_med"] = float(np.median(f["a"][pk])); r["a_sd"] = float(0.5 * np.diff(np.percentile(f["a"][pk], [16, 84]))[0])
            r["n_peak"] = int(pk.sum())
            out[src][run] = r
            print(src, run, z, " ".join(f"{k} {r[k][0]:.1f}({100 * r[k][1] / r[k][0]:.1f}%)" for k in ("S", "G", "nA", "nB")),
                  f"a {r['a_med']:.3f}+-{r['a_sd']:.3f}", flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
