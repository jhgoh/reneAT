#!/usr/bin/env python3
"""Energy-scale stability in the LS era (April-June 2026): the same peaks vs time.

All data in S = N_A + N_B with the mean in-situ gain (A 0.906, B 0.985), so an SPE-gain change does not
cancel and a light change shows directly. Each series is divided by its own median.
- central sources (350 mm): Cs137 0.662, Zn65 1.116, Co60 sum 2.505 (background-subtracted, Gaussian top)
- n-H 2.223 (Cf252, AmBe): G = 2 sqrt(N_A N_B), Gaussian top above 900 p.e.
- background runs: K40 1.461 and Tl208 2.614 (Gaussian + exponential in a window), long runs split by subrun
  (1 subrun ~ 1 min)

    timeline.py OUTDIR   (ntuples from mk.py in cache/commissioning/stage3/nt)
"""
import json, os, sys, datetime as dt
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from common import load, sel, SPE, NT
from srcmc import fit_peak, BKG

INSITU = (0.906, 0.985)
SRC = {"Cs137 0.662": ([3917, 4000, 4002, 4004, 4101, 4107, 4119, 4131, 4185, 4195, 4207], 150, 4, "S"),
       "Zn65 1.116": ([3930, 4062, 4133, 4216], 350, 6, "S"),
       "Co60 2.505": ([3943, 4011, 4017, 4022, 4135, 4146, 4158, 4169], 900, 10, "S"),
       "n-H 2.223": ([3956, 3969, 4223, 4231], 900, 10, "G")}
BKGRUNS = [3893, 3903, 4067, 4099]
BPK = {"K40 1.461": (560, 900), "Tl208 2.614": (1050, 1600)}
CHUNK = 40   # files per time bin for the long background runs


def runsheet():
    rs = json.load(open(os.path.join(NT, "../../../runsheet/runs.json")))["runs"]
    out = {}
    for r, v in rs.items():
        try:
            d = [int(x) for x in v["Start Date (YYYY-MM-DD)"].replace(" ", "").strip(".").split(".")]
            h, m = (int(x) for x in v["Start Time (hh:mm)"].split(":"))
            out[int(r)] = dt.datetime(*d, h, m)
        except (ValueError, KeyError):
            pass
    return out


def var(t, key):
    nA = t["Qsum_0"] / (SPE[0] * INSITU[0]); nB = t["Qsum_1"] / (SPE[1] * INSITU[1])
    return nA + nB if key == "S" else 2 * np.sqrt(np.clip(nA, 0, None) * np.clip(nB, 0, None))


def bkg_hist(key, bins):
    h = 0
    for b in BKG:
        t, m = load(b); h = h + np.histogram(var(t, key)[sel(t)], bins)[0] / float(m["livetime"])
    return h / len(BKG)


def gexp(x, a, b, n, mu, s):
    return a * np.exp(-b * (x - x[0])) + n * np.exp(-0.5 * ((x - mu) / s) ** 2)


def bpeak(v, lo, hi):
    bins = np.arange(lo, hi, 10.0); x = 0.5 * (bins[1:] + bins[:-1]); h = np.histogram(v, bins)[0].astype(float)
    mu0 = 0.5 * (lo + hi) if lo < 1000 else 0.55 * (lo + hi)
    p0 = [h[0], 3.0 / (hi - lo), max(h.max() - h[-1], 1), mu0, 0.06 * mu0]
    try:
        p, c = curve_fit(gexp, x, h, p0=p0, sigma=np.sqrt(h + 1), maxfev=20000)
    except RuntimeError:
        return np.nan, np.nan
    return p[3], np.sqrt(c[3, 3])


def main():
    od = sys.argv[1]; T = runsheet(); res = {}
    for name, (runs, lo, bw, key) in SRC.items():
        bins = np.arange(0, 4000, bw); x = 0.5 * (bins[1:] + bins[:-1]); hb = bkg_hist(key, bins); pts = []
        for r in runs:
            if not os.path.exists(os.path.join(NT, f"data_{r}.npz")):
                print("missing", r); continue
            t, m = load(r)
            h = np.histogram(var(t, key)[sel(t)], bins)[0] / float(m["livetime"])
            h = h - hb if key == "S" else np.where(x < 1600, h, 0)   # n-H: AmBe 4.4 MeV and saturation above
            mu, s = fit_peak(x, h, lo)
            pts.append((T[r].isoformat(), r, mu))
            print(f"{name:12} {r} {T[r]:%m-%d %H:%M} {mu:7.1f}", flush=True)
        res[name] = pts
    for name, (lo, hi) in BPK.items():
        pts = []
        for r in BKGRUNS:
            t, m = load(r); s = sel(t); v = var(t, "S")
            sr = np.asarray(t["SubRun"]); us = np.unique(sr)
            for k in range(0, len(us), CHUNK):
                g = s & np.isin(sr, us[k:k + CHUNK])
                if len(us[k:k + CHUNK]) < CHUNK // 2 and k:
                    continue
                mu, e = bpeak(v[g], lo, hi)
                when = T[r] + dt.timedelta(minutes=float(np.median(us[k:k + CHUNK])))
                pts.append((when.isoformat(), r, mu, e))
            print(f"{name:12} {r} {len(pts)} bins", flush=True)
        res[name] = pts
    json.dump(res, open(os.path.join(od, "timeline.json"), "w"), indent=1)
    fig, ax = plt.subplots(figsize=(11, 5))
    for i, (name, pts) in enumerate(res.items()):
        d = [dt.datetime.fromisoformat(p[0]) for p in pts]; y = np.array([p[2] for p in pts]); y = y / np.nanmedian(y)
        if len(pts[0]) > 3:
            ax.errorbar(d, y, np.array([p[3] for p in pts]) / np.nanmedian([p[2] for p in pts]), fmt=".", ms=3, label=name,
                        alpha=0.7)
        else:
            ax.plot(d, y, "o", label=name)
    ax.set_ylim(0.93, 1.07); ax.axhline(1, c="k", lw=0.5); ax.legend(fontsize=8)
    ax.set_ylabel("peak / own median (S or G, mean in-situ gain)"); ax.grid(alpha=0.3)
    fig.autofmt_xdate(); fig.tight_layout(); fig.savefig(os.path.join(od, "timeline.png"), dpi=110)


if __name__ == "__main__":
    main()
