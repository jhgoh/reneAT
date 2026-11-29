"""Shared selection and helpers for the stage-3 energy study (ntuples from mk.py)."""
import os
import numpy as np
import ntuple

NT = os.path.join(os.path.dirname(__file__), "../../../../cache/commissioning/stage3/nt")
SPE = (50.2, 58.4)          # ADC x sample per p.e. at operating HV (LED gain 0.98, 1.14 pC)
HMAX = 3800                 # below ADC saturation


def load(run):
    t, m = ntuple.load(os.path.join(NT, f"data_{run}.npz"))
    return t, m


def feats(t):
    nA = t["Qsum_0"] / SPE[0]; nB = t["Qsum_1"] / SPE[1]
    with np.errstate(all="ignore"):
        S = nA + nB
        G = 2 * np.sqrt(np.clip(nA, 0, None) * np.clip(nB, 0, None))
        a = (nB - nA) / S
    return {"nA": nA, "nB": nB, "S": S, "G": G, "a": a}


def sel(t):
    """Single inner event: no veto in the same entry, both pulses near the trigger, A and B peak at the same
    sample (removes light produced near one PMT), no saturation."""
    return ((t["EventType"] == 1) & (np.abs(t["Peak_0"] - 203) <= 8) & (np.abs(t["Peak_1"] - 203) <= 8)
            & (np.abs(t["Peak_0"] - t["Peak_1"]) <= 2) & (t["Height_0"] < HMAX) & (t["Height_1"] < HMAX)
            & (t["Qsum_0"] > 0) & (t["Qsum_1"] > 0))


def rate(run, key, bins, extra=None):
    t, m = load(run)
    f = feats(t); s = sel(t)
    if extra is not None:
        s &= extra(f)
    h, _ = np.histogram(f[key][s], bins)
    L = float(m["livetime"])
    return h / L, np.sqrt(h) / L


def sub(src, bkgs, key, bins, extra=None):
    hs, es = rate(src, key, bins, extra)
    hb = np.zeros_like(hs); eb2 = np.zeros_like(hs)
    for b in bkgs:
        h, e = rate(b, key, bins, extra); hb += h; eb2 += e ** 2
    hb /= len(bkgs); eb = np.sqrt(eb2) / len(bkgs)
    return hs - hb, np.hypot(es, eb), hs, hb


def edge(x, h, lo, frac=0.5, smooth=3):
    """High-side edge: position where the (smoothed) spectrum falls to frac of its maximum above x > lo."""
    k = np.ones(smooth) / smooth
    hs = np.convolve(h, k, mode="same")
    s = x > lo
    i0 = np.nonzero(s)[0][0] + np.argmax(hs[s])
    mx = hs[i0]
    j = i0
    while j + 1 < len(hs) and hs[j + 1] > frac * mx:
        j += 1
    if j + 1 >= len(hs):
        return np.nan, x[i0]
    y0, y1 = hs[j], hs[j + 1]
    return x[j] + (y0 - frac * mx) / (y0 - y1) * (x[j + 1] - x[j]), x[i0]
