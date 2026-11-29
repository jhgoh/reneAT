#!/usr/bin/env python3
"""Plots from ev.py output. Usage: plot.py EV.npz OUT.png"""
import sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

SPE = (50.2, 58.4)                      # ADC x sample at operating HV (LED gain 0.98, 1.14 pC)
z = np.load(sys.argv[1]); d = {k: z[k] for k in z}
ok = (~d["S0"]) & (~d["S1"]) & (np.abs(d["k0"] - 203) < 6) & (np.abs(d["k1"] - 203) < 6)
bal = ok & (np.abs(d["k0"] - d["k1"]) <= 2)
with np.errstate(all="ignore"):
    r = d["Q1"] / d["Q0"]
bal &= (r > 1.0) & (r < 1.6)
N = d["Q0"] / SPE[0] + d["Q1"] / SPE[1]
NB = np.array([100, 200, 400, 700, 1000, 1400, 1800, 2300, 2900, 3600, 4500])
NC = 0.5 * (NB[1:] + NB[:-1])
names = {4185: "Cs137 4185", 4146: "Co60 4146", 3990: "Th232 3990", 4062: "Zn 4062", 4223: "AmBe 4223", 4231: "Cf252 4231"}

fig, ax = plt.subplots(2, 3, figsize=(16, 9))
a = ax[0, 0]
hb = np.linspace(0, 4000, 201)
for run in (4185, 4146, 3990, 4231):
    m = (d["run"] == run) & (np.abs(d["k1"] - 203) < 6)
    for c, ls in ((0, ":"), (1, "-")):
        a.hist(d[f"H{c}"][m], hb, histtype="step", density=True, ls=ls, label=f"{names[run]} {'AB'[c]}")
a.axvspan(1200, 1800, color="0.85", zorder=0, label="2025 laser: 2-10% loss (A)")
a.set_yscale("log"); a.set_xlabel("pulse height [ADC]"); a.set_title("pulse height per PMT"); a.legend(fontsize=6, ncol=2)


def prof(run, key, c=None):
    m = bal & (d["run"] == run)
    y = []
    for lo, hi in zip(NB[:-1], NB[1:]):
        s = m & (N >= lo) & (N < hi)
        y.append(np.median(key[s]) if s.sum() > 100 else np.nan)
    return np.array(y)


with np.errstate(all="ignore"):
    tA, tB = d["Qt0"] / d["Q0"], d["Qt1"] / d["Q1"]
    hqA, hqB = 100 * d["H0"] / d["Q0"], 100 * d["H1"] / d["Q1"]
panels = [(ax[0, 1], (d["W0"], d["W1"]), "FWHM [ns]"), (ax[0, 2], (hqA, hqB), "height / charge [%]"),
          (ax[1, 0], (tA, tB), "tail fraction Q(30-200 ns) / Q")]
for a, (yA, yB), lab in panels:
    for run, col in ((3990, "C2"), (4223, "C4"), (4231, "C3")):
        a.plot(NC, prof(run, yA), "o:", color=col, label=f"{names[run]} A")
        a.plot(NC, prof(run, yB), "s-", color=col, label=f"{names[run]} B")
    a.set_xlabel("N p.e. (A + B)"); a.set_ylabel(lab); a.set_title(lab + " vs total p.e. (balanced events)")
    a.legend(fontsize=6)
a = ax[1, 1]
for run, col in ((3990, "C2"), (4146, "C1"), (4223, "C4"), (4231, "C3")):
    a.plot(NC, prof(run, r), "o-", color=col, label=names[run])
a2 = a.twiny(); a2.set_xlim(a.get_xlim())
a.set_xlabel("N p.e. (A + B)"); a.set_ylabel("Q_B / Q_A (median, window 1.0-1.6)"); a.legend(fontsize=7)
a.set_title("Q_B/Q_A vs total p.e.")
a = ax[1, 2]
m = ok & (d["run"] == 3990)
a.hist2d(d["H1"][m], d["W1"][m], bins=[np.linspace(0, 3900, 100), np.linspace(10, 80, 71)], cmap="viridis", norm=matplotlib.colors.LogNorm())
a.set_xlabel("B pulse height [ADC]"); a.set_ylabel("B FWHM [ns]")
a.set_title("Th232 3990 B: narrow population (light near one PMT)")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=70)
