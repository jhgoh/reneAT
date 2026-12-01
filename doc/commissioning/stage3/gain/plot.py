#!/usr/bin/env python3
"""Plots for the in-situ gain study (insitu.json + match.py).

    doc/commissioning/stage3/gain/plot.py cache/commissioning/stage3/gain/insitu.json OUTDIR
1. pre-LS upper-flank peak vs HV (power-law fit) and the LS-era runs placed at the operating HV
2. LS-era gain relative to pre-LS (upper flank, thresholds 4 and 5) per run
3. spectra: pre-LS at the operating HV neighbours vs LS-era low-rate runs, with the flank fit range
Runs at >= RATE_MAX kHz trigger rate and 3893 (other trigger threshold) are shown open / left out of the means.
"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from match import flank, RELW, BETA

RATE_MAX = 10.0  # kHz (run sheet event rate); faster runs read 2-3 % high in both PMTs even after the afterpulse cut
SKIP = {3893}    # 200 mV trigger threshold


def runsheet(path="cache/runsheet/runs.json"):
    rs = json.load(open(path))["runs"]
    out = {}
    for r, v in rs.items():
        try:
            rate = float(v["Event Rate (kHz)"])
        except ValueError:
            rate = float("nan")
        out[int(r)] = (rate, (v.get("source") or "-").split("(")[0])
    return out


def main():
    R = json.load(open(sys.argv[1])); od = sys.argv[2]; os.makedirs(od, exist_ok=True)
    edges = np.array(R["qbins"]); x = 0.5 * (edges[1:] + edges[:-1]); op = R["op_hv"]
    RS = runsheet()
    runs = [r for r in sorted(R["phys"], key=int) if int(r) not in SKIP]
    high = {r for r in runs if not RS[int(r)][0] < RATE_MAX}
    fig1, ax1 = plt.subplots(1, 2, figsize=(11, 4.2))
    fig2, ax2 = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True)
    for c in (0, 1):
        for thr, mk in (("4", "s"), ("5", "o")):
            key = f"{c}_{thr}"
            tm = {}
            for v in R["led"].values():
                tm[v["hv"]] = tm.get(v["hv"], 0) + np.asarray(v["spec"][key], float)
            hvs = np.array(sorted(tm), float)
            mus = np.array([flank(x, tm[h], RELW[c]) for h in hvs])
            p = np.polyfit(np.log(hvs), np.log(mus), 1)
            mu_op = np.exp(np.polyval(p, np.log(op[c])))
            g = np.array([flank(x, np.asarray(R["phys"][r]["spec"][key], float), RELW[c]) / mu_op for r in runs])
            col = "C0" if thr == "4" else "C1"
            a = ax1[c]
            a.plot(hvs, mus, mk, color=col, label=f"pre-LS dark pulses, thr {thr} (slope {p[0]:.2f})")
            hh = np.linspace(1520, 1880, 50)
            a.plot(hh, np.exp(np.polyval(p, np.log(hh))), "-", color=col, lw=0.8)
            a.plot(hh, mu_op * (hh / op[c]) ** BETA[c], ":", color=col, lw=0.8)
            clean = [i for i, r in enumerate(runs) if r not in high]
            a.plot(np.full(len(clean), op[c]) + (5 if thr == "5" else -5), g[clean] * mu_op, "x", color=col, ms=5,
                   label=f"LS era, thr {thr} (< {RATE_MAX:g} kHz)")
            a.axvline(op[c], color="gray", lw=0.5)
            b = ax2[c]
            xi = np.arange(len(runs))
            for i, r in enumerate(runs):
                src = r in high
                b.plot(xi[i] + (0.12 if thr == "5" else -0.12), g[i], mk, color=col, mfc="none" if src else col,
                       label=(f"thr {thr}" if i == clean[0] else None))
            gc = g[clean]
            b.axhline(gc.mean(), color=col, lw=0.6, ls="--")
            print(f"{'AB'[c]} thr {thr}: clean mean {gc.mean():.3f} rms {gc.std():.3f}")
        a = ax1[c]
        a.set(title=f"PMT {'AB'[c]} (operating HV {op[c]:.0f} V)", xlabel="HV [V]",
              ylabel="upper-flank SPE peak [ADC x sample, 16 samples]")
        a.set_yscale("log"); a.legend(fontsize=7); a.text(0.02, 0.97, "dotted: LED gain slope beta", transform=a.transAxes,
                                                          fontsize=7, va="top")
        b = ax2[c]
        b.axhline(1, color="k", lw=0.6)
        b.set(ylabel=f"PMT {'AB'[c]} gain / pre-LS", ylim=(0.85, 1.1)); b.legend(fontsize=7, loc="upper left")
    ax2[1].set_xticks(np.arange(len(runs)))
    ax2[1].set_xticklabels([f"{r}\n{RS[int(r)][1]}\n{RS[int(r)][0]:g}k" for r in runs], fontsize=6)
    ax2[0].set_title(f"LS-era gain, upper flank, > 50 us after previous trigger (open: >= {RATE_MAX:g} kHz runs; "
                     "dashed: mean of the rest)", fontsize=9)
    fig1.tight_layout(); fig1.savefig(f"{od}/flank_vs_hv.png", dpi=120)
    fig2.tight_layout(); fig2.savefig(f"{od}/gain_per_run.png", dpi=120)
    # spectra
    fig3, ax3 = plt.subplots(1, 2, figsize=(11, 4.2))
    ref_runs = [r for r in runs if int(r) in (4099, 4185, 4216)]
    for c in (0, 1):
        key = f"{c}_5"; a = ax3[c]
        tm = {}
        for v in R["led"].values():
            tm[v["hv"]] = tm.get(v["hv"], 0) + np.asarray(v["spec"][key], float)
        lo = max(h for h in tm if h <= op[c]); hi = min(h for h in tm if h > op[c])
        for h, ls in ((lo, "-"), (hi, "--")):
            s = tm[h]; a.step(x, s / s[(x > 8) & (x < 100)].sum(), ls, color="gray", where="mid", lw=0.9,
                              label=f"pre-LS {h:.0f} V")
        for j, r in enumerate(ref_runs):
            s = np.asarray(R["phys"][r]["spec"][key], float)
            m = flank(x, s, RELW[c])
            a.step(x, s / s[(x > 8) & (x < 100)].sum(), color=f"C{j}", where="mid", lw=0.9, label=f"run {r} (peak {m:.1f})")
            a.axvspan(m, 1.6 * m, color=f"C{j}", alpha=0.06)
        a.set(xlim=(-5, 140), title=f"PMT {'AB'[c]}, threshold 5 ADC (shaded: flank fit ranges)",
              xlabel="pulse charge [ADC x sample, 16 samples]", ylabel="fraction (8-100)")
        a.legend(fontsize=7)
    fig3.tight_layout(); fig3.savefig(f"{od}/spectra.png", dpi=120)


if __name__ == "__main__":
    main()
