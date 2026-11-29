#!/usr/bin/env python3
"""Pulse-counting threshold efficiency vs HV, from the LED(spe) HV scan (fixed LED light, HV stepped 1500-2500 V).

For every run: fraction of records with >= 1 pulse (local maximum >= threshold above the per-parity baseline, as in
dark_hv.py) peaking in the LED window, corrected for dark pulses with the same count in an empty window of the same
length: P = 1 - (1 - P_led) / (1 - P_empty). With Poisson photoelectrons, mu_det = -ln(1 - P) is the mean number of
detected p.e. per record. The efficiency at each HV is mu_det / plateau, the plateau being the mean over the highest
HVs (default 2300-2500 V) where almost every p.e. passes the threshold.

Caveats: if some p.e. never pass the threshold even at the highest HV (small under-amplified pulses), the true
efficiency is lower than this. The LED light is assumed constant over the scan (one run per HV, taken in sequence).
Near the operating HV the curve is steep (A: 0.51 at 1600 V, 0.76 at 1700 V), so interpolated values carry ~+-0.05.

This is the efficiency for counting single p.e. at a fixed ADC threshold; it converts counted rates (dark rate,
singles) into photoelectron rates, and checks the MC SPE amplitude (same counting on MC dark hits).

Run after `source reneAT/setup.sh`:
    analysis/led/threshold_eff.py --out DIR
Outputs in DIR: threshold_eff.json (per run, per HV, value at the operating HV), threshold_eff.png.
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from pulse import find_pulses, parity_baseline

LED_WIN = (345, 425)                   # samples: LED pulse at ~366 (LED_PMT_gain_check.config, 1008-sample records)
EMPTY_WIN = (100, 180)                 # same length, before the LED pulse
BASE_WIN = (20, 330)                   # per-parity baseline
THRS = (3.0, 5.0, 8.0)                 # ADC; 3 ADC is dominated by noise fakes, shown for reference only
MARGIN = 6                             # samples searched outside each window so edge peaks are found


def count(fn):
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"])
    out = {"n": 0}
    for c in (0, 1):
        ws = parity_baseline(prd.waveform(a, c), *BASE_WIN)
        out["n"] = len(ws)
        for thr in THRS:
            for nm, (lo, hi) in (("led", LED_WIN), ("empty", EMPTY_WIN)):
                for sg, tag in ((1, ""), (-1, "_fake")):
                    r, k, _ = find_pulses(sg * ws[:, lo - MARGIN:hi + MARGIN], thr)
                    k = k + lo - MARGIN
                    m = (k >= lo) & (k < hi)
                    out[f"{c}_{thr:g}_{nm}{tag}"] = int(len(np.unique(r[m])))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dataset", default="Y2026A")
    ap.add_argument("--source", default="LED(spe)", help="run sheet source of the scan (one LED setting)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--op-hv", type=float, nargs=2, default=[1680.0, 1642.0], metavar=("A", "B"))
    ap.add_argument("--plateau", type=float, nargs=2, default=[2300.0, 2500.0], metavar=("LO", "HI"))
    ap.add_argument("--files-per-run", type=int, default=3)
    ap.add_argument("--jobs", type=int, default=33)
    a = ap.parse_args()
    import prd, runsheet
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    sh = runsheet.RunSheet()
    runs = [r for r in sh.runs(dataset=a.dataset) if sh[r]["type"] == "LED" and sh[r]["source"] == a.source]
    jobs = []
    for r in runs:
        try:
            jobs += [(r, f) for f in prd.run_files(r)[:a.files_per_run]]
        except FileNotFoundError:
            continue
    with ProcessPoolExecutor(a.jobs) as ex:
        outs = list(ex.map(count, [f for _, f in jobs]))
    rows = []
    for r in runs:
        oo = [o for (rr, _), o in zip(jobs, outs) if rr == r]
        if not oo:
            continue
        n = sum(o["n"] for o in oo)
        S = lambda k: sum(o[k] for o in oo) / n
        row = {"run": r, "hv": [float(sh[r]["PMT-A HV (V)"]), float(sh[r]["PMT-B HV (V)"])], "n": n}
        for c in (0, 1):
            for thr in THRS:
                pl, pe = S(f"{c}_{thr:g}_led"), S(f"{c}_{thr:g}_empty")
                p = 1 - (1 - pl) / (1 - pe)
                row[f"{'AB'[c]}_{thr:g}"] = {"p_det": p, "mu_det": float(-np.log(1 - p)), "p_empty": pe,
                                             "p_fake": S(f"{c}_{thr:g}_led_fake")}
        rows.append(row)
    res = {"dataset": a.dataset, "source": a.source, "led_win": LED_WIN, "empty_win": EMPTY_WIN, "plateau_v": a.plateau,
           "op_hv": a.op_hv, "runs": rows, "pmt": {}}
    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    for c in (0, 1):
        p_ = "AB"[c]; res["pmt"][p_] = {}
        hv = np.array([x["hv"][c] for x in rows])
        o = np.argsort(hv)
        for thr in THRS[1:]:
            mu = np.array([x[f"{p_}_{thr:g}"]["mu_det"] for x in rows])
            pm = (hv >= a.plateau[0]) & (hv <= a.plateau[1])
            ref = mu[pm].mean()
            eff = mu / ref
            e_op = float(np.exp(np.interp(np.log(a.op_hv[c]), np.log(hv[o]), np.log(np.maximum(eff[o], 1e-6)))))
            res["pmt"][p_][f"thr{thr:g}"] = {"mu_plateau": float(ref), "eff_by_hv": {f"{h:.0f}": float(e) for h, e in zip(hv[o], eff[o])},
                                            "eff_op": e_op}
            ax[c].plot(hv[o], eff[o], "o-", ms=4, label=f">= {thr:g} ADC: {e_op:.2f} at {a.op_hv[c]:.0f} V")
        ax[c].axvline(a.op_hv[c], color="grey", ls=":"); ax[c].axvspan(*a.plateau, color="grey", alpha=0.1)
        ax[c].axhline(1, color="k", lw=0.5); ax[c].set_ylim(0, 1.1)
        ax[c].set_xlabel("HV [V]"); ax[c].set_ylabel("counting efficiency (rel. to plateau)")
        ax[c].set_title(f"PMT {p_}: single-p.e. counting efficiency ({a.dataset} {a.source})"); ax[c].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "threshold_eff.png"), dpi=80); plt.close(fig)
    json.dump(res, open(os.path.join(a.out, "threshold_eff.json"), "w"), indent=1)
    for p_, v in res["pmt"].items():
        for k, x in v.items():
            print(f"PMT {p_} {k}: efficiency at {a.op_hv['AB'.index(p_)]:.0f} V = {x['eff_op']:.2f}; by HV "
                  + " ".join(f"{h}:{e:.2f}" for h, e in x["eff_by_hv"].items()))


if __name__ == "__main__":
    sys.exit(main())
