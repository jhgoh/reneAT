#!/usr/bin/env python3
"""H2025C laser runs: PMT A only (B unpowered), no LS, HV scan 1500-2500 V at low light (3-20 % of records with a p.e.).

Per run, pulses >= 5 ADC (python/pulse.py) in the whole record, timed at the 20 % leading edge relative to the trigger
(FADC ch2, 50 % edge):
  - prompt pulses: |t - t_prompt| < 6 ns. Occupancy = prompt pulses per record minus dark pulses in the same width.
  - SPE charge of prompt pulses: mode and mean above 0.4 x mode (gain vs HV, beta of G ~ HV^beta), relative rms,
    fraction of pulses below 0.4 x mode (small, under-amplified p.e.; visible only at high HV).
  - timing: rms of the prompt peak (laser width and trigger jitter included).
  - correlated pulses: pulses after the prompt time in records with a prompt pulse minus records without one, per
    record with a prompt pulse (prepulse -30..-8 ns, +15..60, +60..80, +85..115 (late pulse), 100..1100 ns).
    The laser itself emits slow light after the main pulse (~15 % within 100 ns), seen also in records without a
    prompt p.e.; the difference removes it only if the laser intensity does not fluctuate from pulse to pulse.
  - counting efficiency vs HV per laser setting: occupancy / mean occupancy at the highest HVs (--plateau), as in
    analysis/led/threshold_eff.py.
These are 2025 measurements (board settings differ from 2026: pedestal ~180). PMT A SPE vs HV agrees with the 2026 LED
gain (beta ~6.0, ~50 ADC x sample at 1680 V, relative width 0.38).

Run after `source reneAT/setup.sh`:
    analysis/laser/h2025c.py --out DIR
Outputs in DIR: h2025c.json, h2025c.png.
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from pulse import find_pulses, parity_baseline, edge_time

THR = 5.0
TB = np.arange(-600.0, 1500.0, 0.5)    # time from trigger [ns], fine
CB = np.arange(-600.0, 1500.0, 5.0)    # time from prompt [ns], coarse (correlated pulses)
QB = np.arange(-40.0, 2000.0, 5.0)     # pulse charge [ADC x sample]
PROMPT = 6.0                           # ns
SERIES = ("Laser 36.7 mA", "Laser 37.0 mA")     # low-light HV scans


def one(fn):
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_2"])
    ws = parity_baseline(prd.waveform(a, 0), 20, 250); ns = ws.shape[1]
    tr = prd.waveform(a, 2).astype(float); trs = tr - np.median(tr[:, :200], 1)[:, None]
    tt = edge_time(trs, np.argmax(trs, 1), 0.5)
    ok = np.abs(ws[:, 20:250]).max(1) < 30
    ws, tt = ws[ok], tt[ok]
    r, k, q = find_pulses(ws[:, :ns - 14], THR)
    s = k > 6; r, k, q = r[s], k[s], q[s]
    dt = (edge_time(ws, k, 0.2, r) - tt[r]) * 2.0
    h = np.histogram(dt, TB)[0]
    t0 = 0.5 * (TB[1:] + TB[:-1])[np.argmax(h)]
    d = dt - t0; pr = np.abs(d) < PROMPT
    has = np.zeros(len(ws), bool); has[r[pr]] = True
    return {"n": int(len(ws)), "t0": float(t0), "tb": h, "q_prompt": np.histogram(q[pr], QB)[0],
            "nwith": int(has.sum()), "h_with": np.histogram(d[has[r] & ~pr], CB)[0], "h_without": np.histogram(d[~has[r]], CB)[0]}


def summarise(oo, hv):
    n = sum(o["n"] for o in oo); tb = sum(o["tb"] for o in oo); t0 = float(np.median([o["t0"] for o in oo]))
    tc = 0.5 * (TB[1:] + TB[:-1]) - t0
    dark = tb[(tc + t0 > -470) & (tc + t0 < -60)].mean()                   # per 0.5 ns bin, before the trigger
    hs = tb - dark
    occ = hs[np.abs(tc) < PROMPT].sum() / n
    core = np.abs(tc) < 8; mu = (hs[core] * tc[core]).sum() / hs[core].sum()
    sig = float(np.sqrt((hs[core] * (tc[core] - mu) ** 2).sum() / hs[core].sum()))
    q = sum(o["q_prompt"] for o in oo).astype(float); qc = 0.5 * (QB[1:] + QB[:-1])
    qs = np.convolve(q, np.ones(9) / 9, "same")
    lo = max(30.0, 0.6 * 50.0 * (hv / 1680.0) ** 6)        # search above 0.6 x the SPE expected from the 2026 LED gain
    mode = float(qc[np.argmax(np.where(qc > lo, qs, 0))])
    m = qc > 0.4 * mode
    tmean = float((q[m] * qc[m]).sum() / q[m].sum()); trms = float(np.sqrt((q[m] * (qc[m] - tmean) ** 2).sum() / q[m].sum()))
    low = float(q[(qc > 20) & (qc < 0.4 * mode)].sum() / q[qc > 20].sum())
    nw = sum(o["nwith"] for o in oo)
    cc = 0.5 * (CB[1:] + CB[:-1])
    ex = (sum(o["h_with"] for o in oo) / max(nw, 1) - sum(o["h_without"] for o in oo) / max(n - nw, 1))   # per record
    W = lambda a, b: float(ex[(cc > a) & (cc < b)].sum())
    corr = {"pre_-30_-8": W(-30, -8), "15_60": W(15, 60), "60_80": W(60, 80), "late_85_115": W(85, 115),
            "120_140": W(120, 140), "100_1100": W(100, 1100)}
    return {"n": n, "t0_ns": t0, "dark_khz": float(dark / 0.5 / n * 1e6), "occupancy": float(occ), "sigma_prompt_ns": sig,
            "spe_mode": mode, "spe_mean_above_0.4mode": tmean, "spe_rel_rms": trms / tmean, "low_charge_frac": low,
            "corr_per_prompt_record": corr, "q_prompt": q.tolist(), "tb": hs.tolist()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--runs", type=int, nargs="*", help="default: all H2025C laser runs")
    ap.add_argument("--plateau", type=float, nargs=2, default=[2300.0, 2500.0])
    ap.add_argument("--beta-range", type=float, nargs=2, default=[1800.0, 2500.0])
    ap.add_argument("--op-hv", type=float, default=1680.0)
    ap.add_argument("--files-per-run", type=int, default=4)
    ap.add_argument("--jobs", type=int, default=24)
    a = ap.parse_args()
    import prd, runsheet
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    sh = runsheet.RunSheet()
    runs = a.runs or [r for r in sh.runs(dataset="H2025C") if sh[r]["type"] == "laser" and sh[r]["source"] in SERIES]
    jobs = [(r, f) for r in runs for f in prd.run_files(r)[:a.files_per_run]]
    with ProcessPoolExecutor(a.jobs) as ex:
        outs = list(ex.map(one, [f for _, f in jobs]))
    rows = []
    for r in runs:
        oo = [o for (rr, _), o in zip(jobs, outs) if rr == r]
        hv = float(sh[r]["PMT-A HV (V)"])
        rows.append({"run": r, "source": sh[r]["source"], "hv": hv, **summarise(oo, hv)})
    res = {"runs": [{k: v for k, v in x.items() if k not in ("q_prompt", "tb")} for x in rows], "series": {}}
    for s in SERIES:
        xs = sorted([x for x in rows if x["source"] == s], key=lambda x: x["hv"])
        if not xs:
            continue
        hv = np.array([x["hv"] for x in xs]); occ = np.array([x["occupancy"] for x in xs])
        mu = -np.log(1 - occ); ref = mu[(hv >= a.plateau[0]) & (hv <= a.plateau[1])].mean()
        eff = mu / ref
        e_op = float(np.exp(np.interp(np.log(a.op_hv), np.log(hv), np.log(np.maximum(eff, 1e-6)))))
        bm = (hv >= a.beta_range[0]) & (hv <= a.beta_range[1])
        fits = {}
        for key in ("spe_mode", "spe_mean_above_0.4mode"):
            y = np.array([x[key] for x in xs])
            b, lk = np.polyfit(np.log(hv[bm]), np.log(y[bm]), 1)
            fits[key] = {"beta": float(b), "at_op_hv": float(np.exp(lk) * a.op_hv ** b)}
        res["series"][s] = {"eff_by_hv": {f"{h:.0f}": float(e) for h, e in zip(hv, eff)}, "eff_op": e_op, "spe_fit": fits,
                            "spe_rel_rms_high_hv": float(np.median([x["spe_rel_rms"] for x in xs if x["hv"] >= 2200]))}
    json.dump(res, open(os.path.join(a.out, "h2025c.json"), "w"), indent=1)
    fig, ax = plt.subplots(2, 2, figsize=(15, 10)); ax = ax.ravel()
    tcen = 0.5 * (TB[1:] + TB[:-1]); qc = 0.5 * (QB[1:] + QB[:-1])
    for x in rows:
        if x["source"] != SERIES[0] or x["hv"] not in (1500, 1700, 2000, 2200, 2500):
            continue
        tb = np.array(x["tb"]); npr = tb[np.abs(tcen - x["t0_ns"]) < PROMPT].sum()
        ax[0].plot(tcen - x["t0_ns"], tb / npr / 0.5, lw=0.8, label=f"{x['run']} {x['hv']:.0f} V")
        q = np.array(x["q_prompt"]); ax[1].plot(qc, q / q.sum(), lw=0.8, label=f"{x['hv']:.0f} V")
    ax[0].set_xlim(-40, 140); ax[0].set_yscale("log"); ax[0].set_ylim(1e-5, 1); ax[0].set_xlabel("t - t_prompt [ns]")
    ax[0].set_ylabel("per prompt pulse per ns (dark subtracted)"); ax[0].set_title("timing (laser slow light included)"); ax[0].legend(fontsize=7)
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlim(10, 2000); ax[1].set_ylim(1e-4, 0.3)
    ax[1].set_xlabel("prompt pulse charge [ADC x sample]"); ax[1].set_title("prompt pulse charge (low-charge part at high HV)"); ax[1].legend(fontsize=7)
    for s, mk in zip(SERIES, "os"):
        xs = sorted([x for x in rows if x["source"] == s], key=lambda x: x["hv"])
        if not xs:
            continue
        hv = [x["hv"] for x in xs]
        ax[2].plot(hv, [x["spe_mode"] for x in xs], mk + "-", ms=4, label=f"{s}: mode, beta {res['series'][s]['spe_fit']['spe_mode']['beta']:.2f}")
        ax[2].plot(hv, [x["spe_mean_above_0.4mode"] for x in xs], mk + "--", ms=4, mfc="none", label=f"{s}: mean > 0.4 mode")
        ax[3].plot(hv, [res["series"][s]["eff_by_hv"][f"{h:.0f}"] for h in hv], mk + "-", ms=4, label=f"{s}: {res['series'][s]['eff_op']:.2f} at {a.op_hv:.0f} V")
        ax[3].plot(hv, [x["low_charge_frac"] for x in xs], mk + ":", ms=4, mfc="none", label=f"{s}: fraction below 0.4 x mode")
    ax[2].set_yscale("log"); ax[2].set_xscale("log"); ax[2].set_xlabel("HV [V]"); ax[2].set_ylabel("SPE charge [ADC x sample]"); ax[2].set_title("PMT A SPE vs HV"); ax[2].legend(fontsize=7)
    ax[3].axhline(1, color="k", lw=0.5); ax[3].axvline(a.op_hv, color="grey", ls=":"); ax[3].set_xlabel("HV [V]"); ax[3].set_ylim(0, 1.15)
    ax[3].set_title(">= 5 ADC counting efficiency (rel. to plateau), low-charge fraction"); ax[3].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "h2025c.png"), dpi=75); plt.close(fig)
    for x in res["runs"]:
        c = x["corr_per_prompt_record"]
        print(f"{x['run']} {x['source']} {x['hv']:.0f} V occ {x['occupancy']:.3f} sigma {x['sigma_prompt_ns']:.2f} ns SPE mode {x['spe_mode']:.0f} "
              f"low {x['low_charge_frac']:.2f} | corr: pre {c['pre_-30_-8']:.4f} 15-60 {c['15_60']:.4f} late85-115 {c['late_85_115']:.4f} 0.1-1.1us {c['100_1100']:.4f}")
    for s, v in res["series"].items():
        print(s, "eff at op HV %.2f" % v["eff_op"], {k: (round(f["beta"], 2), round(f["at_op_hv"], 1)) for k, f in v["spe_fit"].items()}, "rel rms %.2f" % v["spe_rel_rms_high_hv"])


if __name__ == "__main__":
    sys.exit(main())
