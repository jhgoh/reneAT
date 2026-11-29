#!/usr/bin/env python3
"""H2025A laser runs: PMT A, B at the operating HV and a monitor PMT (ch3), laser intensity scan up to saturation.
Negative pulses (pedestal ~3920), 496-sample records, laser pulse at sample ~286, trigger on ch2.

Per run (first PRD file): mean and variance of the charge of A, B, monitor; fraction of records without a pulse
(height < 5 ADC, p0); median height, FWHM, saturation; A-B time difference (20 % leading edges) of unsaturated
records; covariances of A, B, monitor charges (from consecutive-record increments, so slow drifts cancel); rate of
pulses >= 5 ADC before the laser pulse (fakes subtracted, A-B coincidences vetoed).
  - SPE charge from photostatistics in the low-light runs (0.15 < p0 < 0.9): q1 = mean / (-ln p0).
  - nonlinearity in one continuous series (--series, default 1540-1569): expected charge = monitor charge x (A/monitor
    at --ref-run, ~70 p.e.); measured / expected vs expected. Assumes a linear monitor PMT (if the monitor also
    compresses, the true compression is larger). Local slope dln(q)/dln(q_monitor) from the three-detector
    covariance of pulse-to-pulse laser fluctuations (photostatistics of each PMT cancels) is an independent check.
  - A-B timing width vs number of p.e. (laser and trigger jitter cancel in A-B).
Caveats: 2025 setup (board settings, maybe cables and PMTs, differ from 2026). The pre-laser pulse rate changes from
run to run (~47 to ~470 kHz) independently of the laser setting (outside light?), so do not take dark rates or pulse
shapes (the laser light itself has a 4-5 % tail and a bump at ~90 ns) from these runs.

Run after `source reneAT/setup.sh`:
    analysis/laser/h2025a.py --out DIR
Outputs in DIR: h2025a.json, h2025a.png.
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from pulse import find_pulses, parity_baseline, edge_time

SIG = {0: (264, 370), 1: (264, 370), 3: (234, 340)}     # charge windows [samples]
PEAK = {0: (270, 330), 1: (270, 330), 3: (240, 300)}
BASE = (10, 200)
PRE = (10, 250)                                          # pre-laser window for the pulse rate


def one(fn):
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays([f"F_Waveform_{c}" for c in range(4)])
    tr = prd.waveform(a, 2).astype(float); trs = tr - np.median(tr[:, :80], 1)[:, None]
    tt = edge_time(trs, np.argmax(trs, 1), 0.5)
    o = {"n": len(tt)}; Q = {}; T = {}; G = {}; WS = {}
    for c in (0, 1, 3):
        raw = prd.waveform(a, c)
        ws = -parity_baseline(raw, *BASE); WS[c] = ws
        lo, hi = PEAK[c]
        q = ws[:, SIG[c][0]:SIG[c][1]].sum(1); k = ws[:, lo:hi].argmax(1) + lo; h = ws[np.arange(len(ws)), k]
        sat = raw[:, lo:hi].min(1) <= 0
        fw = (ws[:, lo - 10:hi + 40] > (h / 2)[:, None]).sum(1) * 2.0
        T[c] = (edge_time(ws, k, 0.2) - tt) * 2.0
        G[c] = (h > 10) & ~sat
        Q[c] = q
        noise_q = ws[:, BASE[0]:BASE[0] + SIG[c][1] - SIG[c][0]].sum(1)
        o["AB_M"[c]] = {"q_mean": float(q.mean()), "q_var": float(q.var()), "noise_q_var": float(noise_q.var()),
                        "p0": float((h < 5).mean()), "h_med": float(np.median(h)), "sat": float(sat.mean()),
                        "fwhm_med": float(np.median(fw[h > 20])) if (h > 20).sum() > 100 else None}
    g = G[0] & G[1]
    dt = (T[0] - T[1])[g]
    if len(dt) > 100:
        med = np.median(dt); m = np.abs(dt - med) < 10
        o["dtAB"] = {"median": float(med), "sigma": float(dt[m].std()), "n": int(len(dt))}
    X = np.vstack([Q[0], Q[1], Q[3]])
    o["cov_inc"] = (np.cov(np.diff(X, axis=1)) / 2).tolist()
    # pre-laser pulses (positive after inversion), fakes subtracted, A-B coincidences (+-25 samples) removed
    lo, hi = PRE
    seg = [WS[c][:, lo:hi] for c in (0, 1)]
    ok = (np.abs(seg[0]).max(1) < 200) & (np.abs(seg[1]).max(1) < 200); seg = [s[ok] for s in seg]
    P = [find_pulses(s, 5.0) for s in seg]
    for c in (0, 1):
        r, k, _ = P[c]; ro, ko, _ = P[1 - c]
        other = set()
        for d in range(-25, 26):
            other |= set((ro * 1000 + ko + d).tolist())
        nv = sum(1 for v in (r * 1000 + k).tolist() if v not in other)
        rn, _, _ = find_pulses(-seg[c], 5.0)
        o["AB"[c]]["pre_rate_khz"] = (nv - len(rn)) / ok.sum() / ((hi - lo) * 2e-3) * 1e3
    return o


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--series", type=int, nargs=2, default=[1540, 1569], metavar=("FIRST", "LAST"))
    ap.add_argument("--ref-run", type=int, default=1540)
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args()
    import prd, runsheet
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    sh = runsheet.RunSheet()
    runs = [r for r in sh.runs(dataset="H2025A") if sh[r]["type"] == "laser"]
    with ProcessPoolExecutor(a.jobs) as ex:
        outs = list(ex.map(one, [prd.run_files(r)[0] for r in runs]))
    R = {r: {"run": r, "source": sh[r]["source"], **o} for r, o in zip(runs, outs)}
    # SPE from photostatistics
    q1 = {}
    for p in "AB":
        v = [R[r][p]["q_mean"] / -np.log(R[r][p]["p0"]) for r in runs if 0.15 < R[r]["A"]["p0"] < 0.9]
        q1[p] = float(np.median(v)) if v else None
    # nonlinearity in the series
    ref = R[a.ref_run]; ser = [r for r in runs if a.series[0] <= r <= a.series[1]]
    nl = {}
    for p in "AB":
        k = ref[p]["q_mean"] / ref["M"]["q_mean"]
        rows = []
        for r in ser:
            x = R[r]; exp_q = x["M"]["q_mean"] * k
            C = np.array(x["cov_inc"]); i = "AB".index(p); j = 1 - i
            cpm, cpo, com = C[i, 2], C[i, j], C[j, 2]
            slope = None
            if min(cpm, cpo, com) > 0:
                sp = np.sqrt(cpo * cpm / com); sm = np.sqrt(cpm * com / cpo)
                slope = float((sp / x[p]["q_mean"]) / (sm / x["M"]["q_mean"]))
            rows.append({"run": r, "expected_q": float(exp_q), "expected_pe": float(exp_q / q1[p]) if q1[p] else None,
                         "measured_over_expected": float(x[p]["q_mean"] / exp_q), "height": x[p]["h_med"], "fwhm_ns": x[p]["fwhm_med"],
                         "saturated": x[p]["sat"], "monitor_height": x["M"]["h_med"], "local_slope": slope})
        nl[p] = rows
    res = {"spe_photostat": q1, "series": a.series, "ref_run": a.ref_run, "nonlinearity": nl,
           "runs": [{k: v for k, v in R[r].items() if k != "cov_inc"} for r in runs]}
    json.dump(res, open(os.path.join(a.out, "h2025a.json"), "w"), indent=1)
    fig, ax = plt.subplots(2, 2, figsize=(15, 10)); ax = ax.ravel()
    for p, mk in (("A", "o"), ("B", "s")):
        rows = nl[p]
        ax[0].plot([x["expected_q"] for x in rows], [x["measured_over_expected"] for x in rows], mk + "-", ms=4, label=f"{p}: measured / expected")
        ax[0].plot([x["expected_q"] for x in rows], [x["local_slope"] if x["local_slope"] is not None else np.nan for x in rows], mk, ms=3, mfc="none",
                   alpha=0.6, label=f"{p}: local slope (covariance)")
        ax[1].plot([x["height"] for x in rows], [x["fwhm_ns"] for x in rows], mk + "-", ms=4, label=p)
    ax[0].set_xscale("log"); ax[0].set_ylim(0, 1.4); ax[0].axhline(1, color="k", lw=0.5); ax[0].set_xlabel("expected charge [ADC x sample] (monitor x ref. ratio)")
    ax[0].set_title(f"nonlinearity, runs {a.series[0]}-{a.series[1]} (assumes a linear monitor)"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("median height [ADC]"); ax[1].set_ylabel("FWHM [ns]"); ax[1].set_title("pulse width vs height (same series)"); ax[1].legend()
    xs = [R[r] for r in runs if "dtAB" in R[r] and q1["A"]]
    ax[2].plot([x["A"]["q_mean"] / q1["A"] for x in xs], [x["dtAB"]["sigma"] for x in xs], "o", ms=3)
    ax[2].set_xscale("log"); ax[2].set_yscale("log"); ax[2].set_xlabel("A n p.e."); ax[2].set_ylabel("sigma(t_A - t_B) [ns]"); ax[2].set_title("A-B time difference width (20 % edges)")
    ax[3].plot(runs, [R[r]["A"]["pre_rate_khz"] for r in runs], "o", ms=3, label="A"); ax[3].plot(runs, [R[r]["B"]["pre_rate_khz"] for r in runs], "s", ms=3, label="B")
    ax[3].set_yscale("log"); ax[3].set_xlabel("run"); ax[3].set_ylabel("pre-laser pulse rate [kHz]"); ax[3].set_title("pulses >= 5 ADC before the laser (A-B vetoed)"); ax[3].legend()
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "h2025a.png"), dpi=75); plt.close(fig)
    print("SPE (photostatistics):", {k: round(v, 1) for k, v in q1.items() if v})
    for p in "AB":
        for x in nl[p][::3]:
            print(f"{p} {x['run']}: expected {x['expected_q']:.0f} ({x['expected_pe']:.0f} pe) meas/exp {x['measured_over_expected']:.2f} h {x['height']:.0f} "
                  f"FWHM {x['fwhm_ns']} slope {x['local_slope'] if x['local_slope'] is None else round(x['local_slope'], 2)}")
    print("A-B sigma:", " ".join(f"{x['A']['q_mean'] / q1['A']:.0f}pe:{x['dtAB']['sigma']:.2f}" for x in sorted(xs, key=lambda x: x['A']['q_mean'])[::6]))


if __name__ == "__main__":
    sys.exit(main())
