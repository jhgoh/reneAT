#!/usr/bin/env python3
"""PMT dark rate vs HV, before the LS fill (LED runs of Y2026A, window before the LED pulse).

The window [20, 330) samples (~620 ns) of every record comes before the LED pulse (~sample 366) and the trigger is
LED-synchronous, so it does not depend on the PMT signal. Pulses are counted as in analysis/pmt/afterpulse_singles.py:
local maxima >= threshold above the per-parity baseline of the window, minus the same count on the inverted waveform
(noise fakes). The rate vs HV is fitted with R = k HV^n per PMT around the operating HV and evaluated there. With a fixed ADC
threshold part of the HV dependence is the counting efficiency (the SPE grows with the gain), so the fit is a local
interpolation, not a model of the dark rate over the whole scan.

Three cuts separate the counted pulses (variants in the output):
  all    every pulse in the window.
  veto   no pulse in the other PMT within +-VETO_NS: removes light seen by both PMTs (multi-p.e. flashes, ~2-5 kHz of
         coincidences above the accidental rate in the empty detector). A true dark count has no reason to be coincident.
  indep  veto and no earlier pulse in the same PMT within TAU_NS (burst-first): removes correlated pulses following a
         dark pulse. The count region is [WIN0 + TAU, WIN1) so the lookback stays inside the window.
Random losses from both cuts (accidental veto by the other PMT, a Poisson pulse preceded within TAU) are corrected.
The veto plateaus above +-50 ns; the burst-first rate keeps falling slowly with TAU up to the window length (correlations
longer than ~600 ns cannot be resolved here), so "indep" depends on TAU at the ~10 % level.

This is the PMT's own dark rate (no LS in the detector yet). It is not the single-p.e. background rate ("singles") of
physics runs after the LS fill, which is ~15 times higher (analysis/pmt/afterpulse_singles.py).

Run after `source reneAT/setup.sh`:
    analysis/led/dark_hv.py --out DIR
Outputs in DIR: dark_hv.json (rates per run, fit, value at the operating HV), dark_hv.png.
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "pmt"))
from afterpulse_singles import _pulses, QB  # noqa: E402

WIN = (20, 330)                   # samples before the LED pulse
THRS = (5.0, 8.0)                 # ADC; 3 ADC is dominated by noise fakes (> 700 kHz)
SOURCES = ("LED(spe)", "LED(6-00)", "LED(6-38)", "LED(~10pe)")
VETO_NS = 50.0                    # half width of the A-B veto
TAU_NS = 200.0                    # burst-first lookback
VARIANTS = ("all", "veto", "indep")


def _variants(seg, other, thr, veto, tau):
    """Pulse counts of seg for the variants: (all, veto, indep), and the indep count region length [samples]."""
    n, L = seg.shape
    r, k, q = _pulses(seg, thr)
    ro, ko, _ = other
    cum = np.zeros((n, L + 2), np.int32)                   # cum[:, j] = other-PMT pulses in [0, j)
    np.add.at(cum, (ro, ko + 1), 1); cum = np.cumsum(cum, 1)
    vet = (cum[r, np.clip(k + veto + 1, 0, L + 1)] - cum[r, np.clip(k - veto, 0, L)]) > 0
    prev = np.full(len(r), 10 ** 6)
    if len(r) > 1:
        same = np.r_[False, r[1:] == r[:-1]]
        prev[same] = (k[1:] - k[:-1])[same[1:]]
    ind = ~vet & (k >= tau) & (prev > tau)
    return (len(r), int((~vet).sum()), int(ind.sum())), q


def count(args):
    fn, nmax = args
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"], entry_stop=nmax)
    lo, hi = WIN
    seg = []
    for c in (0, 1):
        w = prd.waveform(a, c)
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        ws = w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None])
        seg.append(ws[:, lo:hi])
    ok = (np.abs(seg[0]).max(1) < 200) & (np.abs(seg[1]).max(1) < 200)
    seg = [s[ok] for s in seg]
    veto, tau = int(round(VETO_NS / 2)), int(round(TAU_NS / 2))
    out = {"n": int(ok.sum())}
    for thr in THRS:
        pos = [_pulses(s, thr) for s in seg]
        for c in (0, 1):
            (pa, pv, pi), qp = _variants(seg[c], pos[1 - c], thr, veto, tau)
            (ma, mv, mi), _ = _variants(-seg[c], pos[1 - c], thr, veto, tau)
            for v, p_, m_ in zip(VARIANTS, (pa, pv, pi), (ma, mv, mi)):
                out[f"p{c}_{thr:g}_{v}"] = p_; out[f"m{c}_{thr:g}_{v}"] = m_
            if thr == THRS[0]:
                out[f"q{c}"] = np.histogram(qp, QB)[0]
    return out


def rates(oo):
    """Rates [kHz] per PMT, threshold and variant from the per-file counts oo (random losses corrected)."""
    L = (WIN[1] - WIN[0]) * 2e-3                                          # us
    Li = L - TAU_NS * 1e-3                                                # us, indep count region
    row = {}
    n = sum(o["n"] for o in oo)
    S = lambda k: sum(o[k] for o in oo)
    for thr in THRS:
        raw = [(S(f"p{c}_{thr:g}_all") - S(f"m{c}_{thr:g}_all")) / n / L for c in (0, 1)]       # per us
        for c in (0, 1):
            acc = np.exp(raw[1 - c] * (2 * VETO_NS + 2) * 1e-3)       # 1 / P(no other-PMT pulse in the veto window)
            d = {}
            for v, Lv in zip(VARIANTS, (L, L, Li)):
                p, m = S(f"p{c}_{thr:g}_{v}"), S(f"m{c}_{thr:g}_{v}")
                f = 1.0 if v == "all" else acc
                rate = (p - m) / n / Lv * f
                if v == "indep":
                    rate *= np.exp(rate * TAU_NS * 1e-3)              # Poisson pulses preceded within TAU
                d[v] = {"rate_khz": rate * 1e3, "err_khz": np.sqrt(p + m) / n / Lv * f * 1e3, "fake_khz": m / n / Lv * 1e3}
            row[f"{'AB'[c]}_{thr:g}"] = d
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dataset", default="Y2026A")
    ap.add_argument("--out", required=True)
    ap.add_argument("--op-hv", type=float, nargs=2, default=[1680.0, 1642.0], metavar=("A", "B"))
    ap.add_argument("--fit-range", type=float, nargs=2, default=[1550.0, 1850.0], metavar=("LO", "HI"),
                    help="HV range of the fit [V] (default 1550-1850, around the operating HV: with a fixed ADC threshold the counting efficiency grows with the gain, so a single power law does not describe 1500-2500 V; PMT A is also unstable above ~2200 V)")
    ap.add_argument("--files-per-run", type=int, default=3)
    ap.add_argument("--nmax", type=int, default=30000)
    ap.add_argument("--jobs", type=int, default=32)
    ap.add_argument("--files", nargs="+", metavar="PRD",
                    help="count these PRD-format files (e.g. renesim MC) as one sample instead of the LED runs; no fit. "
                         "The window is samples 20-330 of each record, so the records must have no signal there")
    a = ap.parse_args()
    import prd, runsheet
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    if a.files:
        with ProcessPoolExecutor(a.jobs) as ex:
            row = rates(list(ex.map(count, [(f, a.nmax) for f in a.files])))
        res = {"files": a.files, "window_samples": WIN, "veto_ns": VETO_NS, "tau_ns": TAU_NS, "rates": row}
        json.dump(res, open(os.path.join(a.out, "dark_files.json"), "w"), indent=1)
        for k, d in row.items():
            print(f"PMT {k} ADC: " + ", ".join(f"{v} {x['rate_khz']:.2f} +- {x['err_khz']:.2f} kHz" for v, x in d.items()))
        return 0
    sh = runsheet.RunSheet()
    runs = [r for r in sh.runs(dataset=a.dataset) if sh[r]["type"] == "LED" and sh[r]["source"] in SOURCES]
    jobs = []
    for r in runs:
        try:
            fs = prd.run_files(r)
        except FileNotFoundError:
            continue
        jobs += [(r, f) for f in fs[:a.files_per_run]]
    with ProcessPoolExecutor(a.jobs) as ex:
        outs = list(ex.map(count, [(f, a.nmax) for _, f in jobs]))
    rows = []
    for r in runs:
        oo = [o for (rr, _), o in zip(jobs, outs) if rr == r]
        if not oo:
            continue
        row = {"run": r, "source": sh[r]["source"], "hv": [float(sh[r]["PMT-A HV (V)"]), float(sh[r]["PMT-B HV (V)"])]}
        row.update(rates(oo))
        rows.append(row)
    res = {"dataset": a.dataset, "window_samples": WIN, "veto_ns": VETO_NS, "tau_ns": TAU_NS, "fit_range_v": a.fit_range, "op_hv": a.op_hv, "runs": rows, "pmt": {}}
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    for c in (0, 1):
        p_ = "AB"[c]; res["pmt"][p_] = {}
        for thr in THRS:
            for v in VARIANTS:
                hv = np.array([x["hv"][c] for x in rows]); y = np.array([x[f"{p_}_{thr:g}"][v]["rate_khz"] for x in rows])
                m = (hv >= a.fit_range[0]) & (hv <= a.fit_range[1]) & (y > 0)
                # log-log straight line; errors from the scatter between runs (statistical errors are much smaller)
                (n_, lnk), cov = np.polyfit(np.log(hv[m]), np.log(y[m]), 1, cov=True)
                resid = np.log(y[m]) - (lnk + n_ * np.log(hv[m]))
                x0 = np.log(a.op_hv[c]); r0 = float(np.exp(lnk + n_ * x0))
                e0 = float(r0 * np.sqrt(cov[1, 1] + 2 * x0 * cov[0, 1] + x0 ** 2 * cov[0, 0]))
                res["pmt"][p_][f"thr{thr:g}_{v}"] = {"n": float(n_), "ln_k": float(lnk), "rms_log_resid": float(resid.std()),
                                                    "rate_op_khz": r0, "rate_op_err_khz": e0, "n_runs_fit": int(m.sum())}
                if thr != THRS[0] or v == "veto":
                    continue
                col = "C0" if v == "all" else "C3"
                ax[c].plot(hv[m], y[m], "o", ms=4, color=col, label=f"{v} (>= {thr:g} ADC)")
                ax[c].plot(hv[~m], y[~m], "o", ms=4, mfc="none", color=col)
                hh = np.linspace(1450, 2550, 100)
                ax[c].plot(hh, np.exp(lnk) * hh ** n_, "-", lw=0.8, color=col,
                           label=f"fit HV^{n_:.1f}: {r0:.1f} +- {e0:.1f} kHz at {a.op_hv[c]:.0f} V (scatter {resid.std() * 100:.0f} %)")
        ax[c].axvline(a.op_hv[c], color="grey", ls=":")
        ax[c].axvspan(1450, a.fit_range[0], color="grey", alpha=0.1); ax[c].axvspan(a.fit_range[1], 2600, color="grey", alpha=0.1)
        ax[c].set_yscale("log"); ax[c].set_xlabel("HV [V]"); ax[c].set_ylabel("dark rate [kHz] (fakes subtracted)")
        ax[c].set_title(f"PMT {p_}: dark rate before the LS fill ({a.dataset} LED, pre-LED window)\n"
                        f"indep = A-B veto +-{VETO_NS:g} ns and burst-first {TAU_NS:g} ns")
        ax[c].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "dark_hv.png"), dpi=80); plt.close(fig)
    json.dump(res, open(os.path.join(a.out, "dark_hv.json"), "w"), indent=1)
    for p_, v in res["pmt"].items():
        for k, x in v.items():
            print(f"PMT {p_} {k}: R = k HV^{x['n']:.2f}, at {a.op_hv['AB'.index(p_)]:.0f} V: {x['rate_op_khz']:.1f} +- "
                  f"{x['rate_op_err_khz']:.1f} kHz, scatter {x['rms_log_resid'] * 100:.0f} % ({x['n_runs_fit']} runs)")


if __name__ == "__main__":
    sys.exit(main())
