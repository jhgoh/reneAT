#!/usr/bin/env python3
"""Mean single-p.e. pulse shape (in situ), and the same for dark pulses before the LS fill.

Isolated pulses (python/pulse.py isolated_spe): peak height 5-25 ADC, no other sample >= 5 ADC outside
[peak-5, peak+16) in the window; per-parity baseline of each record from the samples outside [peak-10, peak+90);
aligned at the peak sample (2 ns steps, so the peak is slightly sharpened). Window from the peak: -20 to +178 ns.
  - physics runs (--runs): pre-trigger window, from sample 12 to 25 samples before the trigger pulse.
  - LED runs before the LS fill (--dark-runs): window before the LED pulse (samples 12-330), i.e. PMT dark pulses only.
    Same tail there means the tail is the PMT/readout response, not LS light.
The height selection removes the upper tail of the SPE charge distribution.

2026 result (4185, 4223, 4230): a tail of ~2 % of the peak at 40-90 ns (area after +30 ns: A 8 %, B 6 %), also in the
pre-LS dark pulses. Do not use PMT A runs with the signal-line problem (3785, 4232 subruns 9-18, 4234-4379).

Run after `source reneAT/setup.sh`:
    analysis/pmt/spe_shape.py --runs 4185 4223 4230 --dark-runs 3596 3614 3645 3646 3647 --out DIR
Outputs in DIR: spe_shape.json (table: t_ns, per PMT peak_norm and area_norm_per_ns, per sample), spe_shape.png.
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from pulse import isolated_spe

PRE, POST = 10, 90                     # samples around the peak
LO = 12                                # first sample searched
LED_END = 330                          # end of the pre-LED window in LED runs


def one(args):
    fn, c, kind, nmax = args
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=nmax)
    w = prd.waveform(a, c)
    if kind == "phys":
        w0 = w - np.median(w[:, :40], 1, keepdims=True)
        big0 = w0.max(1) > 50
        pos = int(np.median(w0[big0].argmax(1))) if big0.sum() > 100 else 200     # trigger pulse
        end = pos - 25
    else:
        end = LED_END
    seg, rows, pk = isolated_spe(w, LO, end, pre=PRE, post=POST)
    return {"sum": seg.sum(0) if len(seg) else np.zeros(PRE + POST), "n": int(len(seg))}


def table(oo):
    n = sum(o["n"] for o in oo)
    m = sum(o["sum"] for o in oo) / max(n, 1)
    t = (np.arange(PRE + POST) - PRE) * 2.0
    pk = m / m.max()
    late = pk[(t > 160)].mean()
    return {"n_pulses": int(n), "peak_norm": [round(float(v), 5) for v in pk],
            "area_norm_per_ns": [round(float(v), 6) for v in m / (m.sum() * 2.0)],
            "mean_40_90ns": float(pk[(t >= 40) & (t < 90)].mean()), "mean_160_178ns": float(late),
            "mean_40_90ns_minus_end": float(pk[(t >= 40) & (t < 90)].mean() - late),
            "area_after_30ns_frac": float(pk[t >= 30].sum() / pk.sum())}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--runs", type=int, nargs="+", default=[4185, 4223, 4230], help="physics runs (in situ)")
    ap.add_argument("--dark-runs", type=int, nargs="*", default=[], help="LED runs before the LS fill (pre-LED dark pulses)")
    ap.add_argument("--files-per-run", type=int, default=2, help="physics: files at 1/3, 2/3 ... of the run")
    ap.add_argument("--dark-files-per-run", type=int, default=6)
    ap.add_argument("--nmax", type=int, default=25000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args()
    import prd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    jobs = []
    for r in a.runs:
        fs = prd.run_files(r); k = a.files_per_run
        jobs += [(r, f, "phys") for f in [fs[len(fs) * (i + 1) // (k + 1)] for i in range(k)]]
    for r in a.dark_runs:
        jobs += [(r, f, "dark") for f in prd.run_files(r)[:a.dark_files_per_run]]
    args = [(f, c, kind, a.nmax if kind == "phys" else None) for _, f, kind in jobs for c in (0, 1)]
    with ProcessPoolExecutor(a.jobs) as ex:
        outs = list(ex.map(one, args))
    t = (np.arange(PRE + POST) - PRE) * 2.0
    res = {"definition": __doc__.split("\n\n")[1], "t_ns": t.tolist(), "runs": a.runs, "dark_runs": a.dark_runs, "pmt": {}, "dark": {}}
    fig, ax = plt.subplots(1, 2, figsize=(15, 5))
    for c in (0, 1):
        p_ = "AB"[c]
        for kind, key in (("phys", "pmt"), ("dark", "dark")):
            oo = [o for (f, cc, kk, _), o in zip(args, outs) if cc == c and kk == kind]
            if not oo:
                continue
            tb = table(oo); res[key][p_] = tb
            lab = "in situ (LS)" if kind == "phys" else "pre-LS dark (LED runs)"
            ax[c].plot(t, tb["peak_norm"], lw=1.2 if kind == "phys" else 0.9,
                       label=f"{lab}: {tb['n_pulses']} pulses, 40-90 ns {tb['mean_40_90ns'] * 100:.1f} % (vs end {tb['mean_40_90ns_minus_end'] * 100:.1f} %)")
        ax[c].set_ylim(-0.04, 0.1); ax[c].axhline(0, color="grey", lw=0.5)
        ax[c].set_xlabel("ns from peak"); ax[c].set_ylabel("peak-normalised"); ax[c].set_title(f"PMT {p_}: mean single-p.e. pulse, tail")
        ax[c].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "spe_shape.png"), dpi=80); plt.close(fig)
    json.dump(res, open(os.path.join(a.out, "spe_shape.json"), "w"), indent=1)
    for key in ("pmt", "dark"):
        for p_, tb in res[key].items():
            print(f"{key} {p_}: {tb['n_pulses']} pulses, 40-90 ns {tb['mean_40_90ns'] * 100:.2f} % (minus end {tb['mean_40_90ns_minus_end'] * 100:.2f} %), "
                  f"area after 30 ns {tb['area_after_30ns_frac'] * 100:.1f} %")


if __name__ == "__main__":
    sys.exit(main())
