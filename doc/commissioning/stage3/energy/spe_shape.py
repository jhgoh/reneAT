#!/usr/bin/env python3
"""Mean single-p.e. pulse shape of PMT A and B in the LS era, for the renesim pulse-shape fit.

Single-p.e. pulses are taken from the pre-trigger part of the record, before the triggered pulse (python/pulse.py
isolated_spe: height 5-25 ADC above the per-parity baseline, nothing else >= 5 ADC outside [-5, +16) samples of the
peak), in events more than 50 us after the previous trigger (PMT B afterpulses). Runs with PMT A healthy, LS era.
Two averages per PMT:
- "peak": aligned on the peak sample (2 ns grid as recorded; the alignment jitter of up to a sample is inside);
- "edge": each pulse linearly interpolated and aligned on its own 50 % leading-edge crossing, on a 0.5 ns grid.
Each average is normalised to unit area in ns. FWHM and 10-90 % rise time come from the "edge" average; the
per-pulse median rise time (linear interpolation between samples) is given too.

    spe_shape.py OUT.json
"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
_trapz = getattr(np, "trapezoid", None) or np.trapz   # numpy >= 2.0 has trapezoid; trapz removed later
sys.path.insert(0, os.path.dirname(__file__))
from pulse import isolated_spe

RUNS = (4099, 4101, 4185, 4216)      # LS era, before the PMT A problem (4234+); 4185 Cs137, others background
NFILES, NEV = 4, 200000
PRE, POST = 10, 60                   # samples around the peak
FG = np.arange(-10.0, 100.0, 0.5)    # ns relative to the 50 % edge


def edge_t(seg, frac):
    """Crossing time [ns, relative to the peak] of frac x peak height on the rising edge, per row."""
    h = seg[:, PRE]; out = np.full(len(seg), np.nan)
    for i in range(len(seg)):
        y = seg[i, :PRE + 1]; thr = frac * h[i]
        below = np.nonzero(y < thr)[0]
        if not len(below):
            continue
        k = below[-1]
        if k >= PRE:
            continue
        out[i] = 2.0 * (k + (thr - y[k]) / (y[k + 1] - y[k]) - PRE)
    return out


def one(args):
    fn, c = args
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays(["TCBTRGTime", f"F_Waveform_{c}"], entry_stop=NEV)
    w = prd.waveform(a, c)
    dt = np.r_[0.0, np.diff(prd.TCBClock().times(np.asarray(a["TCBTRGTime"], float)))]
    w0 = w - np.median(w[:, :40], 1, keepdims=True); big = w0.max(1) > 50
    end = int(np.median(w0[big].argmax(1))) - 25
    seg, rows, pk = isolated_spe(w[dt > 5e4], 12, end, pre=PRE, post=POST)
    if not len(seg):
        return None
    t50, t10, t90 = edge_t(seg, 0.5), edge_t(seg, 0.1), edge_t(seg, 0.9)
    ok = np.isfinite(t50) & np.isfinite(t10) & np.isfinite(t90)
    ts = 2.0 * (np.arange(PRE + POST) - PRE)
    fine = np.zeros(len(FG))
    for i in np.nonzero(ok)[0]:
        fine += np.interp(FG + t50[i], ts, seg[i], left=0.0, right=0.0) / seg[i, PRE]
    return {"peak": seg.sum(0), "n": len(seg), "fine": fine, "nf": int(ok.sum()), "h": seg[:, PRE].sum(),
            "rise": (t90 - t10)[ok].tolist()}


def stats(t, y):
    y = y / _trapz(y, t)
    m = y.max(); k = int(y.argmax())
    up = np.interp([0.1 * m, 0.5 * m, 0.9 * m], y[:k + 1], t[:k + 1])
    dn = t[k:][np.nonzero(y[k:] < 0.5 * m)[0][0]] if (y[k:] < 0.5 * m).any() else np.nan
    return y, {"fwhm_ns": float(dn - up[1]), "rise_10_90_ns": float(up[2] - up[0])}


def main():
    import prd
    jobs = [((c, r), (f, c)) for c in (0, 1) for r in RUNS for f in prd.run_files(r)[:NFILES]]
    with ProcessPoolExecutor(32) as ex:
        res = list(ex.map(one, [j[1] for j in jobs]))
    ts = 2.0 * (np.arange(PRE + POST) - PRE)
    out = {"selection": __doc__.strip().split("\n\n")[0] + " " + __doc__.split("\n\n")[1].replace("\n", " "),
           "runs": RUNS, "files_per_run": NFILES, "events_per_file": NEV,
           "t_peak_ns": ts.tolist(), "t_edge_ns": FG.tolist(), "sample_ns": 2.0}
    for c, p in ((0, "A"), (1, "B")):
        rs = [o for (k, _), o in zip(jobs, res) if k[0] == c and o is not None]
        n = sum(o["n"] for o in rs); nf = sum(o["nf"] for o in rs)
        pk = sum(o["peak"] for o in rs) / n; fn = sum(o["fine"] for o in rs) / nf
        ypk, _ = stats(ts, pk); yf, st = stats(FG, fn)
        rise = np.concatenate([o["rise"] for o in rs])
        out[p] = {"n": int(n), "n_edge": int(nf), "mean_height_adc": float(sum(o["h"] for o in rs) / n),
                  "peak_aligned": ypk.tolist(), "edge_aligned": yf.tolist(), **st,
                  "rise_10_90_per_pulse_median_ns": float(np.median(rise))}
        print(f"PMT {p}: n {n} (edge {nf}), mean height {out[p]['mean_height_adc']:.2f} ADC, FWHM {st['fwhm_ns']:.1f} ns, "
              f"rise 10-90 {st['rise_10_90_ns']:.1f} ns (per pulse median {np.median(rise):.1f})")
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
