#!/usr/bin/env python3
"""Physics runs: single-p.e. background rate ("singles": PMT dark counts + single photons from the detector, mostly
the LS) and afterpulses 1-30 us after large pulses. Not a dark rate: the PMT dark rate alone is measured without LS.

Records are only written when something triggers, so "is there a small pulse at time t?" can only be asked in the
pre-trigger window of each record (samples [PRE0, trigger - PRE_GAP), ~290 ns). Two samples:
  - unbiased: SADC-only records (EventType 2, triggered by the veto). Their FADC windows do not depend on the inner
    PMTs. Used for the results.
  - FADC-triggered records (EventType 1, 3), shown for comparison: a record that exists because an afterpulse burst
    triggered it over-represents afterpulses.
For every record and channel the time since the last large pulse in that channel (npe >= NPE_BIG, or saturated) is
known; pulses in the pre-trigger window are counted vs that time.
  - single-pulse rate: records more than DT_FLAT us after the last large pulse.
  - afterpulse density P(dt) [per p.e. of the large pulse, per us]: (counts - flat rate x window) / sum(npe x window),
    from non-saturated large pulses. Saturated ones (muons) are shown but have no npe.
Pulses: local maxima >= threshold (height above the per-parity baseline of the window); the same search on the
inverted waveform gives the noise fakes, which are subtracted. Pulse charge = sum over [peak-4, peak+12).
npe of the large pulse = charge in [trigger-100, trigger+150) / SPE, SPE from analysis/led/gain.py (--spe-pc).

Run after `source reneAT/setup.sh`:
    analysis/pmt/afterpulse_singles.py --runs 4226 4227 4228 4230 4231 --out DIR
Outputs in DIR: afterpulse_singles.json (result), afterpulse_singles.png. Partial counts cached in DIR/counts.npz
(--replot re-draws from the cache).

Do not use runs or intervals with known signal-line problems (PMT A: 3785, 4232 subruns 9-18, 4234-4379).
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

PC_PER_ADC_SAMPLE = 0.488e-3 * 2e-9 / 50 * 1e12
PRE0, PRE_GAP = 10, 40                 # pre-trigger window [PRE0, pos - PRE_GAP) samples
THRS = (5.0, 8.0)                      # pulse height thresholds [ADC]
NPE_BIG = 30.0                         # "large pulse": npe >= this, or saturated
DT = np.logspace(-0.5, 3.5, 41)        # time since last large pulse [us]
DT_FLAT = 100.0                        # flat region for the single-pulse rate [us]
QB = np.arange(-20.0, 400.0, 4.0)      # pulse charge histogram [ADC x sample]


def _pulses(seg, thr):
    """(record index, peak sample, charge) of local maxima >= thr in each row of seg (2D)."""
    s = seg
    m = (s[:, 1:-1] >= thr) & (s[:, 1:-1] >= s[:, :-2]) & (s[:, 1:-1] > s[:, 2:])
    r, k = np.nonzero(m)
    k = k + 1
    if len(r):                          # keep one peak per 6 samples (largest first not needed: SPE ~7 samples wide)
        keep = np.ones(len(r), bool)
        same = (r[1:] == r[:-1]) & (k[1:] - k[:-1] < 6)
        keep[1:][same] = False
        r, k = r[keep], k[keep]
    n = s.shape[1]
    idx = np.clip(k[:, None] + np.arange(-4, 12)[None], 0, n - 1)
    q = s[r[:, None], idx].sum(1)
    return r, k, q


def count_file(args):
    fn, spe_adc = args                  # spe_adc: SPE charge per channel [ADC x sample]
    import uproot, awkward as ak, prd
    out = {"file": fn}
    try:
        a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "TCBTRGTime", "EventType"])
    except Exception as e:
        out["error"] = str(e)[:100]
        return out
    t = prd.TCBClock().times(ak.to_numpy(a["TCBTRGTime"])) / 1e3          # us
    et = ak.to_numpy(a["EventType"]).astype(int)
    n = len(t)
    nb, nt = len(DT) - 1, len(THRS)
    res = {}
    for c in (0, 1):
        w = prd.waveform(a, c)
        ns = w.shape[1]
        w0 = w - np.median(w[:, :40], 1, keepdims=True)
        big0 = w0.max(1) > 100
        pos = int(np.median(w0[big0].argmax(1))) if big0.sum() > 20 else 196
        lo, hi = PRE0, pos - PRE_GAP
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        par = (np.arange(ns) % 2 == 0)[None]
        ws = w - np.where(par, be[:, None], bo[:, None])
        sat = w.max(1) >= 4095
        npe = ws[:, max(0, pos - 100):min(ns, pos + 150)].sum(1) / spe_adc[c]
        big = sat | (npe >= NPE_BIG)
        # time since the last large pulse (strictly earlier record) in this channel, and its npe / saturation
        last = np.full(n, -1)
        ib = np.nonzero(big)[0]
        j = np.searchsorted(ib, np.arange(n)) - 1
        ok = j >= 0
        last[ok] = ib[j[ok]]
        win_c = t - (pos - 0.5 * (lo + hi)) * 2e-3                          # window centre [us]
        dt = np.where(ok, win_c - t[np.maximum(last, 0)], np.inf)
        lnpe = np.where(ok, npe[np.maximum(last, 0)], 0.0)
        lsat = np.where(ok, sat[np.maximum(last, 0)], False)
        quiet = np.abs(ws[:, lo:hi]).max(1) < 200                            # no big pulse inside the window
        L = (hi - lo) * 2e-3                                                 # window length [us]
        seg = ws[:, lo:hi]
        h = {"L": L, "pos": pos}
        for sname, smask in (("sadc", et == 2), ("fadc", et != 2)):
            for kind, kmask in (("nonsat", ~lsat), ("sat", lsat)):
                m = quiet & smask & kmask & np.isfinite(dt)
                b = np.digitize(dt, DT) - 1
                inb = m & (b >= 0) & (b < nb)
                key = f"{sname}_{kind}"
                h[key + "_nrec"] = np.bincount(b[inb], minlength=nb)
                h[key + "_npe"] = np.bincount(b[inb], weights=lnpe[inb], minlength=nb)
                for it, thr in enumerate(THRS):
                    for sign, sg in (("pos", 1), ("neg", -1)):
                        r, k, q = _pulses(sg * seg, thr)
                        sel = inb[r]
                        h[f"{key}_{sign}{it}_n"] = np.bincount(b[r[sel]], minlength=nb)
                        h[f"{key}_{sign}{it}_q"] = np.bincount(b[r[sel]], weights=q[sel], minlength=nb)
        # flat-region charge spectra (unbiased sample), for the SPE check
        flat = quiet & (et == 2) & (dt > DT_FLAT)
        for sign, sg in (("pos", 1), ("neg", -1)):
            r, k, q = _pulses(sg * seg[flat], THRS[0])
            h[f"qspec_{sign}"] = np.histogram(q, QB)[0]
        h["flat_nrec"] = int(flat.sum())
        res[c] = h
    out["res"] = res
    out["duration_s"] = float(t[-1] - t[0]) / 1e6 if n else 0.0
    return out


def combine(outs):
    tot = {}
    for o in outs:
        for c, h in o.get("res", {}).items():
            d = tot.setdefault(c, {})
            for k, v in h.items():
                if k in ("L", "pos"):
                    d.setdefault(k, []).append(v)
                else:
                    d[k] = d.get(k, 0) + np.asarray(v)
    for c, d in tot.items():
        d["L"] = float(np.mean(d["L"]))
        d["pos"] = int(np.median(d["pos"]))
    return tot


def analyse(tot, outdir, label):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.sqrt(DT[1:] * DT[:-1]); wbin = np.diff(DT)
    res = {"label": label, "thresholds_adc": list(THRS), "npe_big": NPE_BIG, "dt_flat_us": DT_FLAT, "pmt": {}}
    fig, ax = plt.subplots(2, 3, figsize=(22, 11))
    for c in (0, 1):
        d = tot[c]; L = d["L"]; r = {}
        for it, thr in enumerate(THRS):
            key = "sadc_nonsat"
            nrec = d[key + "_nrec"]; npe = d[key + "_npe"]
            npos = d[f"{key}_pos{it}_n"]; nneg = d[f"{key}_neg{it}_n"]
            net = npos - nneg
            flat = x > DT_FLAT
            rate = net[flat].sum() / nrec[flat].sum() / L                         # per us
            rate_err = np.sqrt(npos[flat].sum() + nneg[flat].sum()) / nrec[flat].sum() / L
            fake = nneg[flat].sum() / nrec[flat].sum() / L
            # afterpulse density per p.e. per us
            exc = net - rate * nrec * L
            P = np.where(npe > 0, exc / np.maximum(npe * L, 1e-30), np.nan)
            Pe = np.where(npe > 0, np.sqrt(npos + nneg) / np.maximum(npe * L, 1e-30), np.nan)
            ap = {}
            for a_, b_ in ((1, 20), (1, 5), (5, 20), (0.3, 1)):
                m = (DT[:-1] >= a_) & (DT[1:] <= b_) & (npe > 0)
                ap[f"{a_}-{b_}us"] = [float(np.nansum(P[m] * wbin[m])), float(np.sqrt(np.nansum((Pe[m] * wbin[m]) ** 2)))]
            r[f"thr{thr:g}"] = {"single_pulse_rate_khz": rate * 1e3, "err_khz": rate_err * 1e3, "fake_rate_khz": fake * 1e3,
                                "afterpulse_per_pe": ap, "n_flat_records": int(nrec[flat].sum()),
                                "density_per_pe_per_us": {"dt_us": x.tolist(), "P": np.nan_to_num(P).tolist(), "err": np.nan_to_num(Pe).tolist()}}
            if it == 0:
                a = ax[c, 0]
                for kk, col, lab in (("sadc_nonsat", "C0", "unbiased (SADC-only records), after non-saturated"),
                                     ("sadc_sat", "C3", "unbiased, after saturated"),
                                     ("fadc_nonsat", "C1", "FADC-triggered records, after non-saturated")):
                    nr = d[kk + "_nrec"]; ok = nr > 30
                    y = (d[f"{kk}_pos0_n"] - d[f"{kk}_neg0_n"]) / np.maximum(nr, 1) / L
                    a.plot(x[ok], y[ok], "o-", ms=3, color=col, label=lab)
                a.axhline(rate, color="grey", ls=":", label=f"flat: {rate * 1e3:.1f} kHz")
                a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("time since last large pulse [us]")
                a.set_ylabel(f"pulses >= {thr:g} ADC per us (fakes subtracted)"); a.legend(fontsize=8)
                a.set_title(f"PMT {'AB'[c]} ({label})")
                a = ax[c, 1]; ok = (npe > 0) & (nrec > 30)
                a.errorbar(x[ok], P[ok], yerr=Pe[ok], fmt="o", ms=3)
                a.axhline(0, color="grey", lw=0.5); a.set_xscale("log")
                a.set_xlabel("time since last large pulse [us]"); a.set_ylabel("afterpulses per p.e. per us")
                a.set_title(f"PMT {'AB'[c]}: afterpulse density (>= {thr:g} ADC), 1-20 us: "
                            f"{ap['1-20us'][0] * 100:.2f} +- {ap['1-20us'][1] * 100:.2f} % per p.e.")
                a = ax[c, 2]
                qc = 0.5 * (QB[1:] + QB[:-1])
                a.step(qc, d["qspec_pos"], where="mid", label="pulses (flat region, unbiased)")
                a.step(qc, d["qspec_neg"], where="mid", label="inverted (fakes)")
                a.step(qc, d["qspec_pos"] - d["qspec_neg"], where="mid", label="difference")
                a.set_yscale("log"); a.set_ylim(0.5, None); a.set_xlabel("pulse charge [ADC x sample], 16 samples")
                a.set_title(f"PMT {'AB'[c]}: single-pulse charge (>= {thr:g} ADC)"); a.legend(fontsize=8)
        res["pmt"]["AB"[c]] = r
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "afterpulse_singles.png"), dpi=60); plt.close(fig)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--runs", type=int, nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--files-per-run", type=int, default=20, help="PRD files per run, spread over the run (0 = all)")
    ap.add_argument("--spe-pc", type=float, nargs=2, default=[0.98, 1.14], metavar=("A", "B"),
                    help="SPE charge at the run HV [pC] (default: LED gain at the physics HV, analysis/led/gain.py)")
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--replot", action="store_true")
    a = ap.parse_args()
    import prd
    os.makedirs(a.out, exist_ok=True)
    cache = os.path.join(a.out, "counts.npz")
    label = "runs " + " ".join(map(str, a.runs))
    if a.replot:
        z = np.load(cache, allow_pickle=True); tot = z["tot"].item()
    else:
        jobs = []
        for run in a.runs:
            fs = prd.run_files(run)
            if a.files_per_run and len(fs) > a.files_per_run:
                fs = [fs[i] for i in np.linspace(0, len(fs) - 1, a.files_per_run).astype(int)]
            jobs += [(f, None) for f in fs]
        spe_adc = [p / PC_PER_ADC_SAMPLE for p in a.spe_pc]
        with ProcessPoolExecutor(a.jobs) as ex:
            outs = list(ex.map(count_file, [(f, spe_adc) for f, _ in jobs]))
        bad = [o["file"] for o in outs if "error" in o]
        tot = combine(outs)
        np.savez(cache, tot=np.array(tot, dtype=object))
        if bad:
            print(f"{len(bad)} unreadable files")
    res = analyse(tot, a.out, label)
    res["runs"] = a.runs; res["spe_pc"] = a.spe_pc
    json.dump(res, open(os.path.join(a.out, "afterpulse_singles.json"), "w"), indent=1)
    for p, r in res["pmt"].items():
        for k, v in r.items():
            print(f"PMT {p} {k}: single-pulse rate {v['single_pulse_rate_khz']:.1f} +- {v['err_khz']:.1f} kHz "
                  f"(fakes {v['fake_rate_khz']:.1f}), afterpulse per p.e. " +
                  ", ".join(f"{w} {x[0] * 100:.2f}+-{x[1] * 100:.2f}%" for w, x in v["afterpulse_per_pe"].items()))


if __name__ == "__main__":
    sys.exit(main())
