#!/usr/bin/env python3
"""In-situ single-p.e. charge vs time, compared with the same measurement before the LS fill.

Same pulse definition everywhere (python/pulse.py find_pulses: local max >= 5 ADC above the per-parity baseline,
charge = sum over [peak-4, peak+12), 16 samples). Inverted-waveform fakes are subtracted from the spectrum.
The SPE peak position is fitted with a Gaussian near the mode (iterated over mu +- 0.8 sigma).
  - physics runs (LS era): pre-trigger window [10, trigger-40) of every record without a big pulse in it, and more
    than DT_MIN (50 us) after the previous trigger. Closer records carry PMT afterpulses of the previous event
    (mostly PMT B, peak at 3-5 us, growing with the previous charge), multi-p.e. pulses that pull the upper flank up
    (Cf252: B +6-15 %). Beyond ~30 us the window pulse rate is the same in every run.
  - pre-LS LED runs (Y2026A 3737-3752, 2026-03-12, one configuration, HV 1550-1850 V in 50 V steps, all files):
    window before the LED pulse [20, 330), i.e. PMT dark pulses. Peak vs HV fitted as a power law and evaluated at
    the operating HV (A 1680, B 1642 V).
The pulse threshold is in height, so it sculpts the low side of the SPE charge distribution and pulls the fitted peak
up, more so at low gain. Both eras go through the identical selection, so "LS-era peak = pre-LS curve at the
operating HV" means the gain did not change; the size of a change is converted with the pre-LS slope
(d ln peak / d ln HV) and the LED gain slope (beta ~6, analysis/led/gain.py). Thresholds 4 and 5 ADC as a check.
The 16-sample charge is not the full SPE charge (the LED gain 50.2 / 58.4 ADC x sample is the mean charge per p.e.);
only ratios to the pre-LS value at the same HV are used.

    doc/commissioning/stage3/gain/insitu.py OUT.json            # OMP_NUM_THREADS=1
"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from pulse import find_pulses, parity_baseline

QB = np.arange(-20.0, 200.0, 1.0)
THRS = (4.0, 5.0)
OP_HV = (1680.0, 1642.0)
LED_RUNS = {3737: 1550, 3738: 1550, 3739: 1600, 3740: 1600, 3741: 1650, 3742: 1650, 3743: 1700, 3745: 1700,
            3746: 1750, 3747: 1750, 3748: 1800, 3750: 1800, 3751: 1850, 3752: 1850}
DT_MIN = 5e4  # ns since the previous trigger (afterpulses)
# LS era, PMT A clean (not 3785, 4232 sr 9-18, 4234+); internal AmBe left out (source light fills the pre-trigger
# window). 3893 has a different trigger threshold (200 mV) and is kept only as a check.
PHYS = [3807, 3809, 3871, 3893, 3917, 3930, 3943, 3969, 3981, 3990, 3995, 4006, 4011, 4059, 4062, 4067, 4068, 4099,
        4101, 4146, 4181, 4182, 4185, 4213, 4216, 4217, 4226, 4227, 4230, 4231]
NFILES_PHYS = 6


def one(args):
    fn, kind = args
    import uproot, prd
    out = {"file": fn}
    try:
        a = uproot.open(fn)["Event"].arrays(["TCBTRGTime", "F_Waveform_0", "F_Waveform_1"], entry_stop=200000)
    except Exception as e:
        out["error"] = str(e)[:100]
        return out
    dt = np.r_[0.0, np.diff(prd.TCBClock().times(np.asarray(a["TCBTRGTime"], float)))]
    far = dt > DT_MIN if kind == "phys" else np.ones(len(dt), bool)
    out["far"] = float(far.mean())
    for c in (0, 1):
        w = prd.waveform(a, c)
        if kind == "phys":
            w0 = w - np.median(w[:, :40], 1, keepdims=True)
            big = w0.max(1) > 100
            pos = int(np.median(w0[big].argmax(1))) if big.sum() > 20 else 196
            lo, hi = 10, pos - 40
        else:
            lo, hi = 20, 330
        seg = parity_baseline(w, lo, hi)[:, lo:hi]
        seg = seg[far & (np.abs(seg).max(1) < 200)]
        for t in THRS:
            hp = np.histogram(find_pulses(seg, t)[2], QB)[0]
            hn = np.histogram(find_pulses(-seg, t)[2], QB)[0]
            out[(c, t)] = hp - hn
        out[f"n{c}"] = int(len(seg))
        out[f"occ{c}"] = out[(c, THRS[-1])].sum()  # net pulses (highest threshold), for pulses per record
    return out


def peak(h):
    x = 0.5 * (QB[1:] + QB[:-1]); h = np.asarray(h, float)
    sm = np.convolve(h, np.ones(5) / 5, "same")
    ok = (x > 25) & (x < 120)
    mu = x[ok][sm[ok].argmax()]; s = 0.35 * mu
    for _ in range(20):
        m = (x > mu - 0.8 * s) & (x < mu + 0.8 * s) & (h > 0)
        p = np.polyfit(x[m], np.log(h[m]), 2, w=np.sqrt(h[m]))
        if p[0] >= 0:
            break
        mu2 = -p[1] / (2 * p[0]); s2 = np.sqrt(-1 / (2 * p[0]))
        if abs(mu2 - mu) < 0.01:
            mu, s = mu2, s2
            break
        mu, s = mu2, s2
    n = h[(x > mu - s) & (x < mu + s)].sum()
    return float(mu), float(s), float(s / np.sqrt(max(n, 1)))


def main():
    import prd
    out = sys.argv[1]
    jobs = []
    for r in LED_RUNS:
        jobs += [(f, "led", r) for f in prd.run_files(r)]
    for r in PHYS:
        jobs += [(f, "phys", r) for f in prd.run_files(r)[:NFILES_PHYS]]
    with ProcessPoolExecutor(32) as ex:
        res = list(ex.map(one, [(f, k) for f, k, _ in jobs]))
    tot = {}
    for (f, k, r), o in zip(jobs, res):
        if "error" in o:
            print("skip", f, o["error"]); continue
        d = tot.setdefault(r, {})
        for key, v in o.items():
            if isinstance(key, tuple) or key in ("n0", "n1", "occ0", "occ1"):
                d[key] = d.get(key, 0) + v
    R = {"op_hv": OP_HV, "dt_min_ns": DT_MIN, "thresholds": THRS, "qbins": QB.tolist(), "led": {}, "phys": {}, "led_op": {}}
    for r, d in tot.items():
        k = "led" if r in LED_RUNS else "phys"
        R[k][r] = {"hv": LED_RUNS.get(r),
                   "pk": {f"{c}_{t:g}": peak(d[(c, t)]) for c in (0, 1) for t in THRS},
                   "n": {f"{c}_{t:g}": int(d[(c, t)].sum()) for c in (0, 1) for t in THRS},
                   "spec": {f"{c}_{t:g}": d[(c, t)].tolist() for c in (0, 1) for t in THRS},
                   "records": [int(d["n0"]), int(d["n1"])],
                   "pulses_per_record": [float(d[f"occ{c}"] / max(d[f"n{c}"], 1)) for c in (0, 1)]}
    for t in THRS:
        for c in (0, 1):
            key = f"{c}_{t:g}"
            hv = np.array([v["hv"] for v in R["led"].values()], float)
            mu = np.array([v["pk"][key][0] for v in R["led"].values()])
            p = np.polyfit(np.log(hv), np.log(mu), 1)
            res_ = np.log(mu) - np.polyval(p, np.log(hv))
            R["led_op"][key] = {"slope": float(p[0]), "q_op": float(np.exp(np.polyval(p, np.log(OP_HV[c])))),
                                "scatter": float(res_.std())}
    for t in THRS:
        print(f"== threshold {t:g} ADC")
        for c in (0, 1):
            L = R["led_op"][f"{c}_{t:g}"]
            print(f"PMT {'AB'[c]} pre-LS: slope {L['slope']:.2f}, peak at {OP_HV[c]:.0f} V {L['q_op']:.2f} "
                  f"(scatter {L['scatter'] * 100:.1f} %)")
        for r in sorted(R["led"]):
            v = R["led"][r]["pk"]
            print("  LED", r, R["led"][r]["hv"], " ".join(f"{'AB'[c]} {v[f'{c}_{t:g}'][0]:.2f}" for c in (0, 1)))
        for r in sorted(R["phys"]):
            v = R["phys"][r]["pk"]
            q = [v[f"{c}_{t:g}"] for c in (0, 1)]
            rel = [q[c][0] / R["led_op"][f"{c}_{t:g}"]["q_op"] for c in (0, 1)]
            print(" ", r, " ".join(f"{'AB'[c]} {q[c][0]:.2f}+-{q[c][2]:.2f} (x{rel[c]:.3f})" for c in (0, 1)))
    json.dump(R, open(out, "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
