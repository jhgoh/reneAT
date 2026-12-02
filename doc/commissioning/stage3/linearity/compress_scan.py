#!/usr/bin/env python3
"""Run dependence of the PMT B large-signal loss (compress.py method) and its relation to the PMT anode current.

Per run (files spread over the run): per-record features as ev.py (H, Q [k-10, k+100), tail Qt [k+15, k+100), ...)
plus, per channel, the number of pulses >= 5 ADC in the pre-trigger window [12, 150) (singles, not fake-subtracted)
and the trigger time. Loss curve of B relative to A versus the tail-estimated true B height as in compress.py.
Current proxies per run (PMT B):
- trigger rate, mean Q_B per trigger,
- singles rate from the pre-trigger window,
- anode current I = (singles rate x SPE + sum of Q_B over FADC records / time) x 1.95e-14 C per ADC x sample
  (the singles term is the Am-241 / LS background that is not recorded as triggers; the trigger term covers what is).

    compress_scan.py OUT.json RUN[:NFILES] ...
"""
import json, os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from compress import curves, XB

C_PER_ADCS = 0.488e-3 * 2e-9 / 50          # C per ADC x sample
SPE_B = 58.4                                 # ADC x sample per p.e. (LED gain)


def one(args):
    fn, run = args
    import uproot, awkward as ak, prd
    from ev import one as ev_one
    from pulse import find_pulses
    o = ev_one((fn, run))
    if o is None:
        return None
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "TCBTRGTime"])
    t = prd.TCBClock().times(ak.to_numpy(a["TCBTRGTime"]))
    for c in (0, 1):
        w = prd.waveform(a, c)
        ev = (np.arange(w.shape[1]) % 2 == 0)[None]
        seg = w[:, 12:150] - np.where(ev[:, 12:150], np.median(w[:, 12:150:2], 1)[:, None], np.median(w[:, 13:150:2], 1)[:, None])
        rp, _, _ = find_pulses(seg, 5.0); rn, _, _ = find_pulses(-seg, 5.0)
        o[f"sing{c}"] = np.array([len(rp) - len(rn), len(w) * 138 * 2e-9])   # net pulses, window seconds
    o["span_s"] = float(t[-1] - t[0]) / 1e9 if len(t) > 1 else 0.0
    o["ntrig"] = len(t)
    return o


def main():
    import prd
    jobs = []
    for s in sys.argv[2:]:
        r, _, nf = s.partition(":"); r = int(r); nf = int(nf or 6)
        fs = prd.run_files(r)
        if r == 4232:
            fs = [f for f in fs if prd.subrun_of(f) < 9]
        fs = [fs[i] for i in np.unique(np.linspace(0, len(fs) - 1, nf).astype(int))]
        jobs += [(f, r) for f in fs]
    with ProcessPoolExecutor(32) as ex:
        outs = [o for o in ex.map(one, jobs) if o is not None]
    keys = [k for k in outs[0] if isinstance(outs[0][k], np.ndarray) and outs[0][k].ndim == 1 and len(outs[0][k]) == len(outs[0]["run"])]
    d = {k: np.concatenate([o[k] for o in outs]) for k in keys}
    R = {"H_true_bins": XB.tolist(), "runs": {}}
    hdr = "run    trig/s  <Q_B>   B sing kHz  I_B nA (sing+trig) | DH(B true) 2400 2700 3000 3300 3600 3900 | DQ 3000 3600 | n(>=3000)"
    print(hdr)
    for run in sorted({int(o["run"][0]) for o in outs}):
        oo = [o for o in outs if int(o["run"][0]) == run]
        rate = sum(o["ntrig"] for o in oo) / max(sum(o["span_s"] for o in oo), 1e-9)
        s1 = sum(o["sing1"] for o in oo); sing = s1[0] / s1[1]
        m = (d["run"] == run) & (d["et"] == 1)
        qb = float(np.mean(d["Q1"][m])) if m.any() else float("nan")
        mf = (d["run"] == run) & (d["et"] != 2)                     # records with FADC data
        span = sum(o["span_s"] for o in oo)
        I_trig = float(np.clip(d["Q1"][mf], 0, None).sum()) / max(span, 1e-9) * C_PER_ADCS * 1e9
        I = sing * SPE_B * C_PER_ADCS * 1e9 + I_trig
        c = curves(d, run)["B"]
        R["runs"][run] = {"trig_rate_hz": rate, "mean_QB": qb, "B_singles_khz": sing / 1e3, "I_B_nA": I,
                          "I_B_singles_nA": sing * SPE_B * C_PER_ADCS * 1e9, "I_B_trig_nA": I_trig, "curve_B": c}
        g = lambda lab, h: c[lab][list(XB).index(h)] if h in list(XB) else None
        f = lambda v: "    -" if v is None else f"{v:5.3f}"
        n3 = sum(n for x, n in zip(XB[:-1], c["n"]) if x >= 3000)
        print(f"{run} {rate:8.0f} {qb:7.0f} {sing / 1e3:10.0f} {I:7.1f} ({sing * SPE_B * C_PER_ADCS * 1e9:6.0f}+{I_trig:6.0f}) | " + " ".join(f(g("DH", h)) for h in (2400, 2700, 3000, 3300, 3600, 3900))
              + f" | {f(g('DQ', 3000))} {f(g('DQ', 3600))} | {n3}", flush=True)
    json.dump(R, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
