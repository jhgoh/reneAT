"""Detection probability of >=thr pulses in the LED window vs HV (LED(spe) scan, Y2026A), dark-corrected."""
import json, numpy as np, uproot, prd, runsheet, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt"); from afterpulse_singles import _pulses
SIG, EMP = (345, 425), (100, 180)
def one(f):
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"])
    o = {}
    for c in (0, 1):
        w = prd.waveform(a, c).astype(float); ns = w.shape[1]
        be = np.median(w[:, 20:330:2], 1); bo = np.median(w[:, 21:330:2], 1)
        ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
        n = len(ws)
        for thr in (3.0, 5.0, 8.0):
            for nm, (lo, hi) in (("s", SIG), ("e", EMP)):
                r, k, _ = _pulses(ws[:, lo - 6:hi + 6], thr); k = k + lo - 6; m = (k >= lo) & (k < hi)
                rn, kn, _ = _pulses(-ws[:, lo - 6:hi + 6], thr); kn = kn + lo - 6; mn = (kn >= lo) & (kn < hi)
                o[f"{c}_{thr:g}_{nm}"] = len(np.unique(r[m])); o[f"{c}_{thr:g}_{nm}n"] = len(np.unique(rn[mn]))
        o["n"] = n
    return o
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [r for r in sh.runs(dataset="Y2026A") if sh[r]["type"] == "LED" and sh[r]["source"] == "LED(spe)"]
    jobs = [(r, f) for r in runs for f in prd.run_files(r)[:3]]
    with ProcessPoolExecutor(33) as ex: outs = list(ex.map(one, [f for _, f in jobs]))
    res = []
    for r in runs:
        oo = [o for (rr, _), o in zip(jobs, outs) if rr == r]; n = sum(o["n"] for o in oo); row = {"run": r, "hv": float(sh[r]["PMT-A HV (V)"])}
        for c in (0, 1):
            for thr in (3.0, 5.0, 8.0):
                S = lambda k: sum(o[k] for o in oo) / n
                ps, pe = S(f"{c}_{thr:g}_s"), S(f"{c}_{thr:g}_e")
                row[f"{'AB'[c]}{thr:g}"] = 1 - (1 - ps) / (1 - pe); row[f"{'AB'[c]}{thr:g}_fake"] = S(f"{c}_{thr:g}_sn")
        res.append(row)
    json.dump(res, open("led_eff.json", "w"))
    for x in res: print(x["run"], x["hv"], " ".join(f"{k} {v:.4f}" for k, v in x.items() if k not in ("run", "hv")))
