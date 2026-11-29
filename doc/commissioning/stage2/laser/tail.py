"""Mean shape of isolated dark single pulses (no laser in the window) vs laser pulses, H2025A (neg.) and H2025C (pos.)."""
import sys, json, numpy as np, uproot, prd
from concurrent.futures import ProcessPoolExecutor
from spe import _pulses
PRE, POST = 15, 100
def one(args):
    f, sign, lo, hi = args            # search window [lo, hi) for isolated pulses, needs POST samples after
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"])
    out = {}
    for c in (0, 1):
        w = prd.waveform(a, c).astype(float); ns = w.shape[1]
        be = np.median(w[:, lo:hi + POST:2], 1); bo = np.median(w[:, lo + 1:hi + POST:2], 1)
        ws = sign * (w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None]))
        r, k, q = _pulses(ws[:, lo - PRE:hi + POST], 5.0); k = k + lo - PRE
        cnt = np.bincount(r, minlength=len(ws))
        h = ws[r, k]
        m = (cnt[r] == 1) & (k >= lo) & (k < hi) & (h < 25)
        seg = ws[r[m][:, None], k[m][:, None] + np.arange(-PRE, POST)[None]]
        # require nothing else big in the segment
        okk = np.abs(seg[:, PRE + 10:]).max(1) < 5
        seg = seg[okk]
        out[c] = (seg.sum(0), (seg / seg.max(1, keepdims=True)).sum(0), len(seg))
    return out
if __name__ == "__main__":
    jobs = {"A_dark": [(f, -1, 20, 380) for r in (1647, 1650, 1653, 1648, 1649, 1651, 1652) for f in prd.run_files(r)],
            "C_dark": [(f, +1, 20, 220) for r in (2370, 2365, 2358, 2315, 2320) for f in prd.run_files(r)[:4]]}
    res = {}
    with ProcessPoolExecutor(24) as ex:
        for key, J in jobs.items():
            outs = list(ex.map(one, J))
            for c in (0, 1):
                s = sum(o[c][0] for o in outs); sn = sum(o[c][1] for o in outs); n = sum(o[c][2] for o in outs)
                res[f"{key}{c}"] = {"mean_raw": (s / max(n, 1)).tolist(), "mean_norm": (sn / max(n, 1)).tolist(), "n": int(n)}
                print(key, c, n)
    json.dump(res, open("tail.json", "w"))
