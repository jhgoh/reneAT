"""H2025A pre-trigger single-pulse rate (>=5 ADC, fakes subtracted, A-B veto) in runs with little laser light."""
import json, numpy as np, uproot, prd, runsheet, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/led")
from dark_hv import _variants
from spe import _pulses
LO, HI = 10, 250
def one(f):
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"])
    seg = []
    for c in (0, 1):
        w = prd.waveform(a, c).astype(float)
        be = np.median(w[:, LO:HI:2], 1); bo = np.median(w[:, LO + 1:HI:2], 1)
        ws = np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None]) - w
        seg.append(ws[:, LO:HI])
    ok = (np.abs(seg[0]).max(1) < 200) & (np.abs(seg[1]).max(1) < 200); seg = [s[ok] for s in seg]
    o = {"n": int(ok.sum()), "noise": [float(s.std()) for s in seg]}
    pos = [_pulses(s, 5.0) for s in seg]
    for c in (0, 1):
        (pa, pv, pi), q = _variants(seg[c], pos[1 - c], 5.0, 25, 100)
        (ma, mv, mi), _ = _variants(-seg[c], pos[1 - c], 5.0, 25, 100)
        o[c] = (pa - ma, pv - mv, ma); o[f"q{c}"] = np.histogram(q, np.arange(-20, 400, 4))[0].tolist()
    return o
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [1644, 1645, 1646, 1647, 1648, 1649, 1650, 1651, 1652, 1653, 1517, 1600, 1620]
    jobs = [(r, f) for r in runs for f in prd.run_files(r)]
    with ProcessPoolExecutor(26) as ex: outs = list(ex.map(one, [f for _, f in jobs]))
    L = (HI - LO) * 2e-3
    for r in runs:
        oo = [o for (rr, _), o in zip(jobs, outs) if rr == r]; n = sum(o["n"] for o in oo)
        s = " ".join(f"{'AB'[c]}: all {sum(o[c][0] for o in oo)/n/L*1e3:.1f} veto {sum(o[c][1] for o in oo)/n/L*1e3:.1f} fake {sum(o[c][2] for o in oo)/n/L*1e3:.1f} kHz noise {np.mean([o['noise'][c] for o in oo]):.2f}" for c in (0, 1))
        print(r, sh[r]["source"], sh[r]["Start Date (YYYY-MM-DD)"], s)
