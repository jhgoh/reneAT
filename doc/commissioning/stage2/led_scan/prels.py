"""Same single-pulse counting as analysis/pmt/afterpulse_dark.py (height >= thr above per-parity baseline, inverted
subtracted), on windows without a trigger pulse: LED runs before the LS fill vs physics runs (SADC-only, flat)."""
import sys, numpy as np, uproot, awkward as ak, prd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt")
from afterpulse_dark import _pulses, QB
def one(args):
    f, lo, hi, et_sel = args
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "EventType"], entry_stop=30000)
    et = ak.to_numpy(a.EventType)
    out = {}
    for c in (0, 1):
        w = prd.waveform(a, c)
        if et_sel is not None: w = w[et == et_sel]
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        ws = w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None])
        seg = ws[:, lo:hi]; seg = seg[np.abs(seg).max(1) < 200]
        for thr in (5.0, 8.0):
            rp, kp, qp = _pulses(seg, thr); rn, kn, qn = _pulses(-seg, thr)
            out[(c, thr)] = (len(rp), len(rn), np.histogram(qp, QB)[0] - np.histogram(qn, QB)[0])
        out[(c, "n")] = len(seg)
    out["L"] = (hi - lo) * 2e-3
    return out
cases = [(3648, 20, 330, None, "LS 전, LED 끔(No light), 1700 V"), (3743, 20, 330, None, "LS 전, for pedestal, 1700 V"),
         (3641, 20, 330, None, "LS 전, No light, 1600 V"), (4099, 10, 156, 2, "LS, 2026-05, SADC-only"), (4230, 10, 156, 2, "LS, 2026-06, SADC-only")]
jobs = []
for run, lo, hi, e, lab in cases:
    fs = prd.run_files(run); fs = [fs[i] for i in np.linspace(0, len(fs) - 1, min(8, len(fs))).astype(int)]
    jobs += [(run, (f, lo, hi, e)) for f in fs]
with ProcessPoolExecutor(24) as ex:
    R = list(ex.map(one, [j[1] for j in jobs]))
x = 0.5 * (QB[1:] + QB[:-1])
for run, lo, hi, e, lab in cases:
    rr = [r for j, r in zip(jobs, R) if j[0] == run]; L = rr[0]["L"]
    s = f"{run} {lab}:"
    for c in (0, 1):
        n = sum(r[(c, 'n')] for r in rr)
        for thr in (5.0, 8.0):
            p = sum(r[(c, thr)][0] for r in rr); q = sum(r[(c, thr)][1] for r in rr)
            s += f" {'AB'[c]}>={thr:g}: {(p - q) / n / L * 1e3:6.1f} kHz (fake {q / n / L * 1e3:4.1f})"
        h = sum(r[(c, 5.0)][2] for r in rr); pk = x[np.argmax(np.where(x > 15, h, 0))]
        s += f" [SPE peak {pk:.0f}] |"
    print(s)
