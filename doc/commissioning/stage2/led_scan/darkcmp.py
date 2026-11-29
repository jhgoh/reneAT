"""Single-pulse rate in a window with no trigger pulse: LED runs before LS fill (pre-LED window) vs physics runs
(pre-trigger window, dt > 30 us). Inverted waveform gives the noise fake rate."""
import numpy as np, uproot, awkward as ak, prd
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor
PROMS = (6, 10, 15)

def one(args):
    run, f, win, need_dt = args
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "TCBTRGTime"], entry_stop=20000)
    t = prd.TCBClock().times(ak.to_numpy(a["TCBTRGTime"])) / 1e3
    dt = np.r_[np.inf, np.diff(t)]
    sel = dt > 30 if need_dt else np.ones(len(dt), bool)
    out = {}
    for c in (0, 1):
        w = prd.waveform(a, c).astype(float)[sel]
        lo, hi = win
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        ws = w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None])
        seg = ws[:, lo:hi]
        quiet = np.abs(seg).max(1) < 200                    # drop records with a big pulse in the window
        seg = seg[quiet]
        for sgn, name in ((1, "pos"), (-1, "neg")):
            for p in PROMS:
                n = sum(len(find_peaks(sgn * s, prominence=p, distance=6)[0]) for s in seg)
                out[(c, name, p)] = n
        out[(c, "nrec")] = len(seg)
    out["L"] = (win[1] - win[0]) * 2e-3
    return out

if __name__ == "__main__":
    import runsheet
    sh = runsheet.RunSheet()
    cases = [(3648, (20, 330), False, "LED off (no light), 1700 V, before LS"), (3743, (20, 330), False, "LED 'for pedestal', 1700 V, before LS"),
             (3596, (20, 330), False, "LED spe, 1700 V, before LS (pre-LED window)"),
             (4185, (10, 155), True, "Cs, op HV, LS"), (4230, (10, 155), True, "no source, op HV, LS")]
    jobs = []
    for run, win, nd, lab in cases:
        fs = prd.run_files(run); fs = fs[len(fs) // 4: len(fs) // 4 + 6]
        jobs += [(run, f, win, nd) for f in fs]
    with ProcessPoolExecutor(16) as ex:
        R = list(ex.map(one, jobs))
    for run, win, nd, lab in cases:
        rr = [r for j, r in zip(jobs, R) if j[0] == run]
        L = rr[0]["L"]
        print(f"{run} {lab}  [HV {sh[run].get('PMT-A HV (V)')}/{sh[run].get('PMT-B HV (V)')}]")
        for c in (0, 1):
            nrec = sum(r[(c, 'nrec')] for r in rr)
            s = "   PMT " + "AB"[c] + f" ({nrec} rec): "
            for p in PROMS:
                pos = sum(r[(c, 'pos', p)] for r in rr) / nrec / L * 1e3
                neg = sum(r[(c, 'neg', p)] for r in rr) / nrec / L * 1e3
                s += f" >= {p} ADC: {pos:6.1f} kHz (inverted {neg:5.1f}) |"
            print(s)
