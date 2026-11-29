"""Independent (uncorrelated) dark rate from the pre-LED window [20,330) of Y2026A LED runs.
Count a pulse only if (a) no earlier pulse in the same PMT within tau (burst-first) and (b) no pulse in the other PMT
within +-T (A-B light veto). Count region for given tau: [20+tau, 330) so the lookback is always inside the window.
Same cuts on inverted waveform -> fakes subtracted. Random-loss corrections applied later."""
import os, sys, json, numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt")
from afterpulse_singles import _pulses
W0, W1 = 20, 330
THR = 5.0
TAUS = (0, 25, 50, 100, 200)      # samples (2 ns)
TS = (0, 25, 50)                  # samples, half width of veto
SOURCES = ("LED(spe)", "LED(6-00)", "LED(6-38)", "LED(~10pe)")

def count(args):
    fn, nmax = args
    import uproot, prd
    a = uproot.open(fn)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"], entry_stop=nmax)
    seg = {}
    for c in (0, 1):
        w = prd.waveform(a, c)
        be = np.median(w[:, W0:W1:2], 1); bo = np.median(w[:, W0 + 1:W1:2], 1)
        ws = w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None])
        seg[c] = ws[:, W0:W1]
    ok = (np.abs(seg[0]).max(1) < 200) & (np.abs(seg[1]).max(1) < 200)
    n = int(ok.sum()); L = W1 - W0
    P = {}
    for c in (0, 1):
        s = seg[c][ok]
        P[c, 1] = _pulses(s, THR)[:2]; P[c, -1] = _pulses(-s, THR)[:2]
    out = {"n": n}
    for c in (0, 1):
        # occupancy map of the other PMT's positive pulses
        ro, ko = P[1 - c, 1]
        occ = np.zeros((n, L + 1), np.int32)
        np.add.at(occ, (ro, ko), 1); cum = np.cumsum(occ, 1)
        cum = np.concatenate([np.zeros((n, 1), np.int32), cum], 1)    # cum[:, j] = count in [0, j)
        for sg in (1, -1):
            r, k = P[c, sg]
            # gap to previous pulse in same record (same polarity list)
            prev = np.full(len(r), 10 ** 6)
            if len(r) > 1:
                same = np.r_[False, r[1:] == r[:-1]]
                prev[same] = (k[1:] - k[:-1])[same[1:]]
            for T in TS:
                lo = np.clip(k - T, 0, L); hi = np.clip(k + T + 1, 0, L + 1)
                vet = (cum[r, hi] - cum[r, lo]) > 0 if T > 0 else np.zeros(len(r), bool)
                for tau in TAUS:
                    m = (k >= tau) & (prev > tau if tau > 0 else True) & ~vet
                    out[f"{'AB'[c]}{'pn'[sg < 0]}_t{tau}_T{T}"] = int(m.sum())
        out[f"{'AB'[c]}_all"] = len(P[c, 1][0])
    return out

if __name__ == "__main__":
    import prd, runsheet
    sh = runsheet.RunSheet()
    runs = [r for r in sh.runs(dataset="Y2026A") if sh[r]["type"] == "LED" and sh[r]["source"] in SOURCES]
    jobs = []
    for r in runs:
        try: fs = prd.run_files(r)
        except FileNotFoundError: continue
        jobs += [(r, f) for f in fs[:3]]
    with ProcessPoolExecutor(32) as ex:
        outs = list(ex.map(count, [(f, 30000) for _, f in jobs]))
    rows = []
    for r in runs:
        oo = [o for (rr, _), o in zip(jobs, outs) if rr == r]
        if not oo: continue
        tot = {k: sum(o[k] for o in oo) for k in oo[0]}
        tot.update(run=r, source=sh[r]["source"], hv=[float(sh[r]["PMT-A HV (V)"]), float(sh[r]["PMT-B HV (V)"])])
        rows.append(tot)
    json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "indep.json"), "w"))
    print(len(rows), "runs")
