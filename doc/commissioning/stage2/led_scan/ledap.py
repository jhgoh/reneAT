import sys, numpy as np, uproot, prd
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "../shape"); from shape import baseline
def one(args):
    run, f, c, prom = args
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=30000)
    w = baseline(prd.waveform(a, c).astype(float), 300)
    P = [find_peaks(s, prominence=prom, distance=4)[0] for s in w]
    N = [find_peaks(-s, prominence=prom, distance=4)[0] for s in w]
    q = w[:, 340:480].sum(1) - w[:, 100:240].sum(1)            # LED charge (ADC x sample)
    return P, N, q
if __name__ == "__main__":
    for run, prom in [(3596, 8), (3599, 12), (3604, 20), (3614, 8), (3617, 12), (3622, 20)]:
        for c in (0, 1):
            fs = prd.run_files(run)[:6]
            with ProcessPoolExecutor(6) as ex: R = list(ex.map(one, [(run, f, c, prom) for f in fs]))
            P = sum((r[0] for r in R), []); N = sum((r[1] for r in R), []); q = np.concatenate([r[2] for r in R])
            n = len(P); Tp = np.concatenate(P); Tn = np.concatenate(N)
            cnt = lambda T, lo, hi: ((T >= lo) & (T < hi)).sum() / n / (hi - lo)   # per record per sample
            bp, bn = cnt(Tp, 20, 300), cnt(Tn, 20, 300)
            led = (cnt(Tp, 330, 480) - bp) * 150                                    # LED p.e. per record (spe runs)
            s = f"{run} {'AB'[c]} n {n}: LED pulses/rec {led:.3f}, mean LED charge {q.mean():.0f};"
            for lo, hi in ((480, 600), (600, 800), (800, 1000)):
                ep = (cnt(Tp, lo, hi) - bp) * (hi - lo); en = (cnt(Tn, lo, hi) - bn) * (hi - lo)
                s += f" [{(lo-360)*2}-{(hi-360)*2} ns] +{ep:.4f} / inv {en:.4f} |"
            print(s)
