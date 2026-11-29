import numpy as np, uproot, prd, awkward as ak
from afterpulse_singles import _pulses, QB
x = 0.5 * (QB[1:] + QB[:-1])
def ana(run, c, nfile=3):
    fs = prd.run_files(run)[:nfile]
    K, Q, T, TT = [], [], [], []
    for f in fs:
        a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}", "TCBTRGTime"], entry_stop=30000)
        w = prd.waveform(a, c); lo, hi = 20, 330
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        ws = w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None])
        seg = ws[:, lo:hi]; ok = np.abs(seg).max(1) < 200; seg = seg[ok]
        r, k, q = _pulses(seg, 5.0)
        K.append(np.bincount(r, minlength=len(seg))); Q.append(q)
        TT.append(prd.TCBClock().times(ak.to_numpy(a.TCBTRGTime))[ok] / 1e6)   # ms
    K = np.concatenate(K); Q = np.concatenate(Q); L = 0.62
    mu = K.mean(); p2 = (K >= 2).mean(); p2p = 1 - np.exp(-mu) * (1 + mu)
    qn = Q / np.median(Q)
    big = (Q > 3 * np.median(Q)).mean()
    # rate vs time in run (1-s bins) of first file: burstiness on long scale
    t = TT[0]; k0 = K[:len(t)]
    sb = np.floor(t / 1000).astype(int); rs = np.bincount(sb, weights=k0) / np.maximum(np.bincount(sb), 1) / L * 1e3
    print(f"{run} {'AB'[c]}: rate {mu / L * 1e3:6.1f} kHz, P(>=2 in window) {p2:.4f} vs Poisson {p2p:.4f} (x{p2 / max(p2p, 1e-9):.1f}),"
          f" median q {np.median(Q):.0f}, frac q>3x median {big:.3f}, per-second rate in file 0: min {rs[1:-1].min():.0f} max {rs[1:-1].max():.0f} kHz, trigger rate {len(t) / (t[-1] - t[0]) :.2f} /ms")
for run, c in [(3599, 0), (3701, 0), (3704, 0), (3621, 0), (3604, 0), (3709, 1), (3711, 1), (3622, 1), (3604, 1)]:
    ana(run, c)
