import sys, numpy as np, uproot, prd, matplotlib
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "../shape"); from shape import baseline
matplotlib.use("Agg"); import matplotlib.pyplot as plt
def one(args):
    run, f, c, prom = args
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=30000)
    w = baseline(prd.waveform(a, c).astype(float), 300)
    T, H, Q = [], [], []
    for s in w:
        p, _ = find_peaks(s, prominence=prom, distance=4)
        for k in p:
            # sub-sample peak time (parabola)
            if 0 < k < len(s) - 1:
                d = s[k - 1] - 2 * s[k] + s[k + 1]; T.append(k + (0.5 * (s[k - 1] - s[k + 1]) / d if d != 0 else 0))
                H.append(s[k]); Q.append(s[max(0, k - 4):k + 12].sum())
    return np.array(T), np.array(H), np.array(Q), len(w)
if __name__ == "__main__":
    runs = [(3596, 8), (3597, 9), (3598, 11), (3599, 12), (3601, 15), (3604, 20)]
    fig, ax = plt.subplots(2, 6, figsize=(32, 10))
    for j, (run, prom) in enumerate(runs):
        for c in (0, 1):
            fs = prd.run_files(run)[:6]
            with ProcessPoolExecutor(6) as ex: R = list(ex.map(one, [(run, f, c, prom) for f in fs]))
            T = np.concatenate([r[0] for r in R]); n = sum(r[3] for r in R)
            hb = np.arange(300, 1000, 1.0); h = np.histogram(T, hb)[0]
            t0 = hb[np.argmax(h)]
            b = np.arange(-150, 600, 2.0)  # ns relative to main peak
            hh = np.histogram((T - t0) * 2, b)[0] / n
            bkg = np.histogram((T - t0) * 2, np.arange(-700, -200, 2.0))[0].mean() / n
            a = ax[c, j]
            a.step(b[:-1], hh, where="post"); a.axhline(bkg, color="grey", ls=":")
            a.set_yscale("log"); a.set_xlabel("pulse peak time - main peak [ns]")
            main = (hh[(b[:-1] >= -10) & (b[:-1] < 10)] - bkg).sum()
            win = lambda lo, hi: (hh[(b[:-1] >= lo) & (b[:-1] < hi)] - bkg).sum() / main
            a.set_title(f"{run} {'AB'[c]} prom {prom}: pre(-60,-10) {win(-60,-10):.4f}, (10,30) {win(10,30):.3f}, (30,100) {win(30,100):.3f}, (100,600) {win(100,600):.3f}", fontsize=9)
            print(run, "AB"[c], "occupancy", round(main, 3), "per main pulse: pre", round(win(-60, -10), 4), "10-30", round(win(10, 30), 3), "30-100", round(win(30, 100), 3), "100-600", round(win(100, 600), 3))
    fig.tight_layout(); fig.savefig("ledzoom.png", dpi=50)
