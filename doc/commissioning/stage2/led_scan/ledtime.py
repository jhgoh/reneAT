import sys, numpy as np, uproot, prd, matplotlib
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "../shape"); from shape import baseline
matplotlib.use("Agg"); import matplotlib.pyplot as plt
def one(args):
    run, f, c, prom = args
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=30000)
    w = baseline(prd.waveform(a, c).astype(float), 300)
    tp, tn, hp = [], [], []
    for s in w:
        p, pr = find_peaks(s, prominence=prom, distance=4); tp.append(p); hp.append(s[p])
        q, _ = find_peaks(-s, prominence=prom, distance=4); tn.append(q)
    return np.concatenate(tp), np.concatenate(tn), np.concatenate(hp), len(w)
runs = [3596, 3599, 3604, 3614, 3617, 3622]
fig, ax = plt.subplots(2, 6, figsize=(32, 10))
for j, run in enumerate(runs):
    for c in (0, 1):
        fs = prd.run_files(run)[:4]
        prom = 8 if run in (3596, 3614) else 15
        with ProcessPoolExecutor(4) as ex: R = list(ex.map(one, [(run, f, c, prom) for f in fs]))
        tp = np.concatenate([r[0] for r in R]); tn = np.concatenate([r[1] for r in R]); n = sum(r[3] for r in R)
        b = np.arange(0, 1009, 2)
        a = ax[c, j]
        a.step(b[:-1] * 2, np.histogram(tp, b)[0] / n, where="post", label=f"pulses (prom >= {prom})")
        a.step(b[:-1] * 2, np.histogram(tn, b)[0] / n, where="post", label="inverted")
        a.set_yscale("log"); a.set_title(f"{run} PMT {'AB'[c]}: {n} records"); a.set_xlabel("time in record [ns]"); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig("ledtime.png", dpi=50)
