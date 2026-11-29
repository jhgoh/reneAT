import json, numpy as np, uproot, prd, matplotlib
from shape import baseline, edge
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
S = {r["run"]: r for r in json.load(open("scanall.json"))}
def seg(run, fi, c, PRE=20, POST=230):
    fs = prd.run_files(run); f = fs[fi if fi >= 0 else len(fs) + fi] if fi is not None else fs[len(fs)//2]
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=8000)
    w = prd.waveform(a, c); w0 = w - np.median(w[:, :40], 1, keepdims=True)
    pos = int(np.median(w0[w0.max(1) > 100].argmax(1))); nped = min(100, pos - 60)
    ws = baseline(w, nped); n = ws.shape[1]
    h, pk, le = edge(ws, pos - 50, min(n, pos + 150))
    ok = (h > 100) & (w.max(1) < 4095) & (le - PRE >= 0) & (le + POST <= n)
    s = ws[np.where(ok)[0][:, None], le[ok][:, None] + np.arange(-PRE, POST)[None]] / h[ok][:, None]
    return s, len(fs), f.split("/")[-1]
cases = [(1006, None), (1007, None), (1013, None), (3785, 0), (3785, -1), (3786, None)]
nxt = min(r for r in S if r > 3785 and "slow0" in S[r]); cases[-1] = (nxt, None)
fig, ax = plt.subplots(2, 6, figsize=(30, 9), sharex=True)
yb = np.linspace(-0.3, 1.2, 121); yc = 0.5 * (yb[1:] + yb[:-1])
for j, (run, fi) in enumerate(cases):
    for c in (0, 1):
        try:
            s, nf, fn = seg(run, fi, c)
        except Exception as e:
            ax[c, j].set_title(f"{run} {'AB'[c]}: {str(e)[:40]}"); continue
        t = np.arange(-20, 230) * 2
        H = np.array([np.histogram(x, yb)[0] for x in s.T]).T
        ax[c, j].pcolormesh(t, yc, H + 0.0, norm=LogNorm(vmin=1), shading="nearest")
        ax[c, j].plot(t, s.mean(0), "r-", lw=1); ax[c, j].plot(t, np.median(s, 0), "w--", lw=1)
        ax[c, j].set_title(f"{run} PMT {'AB'[c]} {fn} ({nf} files): {len(s)} pulses")
for a in ax[1]: a.set_xlabel("time after 20% edge [ns]")
fig.tight_layout(); fig.savefig("early_runs.png", dpi=55)
print("next run after 3785:", nxt, S[nxt])
