"""Pulse spread plots: persistence (2D hist), percentile band, RMS around the mean. Pulses aligned at the 20% edge,
normalised to height, height 200-800 ADC, no saturation, quiet pre-trigger."""
import sys, numpy as np, uproot, prd, matplotlib
from shape import baseline, edge
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
plt.rcParams.update({"font.size": 11})
PRE, POST = 20, 230
CASES = [(4185, [None], "2026-05 Cs"), (4232, [5, 7, 12, 14], "06-12: subruns 5,7 + 12,14"), (4370, [None], "2026-10 IBD")]

def load(run, subs, c):
    fs = prd.run_files(run)
    picks = [fs[len(fs) // 3], fs[2 * len(fs) // 3]] if subs == [None] else [f for f in fs if any(f.endswith(f".{s:05d}.root") for s in subs)]
    W, S = [], []
    for f in picks:
        a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=15000)
        w = prd.waveform(a, c); W.append(w); S.append(np.full(len(w), int(f[-10:-5])))
    w = np.concatenate(W); sub = np.concatenate(S); raw_max = w.max(1)
    w0 = w - np.median(w[:, :40], 1, keepdims=True)
    pos = int(np.median(w0[w0.max(1) > 50].argmax(1))); nped = min(100, pos - 60)
    ws = baseline(w, nped); n = ws.shape[1]
    h, pk, le = edge(ws, pos - 50, min(n, pos + 150))
    ok = (ws[:, :nped].max(1) < 5) & (raw_max < 4095) & (h >= 200) & (h < 800) & (le - PRE >= nped) & (le + POST <= n)
    seg = ws[np.where(ok)[0][:, None], le[ok][:, None] + np.arange(-PRE, POST)[None]] / h[ok][:, None]
    noise = ws[ok][:, 10:nped].std(1) / h[ok]
    return seg, noise, sub[ok]

fig, ax = plt.subplots(3, 6, figsize=(30, 14), sharex=True)
t = np.arange(-PRE, POST) * 2
yb = np.linspace(-0.3, 1.2, 121)
for j, (run, subs, lab) in enumerate(CASES):
    for c in (0, 1):
        k = 2 * j + c
        seg, noise, sub = load(run, subs, c)
        H = np.array([np.histogram(s, yb)[0] for s in seg.T]).T
        a = ax[0, k]
        a.pcolormesh(t, 0.5 * (yb[1:] + yb[:-1]), H + 0.0, norm=LogNorm(vmin=1), cmap="viridis", shading="nearest")
        a.plot(t, seg.mean(0), "r-", lw=1, label="mean"); a.plot(t, np.median(seg, 0), "w--", lw=1, label="median")
        a.set_title(f"{run} PMT {'AB'[c]} ({lab}), {len(seg)} pulses"); a.legend(fontsize=9, loc="upper right")
        p = np.percentile(seg, [5, 16, 50, 84, 95], axis=0)
        a = ax[1, k]
        a.fill_between(t, p[0], p[4], color="C0", alpha=0.25, label="5-95%")
        a.fill_between(t, p[1], p[3], color="C0", alpha=0.5, label="16-84%")
        a.plot(t, p[2], "k-", lw=1, label="median"); a.plot(t, seg.mean(0), "r--", lw=1, label="mean")
        a.axhline(0, color="grey", lw=0.5); a.legend(fontsize=9); a.set_ylim(-0.3, 1.2)
        a = ax[2, k]
        a.plot(t, seg.std(0), "k-", lw=1, label="all")
        if subs != [None]:
            for grp, col in (((5, 7), "C2"), ((12, 14), "C3")):
                m = np.isin(sub, grp)
                a.plot(t, seg[m].std(0), "-", color=col, lw=0.8, label=f"subruns {grp}")
        a.axhline(np.median(noise), color="grey", ls=":", label="pedestal noise / height")
        a.set_ylim(0, 0.4); a.set_xlabel("time after 20% edge [ns]"); a.legend(fontsize=9)
ax[0, 0].set_ylabel("pulse / height (persistence, log colour)"); ax[1, 0].set_ylabel("pulse / height: percentiles")
ax[2, 0].set_ylabel("RMS around mean (/ height)")
fig.tight_layout(); fig.savefig("pulse_spread.png", dpi=60)
