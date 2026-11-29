import sys, numpy as np, uproot, prd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
runs = [int(x) for x in sys.argv[1:]]
fig, ax = plt.subplots(len(runs), 2, figsize=(15, 3.2 * len(runs)), squeeze=False)
for i, r in enumerate(runs):
    f = prd.run_files(r)[0]; a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}" for c in range(4)], entry_stop=20000)
    for c in range(4):
        w = prd.waveform(a, c).astype(float); b = np.median(w[:, :40], 1); ws = w - b[:, None]
        m = ws.mean(0); amp = ws.min(1) if m.min() < -abs(m.max()) else ws.max(1)
        ax[i, 0].plot(m / max(abs(m).max(), 1e-9), lw=0.8, label=f"ch{c} (mean max {abs(m).max():.1f})")
        pk = np.argmax(np.abs(ws), 1)
        ax[i, 1].hist(pk, np.arange(0, w.shape[1], 2), histtype="step", label=f"ch{c}", log=True)
        print(r, c, "pedestal", np.median(b), "mean|max| %.1f at %d" % (abs(m).max(), np.argmax(abs(m))), "peak-amp pct", np.percentile(np.abs(amp), [10, 50, 90]).round(1))
    ax[i, 0].set_title(f"run {r}: mean waveform (normalised)"); ax[i, 0].legend(fontsize=7)
    ax[i, 1].set_title(f"run {r}: sample of max |w|"); ax[i, 1].legend(fontsize=7)
fig.tight_layout(); fig.savefig("look_%s.png" % runs[0], dpi=70)
