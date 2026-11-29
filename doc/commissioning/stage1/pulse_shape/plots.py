import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 13, "axes.titlesize": 13, "legend.fontsize": 10})
D = json.load(open("shape.json")); R = D["runs"]; L = D["led"]
LAB = {1704: "2025-01", 4185: "05 Cs", 4223: "06 AmBe", 4230: "06-12", 4237: "06-14", 4302: "08 IBD", 4370: "10 IBD"}
t = (np.arange(-20, 280)) * 2
fig, ax = plt.subplots(3, 2, figsize=(18, 16))
for r in R:
    c = r["c"]; m = r["mean"].get("200-800")
    if not m: continue
    s = np.array(m["shape"]); s = s / s.max()
    ls = "--" if r["run"] >= 4237 and c == 0 else "-"
    ax[0, c].plot(t, s, ls, lw=1.3, label=f"{r['run']} {LAB[r['run']]} ({m['n']})")
    ax[1, c].plot(t, np.abs(s), ls, lw=1.1, label=f"{r['run']}")
    met = {k: np.array(v) for k, v in r["met"].items()}; b = (met["h"] >= 50) & (met["h"] < 3000)
    ax[2, c].hist(met["pk_minus_le"][b] * 2, np.arange(0, 200, 4), histtype="step", density=True, lw=1.3, ls=ls, label=f"{r['run']} {LAB[r['run']]}")
for c in (0, 1):
    ax[0, c].set_title(f"PMT {'AB'[c]}: mean pulse, height 200-800 ADC, aligned at the 20% leading edge (peak = 1)")
    ax[0, c].set_xlim(-40, 400); ax[0, c].axhline(0, color="grey", lw=0.5); ax[0, c].set_xlabel("time from leading edge [ns]")
    ax[0, c].axvline(0, color="grey", ls=":", lw=0.8); ax[0, c].legend()
    ax[1, c].set_yscale("log"); ax[1, c].set_ylim(1e-4, 1.5); ax[1, c].set_xlim(-40, 560)
    ax[1, c].set_title(f"PMT {'AB'[c]}: |mean pulse| on log scale (tail, ringing)"); ax[1, c].set_xlabel("time from leading edge [ns]")
    ax[2, c].set_yscale("log"); ax[2, c].set_xlabel("peak - leading edge [ns], height 50-3000")
    ax[2, c].set_title(f"PMT {'AB'[c]}: rise time per pulse"); ax[2, c].legend()
fig.suptitle("Pulse shapes by period (dashed: PMT A after 2026-06-14)", fontsize=15)
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig("pulse_shapes.png", dpi=70)

fig, ax = plt.subplots(1, 2, figsize=(18, 6))
ts = np.arange(-10, 90) * 2
for r in R:
    if r["spe"]["n"] < 300: continue
    s = np.array(r["spe"]["shape"]); ax[r["c"]].plot(ts, s / s.max(), lw=1, label=f"in situ {r['run']} {LAB[r['run']]} ({r['spe']['n']})")
for l in L:
    s = np.array(l["shape"]); tl = np.arange(-10, 300) * 2
    ax[l["c"]].plot(tl, s / s.max(), "k-" if l["run"] == 3604 else "k:", lw=1.5, label=f"LED {l['run']} ({ {3596: 1700, 3599: 2000, 3604: 2500}[l['run']]} V, height {l['h_median']:.0f})")
for c in (0, 1):
    a = ax[c]; a.axhline(0, color="grey", lw=0.5); a.set_xlim(-20, 300); a.set_ylim(-0.15, 1.05)
    a.axvspan(-8, 24, color="0.9", zorder=0, label="in-situ SPE charge window")
    a.set_xlabel("time from peak [ns]"); a.set_title(f"PMT {'AB'[c]}: single p.e. pulse (peak = 1)"); a.legend(fontsize=9)
fig.tight_layout(); fig.savefig("spe_shapes.png", dpi=70)
