import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import sys
R = {o["run"]: o for o in json.load(open("spe_sel.json"))}
sel = [int(x) for x in sys.argv[1:]]
TB = np.arange(-600, 2000, 0.5); tc = 0.5 * (TB[1:] + TB[:-1]); QB = np.arange(-40, 2000, 5); qc = 0.5 * (QB[1:] + QB[:-1])
fig, ax = plt.subplots(2, 3, figsize=(19, 10)); ax = ax.ravel()
print("run HV occ  sigma_core  pre[-30,-8]  late[+10,+100]  AP[0.1,1.4us]/pe  Qspe")
for r in sel:
    o = R[r]; h = np.array(o["tb"], float); t = tc - o["t0"]
    pre_m = (tc > -470) & (tc < -60)
    b = h[pre_m].mean()
    hs = h - b
    rate_dark = b / 0.5 / o["n"] * 1e6          # kHz (counts per 0.5 ns bin per event)
    npr = hs[(t > -8) & (t < 10)].sum()
    core = (t > -8) & (t < 10); mu = (hs[core] * t[core]).sum() / hs[core].sum(); sig = np.sqrt((hs[core] * (t[core] - mu) ** 2).sum() / hs[core].sum())
    pre = hs[(t > -30) & (t < -8)].sum() / npr; late = hs[(t > 10) & (t < 100)].sum() / npr
    ap = hs[(t > 100) & (t < 1400)].sum() / npr
    q = np.array(o["q_prompt"], float); qm = (q * qc).sum() / q.sum()
    print(r, o["hv"], "dark %.0f kHz" % rate_dark, "%.3f" % (o["n"] and sum(o["q_prompt"]) / o["n"]), "%.2f ns" % sig, "%.4f" % pre, "%.4f" % late, "%.4f" % ap, "%.0f" % qm)
    lab = f"{r} {o['hv']:.0f} V"
    ax[0].plot(t, hs / npr / 0.5, lw=0.8, label=lab)
    k = 10; hh = np.add.reduceat(hs, np.arange(0, len(hs), k)) / npr / (0.5 * k)
    ax[1].plot(t[::k], hh, lw=0.8, label=lab)
    ax[2].plot(qc, q / q.sum(), lw=0.8, label=lab)
    s = np.array(o["shape"]); ax[3].plot((np.arange(-15, 125)) * 2, s, lw=0.8, label=f"{lab} ({o['nshape']})")
    ax[4].plot((np.arange(-15, 125)) * 2, s, lw=0.8, label=lab)
ax[0].set_xlim(-40, 120); ax[0].set_yscale("log"); ax[0].set_ylim(1e-5, 1); ax[0].set_xlabel("t - t_prompt [ns] (20 % edge vs trigger)"); ax[0].set_ylabel("per prompt pulse per ns"); ax[0].set_title("timing: prepulse / prompt / late pulse (dark subtracted)")
ax[1].set_xlim(-50, 1300); ax[1].set_yscale("log"); ax[1].set_ylim(1e-6, 1e-1); ax[1].set_xlabel("t - t_prompt [ns]"); ax[1].set_title("afterpulse up to ~1.5 us (5 ns bins)")
ax[2].set_xlim(-40, 1500); ax[2].set_xlabel("charge of prompt pulses [ADC x sample]"); ax[2].set_title("prompt pulse charge")
ax[3].set_xlabel("ns from peak"); ax[3].set_title("mean SPE-sized prompt pulse (peak-normalised)")
ax[4].set_xlabel("ns from peak"); ax[4].set_ylim(-0.06, 0.08); ax[4].axhline(0, color="k", lw=0.5); ax[4].set_title("same, zoom on tail")
for a in ax[:5]: a.legend(fontsize=7)
# t0 vs HV
hv = np.array([o["hv"] for o in R.values()]); t0 = np.array([o["t0"] for o in R.values()])
ax[5].plot(hv, t0, "o"); ax[5].set_xlabel("HV [V]"); ax[5].set_ylabel("prompt time vs trigger [ns]"); ax[5].set_title("transit time vs HV")
fig.tight_layout(); fig.savefig("laser_spe_%d.png" % sel[0], dpi=70)
