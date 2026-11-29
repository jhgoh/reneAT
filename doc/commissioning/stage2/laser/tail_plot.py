import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = json.load(open("tail.json")); A = {o["run"]: o for o in json.load(open("a_ev.json"))}; C = {o["run"]: o for o in json.load(open("spe_sel.json"))}
def frac(t, s):
    s = np.array(s); return s[(t > 30) & (t < 150)].sum() / s[(t > -10) & (t < 30)].sum()
fig, ax = plt.subplots(1, 2, figsize=(16, 5.5))
td = np.arange(-15, 100) * 2.0; tl = np.arange(-10, 120) * 2.0; tc = np.arange(-15, 125) * 2.0
rows = []
for k, lab in (("A_dark0", "H2025A PMT A dark single pulses"), ("A_dark1", "H2025A PMT B dark single pulses")):
    ax[0].plot(td, T[k]["mean_norm"], lw=1.2, label=f"{lab} ({T[k]['n']})"); rows.append((lab, frac(td, T[k]["mean_norm"])))
for r in (1632, 1608, 1530, 1518, 1520):
    for p, ls in (("A", "-"), ("B", "--")):
        if "shape" in A[r][p]:
            ax[0].plot(tl, A[r][p]["shape"], ls, lw=0.7, label=f"laser {r} {p} h {A[r][p]['h_med']:.0f}"); rows.append((f"H2025A laser {r} {p} h {A[r][p]['h_med']:.0f}", frac(tl, A[r][p]["shape"])))
ax[0].set_ylim(-0.05, 0.12); ax[0].axhline(0, color="k", lw=0.5); ax[0].set_xlabel("ns from peak"); ax[0].set_title("H2025A: tail of dark single pulses vs laser pulses (height-normalised)"); ax[0].legend(fontsize=7)
ax[1].plot(td, T["C_dark0"]["mean_norm"], lw=1.2, label=f"H2025C PMT A dark single pulses ({T['C_dark0']['n']})"); rows.append(("H2025C A dark", frac(td, T["C_dark0"]["mean_norm"])))
for r in (2365, 2315, 2358, 2320):
    ax[1].plot(tc, C[r]["shape"], lw=0.7, label=f"laser SPE {r} {C[r]['hv']:.0f} V"); rows.append((f"H2025C laser SPE {r} {C[r]['hv']:.0f} V", frac(tc, C[r]["shape"])))
ax[1].set_ylim(-0.05, 0.12); ax[1].axhline(0, color="k", lw=0.5); ax[1].set_xlabel("ns from peak"); ax[1].set_title("H2025C (no LS): dark single pulses vs laser SPE"); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig("tail.png", dpi=70)
for l, f in rows: print(f"{l:45s} tail(30-150 ns)/core(-10..30 ns) = {f:.3f}")
