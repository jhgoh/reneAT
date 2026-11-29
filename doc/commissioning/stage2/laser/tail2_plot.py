import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
SP_PRE = int(__import__("sys").argv[1])
T = json.load(open("tail2.json")); S = json.load(open("../shape/shape.json"))["runs"]; C = {o["run"]: o for o in json.load(open("spe_sel.json"))}
def nrm(t, s):
    s = np.array(s, float); return s / s[(t > -4) & (t < 4)].max()
def fr(t, s): return s[(t > 30) & (t < 150)].sum() / s[(t > -10) & (t < 30)].sum(), s[(t > 40) & (t < 90)].mean()
fig, ax = plt.subplots(1, 2, figsize=(17, 6))
td = np.arange(-15, 100) * 2.0
for c, a in ((0, ax[0]), (1, ax[1])):
    P = "AB"[c]
    for x in S:
        if x["c"] == c and x["run"] in (4185, 4223, 4230) and x["spe"]["n"] > 500:
            t = (np.arange(len(x["spe"]["shape"])) - SP_PRE) * 2.0; s = nrm(t, x["spe"]["shape"])
            a.plot(t, s, lw=1, label=f"2026 in-situ SPE {x['run']} ({x['spe']['n']})"); print(P, "insitu", x["run"], "frac %.3f mean40-90 %.3f" % fr(t, s))
    s = nrm(td, T[f"L_dark{c}"]["mean_raw"]); a.plot(td, s, lw=1.4, color="k", label=f"2026-03 pre-LS dark, LED runs 1650-1700 V ({T[f'L_dark{c}']['n']})"); print(P, "LED dark", "frac %.3f mean40-90 %.3f" % fr(td, s))
    if c == 0:
        for k, col in (("C_dark_lo0", "C6"), ("C_dark_hi0", "C8")):
            s = nrm(td, T[k]["mean_raw"]); a.plot(td, s, lw=1.2, color=col, label=f"H2025C dark {'1500-1900' if 'lo' in k else '2100-2500'} V ({T[k]['n']})"); print(P, k, "frac %.3f mean40-90 %.3f" % fr(td, s))
        tc = np.arange(-15, 125) * 2.0
        for r in (2312, 2365):
            s = nrm(tc, C[r]["shape"]); a.plot(tc, s, "--", lw=0.8, label=f"H2025C laser SPE {r} {C[r]['hv']:.0f} V"); print(P, "laser", r, "frac %.3f mean40-90 %.3f" % fr(tc, s))
    a.set_ylim(-0.04, 0.08); a.set_xlim(-30, 200); a.axhline(0, color="grey", lw=0.5); a.set_xlabel("ns from peak"); a.set_ylabel("peak-normalised")
    a.set_title(f"PMT {P}: single-p.e. tail, different sources"); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig("tail2.png", dpi=70)
