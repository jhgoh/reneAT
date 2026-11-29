import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("a_ev.json")); R = [o for o in R if o["src"] not in ("-", "")]
QB = np.arange(-200, 1500, 5); qc = 0.5 * (QB[1:] + QB[:-1])
# 1. photostatistics in low runs
print("run src  | A: p0 mu q1(p0) q1(var) | B: p0 mu q1(p0) q1(var)")
q1 = {"A": [], "B": []}
for o in sorted(R, key=lambda o: o["A"]["q_mean"]):
    if not (0.15 < o["A"]["p0"] < 0.9): continue
    s = f"{o['run']} {o['src']:>5} |"
    for p in "AB":
        d = o[p]; mu = -np.log(d["p0"]); a = d["q_mean"] / mu; v = (d["q_var"] - d["noise_q"] ** 2) / d["q_mean"]
        q1[p].append((mu, a, v)); s += f" {d['p0']:.2f} {mu:.2f} {a:.0f} {v:.0f} |"
    print(s)
Q1 = {p: np.median([x[1] for x in q1[p]]) for p in "AB"}
print("q1 (median, p0 method):", Q1)
fig, ax = plt.subplots(2, 3, figsize=(19, 10)); ax = ax.ravel()
for o in R:
    if 0.3 < o["A"]["p0"] < 0.97 and o["run"] % 3 == 0:
        h = np.array(o["A"]["q_hist"], float); ax[0].plot(qc, h / h.sum(), lw=0.7, label=f"{o['run']} ({o['src']}) p0 {o['A']['p0']:.2f}")
ax[0].set_yscale("log"); ax[0].set_xlim(-150, 800); ax[0].set_ylim(1e-4, 0.2); ax[0].set_xlabel("A charge [ADC x sample]"); ax[0].set_title("A charge, low-intensity runs"); ax[0].legend(fontsize=6)
# 2. linearity
qa = np.array([o["A"]["q_mean"] for o in R]); qb = np.array([o["B"]["q_mean"] for o in R]); qm = np.array([o["M"]["q_mean"] for o in R])
sa = np.array([o["A"]["sat"] for o in R]); sb = np.array([o["B"]["sat"] for o in R]); sm = np.array([o["M"]["sat"] for o in R])
ha = np.array([o["A"]["h_med"] for o in R]); hb = np.array([o["B"]["h_med"] for o in R]); hm = np.array([o["M"]["h_med"] for o in R])
mok = (sm < 0.01) & (qm > 200) & (hm < 3000)
ref = mok & (qa > 1000) & (qa < 8000)
ka = np.median(qa[ref] / qm[ref]); kb = np.median(qb[ref] / qm[ref])
ax[1].plot(qa[mok] / Q1["A"], qa[mok] / qm[mok] / ka, "o", ms=3, label="A / monitor"); ax[1].plot(qb[mok] / Q1["B"], qb[mok] / qm[mok] / kb, "s", ms=3, label="B / monitor")
ax[1].set_xscale("log"); ax[1].axhline(1, color="k", lw=0.5); ax[1].set_xlabel("n p.e. (q / q1)"); ax[1].set_ylabel("ratio to monitor (norm. at 1000-8000 ADCxs)"); ax[1].set_title("linearity vs monitor PMT (monitor unsaturated)"); ax[1].set_ylim(0.6, 1.3); ax[1].legend()
for qq, hh, ss, nm in ((qa, ha, sa, "A"), (qb, hb, sb, "B")):
    print(nm, "linearity:", " ".join(f"{q:.0f}:{q/m/(ka if nm=='A' else kb):.3f}{'*' if s>0 else ''}" for q, m, s in sorted(zip(qq[mok], qm[mok], ss[mok]))[::3]))
ax[2].plot(qa / Q1["A"], qa / qb, "o", ms=3); ax[2].set_xscale("log"); ax[2].set_xlabel("A n p.e."); ax[2].set_ylabel("q_A / q_B"); ax[2].set_title("A/B charge ratio over the whole scan (* saturated in red)")
s = (sa > 0) | (sb > 0); ax[2].plot(qa[s] / Q1["A"], (qa / qb)[s], "o", ms=3, color="r")
# 3. timing
for p_, mk in (("sigma", "o"), ("iqr_sigma", "s")):
    x = [o["A"]["q_mean"] / Q1["A"] for o in R if "dtAB" in o]; y = [o["dtAB"][p_] for o in R if "dtAB" in o]
    ax[3].plot(x, y, mk, ms=3, label=p_)
xx = np.logspace(0, 3.5, 50)
ax[3].set_xscale("log"); ax[3].set_yscale("log"); ax[3].set_xlabel("A n p.e."); ax[3].set_ylabel("sigma(t_A - t_B) [ns]"); ax[3].set_title("A-B time difference width (20 % edge)"); ax[3].legend()
TT = [o for o in sorted(R, key=lambda o: o["A"]["q_mean"]) if "dtAB" in o]
print("timing:", " ".join("%.0fpe:%.2f/%.2f" % (o["A"]["q_mean"] / Q1["A"], o["dtAB"]["sigma"], o["dtAB"]["median"]) for o in TT[::4]))
# 4. width and shape
for p, mk in (("A", "o"), ("B", "s")):
    x = [o[p]["h_med"] for o in R if o[p]["fwhm_med"]]; y = [o[p]["fwhm_med"] for o in R if o[p]["fwhm_med"]]
    ax[4].plot(x, y, mk, ms=3, label=p)
ax[4].set_xscale("log"); ax[4].set_xlabel("median height [ADC]"); ax[4].set_ylabel("FWHM [ns] (2 ns steps, median)"); ax[4].set_title("pulse width vs height"); ax[4].legend()
pick = sorted([o for o in R if "shape" in o["A"]], key=lambda o: o["A"]["h_med"])
for o in pick[::max(1, len(pick) // 7)]:
    ax[5].plot(np.arange(-10, 120) * 2, o["A"]["shape"], lw=0.8, label=f"{o['run']} h {o['A']['h_med']:.0f}")
ax[5].set_xlabel("ns from peak"); ax[5].set_title("A mean shape (height-normalised, unsaturated)"); ax[5].legend(fontsize=7); ax[5].set_ylim(-0.1, 1.05)
fig.tight_layout(); fig.savefig("h2025a.png", dpi=70)
