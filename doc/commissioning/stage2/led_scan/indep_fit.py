import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("indep.json")); L = 310; OP = (1680., 1642.); FR = (1550, 1850)
TAUS = (0, 25, 50, 100, 200); TS = (0, 25, 50)
def rate(x, p, tau, T):
    n = x["n"]; o = "BA"["AB".index(p)]
    r = (x[f"{p}p_t{tau}_T{T}"] - x[f"{p}n_t{tau}_T{T}"]) / n / ((L - tau) * 2e-3) * 1e3   # kHz
    ro = (x[f"{o}p_t0_T0"] - x[f"{o}n_t0_T0"]) / n / (L * 2e-3) * 1e3
    corr = np.exp(ro * 1e3 * (2 * T + 1) * 2e-9) if T else 1.
    r *= corr
    for _ in range(5):                       # random loss of burst-first cut for a Poisson process
        rr = r * np.exp(min(r, 1e9) * 1e3 * tau * 2e-9) if tau else r
    return rr if tau else r
def fit(p, tau, T):
    c = "AB".index(p); hv = np.array([x["hv"][c] for x in R]); y = np.array([rate(x, p, tau, T) for x in R])
    m = (hv >= FR[0]) & (hv <= FR[1]) & (y > 0)
    (n_, lk) = np.polyfit(np.log(hv[m]), np.log(y[m]), 1); res = np.log(y[m]) - lk - n_ * np.log(hv[m])
    return np.exp(lk) * OP[c] ** n_, n_, res.std(), hv, y
print("rate at op HV [kHz] (n, scatter%)")
for p in "AB":
    print(f"PMT {p}:   " + "  ".join(f"T=±{2*T:>3}ns" for T in TS))
    for tau in TAUS:
        print(f" tau={2*tau:>3}ns " + "  ".join("%6.2f (%3.1f,%2.0f%%)" % (lambda f: (f[0], f[1], 100 * f[2]))(fit(p, tau, T)) for T in TS))
fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for c, p in enumerate("AB"):
    for (tau, T), col in zip([(0, 0), (0, 50), (100, 0), (100, 50)], "C0 C1 C2 C3".split()):
        r0, n_, s, hv, y = fit(p, tau, T)
        ax[c].plot(hv, y, ".", color=col, label=f"tau {2*tau} ns, veto ±{2*T} ns: {r0:.1f} kHz at {OP[c]:.0f} V")
    ax[c].set_yscale("log"); ax[c].axvline(OP[c], color="grey", ls=":"); ax[c].set_xlabel("HV [V]"); ax[c].set_ylabel("rate [kHz]")
    ax[c].set_title(f"PMT {p}: pre-LED dark rate, burst-first / A·B veto"); ax[c].legend(fontsize=8)
fig.tight_layout(); fig.savefig("indep.png", dpi=80)
# fractions per HV bin
for c, p in enumerate("AB"):
    for lo, hi in [(1550, 1850), (1950, 2050), (2350, 2550)]:
        xs = [x for x in R if lo <= x["hv"][c] <= hi]
        a = np.mean([rate(x, p, 0, 0) for x in xs]); v = np.mean([rate(x, p, 0, 50) for x in xs])
        b = np.mean([rate(x, p, 100, 0) for x in xs]); bv = np.mean([rate(x, p, 100, 50) for x in xs])
        print(f"{p} {lo}-{hi} V ({len(xs)} runs): all {a:.1f}, veto {v:.1f} ({v/a:.2f}), first {b:.1f} ({b/a:.2f}), both {bv:.1f} ({bv/a:.2f})")
