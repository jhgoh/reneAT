import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.stats import poisson
C = json.load(open("/users/hep/jhgoh/work/RENE/reneAT/cache/analysis/led/gain/led_charges.json"))
E = np.arange(-500, 3001, 10.0); x = 0.5 * (E[1:] + E[:-1])
def spe_pdf(p, lowfrac):
    q1, s1, tau = p
    g = np.exp(-0.5 * ((x - q1) / s1) ** 2) * (x > 0)
    g /= g.sum()
    if lowfrac > 0:
        e = np.exp(-x / tau) * (x > 0); e /= e.sum()
        g = (1 - lowfrac) * g + lowfrac * e
    return g
def model(par, ped, n, with_low):
    mu, q1, s1 = par[:3]; lf, tau = (par[3], par[4]) if with_low else (0, 1)
    s = spe_pdf((q1, s1, tau), lf)
    out = poisson.pmf(0, mu) * ped; cur = ped.copy()
    for k in range(1, 5):
        cur = np.convolve(cur, s)[np.argmin(abs(x - 0)) : np.argmin(abs(x - 0)) + len(x)] if False else np.convolve(cur, s, "full")[np.searchsorted(x, 0):np.searchsorted(x, 0) + len(x)]
        out = out + poisson.pmf(k, mu) * cur
    return n * out
rows = []
fig, ax = plt.subplots(2, 4, figsize=(20, 8))
sel = [x_ for x_ in C if x_.get("source") in ("LED(spe)",) and x_["hv"][0] >= 2100]
for i, r in enumerate(sel):
    for c in ("0", "1"):
        h = np.array(r[c]["hist"], float); h0 = np.array(r[c]["hist0"], float); ped = h0 / h0.sum(); n = h.sum()
        q1g = {"0": 0.8, "1": 0.8}[c] * np.exp(np.log(r[c]["mean"] + 1e-9))
        res = {}
        for wl in (False, True):
            p0 = [0.25, 250 * (r["hv"][0] / 2300) ** 6, 100 * (r["hv"][0] / 2300) ** 6] + ([0.2, 60] if wl else [])
            lb = [0, 20, 5] + ([0, 5] if wl else []); ub = [3, 3000, 2000] + ([0.9, 1000] if wl else [])
            f = lambda p: (model(p, ped, n, wl) - h) / np.sqrt(np.maximum(model(p, ped, n, wl), 1))
            sol = least_squares(f, p0, bounds=(lb, ub)); chi2 = (sol.fun ** 2).sum()
            res[wl] = (sol.x, chi2)
        (pa, ca), (pb, cb) = res[False], res[True]
        rows.append((r["run"], r["hv"][0], "AB"[int(c)], ca, cb, pb))
        print(r["run"], r["hv"][0], "AB"[int(c)], f"Gauss only: mu {pa[0]:.3f} q1 {pa[1]:.0f} relw {pa[2]/pa[1]:.2f} chi2 {ca:.0f} | +low: mu {pb[0]:.3f} q1 {pb[1]:.0f} relw {pb[2]/pb[1]:.2f} lowfrac {pb[3]:.2f} tau {pb[4]:.0f} chi2 {cb:.0f}")
        if r["hv"][0] in (2200, 2300, 2400, 2500):
            a = ax[int(c), [2200, 2300, 2400, 2500].index(r["hv"][0])]
            a.step(x, h, where="mid", color="k", lw=0.8, label="data"); a.plot(x, model(pa, ped, n, False), label="Gauss SPE"); a.plot(x, model(pb, ped, n, True), label=f"+low ({pb[3]:.2f})")
            a.set_yscale("log"); a.set_ylim(1, None); a.set_xlim(-150, 6 * pb[1]); a.set_title(f"{r['run']} {'AB'[int(c)]} {r['hv'][0]:.0f} V LED(spe)"); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig("led_low.png", dpi=70)
