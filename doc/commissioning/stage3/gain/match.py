#!/usr/bin/env python3
"""Two ways to get the SPE gain from the pulse charge spectra of insitu.py, with closure tests on the pre-LS runs.

1. Template matching: pre-LS dark-pulse spectra at each HV (two runs per HV summed) are templates. A target spectrum
   is compared (shape, unit area over [QLO, QHI)) with each template whose charge axis is stretched by s; the best s
   gives the gain relative to that template, g = (HV_i / HV_op)^beta * s_i, relative to the pre-LS gain at the
   operating HV (beta from analysis/led/gain.py). The threshold is in height and is not stretched, so s_i from
   different templates agree only if the threshold matters little; their spread is the method's own check.
2. Upper flank: Gaussian with relative width fixed to the LED value fitted to the spectrum from the mode up to
   mode x (1 + 0.6), where pulses are high enough that the height threshold does not cut.

Closure: each pre-LS HV is treated as a target against the other HVs (method 1) and its expected gain (HV/HV_op)^beta
compared; method 2 should give peak ~ HV^beta.

    doc/commissioning/stage3/gain/match.py cache/commissioning/stage3/gain/insitu.json [THR]
"""
import json, sys
import numpy as np

BETA = (5.96, 6.18)
RELW = (0.378, 0.37)
QLO, QHI = 8.0, 100.0
S_GRID = np.linspace(0.6, 1.6, 401)


def norm_cdf(edges, h):
    c = np.concatenate([[0], np.cumsum(h)])
    return lambda x: np.interp(x, edges, c)


def chi2_curve(edges, h, t):
    """chi2 of target h vs template t stretched by s, both normalised on [QLO, QHI)."""
    m = (edges[:-1] >= QLO) & (edges[1:] <= QHI)
    a, b = edges[:-1][m], edges[1:][m]
    hm = np.clip(h[m], 0, None); nh = hm.sum()
    ct = norm_cdf(edges, np.clip(t, 0, None))
    out = []
    for s in S_GRID:
        ts = ct(b / s) - ct(a / s)
        nt = ts.sum()
        if nt <= 0:
            out.append(np.inf); continue
        var = hm / nh ** 2 + np.clip(ts, 1, None) / nt ** 2
        out.append(float((((hm / nh) - ts / nt) ** 2 / var).sum()))
    return np.array(out)


def best_s(edges, h, t):
    c = chi2_curve(edges, h, t)
    i = int(np.argmin(c))
    lo, hi = max(i - 6, 0), min(i + 7, len(S_GRID))
    p = np.polyfit(S_GRID[lo:hi], c[lo:hi], 2)
    s = -p[1] / (2 * p[0]) if p[0] > 0 else S_GRID[i]
    err = 1 / np.sqrt(p[0]) if p[0] > 0 else np.nan
    ndf = int(((edges[:-1] >= QLO) & (edges[1:] <= QHI)).sum()) - 2
    return float(s), float(err), float(c[i]), ndf


def flank(x, h, r):
    sm = np.convolve(h, np.ones(7) / 7, "same")
    ok = (x > 25) & (x < 120)
    mu = x[ok][sm[ok].argmax()]
    for _ in range(30):
        m = (x >= mu) & (x < mu * 1.6) & (h > 0)
        best = None
        for mu_ in np.linspace(0.8 * mu, 1.2 * mu, 161):
            g = -(x[m] - mu_) ** 2 / (2 * (r * mu_) ** 2)
            A = np.average(np.log(h[m]) - g, weights=h[m])
            c2 = (h[m] * (np.log(h[m]) - g - A) ** 2).sum()
            if best is None or c2 < best[0]:
                best = (c2, mu_)
        if abs(best[1] - mu) < 0.02:
            mu = best[1]; break
        mu = best[1]
    return float(mu)


def main():
    R = json.load(open(sys.argv[1]))
    thr = sys.argv[2] if len(sys.argv) > 2 else "5"
    edges = np.array(R["qbins"]); x = 0.5 * (edges[1:] + edges[:-1])
    op = R["op_hv"]
    out = {"thr": thr}
    for c in (0, 1):
        key = f"{c}_{thr}"
        tmpl = {}
        for r, v in R["led"].items():
            tmpl.setdefault(v["hv"], 0)
            tmpl[v["hv"]] = tmpl[v["hv"]] + np.asarray(v["spec"][key], float)
        hvs = sorted(tmpl)
        gexp = {hv: (hv / op[c]) ** BETA[c] for hv in hvs}
        print(f"\n===== PMT {'AB'[c]}, threshold {thr} ADC (gain relative to pre-LS at {op[c]:.0f} V)")
        # closure, method 1
        print("closure (template matching): target HV -> g from each other template [expected]")
        for hv in hvs:
            gs = []
            for hv2 in hvs:
                if hv2 == hv or abs(hv2 - hv) > 100:
                    continue
                s, e, c2, ndf = best_s(edges, tmpl[hv], tmpl[hv2])
                gs.append((hv2, gexp[hv2] * s, c2 / ndf))
            print(f"  {hv:.0f} V [{gexp[hv]:.3f}]: " + "  ".join(f"{h2:.0f}:{g:.3f}(chi2/ndf {q:.1f})" for h2, g, q in gs))
        # closure, method 2
        mus = [flank(x, tmpl[hv], RELW[c]) for hv in hvs]
        p = np.polyfit(np.log(hvs), np.log(mus), 1)
        print(f"closure (upper flank): peak vs HV slope {p[0]:.2f} [beta {BETA[c]}], "
              f"scatter {np.std(np.log(mus) - np.polyval(p, np.log(hvs))) * 100:.1f} %; "
              + " ".join(f"{hv:.0f}:{m:.1f}" for hv, m in zip(hvs, mus)))
        mu_op = float(np.exp(np.polyval(p, np.log(op[c]))))
        # LS-era targets
        print("LS era: run  | template matching g from the templates within 100 V of the best one | flank g")
        rows = {}
        for r in sorted(R["phys"], key=int):
            h = np.asarray(R["phys"][r]["spec"][key], float)
            fits = [(hv, *best_s(edges, h, tmpl[hv])) for hv in hvs]
            ib = int(np.argmin([f[3] / f[4] for f in fits]))
            near = [f for f in fits if abs(f[0] - fits[ib][0]) <= 100 and f[1] > 0.61 and f[1] < 1.59]
            gs = np.array([gexp[f[0]] * f[1] for f in near])
            gf = flank(x, h, RELW[c]) / mu_op
            rows[r] = {"g_templates": {f"{f[0]:.0f}": [gexp[f[0]] * f[1], f[3] / f[4]] for f in near},
                       "g_mean": float(gs.mean()), "g_spread": float(gs.std()), "g_flank": gf}
            print(f"  {r} " + " ".join(f"{f[0]:.0f}:{gexp[f[0]] * f[1]:.3f}({f[3] / f[4]:.1f})" for f in near)
                  + f" | mean {gs.mean():.3f} spread {gs.std():.3f} | flank {gf:.3f}")
        out["AB"[c]] = rows
    json.dump(out, open(sys.argv[1].replace(".json", f"_match{thr}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
