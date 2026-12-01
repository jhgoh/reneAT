#!/usr/bin/env python3
"""Data/MC centre-source peak ratio vs energy for the renesim kB / Cherenkov scan (srcmc.py outputs).

For each setting: overall scale (mean ratio = light-yield factor), and slope of ratio vs ln(E).
kB that makes the slope zero is the preferred one. The Th232 peak is the Tl208 2.614 + 0.583 sum (3.197 MeV).

    kbscan.py OUTDIR   (reads OUTDIR/srcmc_{default,kb1.5,kb2,kb3,nocher}.json, writes OUTDIR/kbscan.png)
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SETS = {"default": 1.0, "kb1.5": 1.5, "kb2": 2.0, "kb3": 3.0, "nocher": 1.0}
EPK = {"Th232": 3.197}


def main():
    d = sys.argv[1]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    slopes = []
    for s, k in SETS.items():
        r = json.load(open(os.path.join(d, f"srcmc_{s}.json")))
        n = [x for x in r if isinstance(r[x], dict)]
        E = np.array([EPK.get(x, r[x]["E"]) for x in n])
        q = np.array([r[x]["data_S_insitu"] / r[x]["mc_S"] for x in n])
        p, c = np.polyfit(np.log(E), q / q.mean(), 1, cov=True)
        print(f"{s:8} kB x{k:<4} scale {q.mean():.3f}  rms {q.std() / q.mean() * 100:4.1f} %  "
              f"slope/ln(E) {p[0] * 100:+5.1f} +- {np.sqrt(c[0, 0]) * 100:.1f} %")
        o = np.argsort(E)
        ax[0].plot(E[o], q[o] / q.mean(), "o-" if s != "nocher" else "x--", label=f"{s} (scale {q.mean():.3f})")
        if s != "nocher":
            slopes.append((k, p[0], np.sqrt(c[0, 0])))
    k, sl, e = map(np.array, zip(*slopes))
    f = np.polyfit(k, sl, 1)
    print(f"slope = 0 at kB x{-f[1] / f[0]:.2f} (linear in kB factor)")
    ax[0].set_xlabel("peak energy [MeV]"); ax[0].set_ylabel("data / MC, normalised to mean"); ax[0].legend(fontsize=8)
    ax[1].errorbar(k, sl * 100, e * 100, fmt="o"); ax[1].axhline(0, c="k", lw=0.5)
    ax[1].plot(k, np.polyval(f, k) * 100, "-")
    ax[1].set_xlabel("kB factor (x default)"); ax[1].set_ylabel("slope of data/MC vs ln E [%]")
    fig.tight_layout(); fig.savefig(os.path.join(d, "kbscan.png"), dpi=110)


if __name__ == "__main__":
    main()
