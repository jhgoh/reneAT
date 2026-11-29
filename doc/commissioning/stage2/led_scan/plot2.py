import json, glob, numpy as np, runsheet, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys_ = __import__("sys"); sys_.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt")
from afterpulse_singles import QB
sh = runsheet.RunSheet()
R = json.load(open(glob.glob("ledscan/scan_*.json")[0]))
run_of = lambda o: int(o["file"].split("PRD_")[1][:6])
def agg(run):
    oo = [o for o in R if run_of(o) == run]; d = {}
    for k in oo[0]:
        if k in ("file", "sub", "mtime", "L"): continue
        v = [o[k] for o in oo]
        d[k] = np.sum(v, 0) if not k.startswith("shape") else np.mean(v, 0)
    d["L"] = oo[0]["L"]; return d
cases = [(3739, "1600 V"), (3757, "2000 V"), (3701, "2400 V, A high"), (3704, "2400 V, A low"), (3709, "2500 V, B low"), (3711, "2500 V, B high")]
fig, ax = plt.subplots(2, 5, figsize=(32, 11))
x = 0.5 * (QB[1:] + QB[:-1])
for run, lab in cases:
    d = agg(run)
    for c in (0, 1):
        q = np.array(d[f"q{c}"], float); ax[c, 0].step(x, q / q.sum(), where="mid", label=f"{run} {lab}")
        sh_ = np.array(d[f"shape{c}"]); ax[c, 1].plot(np.arange(-10, 50) * 2, sh_ / sh_.max(), label=f"{run}")
        dt = np.array(d[f"dt{c}"], float); n = d[f"n{c}"]
        ax[c, 2].step(np.arange(0, 1290, 10), dt / n, where="post", label=f"{run}")
        pos = np.array(d[f"pos{c}"], float); ax[c, 3].step(np.arange(len(pos)) * 16, pos / n, where="post", label=f"{run}")
        mult = np.array(d[f"mult{c}"], float); mu = (mult * np.arange(8)).sum() / mult.sum()
        from scipy.stats import poisson
        ax[c, 4].plot(np.arange(8), mult / mult.sum(), "o-", label=f"{run} (mu {mu:.3f})")
        ax[c, 4].plot(np.arange(8), poisson.pmf(np.arange(8), mu), ":", color=ax[c, 4].lines[-1].get_color())
        print(run, lab, "AB"[c], "rate %.1f kHz" % ((d[f"np{c}"] - d[f"nn{c}"]) / n / d["L"] * 1e3),
              "P(2+)/Poisson %.1f" % ((mult[2:].sum() / mult.sum()) / (1 - poisson.cdf(1, mu))),
              "coin-acc %.1f kHz (acc %.1f)" % ((d["coin"] - d["acc"]) / n / d["L"] * 1e3, d["acc"] / n / d["L"] * 1e3) if c == 0 else "")
for c in (0, 1):
    p = "AB"[c]
    ax[c, 0].set_yscale("log"); ax[c, 0].set_xlabel("pulse charge [ADC x sample]"); ax[c, 0].set_title(f"PMT {p}: charge of dark pulses"); ax[c, 0].legend(fontsize=8)
    ax[c, 1].set_xlabel("ns from peak"); ax[c, 1].set_title(f"PMT {p}: mean dark pulse (peak-aligned, normalised)"); ax[c, 1].legend(fontsize=8)
    ax[c, 2].set_yscale("log"); ax[c, 2].set_xlabel("time between pulses in the same record [ns]"); ax[c, 2].set_title(f"PMT {p}: pulse pairs per record"); ax[c, 2].legend(fontsize=8)
    ax[c, 3].set_yscale("log"); ax[c, 3].set_xlabel("sample in record (LED window 330-560 excluded)"); ax[c, 3].set_title(f"PMT {p}: pulses per record vs position"); ax[c, 3].legend(fontsize=8)
    ax[c, 4].set_yscale("log"); ax[c, 4].set_xlabel("pulses per record"); ax[c, 4].set_title(f"PMT {p}: multiplicity (dotted: Poisson)"); ax[c, 4].legend(fontsize=8)
fig.tight_layout(); fig.savefig("ledscan/props.png", dpi=50)
