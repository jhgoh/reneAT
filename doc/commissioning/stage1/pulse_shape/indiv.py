"""Individual PMT A/B pulses vs the mean, and the echo fraction per run (one file per run, 4220-4390)."""
import json, numpy as np, uproot, prd, matplotlib
from concurrent.futures import ProcessPoolExecutor
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 12})

def pulses(run, c, nmax=8000, f=None):
    fs = prd.run_files(run); f = f or fs[len(fs) // 2]
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}", "EventType"], entry_stop=nmax)
    w = prd.waveform(a, c); w = w - np.median(w[:, :100], 1, keepdims=True)
    et = np.asarray(a.EventType)
    h = w[:, 150:350].max(1)
    ok = (et != 2) & (h > 100) & (w.max(1) < 3900) & (np.abs(w[:, :100]).max(1) < 15)
    return w[ok]

def echo_frac(run):
    try:
        out = {"run": run}
        for c in (0, 1):
            w = pulses(run, c, 6000)
            if len(w) < 30: return {"run": run, "n": len(w)}
            pk = 150 + w[:, 150:350].argmax(1)
            # edge: first sample >= 0.3 * height in 150..350
            e = 150 + (w[:, 150:350] >= 0.3 * w[:, 150:350].max(1, keepdims=True)).argmax(1)
            out[f"n{c}"] = len(w); out[f"slow{c}"] = float(((pk - e) > 20).mean())
            out[f"edge{c}"] = float(np.median(e)); out[f"pk{c}"] = float(np.median(pk))
        return out
    except Exception as ex:
        return {"run": run, "err": str(ex)[:60]}

if __name__ == "__main__":
    fig, ax = plt.subplots(3, 4, figsize=(22, 13))
    rng = np.random.default_rng(1)
    for j, (run, c) in enumerate([(4230, 0), (4370, 0), (4370, 1), (4302, 0)]):
        w = pulses(run, c)
        n = w / w[:, 150:350].max(1, keepdims=True)
        t = np.arange(w.shape[1]) * 2
        for i in rng.choice(len(w), 6, replace=False):
            ax[0, j].plot(t, n[i], lw=0.8)
        ax[0, j].set_title(f"{run} PMT {'AB'[c]}: 6 random single pulses (height > 100)")
        p = np.percentile(n, [16, 50, 84], axis=0)
        ax[1, j].fill_between(t, p[0], p[2], color="C0", alpha=0.3, label="16-84% of pulses")
        ax[1, j].plot(t, p[1], "k-", lw=1, label="median"); ax[1, j].plot(t, n.mean(0), "r--", lw=1, label="mean")
        ax[1, j].set_title(f"{run} PMT {'AB'[c]}: spread of {len(w)} pulses (not aligned)"); ax[1, j].legend(fontsize=9)
        for a_ in ax[:2, j]: a_.set_xlim(300, 990); a_.axhline(0, color="grey", lw=0.5); a_.set_xlabel("time in record [ns]")
    runs = list(range(4215, 4395))
    with ProcessPoolExecutor(24) as ex:
        R = [r for r in ex.map(echo_frac, runs) if "slow0" in r]
    json.dump(R, open("echo_by_run.json", "w"))
    a_ = plt.subplot2grid((3, 4), (2, 0), colspan=4, fig=fig)
    for k in ax[2]: k.remove()
    x = [r["run"] for r in R]
    a_.plot(x, [r["slow0"] for r in R], "o", label="PMT A"); a_.plot(x, [r["slow1"] for r in R], "s", label="PMT B")
    a_.set_xlabel("run (one file from the middle of each run)"); a_.set_ylabel("fraction of pulses with peak > 40 ns after the edge")
    a_.set_title("echo-type pulses per run"); a_.legend()
    fig.tight_layout(); fig.savefig("individual_pulses.png", dpi=65)
    for r in R: print(r["run"], r["n0"], "A slow %.2f B slow %.2f  A edge/peak %.0f/%.0f  B edge/peak %.0f/%.0f" % (r["slow0"], r["slow1"], r["edge0"], r["pk0"], r["edge1"], r["pk1"]))
