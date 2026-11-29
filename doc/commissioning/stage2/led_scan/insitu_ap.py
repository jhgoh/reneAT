"""In-situ afterpulse / dark rate: pulses in the pre-trigger window (and after the trigger pulse) vs time since the
previous record and its height. Pulses found with scipy find_peaks (prominence >= PROM ADC) after per-parity baseline."""
import sys, numpy as np, uproot, awkward as ak, prd, matplotlib
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor
matplotlib.use("Agg"); import matplotlib.pyplot as plt
PROM = 6
DT = np.logspace(0, 4, 33)            # us
HB = [(0, 200), (200, 1000), (1000, 5000)]

def one(f):
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "TCBTRGTime", "EventType"], entry_stop=40000)
    t = prd.TCBClock().times(ak.to_numpy(a["TCBTRGTime"])) / 1e3          # us
    W = [prd.waveform(a, c).astype(float) for c in (0, 1)]
    n, ns = W[0].shape
    w0 = W[0] - np.median(W[0][:, :40], 1, keepdims=True)
    pos = int(np.median(w0[w0.max(1) > 50].argmax(1)))
    pre = (10, pos - 40); post = (pos + 60, ns - 5)
    out = {"pos": pos, "pre": pre, "post": post, "n": n}
    H, P = [], []
    for c in (0, 1):
        w = W[c]
        be = np.median(w[:, 0:pos - 40:2], 1); bo = np.median(w[:, 1:pos - 40:2], 1)
        ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
        H.append(ws[:, pos - 30:pos + 60].max(1) + (w.max(1) >= 4095) * 10000)   # saturated -> huge
        pk_pre, pk_post = [], []
        for i in range(n):
            p, _ = find_peaks(ws[i, pre[0]:pre[1]], prominence=PROM, distance=6)
            pk_pre.append(p + pre[0])
            q, _ = find_peaks(ws[i, post[0]:post[1]], prominence=PROM, distance=6)
            pk_post.append(q + post[0])
        P.append((pk_pre, pk_post, ws))
    dt = np.r_[np.inf, np.diff(t)]
    hp = [np.r_[0, H[c][:-1]] for c in (0, 1)]                               # previous record's height
    res = {}
    for c in (0, 1):
        o = 1 - c
        pk_pre, pk_post, ws = P[c]; wo = P[o][2]
        npre = np.array([len(p) for p in pk_pre])
        # pulses coincident with the other PMT (other channel >= 4 ADC within +-5 samples): real light
        ncoin = np.array([sum(wo[i, max(0, k - 5):k + 6].max() >= 4 for k in p) for i, p in enumerate(pk_pre)])
        res[c] = {"dt": dt, "hprev": hp[c], "npre": npre, "ncoin": ncoin, "h": H[c],
                  "npost": np.array([len(p) for p in pk_post]),
                  "tpost": np.concatenate([(p - pos) * 2 for p in pk_post]) if n else np.zeros(0),
                  "hpost": np.concatenate([np.full(len(p), H[c][i]) for i, p in enumerate(pk_post)])}
    out["res"] = res
    return out

if __name__ == "__main__":
    runs = [int(x) for x in sys.argv[1:]] or [4230, 4185]
    fig, ax = plt.subplots(len(runs), 4, figsize=(26, 6 * len(runs)), squeeze=False)
    for j, run in enumerate(runs):
        fs = prd.run_files(run); fs = fs[len(fs) // 4: len(fs) // 4 + 8]
        with ProcessPoolExecutor(8) as ex:
            O = list(ex.map(one, fs))
        pre = O[0]["pre"]; post = O[0]["post"]; L = (pre[1] - pre[0]) * 2e-3; Lp = (post[1] - post[0]) * 2e-3
        for c in (0, 1):
            cat = {k: np.concatenate([o["res"][c][k] for o in O]) for k in ("dt", "hprev", "npre", "ncoin", "h", "npost", "tpost", "hpost")}
            a = ax[j, 2 * c]
            x = np.sqrt(DT[1:] * DT[:-1])
            for (lo, hi), col in zip(HB + [(5000, 1e9)], ["C0", "C1", "C2", "C3"]):
                m = (cat["hprev"] >= lo) & (cat["hprev"] < hi)
                cnt = np.histogram(cat["dt"][m], DT, weights=cat["npre"][m])[0]
                cc = np.histogram(cat["dt"][m], DT, weights=(cat["npre"] - cat["ncoin"])[m])[0]
                nr = np.histogram(cat["dt"][m], DT)[0]
                ok = nr > 50
                lab = f"prev. height {lo}-{hi}" if hi < 1e9 else "prev. saturated"
                a.errorbar(x[ok], (cnt / nr / L)[ok], yerr=(np.sqrt(cnt) / nr / L)[ok], fmt="o-", ms=3, color=col, label=lab + " (all)")
                a.plot(x[ok], (cc / nr / L)[ok], "--", color=col, lw=0.8)
            a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("time since previous record [us]")
            a.set_ylabel("pulses / us in pre-trigger window"); a.legend(fontsize=8)
            a.set_title(f"{run} PMT {'AB'[c]}: pre-trigger pulses vs dt (dashed: not coincident with other PMT)")
            a = ax[j, 2 * c + 1]
            tb = np.arange(120, post[1] * 2 - O[0]["pos"] * 2 + 10, 10)
            for (lo, hi), col in zip(HB + [(5000, 1e9)], ["C0", "C1", "C2", "C3"]):
                m = (cat["h"] >= lo) & (cat["h"] < hi); mp = (cat["hpost"] >= lo) & (cat["hpost"] < hi)
                if m.sum() < 50: continue
                hh = np.histogram(cat["tpost"][mp], tb)[0] / m.sum() / 0.010
                a.step(0.5 * (tb[1:] + tb[:-1]), hh, where="mid", color=col, label=f"height {lo}-{hi}: {m.sum()} rec")
            a.set_yscale("log"); a.set_xlabel("time after trigger pulse [ns]"); a.set_ylabel("pulses / us / record")
            a.set_title(f"{run} PMT {'AB'[c]}: pulses after the trigger pulse in the same record"); a.legend(fontsize=8)
            far = cat["dt"] > 1000
            print(run, "AB"[c], f"records {len(cat['dt'])}, dt>1ms: {far.sum()}, pre-window pulse rate {cat['npre'][far].sum() / far.sum() / L:.3f}/us"
                  f" ({cat['npre'][far].sum() / far.sum() / L * 1e3:.0f} kHz), not coincident {(cat['npre'] - cat['ncoin'])[far].sum() / far.sum() / L * 1e3:.0f} kHz")
    fig.tight_layout(); fig.savefig("insitu_ap.png", dpi=55)
