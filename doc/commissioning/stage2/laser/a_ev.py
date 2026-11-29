"""H2025A per-run summaries: charge stats, pedestal fraction, A-B timing, width, mean shape. A=ch0, B=ch1, M=ch3."""
import sys, json, numpy as np, uproot, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
from spe import edge
QB = np.arange(-200, 1500, 5)
def one(r):
    f = prd.run_files(r)[0]
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}" for c in range(4)])
    o = {"run": r}; T = {}
    tr = prd.waveform(a, 2).astype(float); trs = tr - np.median(tr[:, :80], 1)[:, None]
    tt = edge(trs, np.argmax(trs, 1), 0.5)
    for c, nm in ((0, "A"), (1, "B"), (3, "M")):
        w = prd.waveform(a, c).astype(float); ns = w.shape[1]
        be = np.median(w[:, 10:200:2], 1); bo = np.median(w[:, 11:200:2], 1)
        ws = np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None]) - w
        lo, hi = (270, 330) if c != 3 else (240, 300)
        q = ws[:, lo - 6:hi + 40].sum(1); seg = ws[:, lo:hi]; k = seg.argmax(1) + lo; h = ws[np.arange(len(ws)), k]
        sat = (w[:, lo:hi].min(1) <= 0)
        te = edge(ws, k, 0.2) ; T[nm] = (te - tt) * 2.0
        # FWHM
        i = np.arange(len(ws)); half = h / 2
        above = ws[:, lo - 10:hi + 40] > half[:, None]
        fw = above.sum(1) * 2.0
        d = {"q_mean": float(q.mean()), "q_var": float(q.var()), "h_med": float(np.median(h)), "sat": float(sat.mean()),
             "p0": float((h < 5).mean()), "fwhm_med": float(np.median(fw[h > 20])) if (h > 20).sum() > 100 else None,
             "q_hist": np.histogram(q, QB)[0].tolist(), "t_med": float(np.median(T[nm][h > 10])) if (h > 10).sum() > 100 else None,
             "noise_q": float(ws[:, 10:10 + (hi + 40 - lo + 6)].sum(1).std())}
        good = (h > 10) & ~sat
        if good.sum() > 100:
            sg = ws[good][:, None, :]; kk = k[good]
            S = ws[good][np.arange(good.sum())[:, None], np.clip(kk[:, None] + np.arange(-10, 120)[None], 0, ns - 1)]
            d["shape"] = (S / h[good][:, None]).mean(0).tolist()
        o[nm] = d
        o[nm + "_good"] = good
    g = o.pop("A_good") & o.pop("B_good"); o.pop("M_good")
    dt = (T["A"] - T["B"])[g]
    if len(dt) > 100:
        med = np.median(dt); m = np.abs(dt - med) < 10
        o["dtAB"] = {"median": float(med), "mean": float(dt[m].mean()), "sigma": float(dt[m].std()), "iqr_sigma": float(np.subtract(*np.percentile(dt, [75, 25])) / 1.349), "n": int(len(dt))}
    o["n"] = len(tt)
    return o
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [x for x in sh.runs(dataset="H2025A") if sh[x]["type"] == "laser"]
    with ProcessPoolExecutor(32) as ex: R = list(ex.map(one, runs))
    for o in R: o["src"] = sh[o["run"]]["source"]
    json.dump(R, open("a_ev.json", "w"))
    print(len(R))
