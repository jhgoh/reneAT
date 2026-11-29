"""H2025A overview: per run, A/B/monitor charge and height, timing, saturation (negative pulses, pedestal ~3900)."""
import sys, json, numpy as np, uproot, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
def one(r):
    f = prd.run_files(r)[0]
    a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}" for c in range(4)], entry_stop=20000)
    o = {"run": r}
    for c in (0, 1, 3):
        w = prd.waveform(a, c).astype(float); ns = w.shape[1]
        be = np.median(w[:, 10:200:2], 1); bo = np.median(w[:, 11:200:2], 1)
        ws = np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None]) - w        # positive pulses
        lo, hi = (230, 330) if c != 3 else (230, 300)
        seg = ws[:, lo:hi]; h = seg.max(1); k = seg.argmax(1) + lo
        q = seg.sum(1); sat = (w[:, lo:hi].min(1) <= 0)
        o[c] = {"h_med": float(np.median(h)), "h_p10": float(np.percentile(h, 10)), "h_p90": float(np.percentile(h, 90)),
                "q_med": float(np.median(q)), "q_mean": float(q.mean()), "q_rms": float(q.std()), "sat": float(sat.mean()),
                "occ5": float((h > 5).mean()), "k_med": float(np.median(k)), "noise": float(ws[:, 10:200].std())}
    return o
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [x for x in sh.runs(dataset="H2025A") if sh[x]["type"] == "laser"]
    with ProcessPoolExecutor(32) as ex: R = list(ex.map(one, runs))
    for o in R: o["src"] = sh[o["run"]]["source"]
    json.dump(R, open("a_over.json", "w"))
    for o in R:
        print(o["run"], o["src"], " ".join(f"{'AB_M'[c]}: q {o[c]['q_med']:.0f}±{o[c]['q_rms']:.0f} h {o[c]['h_med']:.0f} occ {o[c]['occ5']:.2f} sat {o[c]['sat']:.2f} k {o[c]['k_med']:.0f}" for c in (0, 1, 3)))
