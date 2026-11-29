"""Echo-type pulse fraction for every run with PRD files: one file from the middle, trigger position found per run."""
import json, numpy as np, uproot, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
from shape import baseline, edge

def one(run):
    out = {"run": run}
    try:
        fs = prd.run_files(run)
        if not fs: return out
        a = uproot.open(fs[len(fs) // 2])["Event"].arrays(["F_Waveform_0", "F_Waveform_1"], entry_stop=5000)
        for c in (0, 1):
            w = prd.waveform(a, c)
            if w.ndim != 2 or w.shape[1] < 200: return out
            w0 = w - np.median(w[:, :40], 1, keepdims=True)
            big = w0.max(1) > 100
            if big.sum() < 30: return out
            pos = int(np.median(w0[big].argmax(1))); nped = min(100, pos - 60)
            if nped < 20: return out
            ws = baseline(w, nped); n = ws.shape[1]
            h, pk, le = edge(ws, pos - 50, min(n, pos + 150))
            ok = (h > 100) & (w.max(1) < 4095) & (le + 50 <= n)
            if ok.sum() < 30: return out
            i = np.where(ok)[0]
            r76 = ws[i, le[ok] + 38] / h[ok]                        # normalised value 76 ns after the edge
            out[f"n{c}"] = int(ok.sum()); out[f"slow{c}"] = float(((pk - le)[ok] > 20).mean())
            out[f"r76_{c}"] = float(np.median(r76)); out["pos"] = pos; out["ns"] = n
    except Exception as e:
        out["err"] = str(e)[:60]
    return out

if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = sorted(sh.runs())
    with ProcessPoolExecutor(32) as ex:
        R = list(ex.map(one, runs, chunksize=4))
    json.dump(R, open("scanall.json", "w"))
    good = [r for r in R if "slow0" in r]
    print(len(runs), "runs,", len(good), "with pulses; first/last", runs[0], runs[-1])
