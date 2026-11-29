import json, numpy as np, uproot, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
def one(r):
    try: f = prd.run_files(r)[0]
    except Exception as e: return {"run": r, "err": str(e)[:50]}
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0"], entry_stop=20000)
    w = prd.waveform(a, 0).astype(float); ns = w.shape[1]
    be = np.median(w[:, 10:150:2], 1); bo = np.median(w[:, 11:150:2], 1)
    ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
    m = ws.mean(0); k0 = int(np.argmax(m))
    lo, hi = max(k0 - 30, 160), min(k0 + 120, ns)
    q = ws[:, lo:hi].sum(1); h = ws[:, lo:hi].max(1)
    above = ws[:, lo:hi] > (h / 2)[:, None]; fw = above.sum(1) * 2
    sat = (w[:, lo:hi].max(1) >= 4095) | (w[:, lo:hi].min(1) <= 0)
    return {"run": r, "ns": ns, "k0": k0, "q": float(q.mean()), "qrms": float(q.std()), "h": float(np.median(h)), "fwhm": float(np.median(fw)), "sat": float(sat.mean()), "pmax": float(w.max()), "ped": float(np.median(be))}
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [x for x in sh.runs(dataset="H2025C") if sh[x]["type"] == "LED"]
    with ProcessPoolExecutor(32) as ex: R = list(ex.map(one, runs))
    for o in R: o["src"] = sh[o["run"]]["source"]; o["hv"] = sh[o["run"]]["PMT-A HV (V)"]
    json.dump(R, open("c_led.json", "w"))
    for o in R: print(o)
