import os, glob, json, numpy as np, prd, runsheet, time
from concurrent.futures import ProcessPoolExecutor
from a_dark import one, LO, HI
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [x for x in sh.runs(dataset="H2025A") if sh[x]["type"] == "laser"]
    fs = [prd.run_files(r)[0] for r in runs]
    with ProcessPoolExecutor(36) as ex: outs = list(ex.map(one, fs))
    L = (HI - LO) * 2e-3; rows = []
    for r, f, o in zip(runs, fs, outs):
        raw = sorted(glob.glob(f"/store/cpnr-data/RENE/RAW/{r:06d}/*"))
        mt = os.path.getmtime(raw[0]) if raw else None
        rows.append({"run": r, "src": sh[r]["source"], "mtime": mt, "A": o[0][1] / o["n"] / L * 1e3, "B": o[1][1] / o["n"] / L * 1e3})
    json.dump(rows, open("a_dark_all.json", "w"))
    for x in rows: print(x["run"], x["src"], time.strftime("%Y-%m-%d %H:%M", time.localtime(x["mtime"])) if x["mtime"] else "-", "A %.0f B %.0f kHz" % (x["A"], x["B"]))
