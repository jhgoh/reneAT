"""Differential linearity from pulse-to-pulse laser fluctuations seen by A, B, monitor (three-detector covariance)."""
import json, numpy as np, uproot, prd
from concurrent.futures import ProcessPoolExecutor
def one(r):
    out = []
    for f in prd.run_files(r):
        a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}" for c in (0, 1, 3)])
        Q = {}
        for c, lo, hi in ((0, 264, 370), (1, 264, 370), (3, 234, 340)):
            w = prd.waveform(a, c).astype(float); ns = w.shape[1]
            be = np.median(w[:, 10:200:2], 1); bo = np.median(w[:, 11:200:2], 1)
            ws = np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None]) - w
            Q[c] = ws[:, lo:hi].sum(1)
        out.append(np.vstack([Q[0], Q[1], Q[3]]))
    X = np.hstack(out)
    m = X.mean(1); C = np.cov(X)
    # remove slow drift: also compute on differences of consecutive events (cov of increments / 2)
    D = np.diff(X, axis=1); Cd = np.cov(D) / 2
    res = {"run": r, "mean": m.tolist(), "cov": C.tolist(), "covd": Cd.tolist(), "n": X.shape[1]}
    return res
if __name__ == "__main__":
    runs = list(range(1540, 1570)) + [1519, 1520, 1521, 1522, 1523, 1525]
    with ProcessPoolExecutor(36) as ex: R = list(ex.map(one, runs))
    json.dump(R, open("cov.json", "w"))
    for o in R:
        m = np.array(o["mean"])
        for key in ("cov", "covd"):
            C = np.array(o[key]); cab, cam, cbm = C[0, 1], C[0, 2], C[1, 2]
            sA = np.sqrt(cab * cam / cbm); sB = np.sqrt(cab * cbm / cam); sM = np.sqrt(cam * cbm / cab)
            o[key + "_slope"] = ((sA / m[0]) / (sM / m[2]), (sB / m[1]) / (sM / m[2]), sM / m[2])
        print(o["run"], "qA %.0f qB %.0f qM %.0f | dlnA/dlnM %.3f dlnB/dlnM %.3f (common rms %.3f) | increments: %.3f %.3f (%.3f)" % (
            m[0], m[1], m[2], *o["cov_slope"], *o["covd_slope"]))
