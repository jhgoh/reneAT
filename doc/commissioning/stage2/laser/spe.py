"""H2025C laser runs (PMT A only, no LS): SPE charge, timing vs trigger (prepulse/late pulse), SPE shape, afterpulse."""
import sys, json, numpy as np, uproot, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt")
from afterpulse_singles import _pulses
QB = np.arange(-40, 2000, 5); TB = np.arange(-600, 2000, 0.5)   # ns
def edge(w, k, frac, i=None):
    """interpolated leading-edge crossing at frac*peak before sample k, rows i (default all)."""
    i = np.arange(len(k)) if i is None else i; pk = w[i, k]; thr = frac * pk
    j = k.copy()
    for _ in range(12):
        m = (w[i, np.maximum(j - 1, 0)] > thr) & (j > 1); j = np.where(m, j - 1, j)
    a = w[i, j - 1]; b = w[i, j]
    return (j - 1) + (thr - a) / np.where(b - a == 0, 1, b - a)
def one(f):
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_2"])
    w = prd.waveform(a, 0).astype(float); tr = prd.waveform(a, 2).astype(float)
    ns = w.shape[1]
    be = np.median(w[:, 20:250:2], 1); bo = np.median(w[:, 21:250:2], 1)
    ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
    tb = np.median(tr[:, :200], 1); trs = tr - tb[:, None]
    kt = np.argmax(trs, 1); tt = edge(trs, kt, 0.5)              # trigger 50 % edge [samples]
    ok = np.abs(ws[:, 20:250]).max(1) < 30
    ws, tt = ws[ok], tt[ok]
    r, k, q = _pulses(ws[:, :ns - 14], 5.0)
    sel = k > 6
    r, k, q = r[sel], k[sel], q[sel]
    te = edge(ws, k, 0.2, r); dt = (te - tt[r]) * 2.0                 # ns
    out = {"n": int(ok.sum()), "tb": np.histogram(dt, TB)[0], "q_all": np.histogram(q, QB)[0]}
    h = out["tb"]; t0 = 0.5 * (TB[1:] + TB[:-1])[np.argmax(h)]
    pr = np.abs(dt - t0) < 6
    qp = q[pr]; qm = np.median(qp) if len(qp) else 0
    out["q_prompt"] = np.histogram(qp, QB)[0]
    m = pr & (q > 0.5 * qm) & (q < 1.5 * qm) & (k > 30) & (k < ns - 130)
    seg = ws[r[m][:, None], k[m][:, None] + np.arange(-15, 125)[None]]
    out["shape_sum"] = (seg / seg.max(1, keepdims=True)).sum(0) if m.sum() else np.zeros(140)
    out["nshape"] = int(m.sum())
    return out
def run(r):
    H = None
    for f in prd.run_files(r)[:4]:
        o = one(f)
        if H is None: H = {kk: 0 * v for kk, v in o.items()}
        for kk, v in o.items(): H[kk] = H[kk] + v
    return r, H
if __name__ == "__main__":
    sh = runsheet.RunSheet()
    runs = [int(x) for x in sys.argv[1:]] or [x for x in sh.runs(dataset="H2025C") if sh[x]["type"] == "laser"]
    with ProcessPoolExecutor(16) as ex:
        res = list(ex.map(run, runs))
    out = []
    for r, H in res:
        tbc = 0.5 * (TB[1:] + TB[:-1])
        out.append({"run": r, "hv": float(sh[r]["PMT-A HV (V)"]), "src": sh[r]["source"], "desc": sh[r]["Description"],
                    "n": int(H["n"]), "tb": H["tb"].tolist(), "q_all": H["q_all"].tolist(), "q_prompt": H["q_prompt"].tolist(),
                    "t0": float(tbc[np.argmax(H["tb"])]), "shape": (H["shape_sum"] / max(H["nshape"], 1)).tolist(), "nshape": int(H["nshape"])})
    json.dump(out, open(sys.argv[0].replace(".py", "") + ("_sel" if len(sys.argv) > 1 else "") + ".json", "w"))
    for o in out: print(o["run"], o["hv"], o["src"], o["n"], "t0 %.1f" % o["t0"], "prompt", sum(o["q_prompt"]), "occ %.3f" % (sum(o["q_prompt"]) / o["n"]))
