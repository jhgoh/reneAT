"""LED HV scan, dark pulses outside the LED window: per-file rate with time, pulse charge/shape, pair timing,
A-B coincidences, position in the record. Window: whole record except [330, 560) (LED pulse and its tail)."""
import os, sys, json, numpy as np, uproot, awkward as ak, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt")
from afterpulse_singles import _pulses, QB
THR = 5.0
EXCL = (330, 560)
def one(args):
    run, f = args
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1", "TCBTRGTime"])
    W = []; out = {"file": f, "sub": prd.subrun_of(f)}
    raw = f"/store/cpnr-data/RENE/RAW/{run:06d}/FADC_{run:06d}.root.{out['sub']:05d}"
    out["mtime"] = os.path.getmtime(raw) if os.path.exists(raw) else None
    P = {}
    for c in (0, 1):
        w = prd.waveform(a, c); ns = w.shape[1]
        msk = np.ones(ns, bool); msk[EXCL[0]:EXCL[1]] = False; msk[:10] = False; msk[-10:] = False
        be = np.median(w[:, 20:330:2], 1); bo = np.median(w[:, 21:330:2], 1)
        ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
        ok = np.abs(ws[:, msk]).max(1) < 300
        r, k, q = _pulses(ws, THR); rn, kn, qn = _pulses(-ws, THR)
        s = msk[k] & ok[r]; sn = msk[kn] & ok[rn]
        r, k, q = r[s], k[s], q[s]; rn, kn = rn[sn], kn[sn]
        nrec = int(ok.sum()); Lus = msk.sum() * 2e-3
        out[f"n{c}"] = nrec; out[f"np{c}"] = len(r); out[f"nn{c}"] = len(rn); out[f"L"] = Lus
        out[f"q{c}"] = np.histogram(q, QB)[0].tolist()
        out[f"pos{c}"] = np.histogram(k, np.arange(0, ns + 1, 8))[0].tolist()
        out[f"posn{c}"] = np.histogram(kn, np.arange(0, ns + 1, 8))[0].tolist()
        # pulses per record, and time differences between pulses in the same record (same side of the LED window)
        cnt = np.bincount(r, minlength=len(ws)); out[f"mult{c}"] = np.bincount(cnt[ok], minlength=8)[:8].tolist()
        dts = []
        order = np.lexsort((k, r)); rr, kk = r[order], k[order]
        same = (rr[1:] == rr[:-1]) & ((kk[:-1] < EXCL[0]) == (kk[1:] < EXCL[0]))
        dts = (kk[1:] - kk[:-1])[same] * 2
        out[f"dt{c}"] = np.histogram(dts, np.arange(0, 1300, 10))[0].tolist()
        # mean shape of isolated pulses (no other pulse within 40 samples), aligned at the peak
        sel = (k > 20) & (k < ns - 60)
        seg = ws[r[sel][:, None], k[sel][:, None] + np.arange(-10, 50)[None]]
        out[f"shape{c}"] = (seg.mean(0) if len(seg) else np.zeros(60)).tolist()
        P[c] = (r, k)
    # A-B coincidences: |dk| <= 5 samples; accidental from offsets 50-150 samples
    rA, kA = P[0]; rB, kB = P[1]
    keyA = rA * 2000 + kA
    def coin(off_lo, off_hi):
        n = 0
        sB = set((rB * 2000 + kB).tolist())
        for d in range(off_lo, off_hi + 1):
            n += sum(1 for v in (keyA + d).tolist() if v in sB)
        return n
    out["coin"] = coin(-5, 5); out["acc"] = (coin(50, 60) + coin(-60, -50)) / 2
    return out
if __name__ == "__main__":
    runs = [int(x) for x in sys.argv[1:]]
    jobs = [(r, f) for r in runs for f in prd.run_files(r)]
    with ProcessPoolExecutor(32) as ex:
        R = list(ex.map(one, jobs))
    json.dump(R, open("ledscan/scan_%s.json" % "_".join(map(str, [runs[0], runs[-1]])), "w"))
    print(len(R), "files")
