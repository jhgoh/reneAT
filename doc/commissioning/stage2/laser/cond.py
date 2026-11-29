"""Split non-prompt pulses by whether the event has a prompt pulse: PMT-correlated (late/afterpulse) vs laser light."""
import sys, json, numpy as np, uproot, prd
from concurrent.futures import ProcessPoolExecutor
from spe import edge, _pulses
TB = np.arange(-600, 1300, 5.0)
def one(args):
    f, t0 = args
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_2"])
    w = prd.waveform(a, 0).astype(float); tr = prd.waveform(a, 2).astype(float); ns = w.shape[1]
    be = np.median(w[:, 20:250:2], 1); bo = np.median(w[:, 21:250:2], 1)
    ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
    trs = tr - np.median(tr[:, :200], 1)[:, None]; tt = edge(trs, np.argmax(trs, 1), 0.5)
    ok = np.abs(ws[:, 20:250]).max(1) < 30; ws, tt = ws[ok], tt[ok]
    r, k, q = _pulses(ws[:, :ns - 14], 5.0); s = k > 6; r, k, q = r[s], k[s], q[s]
    dt = (edge(ws, k, 0.2, r) - tt[r]) * 2.0 - t0
    pr = np.abs(dt) < 6
    has = np.zeros(len(ws), bool); has[r[pr]] = True
    big = np.zeros(len(ws), bool); qpe = np.zeros(len(ws)); np.add.at(qpe, r[pr], q[pr])
    o = {"n": len(ws), "nwith": int(has.sum()), "npr": int(pr.sum())}
    o["h_with"] = np.histogram(dt[has[r] & ~pr], TB)[0]; o["h_without"] = np.histogram(dt[~has[r]], TB)[0]
    o["qsum_with"] = float(qpe[has].sum())
    return o
if __name__ == "__main__":
    S = {o["run"]: o for o in json.load(open("spe_sel.json"))}
    runs = [int(x) for x in sys.argv[1:]]
    jobs = [(r, f, S[r]["t0"]) for r in runs for f in prd.run_files(r)[:4]]
    with ProcessPoolExecutor(24) as ex:
        outs = list(ex.map(one, [(f, t0) for _, f, t0 in jobs]))
    tc = 0.5 * (TB[1:] + TB[:-1]); res = {}
    for r in runs:
        oo = [o for j, o in zip(jobs, outs) if j[0] == r]
        n = sum(o["n"] for o in oo); nw = sum(o["nwith"] for o in oo); npr = sum(o["npr"] for o in oo)
        hw = sum(o["h_with"] for o in oo) / nw / 5.0 * 1e3       # per event per us
        ho = sum(o["h_without"] for o in oo) / (n - nw) / 5.0 * 1e3
        d = hw - ho                                                # excess in events with a prompt pulse (per event)
        def W(a, lo, hi): m = (tc > lo) & (tc < hi); return a[m].sum() * 5e-3
        print(f"{r} {S[r]['hv']:.0f}V occ {nw/n:.3f}: rate per us without prompt: pre {ho[(tc>-450)&(tc<-60)].mean():.4f}, +15..100 {ho[(tc>15)&(tc<100)].mean():.4f}, 100..1100 {ho[(tc>100)&(tc<1100)].mean():.4f} | "
              f"excess per prompt event: +15..100 ns {W(d,15,100):.4f}, 100..1100 ns {W(d,100,1100):.4f}, -30..-8 {W(d,-30,-8):.4f}")
        res[r] = {"tc": tc.tolist(), "with": hw.tolist(), "without": ho.tolist(), "hv": S[r]["hv"]}
    json.dump(res, open("cond.json", "w"))
