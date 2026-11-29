"""Pulse shapes per period: big pulses (aligned at 20% leading edge) and in-situ single p.e. (pre-trigger window),
plus LED single p.e. Per-pulse metrics saved for the odd-pulse search."""
import json, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, uproot
import prd
from qsum import _clipped_mean

RUNS = [(1704, "2025-01"), (4185, "2026-05 Cs"), (4223, "2026-06-0x AmBe"), (4230, "06-12 no src"), (4237, "06-14 no src"),
        (4302, "2026-08 IBD"), (4370, "2026-10 IBD")]
PRE, POST = 20, 280                    # samples around the 20% edge
HB = [(15, 50), (50, 200), (200, 800), (800, 3000)]
SP_PRE, SP_POST = 10, 90


def baseline(w, n=100):
    pe = _clipped_mean(w[:, 0:n:2], 4.0); po = _clipped_mean(w[:, 1:n:2], 4.0)
    return w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], pe[:, None], po[:, None])


def edge(ws, lo, hi, frac=0.2):
    seg = ws[:, lo:hi]; h = seg.max(1); pk = seg.argmax(1)
    above = seg >= (frac * h)[:, None]
    # first crossing before the peak: last sample below threshold before the peak, +1
    idx = np.arange(seg.shape[1])[None]
    below_before = (~above) & (idx < pk[:, None])
    le = np.where(below_before.any(1), seg.shape[1] - 1 - np.argmax(below_before[:, ::-1], 1) + 1, 0)
    return h, pk + lo, le + lo


def one(args):
    run, c = args
    fs = prd.run_files(run); picks = [fs[len(fs) // 3], fs[2 * len(fs) // 3]]
    W = []
    for f in picks:
        try:
            a = uproot.open(f)["Event"].arrays([f"F_Waveform_{c}"], entry_stop=25000)
            W.append(prd.waveform(a, c))
        except Exception:
            pass
    w = np.concatenate(W); raw_max = w.max(1)
    w0 = w - np.median(w[:, :40], 1, keepdims=True)
    big0 = w0.max(1) > 50
    pos = int(np.median(w0[big0].argmax(1))) if big0.sum() > 100 else 200      # trigger pulse position of this run
    nped = min(100, pos - 60)
    ws = baseline(w, nped); n = ws.shape[1]
    out = {"run": run, "c": c, "n": len(ws), "pos": pos, "nped": nped}
    h, pk, le = edge(ws, pos - 50, min(n, pos + 150))
    quiet = ws[:, :nped].max(1) < 5
    ok = quiet & (raw_max < 4095) & (h > 10) & (le - PRE >= nped) & (le + POST <= n)
    idx = np.arange(-PRE, POST)
    seg = ws[np.where(ok)[0][:, None], le[ok][:, None] + idx[None]]
    hh = h[ok]
    q = seg.sum(1)
    met = {"h": hh, "q": q,
           "fwhm": ((seg >= 0.5 * hh[:, None]).sum(1)).astype(float),
           "q16": seg[:, PRE - 4:PRE + 12].sum(1) / q, "q80": seg[:, PRE - 4:PRE + 76].sum(1) / q,
           "qwin": np.array([ws[i, le_ - PRE:pos + 147].sum() for i, le_ in zip(np.where(ok)[0], le[ok])]) / np.array([ws[i, le_ - PRE:].sum() for i, le_ in zip(np.where(ok)[0], le[ok])]),
           "late": seg[:, PRE + 40:].sum(1) / q, "under": seg[:, PRE + 10:].min(1) / hh,
           "second": np.array([s[PRE + 15:].max() for s in seg]) / hh, "pk_minus_le": (pk - le)[ok].astype(float)}
    out["met"] = {k: v.tolist() for k, v in met.items()}
    out["mean"] = {}
    for lo, hi in HB:
        m = (hh >= lo) & (hh < hi)
        if m.sum() > 30:
            out["mean"][f"{lo}-{hi}"] = {"n": int(m.sum()), "shape": (seg[m] / q[m][:, None]).mean(0).tolist()}
    # in-situ single p.e.: isolated pulses peaking in samples 12-90, window up to peak+90 (< trigger pulse ~190)
    end = pos - 25                                                     # stay clear of the trigger pulse
    lo, hi = 12, end - SP_POST
    if hi <= lo:
        out["spe"] = {"n": 0, "shape": [], "q16": None, "q90": None}; return out
    k = np.arange(lo, hi)
    wr = w - np.median(w[:, :end], 1, keepdims=True)
    pks = k[wr[:, lo:hi].argmax(1)]; hs = wr[np.arange(len(wr)), pks]
    ii = np.arange(end)[None]
    outside = (ii < pks[:, None] - SP_PRE) | (ii >= pks[:, None] + SP_POST)
    other = (wr[:, :end] >= 5) & ((ii < pks[:, None] - 5) | (ii >= pks[:, None] + 16))
    sel = (hs >= 5) & (hs < 25) & ~other.any(1)
    # baseline per parity from the samples outside the pulse window only (no bias from the pulse itself)
    wsel = w[sel][:, :end].astype(float); osel = outside[sel]
    par = (np.arange(end) % 2 == 0)[None]
    be = np.nansum(np.where(osel & par, wsel, 0), 1) / (osel & par).sum(1)
    bo = np.nansum(np.where(osel & ~par, wsel, 0), 1) / (osel & ~par).sum(1)
    sidx = np.arange(-SP_PRE, SP_POST)
    rows = np.arange(sel.sum())[:, None]; cols = pks[sel][:, None] + sidx[None]
    sseg = wsel[rows, cols] - np.where(cols % 2 == 0, be[:, None], bo[:, None])
    out["spe"] = {"n": int(sel.sum()), "shape": sseg.mean(0).tolist() if sel.sum() else [],
                  "q16": float(sseg[:, SP_PRE - 4:SP_PRE + 12].sum(1).mean()) if sel.sum() else None,
                  "q90": float(sseg.sum(1).mean()) if sel.sum() else None}
    return out


def led(args):
    run, c = args
    a = uproot.open(prd.run_files(run)[0])["Event"].arrays([f"F_Waveform_{c}"], entry_stop=30000)
    ws = baseline(prd.waveform(a, c), 200); n = ws.shape[1]
    pk = 320 + ws[:, 320:440].argmax(1); h = ws[np.arange(len(ws)), pk]
    ii = np.arange(n)[None]
    other = (ws >= 5) & ((ii < pk[:, None] - 5) | (ii >= pk[:, None] + 16)) & (ii >= 200) & (ii < pk[:, None] + 300)
    sel = (h >= 5) & ~other.any(1)
    seg = ws[np.where(sel)[0][:, None], pk[sel][:, None] + np.arange(-SP_PRE, 300)[None]]
    return {"run": run, "c": c, "n": int(sel.sum()), "h_median": float(np.median(h[sel])), "shape": seg.mean(0).tolist(),
            "q16": float(seg[:, SP_PRE - 4:SP_PRE + 12].sum(1).mean()), "q90": float(seg[:, :SP_PRE + 90].sum(1).mean()),
            "q300": float(seg.sum(1).mean())}


if __name__ == "__main__":
    with ProcessPoolExecutor(16) as ex:
        res = list(ex.map(one, [(r, c) for r, _ in RUNS for c in (0, 1)]))
        lres = list(ex.map(led, [(r, c) for r in (3596, 3599, 3604) for c in (0, 1)]))
    json.dump({"runs": res, "led": lres}, open("shape.json", "w"))
    for r in res:
        m = {k: np.array(v) for k, v in r["met"].items()}; b = (m["h"] >= 200) & (m["h"] < 800)
        print(f"{r['run']} {'AB'[r['c']]}: big {b.sum():5d} fwhm {np.median(m['fwhm'][b]):.0f} pk-le {np.median(m['pk_minus_le'][b]):.0f}"
              f" q16 {np.median(m['q16'][b]):.2f} q80 {np.median(m['q80'][b]):.2f} inQsum {np.median(m['qwin'][b]):.3f} pos {r['pos']}"
              f" late {np.median(m['late'][b]):.3f} under {np.median(m['under'][b]):.3f} second {np.median(m['second'][b]):.3f}"
              f" | spe n {r['spe']['n']} q16/q90 {r['spe']['q16'] / r['spe']['q90'] if r['spe']['q90'] else float('nan'):.2f}")
    for r in lres:
        print(f"LED {r['run']} {'AB'[r['c']]}: n {r['n']} h {r['h_median']:.1f} q16/q90 {r['q16'] / r['q90']:.2f} q16/q300 {r['q16'] / r['q300']:.2f} q90/q300 {r['q90'] / r['q300']:.2f}")
