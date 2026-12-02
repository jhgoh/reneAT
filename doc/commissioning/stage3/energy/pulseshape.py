#!/usr/bin/env python3
"""Pulse shape of gammas (Cs137) and AmBe prompt events (proton recoil + 4.4 MeV gamma), data and renesim MC, same code.

Measured per sample (reneAT QSUM, default config: tail window [300, 350) samples, Rtail = Qtail/Qsum):
- gamma: centre Cs137, events in the G peak +- 1 sigma with |a| < 0.1. Data: background runs subtracted (livetime).
- AmBe: prompt events followed by a capture-like event (n-H G 1050-1400 or n-Gd 3300-4600) within 2-200 us.
  Accidentals subtracted with the same tag in 1002-1200 us. Reference gammas in the same run: n-H-like events preceded by an event within 2-200 us (accidentals
  subtracted the same way); the G window alone also holds prompt proton recoils.
Output per class: Rtail histograms (A, B, mean of A and B), mean waveform per PMT (each event normalised to its Qsum,
aligned on the 20 % leading edge of A+B), Rtail median vs G; for AmBe also the 4.4 MeV peak vs Rtail cut.
G = 2 sqrt(nA nB) after the B/A efficiency symmetrisation (data 1.185 from effasym, MC the efficiency set ratio).

    pulseshape.py data|data-cs|data-ambe|data-src|data-cf OUT.json
    pulseshape.py mc OUT.json LABEL KIND FILE...      (KIND gamma[:G_LO]|ambe|capture|capture_window; MC PRD, May efficiency set)
gamma: G_LO is the lower limit of the peak search (Co60 900, Na22 850, Zn65 350, Ge68 300; default 150 for Cs137).
capture_window: single-capture MC with nothing before the capture (G window only).
Rtail_le: tail [edge+107, edge+157) / [edge-93, edge+157) per event (same as the fixed QSUM windows for the data
median edge 193), so a global time offset between data and MC does not enter; computed in the waveform pass.
wave_own: per-PMT mean waveform aligned on that PMT's own 20 % edge (linear interpolation between samples, sub-sample
shift), so an A-B time offset does not distort the leading-edge shape; edge_dAB: per-event A - B own-edge time [ns].
Also per class: Height/Qsum median per PMT (pulse width). n-Gd captures: G 3300-4600, no saturated pulse.
"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import ntuple, prd
from common import load, SPE
from srcmc import INSITU, BKG, fit_peak

R_DATA = 1.185                       # eps_B/eps_A, May, effasym
EFF_MAY = (0.736, 0.899)
SPE_MC = 46.2
PRE, POST = 20, 180                  # mean-waveform window around the leading edge [samples]
LE_SIG, LE_TAIL = (-93, 157), (107, 157)   # edge-referenced windows [samples from the 20 % A+B edge]; equal to the
                                           # fixed QSUM windows [100,350), [300,350) for the data median edge 193
RB = np.linspace(-0.01, 0.05, 121)   # Rtail bins
HQB = np.linspace(0.015, 0.06, 451)  # Height/Qsum bins [1/sample]
DTB = np.linspace(-40, 40, 801)      # A - B own 20 % edge time bins [ns]
GB = np.arange(0, 4000, 20)
GPROF = [0, 300, 600, 900, 1200, 1500, 1800, 2100, 2400, 2700, 3000]
TAG, OFF = (2.0, 200.0), (1002.0, 1200.0)   # us
CUTS = (None, 0.010, 0.008, -0.012)          # Rtail < c (negative: Rtail > |c|)


def feats(t, gains, rsym):
    nA, nB = t["Qsum_0"] / gains[0], t["Qsum_1"] / gains[1] / rsym
    with np.errstate(all="ignore"):
        G = 2 * np.sqrt(np.clip(nA, 0, None) * np.clip(nB, 0, None)); a = (nB - nA) / (nA + nB)
    s = (t["EventType"] == 1) & (t["Height_0"] < 3800) & (t["Height_1"] < 3800) & (t["Qsum_0"] > 0) & (t["Qsum_1"] > 0)
    return s, G, a, 0.5 * (t["Rtail_0"] + t["Rtail_1"])


def times_us(t):
    """Elapsed time per event [us], clock restarted for every sub-run (data) or file (MC)."""
    T = np.zeros(len(t["Entry"]))
    for sr in np.unique(t["SubRun"]):
        k = t["SubRun"] == sr
        T[k] = prd.TCBClock().times(np.asarray(t["TCBTRGTime"][k], float)) / 1e3 + 1e9 * sr
    return T


def ambe_tags(t, s, G):
    T = times_us(t)
    dl = s & (((G > 3300) & (G < 4600)) | ((G > 1050) & (G < 1400)))
    Td = np.sort(T[dl])
    out = []
    for lo, hi in (TAG, OFF):
        j = np.searchsorted(Td, T + lo); ok = j < len(Td); m = np.zeros(len(T), bool)
        m[ok] = (Td[j[ok]] - T[ok]) < hi - lo
        out.append(s & m & ~dl)
    w = (TAG[1] - TAG[0]) / (OFF[1] - OFF[0])
    return out[0], out[1], w, dl


def delayed_tags(t, s, dl):
    """Capture-like events with a preceding selected event 2-200 us before (on) or 1002-1200 us before (off)."""
    T = times_us(t); Tp = np.sort(T[s])
    out = []
    for lo, hi in (TAG, OFF):
        j = np.searchsorted(Tp, T - lo, side="right") - 1; ok = j >= 0; m = np.zeros(len(T), bool)
        m[ok] = (T[ok] - Tp[j[ok]]) < hi
        out.append(dl & m)
    return out


def wmedian(x, h):
    c = np.cumsum(np.clip(h, 0, None)); return float(np.interp(0.5 * c[-1], c, x)) if c[-1] > 0 else float("nan")


def _wave_one(args):
    """Sum of Qsum-normalised, leading-edge-aligned waveforms of the given entries of one file, per PMT."""
    fn, entries, w = args
    import uproot, awkward as ak
    from qsum import QSumConfig
    cfg = QSumConfig(); entries = np.asarray(entries); w = np.asarray(w, float)
    tot = np.zeros((2, PRE + POST)); n = 0.0
    hle = np.zeros((3, len(RB) - 1)); own = np.zeros((2, PRE + POST)); hdt = np.zeros(len(DTB) - 1)
    with uproot.open(fn) as f:
        tree = f["Event"]
        lo, hi = int(entries.min()), int(entries.max()) + 1
        arr = tree.arrays(["F_Waveform_0", "F_Waveform_1"], entry_start=lo, entry_stop=hi, library="ak")
    idx = entries - lo
    ws = []; raw = []
    for c in (0, 1):
        x = ak.to_numpy(arr[f"F_Waveform_{c}"])[idx].astype(float)
        pw = x[:, cfg.ped1:cfg.ped2]
        even = (np.arange(x.shape[1]) % 2 == 0)[None]
        ped = np.where(even, pw[:, 0::2].mean(1)[:, None], pw[:, 1::2].mean(1)[:, None])
        x = x - ped; raw.append(x)
        q = x[:, cfg.sig1:cfg.sig2].sum(1)
        ws.append(x / np.where(q > 0, q, np.nan)[:, None])
    sm = ws[0] + ws[1]
    seg = sm[:, cfg.sig1:cfg.sig2]
    mx = np.nanmax(seg, 1)
    le = np.argmax(seg >= 0.2 * mx[:, None], 1) + cfg.sig1
    ns = ws[0].shape[1]
    fe = []                                     # own 20 % edge per PMT, fractional sample
    for c in (0, 1):
        sc = ws[c][:, cfg.sig1:cfg.sig2]; mc = np.nanmax(sc, 1)
        k = np.argmax(sc >= 0.2 * mc[:, None], 1); km = np.maximum(k - 1, 0); r_ = np.arange(len(k))
        y0, y1 = sc[r_, km], sc[r_, k]
        fr = np.where((k > 0) & (y1 > y0), (0.2 * mc - y0) / np.where(y1 > y0, y1 - y0, 1), 0.0)
        fe.append(cfg.sig1 + km + fr)
    xs = np.arange(ns, dtype=float); grid = np.arange(-PRE, POST, dtype=float)
    for i in range(len(idx)):
        a0 = le[i] - PRE
        if a0 < 0 or a0 + PRE + POST > ns or not np.isfinite(mx[i]):
            continue
        for c in (0, 1):
            tot[c] += w[i] * ws[c][i, a0:a0 + PRE + POST]
        n += w[i]
        for c in (0, 1):
            own[c] += w[i] * np.interp(fe[c][i] + grid, xs, ws[c][i], left=0.0, right=0.0)
        d = (fe[0][i] - fe[1][i]) * 2.0
        hdt[min(max(np.searchsorted(DTB, d) - 1, 0), len(DTB) - 2)] += w[i]
        s0, s1 = le[i] + LE_SIG[0], le[i] + LE_SIG[1]
        if s0 >= 0 and s1 <= ns:
            r = [raw[c][i, le[i] + LE_TAIL[0]:le[i] + LE_TAIL[1]].sum() / raw[c][i, s0:s1].sum() for c in (0, 1)]
            for j, v in enumerate((r[0], r[1], 0.5 * (r[0] + r[1]))):
                hle[j, min(max(np.searchsorted(RB, v) - 1, 0), len(RB) - 2)] += w[i]
    return tot, n, hle, own, hdt


def mean_wave(jobs, pool):
    """jobs: list of (file, entries, weights). Returns normalised mean shapes (2, PRE+POST) and the weight sum."""
    tot = np.zeros((2, PRE + POST)); n = 0.0; hle = np.zeros((3, len(RB) - 1))
    own = np.zeros((2, PRE + POST)); hdt = np.zeros(len(DTB) - 1)
    for a, b, h, o, d in pool.map(_wave_one, [j for j in jobs if len(j[1])]):
        tot += a; n += b; hle += h; own += o; hdt += d
    return (tot / n if n > 0 else tot), n, hle, (own / n if n > 0 else own), hdt


def jobs_for(t, files, mask, weight):
    """Group the selected ntuple rows by source file. files: SubRun -> path."""
    out = []
    for sr in np.unique(t["SubRun"][mask]):
        k = mask & (t["SubRun"] == sr)
        out.append((files[int(sr)], t["Entry"][k], np.full(k.sum(), weight)))
    return out


def summarise(parts, pool, G_key=None):
    """parts: list of (t, files, mask, weight, G, R) of one class (signal +1, background/accidental negative)."""
    hR = {k: np.zeros(len(RB) - 1) for k in ("A", "B", "AB")}
    hq = {k: np.zeros(len(HQB) - 1) for k in ("A", "B")}
    prof = np.zeros((len(GPROF) - 1, len(RB) - 1)); jobs = []
    for t, files, m, w, G, R in parts:
        hR["A"] += w * np.histogram(t["Rtail_0"][m], RB)[0]
        hR["B"] += w * np.histogram(t["Rtail_1"][m], RB)[0]
        hR["AB"] += w * np.histogram(R[m], RB)[0]
        for c, p in ((0, "A"), (1, "B")):
            hq[p] += w * np.histogram(t[f"Height_{c}"][m] / t[f"Qsum_{c}"][m], HQB)[0]
        for i in range(len(GPROF) - 1):
            k = m & (G > GPROF[i]) & (G < GPROF[i + 1])
            prof[i] += w * np.histogram(R[k], RB)[0]
        if files is not None and pool is not None:
            jobs += jobs_for(t, files, m, w)
    rc = 0.5 * (RB[1:] + RB[:-1])
    out = {"n": float(hR["AB"].sum()), "Rtail_hist": {k: v.tolist() for k, v in hR.items()},
           "Rtail_median": {k: wmedian(rc, v) for k, v in hR.items()},
           "Rtail_vs_G": [wmedian(rc, p) if p.sum() > 30 else None for p in prof],
           "Rtail_vs_G_n": prof.sum(1).tolist(),
           "HQ_median": {k: wmedian(0.5 * (HQB[1:] + HQB[:-1]), v) for k, v in hq.items()}}
    if jobs:
        mw, nw, hle, mo, hdt = mean_wave(jobs, pool)
        out["wave"] = {"A": mw[0].tolist(), "B": mw[1].tolist()}; out["wave_n"] = nw
        out["wave_own"] = {"A": mo[0].tolist(), "B": mo[1].tolist()}
        dc = 0.5 * (DTB[1:] + DTB[:-1]); cdt = np.cumsum(np.clip(hdt, 0, None))
        out["edge_dAB_hist"] = hdt.tolist()
        out["edge_dAB_ns"] = {f"p{q}": float(np.interp(q / 100 * cdt[-1], cdt, dc)) if cdt[-1] > 0 else float("nan")
                              for q in (16, 50, 84)}
        out["Rtail_le_hist"] = {k: hle[j].tolist() for j, k in enumerate(("A", "B", "AB"))}
        out["Rtail_le_median"] = {k: wmedian(rc, hle[j]) for j, k in enumerate(("A", "B", "AB"))}
    return out


def peak_vs_cut(parts, nH):
    x = 0.5 * (GB[1:] + GB[:-1]); res = {}
    for c in CUTS:
        h = np.zeros(len(x))
        for t, _, m, w, G, R in parts:
            k = m if c is None else (m & (R < c) if c > 0 else m & (R > -c))
            h += w * np.histogram(G[k], GB)[0]
        mu, sg = fit_peak(x, h, 1800)
        res["all" if c is None else (f"R<{c}" if c > 0 else f"R>{-c}")] = {"G": float(mu), "sigma": float(sg),
                                                                       "E_nH": float(mu / nH * 2.223)}
    return res


def run_gamma(t, files, gains, rsym, bkg, pool, lo=150):
    """bkg: list of (t, files, weight) already livetime-scaled (weight < 0)."""
    s, G, a, R = feats(t, gains, rsym)
    x = 0.5 * (GB[1:] + GB[:-1]); c = s & (np.abs(a) < 0.1)
    h = np.histogram(G[c], GB)[0].astype(float); parts_b = []
    for tb, fb, wb in bkg:
        sb, Gb, ab, Rb = feats(tb, gains, rsym); cb = sb & (np.abs(ab) < 0.1)
        h += wb * np.histogram(Gb[cb], GB)[0]; parts_b.append((tb, fb, cb, wb, Gb, Rb))
    mu, sg = fit_peak(x, h, lo)
    win = lambda G_: (G_ > mu - sg) & (G_ < mu + sg)
    parts = [(t, files, c & win(G), 1.0, G, R)] + [(tb, fb, cb & win(Gb), wb, Gb, Rb) for tb, fb, cb, wb, Gb, Rb in parts_b]
    out = summarise(parts, pool); out["G_peak"] = float(mu); out["G_sigma"] = float(sg)
    out["bkg_frac"] = float(-sum(p[3] * p[2].sum() for p in parts[1:]) / max(parts[0][2].sum(), 1))
    return out


def run_ambe(t, files, gains, rsym, pool):
    s, G, a, R = feats(t, gains, rsym)
    on, off, w, dl = ambe_tags(t, s, G)
    c = np.abs(a) < 0.1
    x = 0.5 * (GB[1:] + GB[:-1])
    nH = fit_peak(x, np.histogram(G[s & c], GB)[0].astype(float), 1050)[0]
    out = {"nH_G": float(nH), "acc_weight": w}
    base = lambda m: [(t, files, on & c & m, 1.0, G, R), (t, files, off & c & m, -w, G, R)]
    out["prompt_all"] = summarise(base(np.ones(len(G), bool)), None)
    out["prompt_low"] = summarise(base((G > 300) & (G < 1200)), pool)      # proton-rich
    out["prompt_44"] = summarise(base((G > 2100) & (G < 2700)), pool)      # 4.4 MeV gamma region
    don, doff = delayed_tags(t, s, dl); k = c & (G > 1050) & (G < 1400)
    out["capture_nH"] = summarise([(t, files, don & k, 1.0, G, R), (t, files, doff & k, -w, G, R)], pool)
    kg = c & (G > 3300) & (G < 4600)      # s: no saturated pulse
    out["capture_nGd"] = summarise([(t, files, don & kg, 1.0, G, R), (t, files, doff & kg, -w, G, R)], pool)
    out["nH_window_all"] = summarise([(t, None, dl & k, 1.0, G, R)], None)   # old reference: includes prompt events
    out["peak44_vs_cut"] = peak_vs_cut(base(np.ones(len(G), bool)), nH)
    return out


def run_capture(t, files, gains, rsym, pool):
    """Capture-like events (n-H, n-Gd) preceded by an event within 2-200 us (e.g. Cf252), accidentals subtracted."""
    s, G, a, R = feats(t, gains, rsym)
    _, _, w, dl = ambe_tags(t, s, G); don, doff = delayed_tags(t, s, dl); c = np.abs(a) < 0.1; out = {}
    for name, lo, hi in (("capture_nH", 1050, 1400), ("capture_nGd", 3300, 4600)):
        k = c & (G > lo) & (G < hi)
        out[name] = summarise([(t, files, don & k, 1.0, G, R), (t, files, doff & k, -w, G, R)], pool)
    return out


def run_capture_window(t, files, gains, rsym, pool):
    """Single-capture MC (e.g. centre thermal neutrons, nothing before the capture): G window only, same windows,
    |a| < 0.1 and saturation cut as run_capture. Not for data (the windows hold prompt events there)."""
    s, G, a, R = feats(t, gains, rsym); c = s & (np.abs(a) < 0.1); out = {}
    for name, lo, hi in (("capture_nH", 1050, 1400), ("capture_nGd", 3300, 4600)):
        out[name] = summarise([(t, files, c & (G > lo) & (G < hi), 1.0, G, R)], pool)
    return out


SRC_RUNS = {"Co60_4146": (4146, 900), "Zn65_4216": (4216, 350), "Na22_3981": (3981, 850), "Ge68_4226": (4226, 300)}


def data_files(run, t):
    fs = {prd.subrun_of(f): f for f in prd.run_files(run)}
    return {int(sr): fs[int(sr)] for sr in np.unique(t["SubRun"])}


def main():
    mode, outp = sys.argv[1], sys.argv[2]
    gd = (SPE[0] * INSITU[0], SPE[1] * INSITU[1])
    R = {"config": {"tail": "QSUM default, tail [300,350) of [100,350)", "align": "20 % leading edge of A+B", "align_own": "own 20 % edge per PMT, interpolated", "dAB_bins_ns": DTB.tolist(),
                    "pre": PRE, "post": POST, "Rtail_bins": RB.tolist(), "G_prof": GPROF}}
    with ProcessPoolExecutor(32) as pool:
        if mode in ("data", "data-cs"):
            t, m = load(4185); L = float(m["livetime"]); bkg = []
            for b in BKG:
                tb, mb = load(b); bkg.append((tb, data_files(b, tb), -L / float(mb["livetime"])))
            R["Cs137_4185"] = run_gamma(t, data_files(4185, t), gd, R_DATA, bkg, pool)
            print("Cs137", {k: R["Cs137_4185"][k] for k in ("G_peak", "bkg_frac", "Rtail_median")}, flush=True)
        if mode in ("data", "data-ambe"):
            t, m = load(4223)
            R["AmBe_4223"] = run_ambe(t, data_files(4223, t), gd, R_DATA, pool)
        if mode == "data-src":
            bk = [(load(b), b) for b in BKG]
            for name, (run, lo) in SRC_RUNS.items():
                t, m = load(run); L = float(m["livetime"])
                bkg = [(tb, data_files(b, tb), -L / float(mb["livetime"])) for (tb, mb), b in bk]
                R[name] = run_gamma(t, data_files(run, t), gd, R_DATA, bkg, pool, lo)
                print(name, {k: R[name][k] for k in ("G_peak", "bkg_frac", "Rtail_median", "HQ_median")}, flush=True)
        if mode == "data-cf":
            t, m = load(4231)
            R["Cf252_4231"] = run_capture(t, data_files(4231, t), gd, R_DATA, pool)
        if mode == "mc":
            label, kind, files = sys.argv[3], sys.argv[4], sys.argv[5:]
            t, m = ntuple.make(files, verbose=False)
            fmap = dict(enumerate(prd.expand(files)))
            g = (SPE_MC, SPE_MC); rs = EFF_MAY[1] / EFF_MAY[0]
            if kind.startswith("gamma"):
                R[label] = run_gamma(t, fmap, g, rs, [], pool, float(kind.partition(":")[2] or 150))
            elif kind == "capture":
                R[label] = run_capture(t, fmap, g, rs, pool)
            elif kind == "capture_window":
                R[label] = run_capture_window(t, fmap, g, rs, pool)
            else:
                R[label] = run_ambe(t, fmap, g, rs, pool)
    for k, v in R.items():
        if k == "config":
            continue
        for c, d in ([(k, v)] if "Rtail_median" in v else [(f"{k} {c}", d) for c, d in v.items() if isinstance(d, dict) and "Rtail_median" in d]):
            print(f"{c:28} n {d['n']:9.0f}  Rtail median A {d['Rtail_median']['A']:.4f} B {d['Rtail_median']['B']:.4f} "
                  f"AB {d['Rtail_median']['AB']:.4f}  edge-ref {d['Rtail_le_median']['AB'] if 'Rtail_le_median' in d else float('nan'):.4f}  H/Q A {d['HQ_median']['A']:.4f} B {d['HQ_median']['B']:.4f}  vs G: " + " ".join("  -  " if r is None else f"{r:.4f}" for r in d["Rtail_vs_G"]))
            if "edge_dAB_ns" in d:
                e = d["edge_dAB_ns"]
                print(f"{'':28} A-B own edge [ns] median {e['p50']:+.2f}  16-84 % {e['p16']:+.2f} .. {e['p84']:+.2f}")
        if "peak44_vs_cut" in v:
            print(f"{k} n-H G {v['nH_G']:.1f}; 4.4 peak: " + ", ".join(f"{c} {p['G']:.0f} ({p['E_nH']:.2f} MeV)" for c, p in v["peak44_vs_cut"].items()))
    json.dump(R, open(outp, "w"))


if __name__ == "__main__":
    main()
