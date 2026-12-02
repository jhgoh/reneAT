#!/usr/bin/env python3
"""Large-signal loss of PMT B relative to PMT A versus the uncompressed B pulse height (2026, PMT A clean period).

Input: ev.npz from ev.py (per channel H, Q [k-10, k+100), tail charge Qt [k+15, k+100) = 30-200 ns after the peak).
Assumption: the tail 30-200 ns after the peak is not compressed (the loss is driven by the peak current).
- True (uncompressed) height of PMT X estimated from its tail: H_true = Qt_X * <H_X/Qt_X> of 600 < H_X < 1500.
- Loss of B relative to A in the same event: DH = (H_B/Qt_B)/(H_A/Qt_A), DQ = (Q_B/Qt_B)/(Q_A/Qt_A), normalised to
  H_true(B) 600-1500. The emission time profile is common to both PMTs for central events, so physics pulse-shape
  changes (particle type, energy) cancel; A's own loss (if any) does not: DH, DQ = loss_B / loss_A.
- Central events: tail asymmetry (Qt_B/1.2 - Qt_A)/(sum) within 0.05 of its low-height median (no compressed
  quantity in the selection); EventType 1, no ADC saturation, A-B peak samples within 2.
Runs: Cf252 4231 (main), AmBe 4223 (comparison).

    compress.py OUT.json
"""
import json, os, sys
import numpy as np

EV = os.path.join(os.path.dirname(__file__), "../../../../cache/commissioning/stage3/ev.npz")
XB = np.arange(0, 5400, 300)


def curves(d, run):
    m = ((d["run"] == run) & (d["et"] == 1) & ~d["S0"] & ~d["S1"] & (np.abs(d["k0"].astype(int) - d["k1"]) <= 2)
         & (d["Qt0"] > 0) & (d["Qt1"] > 0) & (d["Q0"] > 200))
    at = (d["Qt1"] / 1.2 - d["Qt0"]) / (d["Qt1"] / 1.2 + d["Qt0"])
    mc = m & (np.abs(at - np.median(at[m & (d["H1"] < 1500)])) < 0.05)
    out = {}
    for X, Y, p in ((1, 0, "B"), (0, 1, "A")):
        lo = mc & (d[f"H{X}"] > 600) & (d[f"H{X}"] < 1500)
        x = d[f"Qt{X}"] * np.median(d[f"H{X}"][lo] / d[f"Qt{X}"][lo])
        DH = (d[f"H{X}"] / d[f"Qt{X}"]) / (d[f"H{Y}"] / d[f"Qt{Y}"])
        DQ = (d[f"Q{X}"] / d[f"Qt{X}"]) / (d[f"Q{Y}"] / d[f"Qt{Y}"])
        r = {"n": [], "DH": [], "DQ": [], "H_meas": []}
        for i in range(len(XB) - 1):
            k = mc & (x >= XB[i]) & (x < XB[i + 1]); n = int(k.sum()); r["n"].append(n)
            for lab, D in (("DH", DH), ("DQ", DQ), ("H_meas", d[f"H{X}"])):
                r[lab].append(float(np.median(D[k])) if n > 80 else None)
        ref = [i for i in range(len(XB) - 1) if 600 <= XB[i] < 1500 and r["DH"][i] is not None]
        for lab in ("DH", "DQ"):
            c = np.mean([r[lab][i] for i in ref])
            r[lab] = [None if v is None else v / c for v in r[lab]]
        out[p] = r
    return out


def main():
    d = dict(np.load(EV))
    R = {"H_true_bins": XB.tolist(), "doc": __doc__.split("\n\n")[0] + " " + __doc__.split("\n\n")[1]}
    print("H_true bins  " + " ".join(f"{v:6d}" for v in XB[:-1]))
    for run in (4231, 4223):
        c = curves(d, run); R[str(run)] = c
        for p in ("B", "A"):
            for lab in ("DH", "DQ", "H_meas"):
                print(f"{run} {p} {lab:6} " + " ".join("     -" if v is None else (f"{v:6.0f}" if lab == "H_meas" else f"{v:6.3f}")
                                                     for v in c[p][lab]))
            print(f"{run} {p} n      " + " ".join(f"{v:6d}" for v in c[p]["n"]))
    json.dump(R, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
