#!/usr/bin/env python3
"""Long-time readout response: pedestal shift of an event versus time since the previous trigger, per unit charge
of the previous event. r(dt) = <Ped - Ped_ref> / <Qsum_prev> [per sample, per ADC x sample of the previous pulse],
Ped_ref = mean pedestal of events more than 3 ms after the previous trigger. From the stage-3 ntuples (QSUM).
Caveat: only the previous trigger is used; bursty sources (Cf252 fission) pile several pulses before an event.

    longtime.py OUT.json RUN ...
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../stage3/energy"))
import prd
from common import load

DT = [1, 3, 10, 30, 100, 300, 1000, 3000]
QP = ((2e4, 1e5), (1e5, 1e7))


def main():
    R = {"dt_bins_us": DT, "Qprev_bins": QP}
    for run in map(int, sys.argv[2:]):
        t, m = load(run); T = np.zeros(len(t["Entry"]))
        for sr in np.unique(t["SubRun"]):
            k = t["SubRun"] == sr; T[k] = prd.TCBClock().times(np.asarray(t["TCBTRGTime"][k], float)) / 1e3 + 1e10 * sr
        o = np.argsort(T, kind="stable"); dt = np.r_[np.inf, np.diff(T[o])]
        R[run] = {}
        for c, p in ((0, "A"), (1, "B")):
            ped = t[f"Ped_{c}"][o]; qp = np.r_[0, t[f"Qsum_{c}"][o][:-1]]
            ref = (dt > 3000) & (dt < 1e6); base = np.mean(ped[ref]) if ref.sum() > 100 else np.mean(ped[dt > 1000])
            for lo, hi in QP:
                r, n = [], []
                for i in range(len(DT) - 1):
                    k = (dt >= DT[i]) & (dt < DT[i + 1]) & (qp > lo) & (qp < hi); n.append(int(k.sum()))
                    r.append(float(np.mean(ped[k] - base) / np.mean(qp[k])) if k.sum() > 50 else None)
                R[run][f"{p}_{lo:.0e}"] = {"r_per_sample": r, "n": n}
                print(f"{run} {p} Qprev {lo:.0e}-{hi:.0e}: r x1e6 " + " ".join("    -" if v is None else f"{v * 1e6:+6.2f}" for v in r))
    json.dump(R, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
