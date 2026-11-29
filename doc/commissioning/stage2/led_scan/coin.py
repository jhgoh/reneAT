import sys, numpy as np, uproot, prd
sys.path.insert(0, "/users/hep/jhgoh/work/RENE/reneAT/analysis/pmt")
from afterpulse_singles import _pulses
def run(r, nf=4):
    DK, QA, QB_, HA, HB = [], [], [], [], []
    nrec = 0; nA = nB = 0
    for f in prd.run_files(r)[:nf]:
        a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"], entry_stop=30000)
        P = []
        for c in (0, 1):
            w = prd.waveform(a, c); ns = w.shape[1]
            be = np.median(w[:, 20:330:2], 1); bo = np.median(w[:, 21:330:2], 1)
            ws = w - np.where((np.arange(ns) % 2 == 0)[None], be[:, None], bo[:, None])
            seg = ws[:, 20:330]
            rr, kk, qq = _pulses(seg, 5.0); P.append((rr, kk, qq, seg[rr, kk]))
        nrec += len(seg); nA += len(P[0][0]); nB += len(P[1][0])
        dB = {}
        for i, (r_, k_) in enumerate(zip(P[1][0], P[1][1])): dB.setdefault(r_, []).append(i)
        for i, (r_, k_) in enumerate(zip(P[0][0], P[0][1])):
            for j in dB.get(r_, []):
                dk = P[1][1][j] - k_
                if abs(dk) <= 30:
                    DK.append(dk); QA.append(P[0][2][i]); QB_.append(P[1][2][j]); HA.append(P[0][3][i]); HB.append(P[1][3][j])
    DK = np.array(DK); QA = np.array(QA); QB_ = np.array(QB_)
    L = 0.62
    print(f"{r} HV {sh[r]['PMT-A HV (V)']}: rates A {nA/nrec/L*1e3:.1f} B {nB/nrec/L*1e3:.1f} kHz; pairs |dk|<=30: {len(DK)}")
    print("   dk histogram (-30..30 by 2 samples):", np.histogram(DK, np.arange(-31, 32, 2))[0].tolist())
    m = np.abs(DK) <= 3
    print(f"   coincident (|dk|<=3): {m.sum()} -> {m.sum()/nrec/L*1e3:.2f} kHz; median charge A {np.median(QA[m]):.0f} B {np.median(QB_[m]):.0f}; "
          f"median height A {np.median(np.array(HA)[m]):.1f} B {np.median(np.array(HB)[m]):.1f}; frac A charge > 3 x SPE-ish(150*g) ?")
    return QA[m], QB_[m]
import runsheet; sh = runsheet.RunSheet()
for r in (3739, 3745, 3757, 3769, 3782):
    run(r)
