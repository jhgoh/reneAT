import os, sys, datetime, numpy as np, prd, matplotlib
from concurrent.futures import ProcessPoolExecutor
from afterpulse_dark import count_file, DT, DT_FLAT, PC_PER_ADC_SAMPLE
matplotlib.use("Agg"); import matplotlib.pyplot as plt
run = int(sys.argv[1]); step = int(sys.argv[2])
fs = prd.run_files(run)[::step]
spe = [0.98 / PC_PER_ADC_SAMPLE, 1.14 / PC_PER_ADC_SAMPLE]
with ProcessPoolExecutor(32) as ex:
    outs = list(ex.map(count_file, [(f, spe) for f in fs]))
x = np.sqrt(DT[1:] * DT[:-1]); fl = x > DT_FLAT
T, R = [], []
for f, o in zip(fs, outs):
    if "res" not in o: continue
    sub = prd.subrun_of(f); raw = f"/store/cpnr-data/RENE/RAW/{run:06d}/FADC_{run:06d}.root.{sub:05d}"
    if not os.path.exists(raw): continue
    T.append(datetime.datetime.fromtimestamp(os.path.getmtime(raw)))
    r = []
    for c in (0, 1):
        h = o["res"][c]; n = h["sadc_nonsat_nrec"][fl].sum() + h["fadc_nonsat_nrec"][fl].sum()
        p = h["sadc_nonsat_pos0_n"][fl].sum() + h["fadc_nonsat_pos0_n"][fl].sum() - h["sadc_nonsat_neg0_n"][fl].sum() - h["fadc_nonsat_neg0_n"][fl].sum()
        r.append(p / max(n, 1) / h["L"] * 1e3)
    R.append(r)
R = np.array(R); hr = np.array([t.hour + t.minute / 60 for t in T])
fig, ax = plt.subplots(1, 2, figsize=(18, 5))
for c in (0, 1):
    ax[0].plot(T, R[:, c], ".", label=f"PMT {'AB'[c]}")
    hb = np.arange(0, 25, 2); m = [R[(hr >= a) & (hr < b), c].mean() for a, b in zip(hb[:-1], hb[1:])]
    ax[1].plot(hb[:-1] + 1, m, "o-", label=f"PMT {'AB'[c]}")
ax[0].set_ylabel("single-pulse rate >= 5 ADC [kHz]"); ax[0].set_title(f"run {run}: rate vs time (each point one subrun)"); ax[0].legend()
ax[1].set_xlabel("hour of day (KST)"); ax[1].set_ylabel("mean rate [kHz]"); ax[1].set_title("by hour of day"); ax[1].legend()
fig.autofmt_xdate(); fig.tight_layout(); fig.savefig(f"daynight_{run}.png", dpi=70)
for c in (0, 1):
    print("AB"[c], "first day %.0f, last day %.0f kHz;" % (R[:len(R)//13, c].mean(), R[-len(R)//13:, c].mean()),
          "by hour:", " ".join(f"{m:.0f}" for m in [R[(hr >= a) & (hr < a + 4), c].mean() for a in range(0, 24, 4)]))
