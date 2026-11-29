"""Is the PMT A echo shape tied to the trigger? (1) shape by EventType, (2) untriggered pulses before the trigger,
(3) run 4232 sub-runs around the change (same DAQ config)."""
import numpy as np, uproot, prd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 12})
fig, ax = plt.subplots(1, 3, figsize=(21, 6))
run = 4370
fs = prd.run_files(run)
W, ET = [], []
for f in fs[len(fs)//4::max(1, len(fs)//6)][:6]:
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "EventType"], entry_stop=30000)
    W.append(prd.waveform(a, 0)); ET.append(np.asarray(a.EventType))
w = np.concatenate(W); et = np.concatenate(ET)
w = w - np.median(w[:, :40], 1, keepdims=True)
t = np.arange(w.shape[1]) * 2
# (1) by event type: trigger pulse
for e in (1, 3):
    s = (et == e) & (w[:, 150:350].max(1) > 100) & (w.max(1) < 3900)
    n = w[s] / w[s][:, 150:350].max(1, keepdims=True)
    ax[0].plot(t, np.median(n, 0), label=f"EventType {e} ({s.sum()})")
    print("ET", e, s.sum())
ax[0].set_xlim(300, 990); ax[0].set_title(f"{run} PMT A: trigger pulse by trigger type (median)"); ax[0].legend(); ax[0].set_xlabel("time in record [ns]")
# (2) pulses well before the trigger pulse (not what fired the trigger), aligned at their own 30% edge
seg = w[:, 5:60]; h = seg.max(1)
cand = (h > 25) & (w.max(1) < 3900)
e0 = 5 + (seg >= 0.3 * h[:, None]).argmax(1)
ok = cand & (e0 >= 10) & (e0 <= 40)
idx = np.arange(-10, 140)
P = w[np.where(ok)[0][:, None], e0[ok][:, None] + idx[None]]
P = P / P[:, :40].max(1, keepdims=True)
ax[1].plot(idx * 2, np.median(P, 0), "k-", label=f"median of {ok.sum()} pre-trigger pulses")
ax[1].fill_between(idx * 2, *np.percentile(P, [16, 84], 0), alpha=0.3)
s = (w[:, 150:350].max(1) > 100) & (w.max(1) < 3900)
tr = w[s]; le = 150 + (tr[:, 150:350] >= 0.3 * tr[:, 150:350].max(1, keepdims=True)).argmax(1)
T = tr[np.arange(len(tr))[:, None], le[:, None] + idx[None]]; T = T / T[:, :40].max(1, keepdims=True)
ax[1].plot(idx * 2, np.median(T, 0), "r--", label="trigger pulses, same alignment")
ax[1].set_title(f"{run} PMT A: pulses that did not make the trigger (samples 10-40)"); ax[1].legend(); ax[1].set_xlabel("time from own edge [ns]")
print("pre-trigger pulses", ok.sum())
# (3) run 4232: sub-run by sub-run, fraction of slow (echo) pulses, same configuration all along
f2 = prd.run_files(4232); xs, ys = [], []
for f in f2:
    try:
        a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "EventType"], entry_stop=3000)
    except Exception:
        continue
    v = prd.waveform(a, 0); v = v - np.median(v[:, :40], 1, keepdims=True)
    s = (np.asarray(a.EventType) != 2) & (v[:, 150:350].max(1) > 100) & (v.max(1) < 3900)
    if s.sum() < 20: continue
    v = v[s]; pk = 150 + v[:, 150:350].argmax(1); e = 150 + (v[:, 150:350] >= 0.3 * v[:, 150:350].max(1, keepdims=True)).argmax(1)
    xs.append(prd.subrun_of(f)); ys.append(((pk - e) > 20).mean())
ax[2].plot(xs, ys, "o-"); ax[2].set_xlabel("sub-run of run 4232 (one DAQ configuration)"); ax[2].set_ylabel("fraction of echo-type A pulses")
ax[2].set_title("run 4232: when the A shape changed")
print(list(zip(xs, np.round(ys, 2))))
fig.tight_layout(); fig.savefig("trigger_test.png", dpi=65)
