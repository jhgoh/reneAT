import json, glob, datetime, numpy as np, runsheet, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.dates as mdates
sh = runsheet.RunSheet()
R = json.load(open(glob.glob("ledscan/scan_*.json")[0]))
run_of = lambda o: int(o["file"].split("PRD_")[1][:6])
import re
def dur_min(d):
    h = re.search(r"(\d+)h", d); m = re.search(r"(\d+)m", d); dd = re.search(r"(\d+)d", d)
    return (int(dd.group(1)) * 1440 if dd else 0) + (int(h.group(1)) * 60 if h else 0) + (int(m.group(1)) if m else 0)
nf = {}
for o in R: nf[run_of(o)] = max(nf.get(run_of(o), 0), o["sub"] + 1)
def tstart(o):
    x = sh[run_of(o)]; d = x["Start Date (YYYY-MM-DD)"].replace(" ", "").rstrip("."); d = d.replace(".", "-")
    t0 = datetime.datetime.strptime(d + " " + x["Start Time (hh:mm)"], "%Y-%m-%d %H:%M")
    return t0 + datetime.timedelta(minutes=dur_min(x["Duration"]) * (o["sub"] + 0.5) / nf[run_of(o)])
for o in R: o["t"] = tstart(o)
fig, ax = plt.subplots(3, 1, figsize=(24, 14), sharex=True)
t = np.array([o["t"] for o in R])
hv = np.array([float(sh[run_of(o)]["PMT-A HV (V)"]) for o in R])
for c in (0, 1):
    rate = np.array([(o[f"np{c}"] - o[f"nn{c}"]) / o[f"n{c}"] / o["L"] * 1e3 for o in R])
    sc = ax[c].scatter(t, rate, c=hv, s=8, cmap="viridis")
    ax[c].set_yscale("log"); ax[c].set_ylabel(f"PMT {'AB'[c]} dark rate >= 5 ADC [kHz]")
    plt.colorbar(sc, ax=ax[c], label="HV [V]")
coin = np.array([o["coin"] for o in R]); acc = np.array([o["acc"] for o in R]); n = np.array([o["n0"] for o in R])
ax[2].scatter(t, (coin - acc * 11 / 11) / n / (R[0]["L"]) * 1e3, s=8, c=hv)
ax[2].set_ylabel("A-B coincidences (+-10 ns) minus accidental [kHz]")
ax[2].xaxis.set_major_formatter(mdates.DateFormatter("%m-%d %H:%M"))
fig.autofmt_xdate(); fig.tight_layout(); fig.savefig("ledscan/rate_time.png", dpi=55)
# day blocks
days = sorted(set(x.date() for x in t))
for d in days:
    m = np.array([x.date() == d for x in t])
    print(d, "files", m.sum(), "HV", hv[m].min(), "-", hv[m].max())
