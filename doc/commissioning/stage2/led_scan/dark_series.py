import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("/users/hep/jhgoh/work/RENE/reneAT/cache/analysis/led/dark_hv/dark_hv.json"))
fig, ax = plt.subplots(1, 3, figsize=(24, 6))
ser = {"LED(spe)": "C0", "LED(~10pe)": "C1", "LED(6-38)": "C2", "LED(6-00)": "C3"}
for c, p in enumerate("AB"):
    for s, col in ser.items():
        xs = [x for x in r["runs"] if x["source"] == s]
        ax[c].plot([x["hv"][c] for x in xs], [x[f"{p}_5"]["rate_khz"] for x in xs], "o", color=col, ms=5, label=s)
    ax[c].set_yscale("log"); ax[c].set_xlabel("HV [V]"); ax[c].set_ylabel("rate >= 5 ADC [kHz]"); ax[c].legend()
    ax[c].set_title(f"PMT {p}: dark rate by LED run series")
xs = [x for x in r["runs"] if x["hv"][0] >= 2000]
for c, p in enumerate("AB"):
    ax[2].plot([x["run"] for x in xs], [x[f"{p}_5"]["rate_khz"] for x in xs], "o-" if c == 0 else "s-", ms=4, label=f"PMT {p}")
for x in xs:
    pass
ax[2].set_yscale("log"); ax[2].set_xlabel("run number (HV >= 2000 V, time order)"); ax[2].set_ylabel("rate >= 5 ADC [kHz]")
hvs = [(x["run"], x["hv"][0]) for x in xs]
for i in range(1, len(hvs)):
    if hvs[i][1] != hvs[i - 1][1]:
        ax[2].axvline(hvs[i][0] - 0.5, color="grey", lw=0.4)
        ax[2].text(hvs[i][0], 600, f"{hvs[i][1]:.0f}", fontsize=7, rotation=90)
ax[2].legend(); ax[2].set_title("high-HV runs in time order (grey lines: HV change)")
fig.tight_layout(); fig.savefig("dark_series.png", dpi=60)
