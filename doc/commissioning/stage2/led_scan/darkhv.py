"""PMT dark rate vs HV before the LS fill: LED runs (Y2026A), pre-LED window samples [20, 330). Same counting as
analysis/pmt/afterpulse_singles.py. Also the SPE peak of the counted pulses (gain check) and the fraction of the
SPE charge spectrum below threshold estimated from a Gaussian fit."""
import numpy as np, uproot, prd, runsheet
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import curve_fit
from afterpulse_singles import _pulses, QB
def one(args):
    f = args
    a = uproot.open(f)["Event"].arrays(["F_Waveform_0", "F_Waveform_1"], entry_stop=30000)
    out = {}
    for c in (0, 1):
        w = prd.waveform(a, c); lo, hi = 20, 330
        be = np.median(w[:, lo:hi:2], 1); bo = np.median(w[:, lo + 1:hi:2], 1)
        ws = w - np.where((np.arange(w.shape[1]) % 2 == 0)[None], be[:, None], bo[:, None])
        seg = ws[:, lo:hi]; seg = seg[np.abs(seg).max(1) < 200]
        for thr in (3.0, 5.0, 8.0):
            rp, _, qp = _pulses(seg, thr); rn, _, qn = _pulses(-seg, thr)
            out[(c, thr)] = (len(rp) - len(rn), len(rn), np.histogram(qp, QB)[0] - np.histogram(qn, QB)[0])
        out[(c, "n")] = len(seg)
    return out
sh = runsheet.RunSheet()
runs = [r for r in sh.runs(dataset="Y2026A") if sh[r]["type"] == "LED" and sh[r]["source"] in ("LED(spe)", "LED(6-00)") ]
jobs = []
for r in runs:
    fs = prd.run_files(r)
    jobs += [(r, f) for f in fs[:3]]
with ProcessPoolExecutor(32) as ex:
    R = list(ex.map(one, [j[1] for j in jobs]))
x = 0.5 * (QB[1:] + QB[:-1]); L = 310 * 2e-3
g = lambda x, N, m, s: N * np.exp(-0.5 * ((x - m) / s) ** 2)
rows = {}
for r in runs:
    rr = [o for j, o in zip(jobs, R) if j[0] == r]
    if not rr: continue
    hv = sh[r]["PMT-A HV (V)"]
    s = f"{r} {sh[r]['source']:10s} {str(sh[r]['Description'])[:12]:12s} HV {hv}:"
    for c in (0, 1):
        n = sum(o[(c, "n")] for o in rr)
        rates = [sum(o[(c, t)][0] for o in rr) / n / L * 1e3 for t in (3.0, 5.0, 8.0)]
        fakes = [sum(o[(c, t)][1] for o in rr) / n / L * 1e3 for t in (3.0, 5.0, 8.0)]
        h = sum(o[(c, 5.0)][2] for o in rr)
        try:
            m = (x > 0.6 * x[np.argmax(np.where(x > 15, h, 0))]) & (x < 2.0 * x[np.argmax(np.where(x > 15, h, 0))])
            p, _ = curve_fit(g, x[m], h[m], p0=[h.max(), x[np.argmax(np.where(x > 15, h, 0))], 15])
            eff = h[(x > 0) & (x < p[1] + 3 * abs(p[2]))].sum() / g(x, *p).sum(); pk = p[1]
        except Exception:
            eff, pk = np.nan, np.nan
        s += f" {'AB'[c]} >=3/5/8: {rates[0]:5.1f}/{rates[1]:5.1f}/{rates[2]:5.1f} kHz (fake {fakes[0]:4.1f}/{fakes[1]:3.1f}/{fakes[2]:3.1f}), SPE pk {pk:5.0f}, eff5 {eff:.2f} |"
    print(s)
