"""
Calibration layer between the calibration-free ``qsum``/``ntuple`` columns and reconstruction.

Per channel c (0 = PMT A, 1 = PMT B) it adds
    NPE_c = Qsum_c * pc_per_adc_sample / spe_pc_c          photoelectrons (single-p.e. peak units)
    T_c   = 2 ns * Tcfd_c - t_offset_ns_c                  constant-fraction time in the record [ns]
with the constants of ``db/calib.json``. An entry with run_range [0, 0] is the default for all
runs; an entry with a real run range [first, last] overrides it for those runs. Data and MC
have separate entries (``mc``). For now only the defaults exist (one number per channel).

spe_pc is the charge at the single-p.e. peak, as in the LED gain fits and in renesim's
PMTCHARGE tables. Because the single-p.e. charge spectrum also has a low-charge part, the
mean Qsum per photoelectron is below the peak (renesim: about 0.81 of it), the same way in
data and MC, so NPE is comparable between them but is not the truth p.e. count.
"""
import json
import os

import numpy as np

DB_PATH = os.environ.get("RENEAT_CALIB", os.path.join(os.path.dirname(__file__), "..", "db", "calib.json"))
SAMPLE_NS = 2.0


class Calib:
    def __init__(self, path=None):
        self.path = os.path.abspath(path or DB_PATH)
        with open(self.path) as f:
            d = json.load(f)
        self.pc_per_adc_sample = float(d["pc_per_adc_sample"])
        self.entries = d["entries"]

    def entry(self, run, mc=False):
        """Constants for one run: the specific run range if any, else the [0, 0] default."""
        best = None
        for e in self.entries:
            if bool(e.get("mc", False)) != bool(mc):
                continue
            lo, hi = e["run_range"]
            if lo == 0 and hi == 0:
                best = best or e
            elif lo <= run <= hi:
                return e
        if best is None:
            raise KeyError(f"no calibration for run {run} (mc={mc}) in {self.path}")
        return best

    def apply(self, table, mc=None, channels=(0, 1)):
        """Add NPE_c and T_c to a copy of an ntuple table; returns (table, info)."""
        out = dict(table)
        mc = bool(mc) if mc is not None else ("CenX" in table)
        runs = np.asarray(table["Run"]).astype(int) if "Run" in table else np.zeros(len(table[f"Qsum_{channels[0]}"]), int)
        used = {}
        for c in channels:
            npe = np.empty(len(runs)); t = np.empty(len(runs))
            for r in np.unique(runs):
                e = self.entry(int(r), mc)
                used[int(r)] = e["run_range"]
                m = runs == r
                npe[m] = np.asarray(table[f"Qsum_{c}"])[m] * self.pc_per_adc_sample / e["spe_pc"][c]
                t[m] = SAMPLE_NS * np.asarray(table[f"Tcfd_{c}"])[m] - e["t_offset_ns"][c]
            out[f"NPE_{c}"] = npe.astype(np.float32)
            out[f"T_{c}"] = t.astype(np.float32)
        return out, {"calib_db": self.path, "mc": mc, "run_ranges_used": {str(k): v for k, v in used.items()}}
