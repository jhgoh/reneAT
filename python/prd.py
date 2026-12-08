"""
PRD file access, identical for detector data and renesim MC.

Both carry the same ``Event`` tree (TrgNum, EventType, TCBTRGTime, F_*, S_*).
MC files add ``MC`` (per decay/primary truth, one row per Geant4 event) and
``MCInfo`` (one row per job). Data files from the official production have
no ``Run`` tree in the 2026 commissioning runs, so nothing here relies on it.

FADC channel map (commissioning 2026, data and MC):
    F_Waveform_0 = PMT A (x = -910 mm), F_Waveform_1 = PMT B (x = +910 mm, DAQ side)
Waveforms are positive pulses above the pedestal, 2 ns per sample.
"""
import glob
import os

import awkward as ak
import numpy as np
import uproot

PRD_BASE = os.environ.get("RENE_PRD", "/store/cpnr-data/RENE/PRD")
SAMPLE_NS = 2.0
CHANNELS = {0: "A", 1: "B"}

# EventType: which digitiser fired
ET_NONE, ET_FADC, ET_SADC, ET_BOTH = 0, 1, 2, 3


def run_files(run, base=None, subruns=None):
    """Sorted PRD files of a run: <base>/<run:06d>/[PRD/]PRD_<run:06d>.<sub:05d>.root
    (a few runs keep their files in an extra PRD/ sub-directory)."""
    base = base or PRD_BASE
    name = f"PRD_{run:06d}.*.root"
    files = sorted(glob.glob(os.path.join(base, f"{run:06d}", name)) +
                   glob.glob(os.path.join(base, f"{run:06d}", "PRD", name)), key=subrun_of)
    if subruns is not None:
        keep = {int(s) for s in subruns}
        files = [f for f in files if subrun_of(f) in keep]
    if not files:
        raise FileNotFoundError(f"no PRD files for run {run} under {base}")
    return files


def subrun_of(path):
    """Sub-run number from a PRD file name, -1 if it does not follow the pattern."""
    try:
        return int(os.path.basename(path).split(".")[-2])
    except (IndexError, ValueError):
        return -1


def is_mc(path):
    with uproot.open(path) as f:
        return "MC" in f and "MCInfo" in f


def expand(inputs, base=None):
    """Turn a mix of run numbers and file names/globs into a list of files."""
    files = []
    for x in inputs:
        x = str(x)
        if x.isdigit():
            files += run_files(int(x), base)
        else:
            hit = sorted(glob.glob(x))
            if not hit:
                raise FileNotFoundError(x)
            files += hit
    return files


def iterate(files, branches, step_size="200 MB", entry_stop=None, unwrap=True):
    """Yield (file_index, path, entry_start, arrays) over the Event tree.

    ``arrays`` is an awkward record array of ``branches``; ``entry_start`` is
    the Event-tree entry of its first row inside ``path``.
    ``entry_stop`` caps the total number of entries read over all files.
    ``unwrap``: undo the TCB wrap of the time branches with ``unwrap_tcb`` (the reference
    WaveStartTime branches are read for it and dropped again if not asked for).
    """
    branches = list(branches)
    do_unwrap = unwrap and bool(set(branches) & set(_TIME_BRANCHES))
    extra = [b for b in _TIME_REFS if b not in branches] if do_unwrap else []
    left = entry_stop
    for i, fn in enumerate(files):
        if left is not None and left <= 0:
            return
        with uproot.open(fn) as f:
            tree = f["Event"]
            stop = tree.num_entries if left is None else min(left, tree.num_entries)
            read = branches + [b for b in extra if b in tree]
            start = 0
            for arr in tree.iterate(read, step_size=step_size, entry_stop=stop, library="ak"):
                if do_unwrap:
                    arr = unwrap_tcb(arr)
                    if len(read) > len(branches):
                        arr = arr[branches]
                yield i, fn, start, arr
                start += len(arr)
            if left is not None:
                left -= stop


def waveform(arr, ch, dtype=np.float64):
    """(N, NDP) array of channel ``ch`` raw ADC samples."""
    return ak.to_numpy(arr[f"F_Waveform_{ch}"]).astype(dtype)


# TCBTRGTime is in ns and wraps every 2^24 us (16.78 s); TrgNum is not usable as a clock
# either (it restarts within long runs, e.g. 4099).
TCB_WRAP_NS = float(2 ** 24 * 1000)
# branches unwrap_tcb touches, and the ones it needs to do so
_TIME_BRANCHES = ("TCBTRGTime", "F_WaveStartTime", "S_WaveStartTime", "S_PeakTime", "S_VETO_DeltaT")
_TIME_REFS = ("TCBTRGTime", "F_WaveStartTime", "S_WaveStartTime")


class TCBClock:
    """Accumulates elapsed time over consecutive entries, undoing the TCB wrap.

    A backward step larger than half the wrap period counts as one wrap; a small
    backward step (out-of-order entries) adds nothing. Gaps longer than one wrap
    period (16.8 s without any trigger) cannot be seen and are lost.
    """

    def __init__(self):
        self.prev = None
        self.elapsed_ns = 0.0
        self.n_wrap = 0
        self.n_back = 0              # backward steps that are not a wrap (out-of-order entries)

    def add(self, t):
        self.times(t)

    def times(self, t):
        """Add entries and return their elapsed time [ns] since the first entry ever added."""
        t = np.asarray(t, dtype=np.float64)
        if len(t) == 0:
            return np.zeros(0)
        first = self.prev is None
        t = np.r_[t[0] if first else self.prev, t]
        d = np.diff(t)
        wrap = d < -0.5 * TCB_WRAP_NS
        self.n_back = getattr(self, "n_back", 0) + int(((d < 0) & ~wrap).sum())
        d = np.where(wrap, d + TCB_WRAP_NS, np.maximum(d, 0.0))
        el = self.elapsed_ns + np.cumsum(d)
        self.elapsed_ns = float(el[-1])
        self.n_wrap += int(wrap.sum())
        self.prev = t[-1]
        return el

    @property
    def seconds(self):
        return self.elapsed_ns * 1e-9


def _fold(d):
    """Multiple of TCB_WRAP_NS nearest to d."""
    return np.rint(d / TCB_WRAP_NS) * TCB_WRAP_NS


def unwrap_tcb(arr):
    """Undo the 2^24 us TCB wrap left in official PRD files (in place, returns arr).

    What the /store PRD files carry (checked 2026-12, see reneAT PR #7):
      runs <= ~3461 (old pipeline, cycle counter): TCBTRGTime is unwrapped, but on the one
          row at each wrap F_/S_WaveStartTime are 2^24 us too small (off-by-one in the old
          timecorrection()); TCBTRGTime - F_WaveStartTime = DLY.
      runs ~3594-4287: TCBTRGTime wraps; S_PeakTime is fine (window time, ~0-1000 ns);
          TCBTRGTime - F_WaveStartTime = 2 DLY.
      runs >= ~4288 (with S_VETO_DeltaT): TCBTRGTime, S_PeakTime and S_VETO_DeltaT wrap;
          S_PeakTime = hit time - S_WaveStartTime (DLY larger than before).
    F_/S_WaveStartTime are the monotone trigger time in the newer files, so the wrap is the
    multiple k (in ns) of 2^24 us nearest to F_WaveStartTime[0] - TCBTRGTime:
      k > 0: TCBTRGTime is wrapped, add k wraps to it;
      k < 0: (old pipeline) the WaveStartTimes of that row lack -k wraps, add them there.
    S_PeakTime (hit rows, S_ADC > 0 or S_PeakTime != -S_WaveStartTime) and S_VETO_DeltaT
    (!= -9999) are moved next to S_WaveStartTime. The S_PeakTime definition change at ~4288
    is not undone. Correct files and MC come out unchanged. ``arr`` is an awkward record
    array of the Event tree; missing branches are skipped.
    """
    f = arr.fields
    if "TCBTRGTime" in f and "F_WaveStartTime" in f:
        tcb = ak.to_numpy(arr["TCBTRGTime"]).astype(np.float64)
        ref = ak.to_numpy(ak.fill_none(ak.firsts(arr["F_WaveStartTime"]), np.nan)).astype(np.float64)
        k = np.where(np.isnan(ref), 0.0, _fold(np.nan_to_num(ref) - tcb))
        arr["TCBTRGTime"] = tcb + np.maximum(k, 0.0)
        late = np.maximum(-k, 0.0)                       # >= 0, nonzero on old-pipeline wrap rows
        if late.any():
            for b in ("F_WaveStartTime", "S_WaveStartTime"):
                if b in f:
                    arr[b] = arr[b] + late
    if "S_WaveStartTime" in f:
        ws = arr["S_WaveStartTime"]
        if "S_PeakTime" in f:
            pk = arr["S_PeakTime"]
            hit = ws + pk
            arr["S_PeakTime"] = ak.where(hit == 0, pk, pk + _fold(ws - hit))
        if "S_VETO_DeltaT" in f:
            dt = arr["S_VETO_DeltaT"]
            arr["S_VETO_DeltaT"] = ak.where(dt == -9999, dt, dt + _fold(ws - dt))
    return arr


def last_trgnum(files):
    """Largest TrgNum in the last file (the run's trigger count if all files are given)."""
    with uproot.open(files[-1]) as f:
        t = f["Event"]
        return int(t["TrgNum"].array(library="np", entry_start=max(t.num_entries - 1000, 0)).max())


def mc_info(files):
    """Concatenated MCInfo rows of MC files (dict of numpy arrays)."""
    rows = [uproot.open(fn)["MCInfo"].arrays(library="np") for fn in files]
    return {k: np.concatenate([r[k] for r in rows]) for k in rows[0]}
