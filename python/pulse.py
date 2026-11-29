"""Small-pulse tools shared by the analyses: per-parity baseline, local-maximum pulse search, leading-edge time,
isolated single-p.e. pulses.

Waveforms are 2D arrays (records x samples, 2 ns per sample) in ADC counts. The FADC has a per-parity (even/odd sample)
offset, so baselines are taken per parity. Positive pulses are assumed: for negative-polarity data pass -w.
"""
import numpy as np

CHARGE_WIN = (-4, 12)          # pulse charge window around the peak [samples]
MIN_SEP = 6                    # one pulse per MIN_SEP samples (an SPE is ~7 samples wide)


def parity_baseline(w, lo, hi):
    """Waveform minus the per-record, per-parity median of samples [lo, hi). Returns float array."""
    w = np.asarray(w, float)
    be = np.median(w[:, lo:hi:2] if lo % 2 == 0 else w[:, lo + 1:hi:2], 1)
    bo = np.median(w[:, lo + 1:hi:2] if lo % 2 == 0 else w[:, lo:hi:2], 1)
    even = (np.arange(w.shape[1]) % 2 == 0)[None]
    return w - np.where(even, be[:, None], bo[:, None])


def find_pulses(seg, thr):
    """(record index, peak sample, charge) of local maxima >= thr in each row of seg (2D).

    A local maximum is >= its left neighbour and > its right one; within MIN_SEP samples only the first is kept.
    Charge = sum over CHARGE_WIN around the peak (clipped to the array). The same call on -seg counts noise fakes,
    which are subtracted from the positive count in rate measurements."""
    s = seg
    m = (s[:, 1:-1] >= thr) & (s[:, 1:-1] >= s[:, :-2]) & (s[:, 1:-1] > s[:, 2:])
    r, k = np.nonzero(m)
    k = k + 1
    if len(r):
        keep = np.ones(len(r), bool)
        same = (r[1:] == r[:-1]) & (k[1:] - k[:-1] < MIN_SEP)
        keep[1:][same] = False
        r, k = r[keep], k[keep]
    n = s.shape[1]
    idx = np.clip(k[:, None] + np.arange(*CHARGE_WIN)[None], 0, n - 1)
    q = s[r[:, None], idx].sum(1)
    return r, k, q


def edge_time(w, k, frac, rows=None, max_back=12):
    """Interpolated sample where the pulse peaking at sample k first crosses frac x peak, searching back from k.

    rows: record index of each pulse (default: one pulse per row, in order). Returns float samples."""
    i = np.arange(len(k)) if rows is None else np.asarray(rows)
    k = np.asarray(k)
    thr = frac * w[i, k]
    j = k.copy()
    for _ in range(max_back):
        m = (w[i, np.maximum(j - 1, 0)] > thr) & (j > 1)
        j = np.where(m, j - 1, j)
    a = w[i, j - 1]; b = w[i, j]
    return (j - 1) + (thr - a) / np.where(b - a == 0, 1, b - a)


def isolated_spe(w, lo, hi, hmin=5.0, hmax=25.0, pre=10, post=90, quiet_lo=-5, quiet_hi=16, parity=True):
    """Isolated single-p.e. candidates in raw waveforms w (not baseline-subtracted), samples [0, hi).

    The peak (largest sample in [lo, hi - post)) must have height hmin <= h < hmax above the per-record, per-parity
    median of [0, hi) (parity=False: one median for both parities, as in the first 2026 SPE table), and no
    other sample >= hmin outside [peak + quiet_lo, peak + quiet_hi). Each selected record gets a per-parity baseline
    from the samples outside [peak - pre, peak + post), so the pulse does not bias it.
    Returns (segments [n, pre + post] aligned at the peak, record indices, peak samples)."""
    w = np.asarray(w, float)
    end = hi
    a, b = lo, end - post
    if b <= a:
        return np.zeros((0, pre + post)), np.zeros(0, int), np.zeros(0, int)
    wr = parity_baseline(w[:, :end], 0, end) if parity else w[:, :end] - np.median(w[:, :end], 1, keepdims=True)
    pks = a + wr[:, a:b].argmax(1)
    hs = wr[np.arange(len(wr)), pks]
    ii = np.arange(end)[None]
    other = (wr >= hmin) & ((ii < pks[:, None] + quiet_lo) | (ii >= pks[:, None] + quiet_hi))
    sel = (hs >= hmin) & (hs < hmax) & ~other.any(1)
    rows = np.nonzero(sel)[0]
    if not len(rows):
        return np.zeros((0, pre + post)), rows, pks[rows]
    ws = w[rows, :end]; pk = pks[rows]
    outside = (ii < pk[:, None] - pre) | (ii >= pk[:, None] + post)
    par = (np.arange(end) % 2 == 0)[None]
    be = np.where(outside & par, ws, 0).sum(1) / (outside & par).sum(1)
    bo = np.where(outside & ~par, ws, 0).sum(1) / (outside & ~par).sum(1)
    cols = pk[:, None] + np.arange(-pre, post)[None]
    seg = ws[np.arange(len(rows))[:, None], cols] - np.where(cols % 2 == 0, be[:, None], bo[:, None])
    return seg, rows, pk
