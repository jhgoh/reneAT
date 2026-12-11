"""
Event vertex (x along the PMT axis; PMT A at x = -910 mm, PMT B at x = +910 mm), event time
and position-corrected light from the two PMT signals, used together.

Input: the calibrated columns of ``calib`` (photoelectrons NPE_c and times T_c [ns]); a
table without them is calibrated on the fly with the default ``db/calib.json``.

Model per record:  N_A = N k_A(x),  N_B = N k_B(x),  t_A = t0 + tau_A(x),  t_B = t0 + tau_B(x).
The asymmetry a and the time difference dt do not depend on N and t0, so x comes from
(a, dt) alone, and then
    N  = S / K(x)                       K(x) = (k_A + k_B)(x) / (k_A + k_B)(0)
    t0 = (t_A + t_B)/2 - taubar(x)      taubar(0) = 0
N is the light (p.e.) an event at x = 0 would give, with no energy nonlinearity correction;
the MeV scale comes later. t0 is the event time in the record [ns] referred to x = 0
(absolute: TCB time - DLY + t0). sigN and sigT are per-event spreads learnt from MC
(N: relative to the true quenched energy, T: relative to the MC trigger time), in bins of S.
The MC p.e. per quenched MeV at x = 0 is kept as ``npe_per_mev`` for reference only.

Per record (from the ``ntuple`` columns, same code for data and MC):
    a  = (N_B - N_A) / (N_A + N_B)                 light asymmetry (B - A)
    dt = T_0 - T_1                                 t_A - t_B [ns], constant-fraction times
    S  = N_A + N_B                                 total p.e., sets the resolution

Model, learnt from MC with the true energy-weighted centroid x (``CenX``):
    mean   mu(x) = (mu_a(x), mu_t(x))       smooth in x (polynomial), size independent
    spread C(x, S)                           2x2 covariance in bins of x and S, including
                                             the a-dt correlation (robust, MAD-based)
Reconstruction minimises over x
    chi2(x) = r^T C^-1 r,   r = (a - a_shift - mu_a(x), dt - t_shift - mu_t(x))
on a grid with a parabolic refinement; sigma_x is taken from chi2_min + 1.

``a_shift`` and ``t_shift`` carry what is left of the data-MC alignment after the
calibration (PMT efficiency ratio, residual delays): they are 0 for MC and are set from data anchors (e.g. a centre source), not
from MC defaults.
"""
import json

import numpy as np

def calibrated(table):
    """The table with NPE_c, T_c (calibrating with the default db if they are missing)."""
    if "NPE_0" in table and "T_0" in table:
        return table
    import calib
    return calib.Calib().apply(table)[0]


def times(table):
    """(t_A, t_B) [ns in the record] from a calibrated table."""
    return np.asarray(table["T_0"], float), np.asarray(table["T_1"], float)


def features(table):
    """(a, dt [ns], S [p.e.]) arrays from a calibrated table."""
    na = np.asarray(table["NPE_0"], float)
    nb = np.asarray(table["NPE_1"], float)
    S = na + nb
    with np.errstate(invalid="ignore", divide="ignore"):
        a = np.where(S > 0, (nb - na) / S, np.nan)
    dt = np.asarray(table["T_0"], float) - np.asarray(table["T_1"], float)
    return a, dt, S


def _robust_cov(u, v):
    """Covariance of (u, v) from the MAD widths and the correlation of the core (3 sigma clip)."""
    mu, mv = np.median(u), np.median(v)
    su = 1.4826 * np.median(np.abs(u - mu))
    sv = 1.4826 * np.median(np.abs(v - mv))
    core = (np.abs(u - mu) < 3 * su) & (np.abs(v - mv) < 3 * sv)
    rho = np.corrcoef(u[core], v[core])[0, 1] if core.sum() > 10 else 0.0
    return su, sv, float(np.clip(rho, -0.95, 0.95))


def _binned_median(x, v, edges, min_n=30):
    """Median of v in x bins; NaN where fewer than min_n entries."""
    ib = np.digitize(x, edges) - 1
    out = np.full(len(edges) - 1, np.nan)
    for i in range(len(out)):
        m = ib == i
        if m.sum() >= min_n:
            out[i] = np.median(v[m])
    return out


def _smooth(y):
    """3-point running median, then 3-point mean (ends kept)."""
    y = np.asarray(y, float)
    if len(y) < 3:
        return y
    m = y.copy()
    m[1:-1] = np.median(np.stack([y[:-2], y[1:-1], y[2:]]), axis=0)
    s = m.copy()
    s[1:-1] = (m[:-2] + m[1:-1] + m[2:]) / 3
    return s


class VertexModel:
    """Curves are tables on a fine x grid (linear interpolation, no extrapolation beyond the
    x range covered by the training sample); spreads are tables in coarser x bins x S bins."""

    def __init__(self, xbin=50.0, curve_bin=20.0, n_sbins=5, a_shift=0.0, t_shift=0.0):
        self.xbin, self.curve_bin, self.n_sbins = float(xbin), float(curve_bin), int(n_sbins)
        self.a_shift, self.t_shift = float(a_shift), float(t_shift)
        self.xrange = None                          # [lo, hi] of the training centroids
        self.xg = self.ma = self.mt = None          # curve grid and mean asymmetry / dt
        self.xc = self.sedges = self.sig_a = self.sig_t = self.rho = None
        self.sig_scale = 1.0                        # sigma_x scale so that the pull width is 1
        self.xgq = self.mk = self.mtau = self.relq = self.sigt0 = None
        self.npe_per_mev = None                     # MC p.e. per quenched MeV at x = 0 (reference only)
        self.t_ref = None

    # ---------------- learning ----------------
    def fit(self, table, x_true=None, min_cell=40):
        table = calibrated(table)
        a, dt, S = features(table)
        x = np.asarray(table["CenX"] if x_true is None else x_true, float)
        ok = np.isfinite(a) & np.isfinite(dt) & np.isfinite(x) & (S > 0)
        lo, hi = np.percentile(x[ok], [0.2, 99.8])
        self.xrange = [float(lo), float(hi)]
        ok &= (x >= lo) & (x <= hi)
        a, dt, S, x = a[ok], dt[ok], S[ok], x[ok]

        ce = np.arange(lo, hi + self.curve_bin, self.curve_bin)
        xg = 0.5 * (ce[1:] + ce[:-1])
        ma, mt = _binned_median(x, a, ce), _binned_median(x, dt, ce)
        good = np.isfinite(ma) & np.isfinite(mt)
        self.xg, self.ma, self.mt = xg[good].tolist(), _smooth(ma[good]).tolist(), _smooth(mt[good]).tolist()

        edges = np.arange(lo, hi + self.xbin, self.xbin)
        xc = 0.5 * (edges[1:] + edges[:-1])
        ib = np.digitize(x, edges) - 1
        q = np.quantile(S, np.linspace(0, 1, self.n_sbins + 1))
        q[0], q[-1] = 0.0, np.inf
        js = np.clip(np.digitize(S, q) - 1, 0, self.n_sbins - 1)
        ra, rt = a - self._mu_a(x), dt - self._mu_t(x)
        sa = np.full((len(xc), self.n_sbins), np.nan); st = sa.copy(); rh = sa.copy()
        for i in range(len(xc)):
            for j in range(self.n_sbins):
                m = (ib == i) & (js == j)
                if m.sum() >= min_cell:
                    sa[i, j], st[i, j], rh[i, j] = _robust_cov(ra[m], rt[m])
        for arr in (sa, st, rh):                    # fill sparse cells from the nearest x bin
            for j in range(self.n_sbins):
                g = np.isfinite(arr[:, j])
                if not g.any():
                    raise ValueError(f"light bin {j} has no x cell with >= {min_cell} events; "
                                     "use fewer n_sbins, a larger xbin or a smaller min_cell")
                arr[~g, j] = np.interp(xc[~g], xc[g], arr[g, j])
        self.xc, self.sedges = xc.tolist(), q.tolist()
        self.sig_a, self.sig_t, self.rho = sa.tolist(), st.tolist(), rh.tolist()

        # sigma_x scale from the pull of the training sample (robust width)
        self.sig_scale = 1.0
        sub = {k: np.asarray(v)[ok] for k, v in table.items()}
        rec = self.reco(sub, _qt=False)
        pull = (rec["X"] - x) / rec["sigX"]
        pull = pull[np.isfinite(pull)]
        self.sig_scale = float(1.4826 * np.median(np.abs(pull - np.median(pull))))

        if x_true is None and "Equench" in table:
            self._fit_qt(table, ce)
        return self

    def _fit_qt(self, table, ce):
        """K(x), taubar(x) and the N, t0 spreads from MC truth (Equench, TrigT)."""
        a, dt, S = features(table)
        tA, tB = times(table)
        x = np.asarray(table["CenX"], float)
        E = np.asarray(table["Equench"], float)
        T = np.asarray(table["TrigT"], float)
        lo, hi = self.xrange
        ok = (np.isfinite(a) & np.isfinite(dt) & np.isfinite(x) & (x >= lo) & (x <= hi)
              & (E > 1.0) & (E < 8.0) & (S > 0) & (T < 1000))        # first trigger of the event
        mk = _binned_median(x[ok], S[ok] / E[ok], ce)
        mtau = _binned_median(x[ok], 0.5 * (tA + tB)[ok] + T[ok], ce)
        xg = 0.5 * (ce[1:] + ce[:-1])
        g = np.isfinite(mk) & np.isfinite(mtau)
        mk, mtau = _smooth(mk[g]), _smooth(mtau[g])
        k0 = float(np.interp(0.0, xg[g], mk))
        t00 = float(np.interp(0.0, xg[g], mtau))
        self.npe_per_mev = k0
        self.xgq = xg[g].tolist()
        self.mk = (mk / k0).tolist()
        self.mtau = (mtau - t00).tolist()
        # per-event spreads in S bins, using the reconstructed x
        rec = self.reco({k: np.asarray(v)[ok] for k, v in table.items()}, _qt=False)
        X = rec["X"]
        Q = S[ok] / self._K(X)
        t0 = 0.5 * (tA + tB)[ok] - self._tau(X)
        q = np.asarray(self.sedges)
        js = np.clip(np.digitize(S[ok], q) - 1, 0, self.n_sbins - 1)
        relq, sigt = [], []
        for j in range(self.n_sbins):
            m = (js == j) & np.isfinite(X)
            rq = Q[m] / (self.npe_per_mev * E[ok][m])
            v = t0[m] + T[ok][m]
            relq.append(float(1.4826 * np.median(np.abs(rq - np.median(rq)))))
            sigt.append(float(1.4826 * np.median(np.abs(v - np.median(v)))))
        self.relq, self.sigt0 = relq, sigt
        self.t_ref = float(np.nanmedian(t0 + T[ok]))  # t0 + TrigT in MC (record offset of the trigger)

    def _K(self, x):
        return np.interp(x, self.xgq, self.mk)

    def _tau(self, x):
        return np.interp(x, self.xgq, self.mtau)

    def _mu_a(self, x):
        return np.interp(x, self.xg, self.ma)

    def _mu_t(self, x):
        return np.interp(x, self.xg, self.mt)

    # ---------------- reconstruction ----------------
    def reco(self, table, step=5.0, use=("a", "t"), _qt=True):
        """Returns dict: X (mm), sigX (mm), chi2 (at minimum), ok (bool), and when the model has
        learnt them, N (position-corrected p.e.), sigN, T (event time [ns] in the record,
        referred to x = 0), sigT. X is limited to the x range of the training sample."""
        table = calibrated(table)
        a, dt, S = features(table)
        a = a - self.a_shift
        dt = dt - self.t_shift
        grid = np.arange(self.xg[0], self.xg[-1] + 1e-6, step)
        mua, mut = self._mu_a(grid), self._mu_t(grid)
        xc = np.asarray(self.xc)
        q = np.asarray(self.sedges)
        js = np.clip(np.digitize(S, q) - 1, 0, self.n_sbins - 1)
        # covariance on the grid for each S bin
        SA = np.array([np.interp(grid, xc, np.asarray(self.sig_a)[:, j]) for j in range(self.n_sbins)])
        ST = np.array([np.interp(grid, xc, np.asarray(self.sig_t)[:, j]) for j in range(self.n_sbins)])
        RH = np.array([np.interp(grid, xc, np.asarray(self.rho)[:, j]) for j in range(self.n_sbins)])
        n = len(a)
        X = np.full(n, np.nan); sig = np.full(n, np.nan); c2 = np.full(n, np.nan)
        ok = np.isfinite(a) & (S > 0)
        use_t = "t" in use
        use_a = "a" in use
        for start in range(0, n, 20000):
            sl = slice(start, min(start + 20000, n))
            o = ok[sl]
            j = js[sl]
            ra = a[sl][:, None] - mua[None, :]
            rt = dt[sl][:, None] - mut[None, :]
            sa, st, rh = SA[j], ST[j], RH[j]
            has_t = np.isfinite(dt[sl]) & use_t
            if use_a:
                za, zt = ra / sa, rt / st
                chi_both = (za ** 2 - 2 * rh * za * zt + zt ** 2) / (1 - rh ** 2)
                chi = np.where(has_t[:, None], chi_both, za ** 2)
            else:
                chi = (rt / st) ** 2
                o = o & has_t
            chi = np.where(np.isfinite(chi), chi, np.inf)
            k = chi.argmin(axis=1)
            r = np.arange(len(k))
            cmin = chi[r, k]
            o = o & np.isfinite(cmin)                # no finite chi2 on the grid -> no position
            # parabolic refinement
            km, kp = np.clip(k - 1, 0, len(grid) - 1), np.clip(k + 1, 0, len(grid) - 1)
            c_m, c_p = chi[r, km], chi[r, kp]
            with np.errstate(invalid="ignore"):
                den = c_m - 2 * cmin + c_p
            inner = (k > 0) & (k < len(grid) - 1) & (den > 0)
            with np.errstate(invalid="ignore"):
                dx = np.where(inner, 0.5 * (c_m - c_p) / np.where(den > 0, den, 1.0), 0.0)
            Xs = grid[k] + dx * step
            sg = np.where(inner, step * np.sqrt(2.0 / np.where(den > 0, den, 1.0)), np.nan)
            X[sl] = np.where(o, Xs, np.nan)
            sig[sl] = np.where(o, sg * self.sig_scale, np.nan)
            c2[sl] = np.where(o, cmin, np.nan)
        out = {"X": X, "sigX": sig, "chi2": c2, "ok": np.isfinite(X)}
        if _qt and self.mk is not None:
            tA, tB = times(table)
            out["N"] = S / self._K(X)
            out["sigN"] = np.asarray(self.relq)[js] * out["N"]
            out["T"] = 0.5 * (tA + tB) - self._tau(X)
            out["sigT"] = np.asarray(self.sigt0)[js]
        return out

    # ---------------- io ----------------
    _KEYS = ("xbin", "curve_bin", "n_sbins", "a_shift", "t_shift", "xrange", "xg", "ma", "mt", "xc",
             "sedges", "sig_a", "sig_t", "rho", "sig_scale", "xgq", "mk", "mtau", "relq", "sigt0",
             "npe_per_mev", "t_ref")

    def to_dict(self):
        d = {k: getattr(self, k) for k in self._KEYS}
        d["sedges"] = [x if np.isfinite(x) else 1e300 for x in d["sedges"]]
        return d

    def save(self, path, meta=None):
        d = self.to_dict()
        if meta:
            d["meta"] = meta
        with open(path, "w") as f:
            json.dump(d, f, indent=1)
        return path

    @classmethod
    def load(cls, path):
        with open(path) as f:
            d = json.load(f)
        m = cls()
        for k in cls._KEYS:
            setattr(m, k, d[k])
        m.sedges = [x if x < 1e299 else np.inf for x in m.sedges]
        return m
