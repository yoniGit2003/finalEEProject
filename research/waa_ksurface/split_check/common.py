"""Library of the split check: the setting, the storm totals of a link-event, the Huber regression and the event bootstrap.

Rules: docs/waa_ksurface/decisions.md, "Split check" (committed before this code was run).

    st = setting()                              the w_cv TRAIN setting (14 learning events) + R5, ITU (a, b), the gauge set
    tot = totals(st, y5, R5)                    per link-event over its scored bins: S_A, S_ITU, S_sqrt, T (5 min rain)
    g = gamma_fit(tot, rows, mult)              the Huber regression of one band (one intercept per event) -> coefficients
    mult = draws(n_events)                      the 1000 event-bootstrap multiplicities (seed 4800), shared by every step
"""
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface.p_heavy import common as PH
from research.waa_ksurface.split_check import paths as P
from research.wet_antenna.system_id import PADM

SEED, DRAWS, Q = 4800, 1000, (5, 95)
BANDS = ("28 GHz", "38 GHz")
LENGTH_CLASSES = [("< 1 km", 0.0, 1.0), ("1-3 km", 1.0, 3.0), (">= 3 km", 3.0, np.inf)]
GAUGE_MAX_M = 1000.0
HUBER_K = 1.345
MAX_IT = 200
TOL = 1e-10
COEFS = ["u (T)", "w1 (S_sqrt)", "w2 (S_ITU)", "gamma (L S_ITU)"]
H = 5.0 / 60.0                                                  # hours per 5 min bin


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


def record_time(script, part, minutes):
    """Append one run time to the run-time table (one row per script part)."""
    row = pd.DataFrame([{"script": script, "part": part, "minutes": round(float(minutes), 2), "finished": time.strftime("%Y-%m-%d %H:%M")}])
    if P.RUNTIMES.exists():
        old = pd.read_csv(P.RUNTIMES)
        row = pd.concat([old[~((old.script == script) & (old.part == part))], row], ignore_index=True)
    save(row, P.RUNTIMES, index=False)


# =================================================================================================== the setting
def setting():
    """The w_cv setting (p_heavy adds R5) + ITU (a, b) per link-event + the gauge link-events (City gauge within 1 km)."""
    st = PH.setting()
    le = st["le"]
    st["a"], st["b"] = PH.itu_ab(le)
    st["gauge_le"] = (le.gauge_id != "").to_numpy() & (le.gauge_distance_m.to_numpy(float) <= GAUGE_MAX_M)
    D = st["D"]
    st["g1"] = np.concatenate([D["rain_gauge"][o + PADM:o + PADM + k] for o, k in zip(D["le_roff"], D["le_n"])])     # 1 min gauge rate
    st["g5_ok"] = np.isfinite(st["g1"].reshape(-1, 5)).all(axis=1)
    st["band_name"] = le.band_name.to_numpy()
    return st


def length_class(L):
    out = np.full(len(L), "", object)
    for name, lo, hi in LENGTH_CLASSES:
        out[(L >= lo) & (L < hi)] = name
    return out


# =================================================================================================== storm totals
def totals(st, y5, R5, bins=None, itu_1min=None, sqrt_1min=None):
    """Per link-event over its scored bins (bins = an extra boolean mask, default all scored): S_A = sum y5 * 5/60 (dB h),
    S_ITU = sum a R^b * 5/60, S_sqrt = sum sqrt(R) * 5/60, T = hours. itu_1min / sqrt_1min (per bin, already summed over
    its 5 minutes / 60) replace the 5 min forms (the 1 min gauge of 1d)."""
    use = st["scored"] & np.isfinite(y5) if bins is None else st["scored"] & np.isfinite(y5) & bins
    bl = st["bin_le"]
    n = len(st["le"])
    a, b = st["a"][bl], st["b"][bl]
    R = np.maximum(np.nan_to_num(R5), 0.0)
    itu = a * R ** b * H if itu_1min is None else itu_1min
    sq = np.sqrt(R) * H if sqrt_1min is None else sqrt_1min

    def s(v):
        return np.bincount(bl[use], weights=v[use], minlength=n)
    t = pd.DataFrame({"S_A": s(np.nan_to_num(y5) * H), "S_ITU": s(itu), "S_sqrt": s(sq), "T": s(np.full(len(bl), H)),
                      "nbins": np.bincount(bl[use], minlength=n)})
    t["L"] = st["L"]
    t["event"] = st["ev_le"]
    t["band"] = st["band_name"]
    t["cml_id"] = st["le"].cml_id.to_numpy()
    return t


# =================================================================================================== the Huber regression
def _wmedian(v, w):
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return float(v[o][np.searchsorted(c, 0.5 * c[-1])])


def huber_regression(X, y, w):
    """Weighted Huber regression by IRLS (k = 1.345, scale = weighted median |r| / 0.6745 each iteration, least-squares
    start). w = how often each row counts. Returns (coefficients, converged, iterations)."""
    keep = w > 0
    X, y, w = X[keep], y[keep], w[keep].astype(float)
    sw = np.sqrt(w)
    beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
    for it in range(1, MAX_IT + 1):
        r = y - X @ beta
        s = _wmedian(np.abs(r), w) / 0.6745
        if s <= 1e-15:
            return beta, True, it
        u = np.abs(r) / s
        ww = w * np.where(u <= HUBER_K, 1.0, HUBER_K / np.maximum(u, 1e-300))
        sq = np.sqrt(ww)
        new = np.linalg.lstsq(X * sq[:, None], y * sq, rcond=None)[0]
        if np.all(np.abs(new - beta) <= TOL * np.maximum(1.0, np.abs(beta))):
            return new, True, it
        beta = new
    return beta, False, MAX_IT


def design(t):
    """(X, column names): one indicator per event present, then T, S_sqrt, S_ITU, L S_ITU."""
    ev = np.unique(t.event)
    E = (t.event.to_numpy()[:, None] == ev[None, :]).astype(float)
    X = np.column_stack([E, t["T"], t.S_sqrt, t.S_ITU, t.L * t.S_ITU])
    return X, [f"I_e {e}" for e in ev] + COEFS


def gamma_fit(t, y=None, mult=None):
    """The regression of one table t (rows of totals(): one band, any subset; its index = the link-event number). y = an
    S_A per link-event of the WHOLE setting to use instead of t.S_A (default t.S_A). mult = event multiplicities
    (bootstrap) or None. Returns {coef name: value} for the four common coefficients + info."""
    t = t[t.nbins > 0]
    y = t.S_A.to_numpy() if y is None else np.asarray(y, float)[t.index.to_numpy()]
    w = np.ones(len(t)) if mult is None else mult[t.event.to_numpy()]
    X, names = design(t)
    live = (X[w > 0] != 0).any(axis=0)                          # a draw without an event drops its column
    beta, conv, it = huber_regression(X[:, live], y, w)
    full = np.full(len(names), np.nan)
    full[live] = beta
    out = dict(zip(names[-4:], full[-4:]))
    out.update({"converged": conv, "iterations": it, "link_events": int((w > 0).sum()), "events": int(len(np.unique(t.event[w > 0])))})
    return out


def draws(E):
    """The event-bootstrap multiplicities: DRAWS x E, seed 4800 (the same draws for every quantity of the check)."""
    rng = np.random.default_rng(SEED)
    return np.array([np.bincount(rng.integers(0, E, E), minlength=E) for _ in range(DRAWS)], float)


def interval(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return (float(np.percentile(v, Q[0])), float(np.percentile(v, Q[1]))) if len(v) else (np.nan, np.nan)
