"""Library of the P heavy check: the setting (the w_cv TRAIN setting of the 14 learning events) and the classes."""
import numpy as np
import pandas as pd
import yaml

from research.waa_ksurface import b_val as B, ksurf, w_cv as W
from research.wet_antenna import system_id as sid
from research.wet_antenna._shared import itu_p838
from research.waa_ksurface.p_heavy import paths as P


def config():
    return yaml.safe_load(P.CONFIG_FILE.read_text(encoding="utf-8"))


def classes(edges):
    return [tuple(float(v) for v in c) for c in edges]


def cname(c, unit=""):
    lo, hi = c
    return f">={lo:g}{unit}" if hi >= 100 else f"{lo:g}-{hi:g}{unit}"


def class_of(x, cls):
    """Index of the half-open class [lo, hi) of every value, -1 outside every class."""
    out = np.full(len(x), -1)
    for i, (lo, hi) in enumerate(cls):
        out[(x >= lo) & (x < hi)] = i
    return out


def setting():
    """The w_cv TRAIN setting plus the 5 min rain R5 (mean of the 5 one-minute inputs), the link-event of every bin."""
    st = W.setting()
    st["R5"] = st["R1"].reshape(-1, 5).mean(axis=1)
    return st


# =================================================================================================== the frozen W
PADM = sid.PADM


def window_idx(D):
    """Positions of the window minutes inside the padded 1 min arrays (the layout of D["rain"])."""
    return np.concatenate([o + PADM + np.arange(k) for o, k in zip(D["le_roff"], D["le_n"])])


def frozen_W(st, rain_pad, f_shift=0.0, shift_from_mmh=1.0, f_add=None):
    """W per minute and its 5 min mean of the FROZEN k-surface equation (a8_equation_frozen.json, unchanged) driven by the
    padded 1 min rain `rain_pad`. f_shift (dB) is added to F wherever the rain of the minute is >= shift_from_mmh (the
    deliberately wrong W of Step 2); f_add (per minute, optional) is added to F wherever it rains (the fake link shift)."""
    prob = ksurf.prepare(st["D"], st["band"], st["curves"], rain_pad, 0)
    r_w = np.nan_to_num(np.asarray(rain_pad, float)[window_idx(st["D"])])
    if f_shift:
        prob["Ffix"] = prob["Ffix"] + f_shift * (r_w >= shift_from_mmh)
    if f_add is not None:
        prob["Ffix"] = prob["Ffix"] + np.where(r_w > 0, f_add, 0.0)
    m, x = B.ours_model(prob)
    W1, _ = m.simulate(x)
    return W1, W1.reshape(-1, 5).mean(axis=1)


def itu_ab(le):
    """ITU-R P.838-3 (a, b) of every link-event at its sub-link frequency and polarization."""
    ab = np.array([itu_p838(f, p) for f, p in zip(le.frequency_ghz, le.polarization)])
    return ab[:, 0], ab[:, 1]


# =================================================================================================== the estimator
def huber_loc(v, w, k=1.345, iterations=50):
    """Robust location of v (Huber, IRLS, scale = weighted MAD / 0.6745: the tuning of the E4 line, intercept only).
    w = how many times each value counts (the event bootstrap)."""
    keep = w > 0
    v, w = v[keep], w[keep].astype(float)
    if len(v) == 0:
        return np.nan
    o = np.argsort(v)
    mu = v[o][np.searchsorted(np.cumsum(w[o]), 0.5 * w.sum())]
    ww = w.copy()
    for i in range(iterations + 1):
        res = np.abs(v - mu)
        o = np.argsort(res)
        cw = np.cumsum(w[o])
        scale = res[o][np.searchsorted(cw, 0.5 * cw[-1])] / 0.6745
        if scale <= 1e-12:
            return float(mu)
        u = res / scale
        ww = w * np.where(u <= k, 1.0, k / np.maximum(u, 1e-12))
        new = float((ww * v).sum() / ww.sum())
        if i and abs(new - mu) <= 1e-9 * max(1.0, abs(mu)):
            return new
        mu = new
    return float(mu)


def link_event_values(st, y5c, W5, R5, scored, band, rc, cls=None):
    """Per (link-event, rain class) of one band: the median of p = (A - c - W5) / L over its scored bins in the class and
    the mean R5 of those bins. cls = the class of every bin (-1 = not used); default: the class of R5 itself (the first
    run). Returns a DataFrame (le, cls, p, R, L, event, cml_id, f)."""
    le = st["le"]
    b = st["bin_le"]
    cls = class_of(R5, rc) if cls is None else cls
    m = scored & (cls >= 0) & (le.band_name.to_numpy()[b] == band)
    L = st["L"][b[m]]
    t = pd.DataFrame({"le": b[m], "cls": cls[m], "p": (y5c[m] - W5[m]) / L, "R": R5[m]})
    g = t.groupby(["le", "cls"], sort=True)
    out = g.agg(p=("p", "median"), R=("R", "mean"), nbins=("p", "size")).reset_index()
    lei = out["le"].to_numpy()
    out["L"] = st["L"][lei]
    out["event"] = st["ev_le"][lei]
    out["cml_id"] = le.cml_id.to_numpy()[lei]
    out["f"] = le.frequency_ghz.to_numpy(float)[lei]
    return out


def class_estimates(v, rc, lmin, lmax=np.inf, mult=None, floor=None):
    """Per rain class: P_hat (Huber location of the link-event medians), R_cell (median of their mean R), counts, the
    median frequency; only link-events with lmin <= L < lmax. mult = event multiplicities (bootstrap) or None.
    floor = {min_links, min_events}: a class below it gets P_hat = NaN (its counts are kept)."""
    s = v[(v.L >= lmin) & (v.L < lmax)]
    rows = []
    for c in range(len(rc)):
        g = s[s.cls == c]
        w = np.ones(len(g)) if mult is None else mult[g.event.to_numpy()]
        gg = g[w > 0]
        nl, ne = gg.cml_id.nunique(), gg.event.nunique()
        ok = floor is None or (nl >= floor["min_links"] and ne >= floor["min_events"])
        if len(gg) and ok:
            P_hat = huber_loc(g.p.to_numpy(), w)
            r, ww = g.R.to_numpy(), w
            o = np.argsort(r)
            R_cell = float(r[o][np.searchsorted(np.cumsum(ww[o]), 0.5 * ww.sum())])
        else:
            P_hat, R_cell = np.nan, (float(gg.R.median()) if len(gg) else np.nan)
        rows.append({"cls": c, "rain": cname(rc[c]), "P_hat": P_hat, "R_cell": R_cell, "link_events": len(gg), "links": nl, "events": ne,
                     "f_median": float(gg.f.median()) if len(gg) else np.nan, "estimated": bool(len(gg) and ok)})
    return pd.DataFrame(rows)

