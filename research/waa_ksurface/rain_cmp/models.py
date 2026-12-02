"""Library: the six frozen models as one step per minute, run forward (rain -> A - c) and backwards (A - c -> rain).

Rules: docs/waa_ksurface/decisions.md, "Rain comparison on OpenMRG" (committed before this code). Nothing is fitted here:
every number comes from the frozen files that t_test.py used.

Every model is an object with
    lag              the model's lag d (min): the output of minute t answers the rain of minute t - d
    init()           the state before the first minute (W = 0 in every store), one value per link-event
    step(state, R)   one minute: (new state, A - c of the minute); R = the rain input of that minute (mm/h), per link-event

    forward(model, rain_in)    the A - c of every minute (rain_in[:, t] = the input of minute t, already lagged)
    invert(model, y, r_hi)     for every minute the smallest R in [0, r_hi] with step(state, R) >= y (bisection), then
                               the state steps on with that R; returns the retrieved INPUT of every minute and the clipped mask

The arrays are (link-events x minutes), padded with NaN after the end of each window.
"""
import json

import numpy as np

from research.waa_ksurface import b_val as B, fp, ksurf
from research.waa_ksurface import paths as WP
from research.wet_antenna import literature_s8c as lit
from research.wet_antenna.system_id import PADM
WAAEquation = B.WAAEquation                # ksurface branch: skipped when the Part 1 equation is absent (B.P1_EQ; decisions.md, 2026-12-02)

MODELS = list(B.MODELS)                    # ours, Schleiss b, Pastorek b, Part 1 equation, no WAA, no memory
R_HI = {m: 200.0 for m in MODELS}
R_HI["Part 1 equation"] = 40.0             # its file holds F and P constant above 40 mm/h (valid range): g is flat there
HALVINGS = 60


# =================================================================================================== the models
class Ours:
    """The frozen equation (a8_equation_frozen.json): K0 wetting, K1 drying, lag 0, the measured F, P of E4 with the frozen
    extension. The same arithmetic as ksurf._kernel, one minute at a time."""
    lag = 0

    def __init__(self, le):
        eq = json.loads(WP.B_EQUATION.read_text(encoding="utf-8"))
        cfg = dict(eq["ksurf_config_a5"])
        cfg["w_knots_dry_db"] = [float(v) for v in eq["w_knots_dry_db"]]
        self.curves, band_idx = B.band_setting(le)
        self.m = ksurf.Model({"nb": len(self.curves), "curves": self.curves}, "K0", "K1", 0.0, cfg=cfg)
        self.x = np.asarray(eq["ksurf_parameter_vector"], float)
        assert len(self.x) == self.m.n
        _, _, _, _, self.iF, self.iP = self.m.parts(self.x)
        self.cfg = ksurf.config()              # the knots ksurf.prepare uses (the forward code check confirms they agree)
        self.band = band_idx
        self.L = le.L_km.to_numpy(float)
        self.n = len(le)

    def _curve(self, kind, R):
        out = np.empty(len(R))
        for b, c in enumerate(self.curves):
            m = self.band == b
            out[m] = ksurf.full_curve(c, kind, (self.iF if kind == "F" else self.iP)[b], R[m], self.cfg)
        return out

    def init(self):
        return np.zeros(self.n)

    def step(self, W, R):
        v = self._curve("F", R)
        k = np.where(v > W, self.m.k(self.x, "wetting", R, W), self.m.k(self.x, "drying", R, W))
        Wn = v + (W - v) * np.exp(-k)
        return Wn, Wn + self.L * self._curve("P", R)


class Recipe:
    """No WAA (A - c = L P_full(R)) or no memory (A - c = F_full(R) + L P_full(R)), the increments of b_val_recipes.json."""
    lag = 0

    def __init__(self, le, kind):
        rec = json.loads(WP.B_RECIPES.read_text(encoding="utf-8"))["recipes"][kind]
        self.curves, self.band = B.band_setting(le)
        self.cfg = ksurf.config()
        nb, nF, nP = len(self.curves), len(self.cfg["f_knots_mmh"]), len(self.cfg["p_knots_mmh"])
        inc = np.asarray(rec["increments"], float)
        self.memoryless_F = kind == "no memory"
        self.iF = inc[:nb * nF].reshape(nb, nF) if self.memoryless_F else None
        self.iP = inc[nb * nF:].reshape(nb, nP) if self.memoryless_F else inc.reshape(nb, nP)
        self.L = le.L_km.to_numpy(float)
        self.n = len(le)

    def init(self):
        return np.zeros(self.n)

    def step(self, W, R):
        out = np.zeros(len(R))
        for b, c in enumerate(self.curves):
            m = self.band == b
            if self.memoryless_F:
                out[m] += ksurf.full_curve(c, "F", self.iF[b], R[m], self.cfg)
            out[m] += self.L[m] * ksurf.full_curve(c, "P", self.iP[b], R[m], self.cfg)
        return W, out


class Part1:
    """The Part 1 equation (WAAEquation, its file, default grid): two stores, lag 1 min, a_link per link."""

    def __init__(self, le):
        self.eq = WAAEquation()
        self.lag = self.eq.lag
        a = {str(k): v for k, v in self.eq.eq["a_link"]["per_link"].items()}
        self.a = np.array([a[str(c)] for c in le.cml_id], float)
        self.bands = le.band_name.to_numpy()
        self.L = le.L_km.to_numpy(float)
        self.n = len(le)
        e = self.eq
        self.kfw, self.kfd, self.ks = np.exp(-1.0 / e.tau_wet), np.exp(-1.0 / e.tau_dry), np.exp(-1.0 / e.tau_s)

    def init(self):
        return np.zeros((2, self.n))

    def step(self, S, R):
        F, Pp = np.empty(len(R)), np.empty(len(R))
        for b in np.unique(self.bands):
            m = self.bands == b
            F[m], Pp[m] = self.eq.F(R[m], b), self.eq.P(R[m], b)
        u = self.a * F
        uf, us = self.eq.phi * u, (1.0 - self.eq.phi) * u
        wf = uf + (S[0] - uf) * np.where(uf > S[0], self.kfw, self.kfd)
        ws = us + (S[1] - us) * self.ks
        return np.vstack([wf, ws]), wf + ws + self.L * Pp


class Literature:
    """Schleiss b or Pastorek b: Part 1's stored TRAIN fit and literature_s8c's step, lag 1 min, a_link per link."""

    def __init__(self, le, name):
        f = B.lit_fits()[name]
        self.kind, self.shape = f["kind"], [float(s) for s in f["shape"]]
        a = {str(k): v for k, v in f["a_link_per_link"].items()}
        band = le.band.to_numpy(int)                       # the Part 1 band index (0 = 28, 1 = 32, 2 = 38 GHz)
        self.A = np.array([a[str(c)] for c in le.cml_id], float) * np.asarray(f["amp"], float)[band]
        self.cL = np.asarray(f["c_band"], float)[band] * le.L_km.to_numpy(float)
        self.lag = lit.LAG
        sc = lit.S["schleiss"]
        self.thr, self.dt, self.d = sc["wet_mmh"], sc["dt_min"], lit.S["pastorek"]["d"]
        self.n = len(le)

    def init(self):
        return np.zeros(self.n)

    def step(self, w, R):
        if self.kind == "schleiss":
            tw, td = self.shape
            wn = np.where(R > self.thr, np.minimum(1.0, w + (1.0 - w) * 3.0 * self.dt / tw), w - w * 3.0 * self.dt / td)
        else:
            wn = lit.pastorek_unit(R, self.shape[0], self.d)
        return wn, self.A * wn + self.cL * R


def build(le):
    """{model name: model object} for one set of link-events."""
    out = {"ours": Ours(le)}
    for n in ("Schleiss b", "Pastorek b"):
        out[n] = Literature(le, n)
    if B.P1_EQ:                                                 # ksurface branch: skipped when the Part 1 equation is absent (B.P1_EQ; decisions.md, 2026-12-02)
        out["Part 1 equation"] = Part1(le)
    for k in ("no WAA", "no memory"):
        out[k] = Recipe(le, k)
    assert list(out) == MODELS
    return out


# =================================================================================================== layout helpers
def minutes(D, a1):
    """A 1 min array of the D layout (le_boff1) as (link-events x minutes), NaN after each window."""
    n = D["le_n"]
    M = np.full((len(n), int(n.max())), np.nan)
    for e, (o, k) in enumerate(zip(D["le_boff1"], n)):
        M[e, :k] = a1[o:o + k]
    return M


def rain_minutes(D, rain, shift=0):
    """A rain array of the padded layout (le_roff, PADM minutes before and after) as (link-events x minutes): the value of
    minute t - shift for minute t (NaN -> 0 inside the window, NaN after it)."""
    n = D["le_n"]
    M = np.full((len(n), int(n.max())), np.nan)
    r = np.nan_to_num(np.asarray(rain, float))
    for e, (o, k) in enumerate(zip(D["le_roff"], n)):
        M[e, :k] = r[o + PADM - shift:o + PADM - shift + k]
    return M


def to5(M, n, min_valid=5):
    """(link-events x minutes) -> concatenated 5 min means (the D layout of y5); NaN if fewer than min_valid minutes."""
    out = []
    for e, k in enumerate(n):
        b = M[e, :k].reshape(-1, 5)
        cnt = np.isfinite(b).sum(axis=1)
        with np.errstate(invalid="ignore"):
            s = np.nansum(b, axis=1) / np.maximum(cnt, 1)
        out.append(np.where(cnt >= min_valid, s, np.nan))
    return np.concatenate(out)


# =================================================================================================== forward and backwards
def forward(model, rain_in):
    """The A - c of every minute; rain_in[:, t] = the input of minute t (NaN after the window: the output is NaN there)."""
    S = model.init()
    out = np.full(rain_in.shape, np.nan)
    for t in range(rain_in.shape[1]):
        R = np.nan_to_num(rain_in[:, t])
        S, o = model.step(S, R)
        out[:, t] = np.where(np.isfinite(rain_in[:, t]), o, np.nan)
    return out


def invert(model, y, r_hi):
    """Backwards, minute by minute. y[:, t] = the measured A - c of minute t (NaN = missing: the model steps with R = 0 and
    the retrieved value is NaN). Returns (R_in, clipped): R_in[:, t] = the retrieved input of minute t (i.e. the rain of
    minute t - lag), clipped = minutes with y above g(r_hi) (R set to r_hi)."""
    S = model.init()
    nle, T = y.shape
    R_in = np.full(y.shape, np.nan)
    clipped = np.zeros(y.shape, bool)
    zero, top = np.zeros(nle), np.full(nle, float(r_hi))
    for t in range(T):
        yt = y[:, t]
        has = np.isfinite(yt)
        if not has.any():
            S, _ = model.step(S, zero)
            continue
        _, g0 = model.step(S, zero)
        _, gh = model.step(S, top)
        need = has & (g0 < yt) & (gh >= yt)
        lo, hi = zero.copy(), top.copy()
        if need.any():
            for _ in range(HALVINGS):
                mid = 0.5 * (lo + hi)
                _, gm = model.step(S, mid)
                up = gm >= yt
                hi = np.where(up, mid, hi)
                lo = np.where(up, lo, mid)
        R = np.where(~has | (g0 >= yt), 0.0, np.where(gh < yt, r_hi, hi))
        clipped[:, t] = has & (gh < yt)
        S, _ = model.step(S, R)
        R_in[:, t] = np.where(has, R, np.nan)
    return R_in, clipped


def unlag(R_in, lag, n):
    """The retrieved rain of minute t (= the retrieved input of minute t + lag); the last `lag` minutes are not retrieved."""
    R = np.full(R_in.shape, np.nan)
    for e, k in enumerate(n):
        R[e, :k - lag] = R_in[e, lag:k]
    return R


def measured_minutes(D):
    """y = A - c per minute: the 1 min value; a missing minute takes its 5 min bin's value if that bin is valid."""
    y1 = minutes(D, np.where(np.asarray(D["w1"]) > 0, np.asarray(D["y1"], float), np.nan))      # the data layer stores 0 + a weight
    c = np.asarray(D["le_c"], float)[:, None]
    y5 = np.where(np.asarray(D["w5"]) > 0, np.asarray(D["y5"], float), np.nan)
    y5m = minutes(D, np.repeat(y5, 5))
    y = np.where(np.isfinite(y1), y1, y5m)
    return y - c, int(np.isfinite(y1).sum()), int((~np.isfinite(y1) & np.isfinite(y5m)).sum())


def retrieve(models, D, y):
    """Every model backwards on one set: {name: (R per minute, clipped minutes)} (R is the rain of minute t)."""
    out = {}
    for name, m in models.items():
        R_in, clip = invert(m, y, R_HI[name])
        out[name] = (unlag(R_in, m.lag, D["le_n"]), int(clip.sum()))
    return out
