"""wet_antenna step S8c: our final WAA equation against two literature WAA models (a POST-FREEZE COMPARISON).

TEST was read in S8 / S8b. Here the literature models are fitted on TRAIN only, our equation is not refitted, and no choice
about our equation depends on this step.

  The task (as S8): every model gets only the rain input V1 (radar / g_e), the link length and band, and predicts the 5 min
  attenuation A - c = W + L c_band R(t - d). The same link-events, baseline, offset c and lag d (1 min) as S8.

  Pastorek et al. 2022 (KR-alt):  W = C (1 - exp(-d R^zeta)), d = 0.1. No memory, an upper limit C.
  Schleiss et al. 2013:           a model with memory. While the radar says wet (V1 > 0.1 mm/h) W rises toward W_max
                                  (pycomlink's step); when dry it decays (an exponential step that replaces pycomlink's use of
                                  the measured attenuation, which would hand the model the answer).
  Two versions of each: (a) the published / pycomlink parameters, a_link = 1, only c_band fitted on TRAIN (Schleiss a = "pycomlink
  defaults plus an assumed drying time equal to the wetting time (15 min), not taken from the paper"); (b) everything fitted on
  TRAIN (amplitude per band, shared shape, c_band, a_link with the ridge of our model). The verdict that counts is version (b).
  Schleiss b: a grid over (tau_wet, tau_dry), then Nelder-Mead from its best point. Every outer step is cached at once.

  The fit: for given shape parameters the model is linear in the amplitude and in c_band, so an inner L-BFGS-B fits
  (amplitude per band, c_band, log a_link) with the Huber loss and the a_link ridge of our model, and an outer search moves
  the shape parameters (zeta; tau_wet, tau_dry).

Settings: config `wet_antenna.literature_s8c` (written before the run). Caches: research/.cache/wet_antenna/literature_s8c/.

Branch `ksurface` (docs/waa_ksurface/decisions.md, 2026-12-02): a LIBRARY here, not a step. Kept: the Schleiss / Pastorek
forward code (Set, schleiss_unit, pastorek_unit, S, LAG) that research/waa_ksurface calls, and the TRAIN fit code (inner,
fit_model) that made the stored fits outputs/products/literature_s8c_fits.json, which k-surface reads. Removed: main() and
its figures / report (the Part 1 comparison against the Part 1 equation, which needs Part 1 model code not on this branch).
"""
import pickle
import time

import numpy as np
from numba import njit
from scipy.optimize import minimize, minimize_scalar

from research.wet_antenna import length_test as LTL
from research.wet_antenna import paths as P
from research.wet_antenna import system_id as sid
from research.wet_antenna._shared import WA

S = WA["literature_s8c"]
F_ = S["fit"]
CACHE = P.S8C_CACHE
PADM = sid.PADM
LAG = 1                                                           # d of our equation (checked against the fit in main)
VL = "VAL (used, optimistic)"
LIT = ("Schleiss a", "Schleiss b", "Pastorek a", "Pastorek b")
ORDER = ["ours", "table F", "B0", "B1", "B2", *LIT]
STATUS = ("**Status.** TEST was read in S8 / S8b. This is a **post-freeze comparison**. The literature models are fitted on TRAIN only, our "
          "equation is not refitted, and no choice about our equation depends on this step.")

# The pycomlink 0.6.0 code these models follow (processing/wet_antenna.py), quoted in the report:
PYCOMLINK_PASTOREK = '''def waa_pastorek_2021(R, A_max=14, zeta=0.55, d=0.1):
    R = np.asanyarray(R)
    waa = A_max * (1 - np.exp(-d * (R**zeta)))
    # Assure that numeric inaccuracy does not lead to waa > 0 for R == 0
    waa[R == 0] = 0
    return waa'''
PYCOMLINK_SCHLEISS = '''def _numba_waa_schleiss_2013(rsl, baseline, wet, waa_max, delta_t, tau):
    waa = np.zeros_like(rsl, dtype=np.float64)
    A = rsl - baseline
    for i in range(1, len(rsl)):
        if wet[i] == True:
            waa[i] = min(A[i], waa_max, waa[i - 1] + (waa_max - waa[i - 1]) * 3 * delta_t / tau)
        else:
            waa[i] = min(A[i], waa_max)
    return waa'''
OURS_SCHLEISS = '''for every link-event, W = 0 before its first minute; for every minute i:
    if V1(i - d) > 0.1 mm/h:  W[i] = min(W_max, W[i-1] + (W_max - W[i-1]) * 3 * dt / tau_wet)   # pycomlink's step, without A[i]
    else:                     W[i] = W[i-1] - W[i-1] * 3 * dt / tau_dry                          # replaces min(A[i], W_max)
with dt = 1 min; the prediction is a_link W + L c_band V1(i - d) + c'''


# =================================================================================================== the two literature models (unit amplitude)
def pastorek_unit(R, zeta, d=S["pastorek"]["d"]):
    """KR-alt with C = 1: the pycomlink expression A_max (1 - exp(-d R^zeta)), 0 where R == 0."""
    R = np.asarray(R, float)
    w = 1.0 * (1 - np.exp(-d * (np.maximum(R, 0.0) ** zeta)))
    w[R <= 0] = 0.0
    return w


@njit(cache=True)
def schleiss_unit(R1, starts, lens, tau_wet, tau_dry, thr, dt):
    """Schleiss with W_max = 1 (W scales exactly with W_max), driven by the radar wet flag R1 > thr."""
    g = np.zeros(len(R1))
    for e in range(len(starts)):
        w = 0.0
        for t in range(lens[e]):
            i = starts[e] + t
            if R1[i] > thr:
                w = min(1.0, w + (1.0 - w) * 3.0 * dt / tau_wet)
            else:
                w = w - w * 3.0 * dt / tau_dry
            g[i] = w
    return g


class Set:
    """One dataset prepared for the literature models: the lagged rain per minute, the 5 min path input, the bins that count."""

    def __init__(self, D, le, train_ids=None):
        self.D, self.le = D, le
        n, roff = D["le_n"], D["le_roff"]
        self.starts, self.lens = D["le_boff1"].astype(np.int64), n.astype(np.int64)
        idx = np.concatenate([roff[e] + PADM - LAG + np.arange(n[e]) for e in range(len(n))])
        self.R1 = D["rain"][idx].astype(float)                    # V1(t - d) per minute, aligned with y1
        self.p5 = D["le_L"][D["bin_le"]] * self.R1.reshape(-1, 5).mean(axis=1)
        self.m = D["w5"] > 0
        self.band5 = D["le_band"][D["bin_le"]]
        self.c5 = D["le_c"][D["bin_le"]]
        ids = LTL.link_ids(D, le)
        self.link5 = D["le_link"][D["bin_le"]]
        self.ids = ids
        self.nl, self.nb = int(D["nl"]), int(D["nb"])
        m = self.m                                                      # the counted bins, once (used by every inner fit)
        self.pm, self.ym, self.cm, self.bm, self.lm = self.p5[m], D["y5"][m], self.c5[m], self.band5[m], self.link5[m]

    def unit(self, kind, shape):
        """Unit-amplitude W per minute of a model."""
        if kind == "pastorek":
            return pastorek_unit(self.R1, shape[0])
        sc = S["schleiss"]
        return schleiss_unit(self.R1, self.starts, self.lens, float(shape[0]), float(shape[1]), sc["wet_mmh"], sc["dt_min"])

    def a_le(self, a_by_id):
        """a_link per link index of this dataset (1 for a link not in the fit)."""
        return np.array([a_by_id.get(c, 1.0) for c in self.ids])

    def predict(self, fit):
        g1 = self.unit(fit["kind"], fit["shape"])
        a = self.a_le(fit["a"])
        amp = np.asarray(fit["amp"], float)
        W1 = a[self.D["le_link"]].repeat(self.D["le_n"]) * amp[self.D["le_band"]].repeat(self.D["le_n"]) * g1
        pred5 = W1.reshape(-1, 5).mean(axis=1) + np.asarray(fit["c_band"])[self.band5] * self.p5 + self.c5
        return pred5, W1


def inner(T, g5, amp, c, la, free_amp, free_a):
    """Fit (amplitude per band, c_band, log a_link) for one unit curve g5 (5 min means): Huber loss + the a_link ridge of our model."""
    g, p, y, cc, band, link = g5[T.m], T.pm, T.ym, T.cm, T.bm, T.lm
    nb, nl, dl = T.nb, T.nl, F_["huber_delta_db"]
    pen = 0.5 * (dl / F_["a_prior_sd"]) ** 2

    def split(x):
        k = 0
        A = x[k:k + nb] if free_amp else np.asarray(amp, float)
        k += nb if free_amp else 0
        C = x[k:k + nb]
        k += nb
        L = x[k:k + nl] if free_a else np.zeros(nl)
        return A, C, L

    def fun(x):
        A, C, L = split(x)
        ea = np.exp(L)[link]
        Wb = ea * A[band] * g
        r = Wb + C[band] * p + cc - y
        ar = np.abs(r)
        loss = float(np.where(ar <= dl, 0.5 * r * r, dl * (ar - 0.5 * dl)).sum() + pen * L @ L)
        psi = np.clip(r, -dl, dl)
        gr = []
        if free_amp:
            gr.append(np.bincount(band, psi * ea * g, nb))
        gr.append(np.bincount(band, psi * p, nb))
        if free_a:
            gr.append(np.bincount(link, psi * Wb, nl) + 2 * pen * L)
        return loss, np.concatenate(gr)

    x0 = np.r_[np.asarray(amp, float) if free_amp else [], c, la if free_a else []]
    bnd = ([tuple(F_["amp_bounds_db"])] * nb if free_amp else []) + [tuple(F_["c_band_bounds"])] * nb + ([tuple(F_["log_a_bounds"])] * nl if free_a else [])
    r = minimize(fun, np.clip(x0, [b[0] for b in bnd], [b[1] for b in bnd]), jac=True, method="L-BFGS-B", bounds=bnd,
                 options={"maxiter": F_["inner"]["maxiter"], "ftol": 1e-12, "gtol": 1e-7})
    A, C, L = split(r.x)
    return {"amp": A, "c_band": C, "la": L, "loss": float(r.fun), "converged": bool(r.success), "nit": int(r.nit)}


def fit_model(T, kind, version, c_start, log):
    """One literature model version on TRAIN (cached)."""
    name = f"{'Schleiss' if kind == 'schleiss' else 'Pastorek'} {version}"
    file = CACHE / f"fit_{name.replace(' ', '_')}.pkl"
    if file.exists():
        return pickle.loads(file.read_bytes())
    t0 = time.time()
    df = S[kind]["default"]
    amp0 = np.full(T.nb, df["C_db"] if kind == "pastorek" else df["W_max_db"])
    shape0 = [df["zeta"]] if kind == "pastorek" else [df["tau_wet_min"], df["tau_dry_min"]]
    if version == "a":
        g5 = T.unit(kind, shape0).reshape(-1, 5).mean(axis=1)
        r = inner(T, g5, amp0, c_start, np.zeros(T.nl), False, False)
        shape, evals = shape0, 1
    else:
        steps_file = CACHE / f"steps_{name.replace(' ', '_')}.pkl"          # every outer evaluation, saved at once
        done = pickle.loads(steps_file.read_bytes()) if steps_file.exists() else {}
        state = {"amp": amp0, "c": np.asarray(c_start, float), "la": np.zeros(T.nl), "best": None, "n": 0}
        for key, r in done.items():                                        # resume: the best saved step is the warm start
            if state["best"] is None or r["loss"] < state["best"][1]["loss"]:
                state["best"] = (list(key), r)
                state["amp"], state["c"], state["la"] = r["amp"], r["c_band"], r["la"]

        def outer(shape):
            key = tuple(round(float(s), 6) for s in shape)
            if key in done:
                r = done[key]
            else:
                g5 = T.unit(kind, shape).reshape(-1, 5).mean(axis=1)
                r = inner(T, g5, state["amp"], state["c"], state["la"], True, True)
                done[key] = r
                steps_file.write_bytes(pickle.dumps(done))
                log(f"   {name} step {len(done)}: shape {np.round(shape, 4).tolist()} loss {r['loss']:.2f} ({(time.time() - t0) / 60:.1f} min)")
            state["n"] += 1
            if state["best"] is None or r["loss"] < state["best"][1]["loss"]:
                state["best"] = (list(key), r)
                state["amp"], state["c"], state["la"] = r["amp"], r["c_band"], r["la"]      # warm start of the next inner fit
            return r["loss"]

        if kind == "pastorek":
            lo, hi = S["pastorek"]["zeta_bounds"]
            minimize_scalar(lambda z: outer([z]), bounds=(lo, hi), method="bounded", options={"xatol": 1e-3})
        else:
            lo, hi = np.log(S["schleiss"]["tau_bounds_min"])
            o = F_["outer_schleiss"]
            grid = [(tw, td) for tw in o["grid"]["tau_wet_min"] for td in o["grid"]["tau_dry_min"]]
            gl = {g: outer(list(map(float, g))) for g in grid}
            q0 = np.log(min(gl, key=gl.get))
            st = o["refine_step_log"]
            simplex = np.array([q0, q0 + [st, 0.0], q0 + [0.0, st]])
            simplex = np.where(simplex > hi, simplex - 2 * st, simplex)    # keep the first simplex inside the bounds
            minimize(lambda q: outer(np.exp(np.clip(q, lo, hi))), q0, method="Nelder-Mead",
                     options={"initial_simplex": simplex, "xatol": o["xatol"], "fatol": o["fatol"], "maxiter": o["maxiter"]})
        shape, r = state["best"]
        evals = len(done)
    out = {"name": name, "kind": kind, "version": version, "shape": [float(s) for s in shape], "amp": [float(v) for v in r["amp"]],
           "c_band": [float(v) for v in r["c_band"]], "a": dict(zip(T.ids, np.exp(r["la"]).tolist())), "loss": r["loss"],
           "inner_converged": r["converged"], "outer_evals": evals, "seconds": time.time() - t0}
    file.write_bytes(pickle.dumps(out))
    return out

