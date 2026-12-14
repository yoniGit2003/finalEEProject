"""Library of the pinned-path step (decisions.md, "Pinned path", committed before this code was run).

    prob2 = pin(prob, D, le, gammas)              the kernel arrays with the path P(R) = gamma_band x a R^b (ITU-R P.838 at each
                                                  sub-link's own frequency and polarization), the P extension off
    fm = PinnedFormModel(prob2, form, wet, cfg)   the step 8 plug-back model (a8_forms.FormModel) with the P increments held at 0
    z = fm.fit(fm.start(theta, x_a7), use)        theta and the F extension refitted, the path pinned

Nothing in the kernel (ksurf) changes: the pinned path enters through the kernel's own per-minute array `Pfix`.
"""
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import a8_forms as F8, ksurf
from research.waa_ksurface.p_heavy import common as PH
from research.waa_ksurface.pinned_path import paths as P
from research.wet_antenna.system_id import PADM

BANDS = ("28 GHz", "38 GHz")
GAMMA = {"28 GHz": 0.833, "38 GHz": 0.901}                      # the split check 1b values, as given (three decimals)
GAMMA_LO = {"28 GHz": 0.662, "38 GHz": 0.766}                   # the low ends of their 90 % intervals
GAMMA_HI = {"28 GHz": 1.020, "38 GHz": 1.056}                   # the high ends
F_INC_MAX = 6.0
F_AT = [5.0, 10.0, 20.0]
ON_BOUND = 1e-6


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


def record_time(script, part, minutes):
    row = pd.DataFrame([{"script": script, "part": part, "minutes": round(float(minutes), 2), "finished": time.strftime("%Y-%m-%d %H:%M")}])
    if P.RUNTIMES.exists():
        old = pd.read_csv(P.RUNTIMES)
        row = pd.concat([old[~((old.script == script) & (old.part == part))], row], ignore_index=True)
    save(row, P.RUNTIMES, index=False)


def cfg6():
    return {**ksurf.config(), "f_inc_max_db": F_INC_MAX}


# =================================================================================================== the pinned path
def window_idx(D):
    return np.concatenate([o + PADM + np.arange(k) for o, k in zip(D["le_roff"], D["le_n"])])


def rain_minutes(D, rain=None):
    """The rain that drives the model, per minute of the windows (as ksurf.prepare with lag 0)."""
    return np.nan_to_num(np.asarray(D["rain"] if rain is None else rain, float)[window_idx(D)])


def gamma_of(le, gammas):
    return le.band_name.map(gammas).to_numpy(float)


def itu_path(D, le, gammas, rain=None):
    """gamma_band x a R^b per minute (dB/km), each sub-link's own ITU (a, b)."""
    a, b = PH.itu_ab(le)
    rep = np.repeat(np.arange(len(le)), D["le_n"])
    r = rain_minutes(D, rain)
    return gamma_of(le, gammas)[rep] * a[rep] * np.power(r, b[rep])


def pin(prob, D, le, gammas, rain=None):
    """A copy of the kernel arrays with Pfix = gamma_band a R^b per minute and the P extension off (jP = -1)."""
    p = dict(prob)
    p["Pfix"] = itu_path(D, le, gammas, rain)
    p["jP"] = np.full(len(p["Pfix"]), -1, np.int64)
    return p


def no_waa(prob):
    """A copy with W forced to 0: Ffix = 0 and the F extension off (v = 0 every minute, so W stays at its start 0)."""
    p = dict(prob)
    p["Ffix"] = np.zeros(len(p["Ffix"]))
    p["jF"] = np.full(len(p["jF"]), -1, np.int64)
    return p


class PinnedFormModel(F8.FormModel):
    """a8_forms.FormModel with the P increments held at 0 (they do not act when jP = -1; held so the vector is defined)."""

    def __init__(self, prob, form, wet, cfg=None):
        super().__init__(prob, form, wet, cfg)
        self.bounds = self.bounds[:form.p + self.nF] + [(0.0, 0.0)] * self.nP

    def start(self, theta, x_ext):
        z = super().start(theta, x_ext)
        z[self.form.p + self.nF:] = 0.0
        return z

    def start_held(self, theta, f_inc):
        """z from theta and F increments of the same value at every knot of every band (the A6 start)."""
        return np.r_[np.asarray(theta, float), np.full(self.nF, f_inc), np.zeros(self.nP)]


# =================================================================================================== what a fit says
def theta_parts(th):
    c0, c1, c2 = (float(v) for v in th[:3])
    w_half = np.log(-c1) / c0 if (c1 < 0 and c2 < 0) else np.nan
    return c0, c1, c2, c1 / c2, w_half                          # 1 / k_inf = c1 / c2


def f_values(fm, z, at=F_AT):
    """{band: F_full at the rain values `at`} and the F increments per band of a fitted z."""
    x = fm.xfull(z)
    iF = x[fm.m.sl["F"]].reshape(fm.m.nb, -1)
    return {c.band: ksurf.full_curve(c, "F", iF[b], at, fm.cfg) for b, c in enumerate(fm.m.p["curves"])}, iF
