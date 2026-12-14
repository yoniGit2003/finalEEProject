"""Split check, Step 2 (Q-a): rain totals by link length, from the rain_cmp inversion on TRAIN (decisions.md, "Split check").

    python -m research.waa_ksurface.split_check.rain_totals            forward code check (STOP if it fails), inversion, table
    python -m research.waa_ksurface.split_check.rain_totals --table    the table from the saved retrievals (no inversion)
    python -m research.waa_ksurface.split_check.rain_totals --add-v    variant (v) only (decisions.md, "Pinned path (v2) dropped;
                                                                       split check Step 2 variant (v)"): forward check, its
                                                                       inversion, (i)-(iv) from the cache, table rain_totals_v.csv

Variants (lag 0, W = 0 at the start of every window, the rain_cmp bisection with R_hi = 200 mm/h):
    (i)   the frozen equation (rain_cmp.models.Ours, unchanged)
    (ii)  frozen WAA (k_wet, k_dry form, F with its frozen extension), path replaced by ITU: L a R^b
    (iii) F held at its last measured value above 3.2 mm/h (extension increments 0), frozen k, ITU path
    (iv)  no WAA, ITU path: L a R^b (context)
    (v)   frozen WAA, path gamma_band L a R^b with the Step 1b gamma_data (0.833 at 28 GHz, 0.901 at 38 GHz); --add-v
Metric: sum retrieved / sum reference - 1 per band and length class, references radar / g_e (all learning link-events) and
the City gauge (gauge link-events with a gauge total >= 1 mm). TRAIN only.
"""
import sys
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import b_val as B, ksurf
from research.waa_ksurface.rain_cmp import models as M
from research.waa_ksurface.split_check import common as C, paths as P

VARIANTS = ["(i) frozen equation", "(ii) frozen WAA, ITU path", "(iii) F held above 3.2 mm/h, frozen k, ITU path", "(iv) no WAA, ITU path"]
VARIANT_V = "(v) frozen WAA, gamma x ITU path"
GAMMA_V = {"28 GHz": 0.833, "38 GHz": 0.901}
R_HI = 200.0
TOL_FORWARD = 1e-9
MIN_GAUGE_MM = 1.0
log = C.log


# =================================================================================================== the variants
class OursITU(M.Ours):
    """The frozen equation's WAA (one minute at a time, as rain_cmp.models.Ours) with the path L a R^b (ITU-R P.838 at the
    sub-link's own frequency and polarization). zero_F: the F extension increments set to 0 (F held above its valid range)."""

    def __init__(self, le, a, b, zero_F=False):
        super().__init__(le)
        self.a, self.b = np.asarray(a, float), np.asarray(b, float)
        if zero_F:
            self.iF = np.zeros_like(self.iF)

    def step(self, W, R):
        v = self._curve("F", R)
        k = np.where(v > W, self.m.k(self.x, "wetting", R, W), self.m.k(self.x, "drying", R, W))
        Wn = v + (W - v) * np.exp(-k)
        return Wn, Wn + self.L * self.a * np.power(R, self.b)


class NoWAAITU:
    """A - c = L a R^b: no WAA, the ITU path."""
    lag = 0

    def __init__(self, le, a, b):
        self.L, self.a, self.b, self.n = le.L_km.to_numpy(float), np.asarray(a, float), np.asarray(b, float), len(le)

    def init(self):
        return np.zeros(self.n)

    def step(self, W, R):
        return W, self.L * self.a * np.power(R, self.b)


def build(st):
    le = st["le"]
    return {VARIANTS[0]: M.Ours(le), VARIANTS[1]: OursITU(le, st["a"], st["b"]), VARIANTS[2]: OursITU(le, st["a"], st["b"], zero_F=True),
            VARIANTS[3]: NoWAAITU(le, st["a"], st["b"])}


def gamma_le(st):
    """gamma_band of every link-event (variant (v))."""
    bn = st["band_name"]
    assert set(np.unique(bn)) <= set(GAMMA_V), np.unique(bn)
    return np.array([GAMMA_V[b] for b in bn], float)


# =================================================================================================== forward code check
def official(st):
    """The 5 min A - c of each variant from the official kernel (ksurf) or the direct formula, radar / g_e input."""
    D = st["D"]
    prob = ksurf.prepare(D, st["band"], st["curves"], D["rain"], 0)
    m, x = B.ours_model(prob)
    out = {VARIANTS[0]: m.simulate(x)[1]}
    r_w = np.nan_to_num(np.asarray(D["rain"], float)[np.concatenate([o + M.PADM + np.arange(k) for o, k in zip(D["le_roff"], D["le_n"])])])
    a1, b1 = st["a"][st["rep"]], st["b"][st["rep"]]
    path1 = a1 * np.power(r_w, b1)
    p2 = dict(prob)
    p2["Pfix"] = path1.copy()
    p2["jP"] = np.full(len(path1), -1, np.int64)               # the P extension off: the path term is L a R^b per minute
    m2, _ = B.ours_model(p2)
    out[VARIANTS[1]] = m2.simulate(x)[1]
    x3 = x.copy()
    x3[m2.sl["F"]] = 0.0
    out[VARIANTS[2]] = m2.simulate(x3)[1]
    out[VARIANTS[3]] = (st["L"][st["rep"]] * path1).reshape(-1, 5).mean(axis=1)
    p5 = dict(prob)
    p5["Pfix"] = gamma_le(st)[st["rep"]] * path1              # variant (v): the path term gamma_band a R^b per minute
    p5["jP"] = np.full(len(path1), -1, np.int64)
    m5, _ = B.ours_model(p5)
    out[VARIANT_V] = m5.simulate(x)[1]
    return out


def forward_check(st, models, out=P.RT_FORWARD):
    D = st["D"]
    ref = official(st)
    rain_in = M.rain_minutes(D, D["rain"], 0)
    rows = []
    for name, mod in models.items():
        own = M.to5(M.forward(mod, rain_in), D["le_n"], 5)
        dev = float(np.nanmax(np.abs(own - ref[name])))
        rows.append({"variant": name, "largest |own step - official| (dB, 5 min)": dev, "pass": dev <= TOL_FORWARD})
        log(f"   forward check {name}: {dev:.2e} dB -> {'pass' if dev <= TOL_FORWARD else 'FAIL'}")
    t = pd.DataFrame(rows)
    save(t, out, index=False)
    return bool(t["pass"].all())


# =================================================================================================== inversion and table
def retrieve(st, models):
    D = st["D"]
    y, n1, nfill = M.measured_minutes(D)
    log(f"   1 min A - c: {n1} minutes from the 1 min value, {nfill} from the 5 min bin")
    out = {}
    for name, mod in models.items():
        t0 = time.time()
        R_in, clip = M.invert(mod, y, R_HI)
        out[name] = M.to5(M.unlag(R_in, mod.lag, D["le_n"]), D["le_n"], 3)
        log(f"   {name}: retrieved; {int(clip.sum())} minutes clipped at {R_HI:g} mm/h ({(time.time() - t0) / 60:.1f} min)")
        out[f"clipped|{name}"] = int(clip.sum())
    P.CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(P.RT_CACHE, **{f"v{i}": out[v] for i, v in enumerate(VARIANTS)}, clipped=np.array([out[f"clipped|{v}"] for v in VARIANTS]),
                        minutes_1min=np.array([n1]), minutes_from_5min=np.array([nfill]))
    return out


def table(st, ret, mult, variants=VARIANTS, out=P.RT_TABLE):
    bl, ev_le, H = st["bin_le"], st["ev_le"], C.H
    common = st["scored"] & np.logical_and.reduce([np.isfinite(ret[v]) for v in variants])
    g5 = st["g1"].reshape(-1, 5).mean(axis=1)
    n = len(st["le"])
    E = len(st["events"])
    lc = C.length_class(st["L"])
    rows = []
    refs = []
    # (a) radar / g_e, all learning link-events
    refs.append(("radar / g_e", common, st["R5"], np.ones(n, bool)))
    # (b) City gauge, gauge link-events with a gauge total >= 1 mm over their common, gauge-valid bins
    gm = common & st["g5_ok"] & st["gauge_le"][bl]
    gtot = np.bincount(bl[gm], weights=g5[gm] * H, minlength=n)
    refs.append(("City gauge (total >= 1 mm)", gm, g5, gtot >= MIN_GAUGE_MM))
    for ref_name, bins, ref5, le_ok in refs:
        b = bins & le_ok[bl]
        ref_le = np.bincount(bl[b], weights=ref5[b] * H, minlength=n)
        has = np.bincount(bl[b], minlength=n) > 0
        for v in variants:
            ret_le = np.bincount(bl[b], weights=ret[v][b] * H, minlength=n)
            for band in C.BANDS:
                for cname in [c[0] for c in C.LENGTH_CLASSES] + ["all lengths"]:
                    g = has & (st["band_name"] == band) & ((lc == cname) if cname != "all lengths" else True)
                    re_ = np.bincount(ev_le[g], weights=ret_le[g], minlength=E)
                    rf_ = np.bincount(ev_le[g], weights=ref_le[g], minlength=E)
                    if rf_.sum() <= 0:
                        rows.append({"reference": ref_name, "variant": v, "band": band, "length class": cname, "link_events": int(g.sum()), "links": 0,
                                     "events": 0, "retrieved (mm)": np.nan, "reference (mm)": np.nan, "ratio - 1": np.nan, "90 % lo": np.nan, "90 % hi": np.nan})
                        continue
                    bt = (mult @ re_) / np.where(mult @ rf_ > 0, mult @ rf_, np.nan) - 1
                    lo, hi = C.interval(bt)
                    rows.append({"reference": ref_name, "variant": v, "band": band, "length class": cname, "link_events": int(g.sum()),
                                 "links": int(st["le"].cml_id[g].nunique()), "events": int(len(np.unique(ev_le[g]))), "retrieved (mm)": float(re_.sum()),
                                 "reference (mm)": float(rf_.sum()), "ratio - 1": float(re_.sum() / rf_.sum() - 1), "90 % lo": lo, "90 % hi": hi})
    t = pd.DataFrame(rows)
    save(t, out, index=False)
    log(f"   bins scored by every variant: {int(common.sum())} of {int(st['scored'].sum())} scored")
    return t


def add_v():
    """Variant (v): forward check (all five variants), inversion of (v) only, (i)-(iv) from the cache, code check that
    their rows equal the committed rain_totals.csv, table rain_totals_v.csv."""
    t0 = time.time()
    log("=== split check, Step 2 addition: variant (v), path gamma_band x ITU ===")
    st = C.setting()
    mult = C.draws(len(st["events"]))
    models = build(st)
    models[VARIANT_V] = OursITU(st["le"], gamma_le(st) * np.asarray(st["a"], float), st["b"])
    if "--table" in sys.argv:                                   # the table step only, from the saved retrievals
        rv = np.load(P.RT_CACHE_V)["v4"]
    else:
        ok = forward_check(st, models, P.RT_FORWARD_V)
        C.record_time("rain_totals", "(v) forward check", (time.time() - t0) / 60)
        if not ok:
            log("=== FORWARD CODE CHECK FAILED: STOP (no inversion) ===")
            sys.exit(2)
        t1 = time.time()
        D = st["D"]
        y, n1, nfill = M.measured_minutes(D)
        R_in, clip = M.invert(models[VARIANT_V], y, R_HI)
        rv = M.to5(M.unlag(R_in, models[VARIANT_V].lag, D["le_n"]), D["le_n"], 3)
        log(f"   {VARIANT_V}: retrieved; {int(clip.sum())} minutes clipped at {R_HI:g} mm/h ({(time.time() - t1) / 60:.1f} min)")
        np.savez_compressed(P.RT_CACHE_V, v4=rv, clipped=np.array([int(clip.sum())]))
        C.record_time("rain_totals", "(v) inversion", (time.time() - t1) / 60)
    z = np.load(P.RT_CACHE)
    ret = {v: z[f"v{i}"] for i, v in enumerate(VARIANTS)}
    ret[VARIANT_V] = rv
    old_common = st["scored"] & np.logical_and.reduce([np.isfinite(ret[v]) for v in VARIANTS])
    new_common = old_common & np.isfinite(rv)
    log(f"   bins scored by (i)-(iv): {int(old_common.sum())}; also by (v): {int(new_common.sum())}")
    t = table(st, ret, mult, VARIANTS + [VARIANT_V], P.RT_TABLE_V)
    old = pd.read_csv(P.RT_TABLE)
    new = t[t.variant != VARIANT_V].reset_index(drop=True)
    num = ["link_events", "links", "events", "retrieved (mm)", "reference (mm)", "ratio - 1", "90 % lo", "90 % hi"]
    lab = ["reference", "variant", "band", "length class"]      # labels compared as plain text (fix logged in decisions.md)
    same = len(old) == len(new) and all((old[c].astype(str).to_numpy() == new[c].astype(str).to_numpy()).all() for c in lab) and all(
        np.allclose(old[c].to_numpy(float), new[c].to_numpy(float), rtol=0, atol=1e-9, equal_nan=True) for c in num)
    log(f"   code check: rows (i)-(iv) equal the committed rain_totals.csv: {'pass' if same else 'FAIL'}")
    if not same:
        log("=== CODE CHECK FAILED: STOP ===")
        sys.exit(3)
    v = t[t.variant.isin([VARIANTS[0], VARIANTS[1], VARIANT_V])]
    print(v.round(3).to_string())
    log(f"=== Step 2 addition ended ({(time.time() - t0) / 60:.1f} min) ===")


def main():
    if "--add-v" in sys.argv:
        return add_v()
    t0 = time.time()
    log("=== split check, Step 2: rain totals by link length ===")
    st = C.setting()
    mult = C.draws(len(st["events"]))
    models = build(st)
    if "--table" in sys.argv:
        z = np.load(P.RT_CACHE)
        ret = {v: z[f"v{i}"] for i, v in enumerate(VARIANTS)}
    else:
        ok = forward_check(st, models)
        C.record_time("rain_totals", "forward check", (time.time() - t0) / 60)
        if not ok:
            log("=== FORWARD CODE CHECK FAILED: STOP (no inversion) ===")
            sys.exit(2)
        t1 = time.time()
        ret = retrieve(st, models)
        C.record_time("rain_totals", "inversion", (time.time() - t1) / 60)
    t = table(st, ret, mult)
    print(t[t["length class"] != "x"].round(3).to_string())
    log(f"=== Step 2 ended ({(time.time() - t0) / 60:.1f} min) ===")


if __name__ == "__main__":
    main()
