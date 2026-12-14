"""Split check, Step 3 (Q-b): the frozen equation refitted on a grid of k_wet and of the F increment bound (decisions.md,
"Split check", committed before this code was run).

    python -m research.waa_ksurface.split_check.kwet_grid       the six fits (cached per grid point), code check, tables

The step 8 plug-back full fit exactly (a8_name.setting(): the A7 setting, stage-2 values, the learning events; the accepted
drying form through a8_forms.FormModel; F, P measured parts fixed, extensions free; L-BFGS-B, maxiter 300; Huber 0.3 dB),
on 1 / k_wet = 1.74 (gauge estimate), 5, 10.92 min (radar estimate) x f_inc_max_db = 3, 6. TRAIN only.
Code check: (1.74, 3) and (10.92, 3) must reproduce step 8's stored fits (plug_0.pkl) to 1e-9 relative, else STOP.
"""
import pickle
import sys
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import a8_forms as F8, a8_name as a8, ksurf
from research.waa_ksurface.split_check import common as C, paths as P

KWET = [("1.74 (gauge estimate)", "gauge", "gauge"), ("5", None, "radar"), ("10.92 (radar estimate)", "radar", "radar")]   # (label, stored wet, start)
FMAX = [3.0, 6.0]
F_AT = [5.0, 10.0, 20.0]
RTOL = 1e-9
ON_BOUND = 1e-6
F20_DIFF_DB = 1.0
LOSS_DIFF_DB = 0.0029
log = C.log


def rms(loss):
    return float(np.sqrt(2.0 * loss))


def fit_point(ctx, label, wet_key, start_key, fmax):
    f = P.KG_CACHE / f"kwet_{label.split()[0]}_fmax_{fmax:g}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    prob, use, fit, rk, rf, form, name = (ctx[k] for k in ("prob", "use", "fit", "rk", "rf", "form", "name"))
    wet = rf["wet"][wet_key] if wet_key else (np.array([np.log(1.0 / 5.0)]), np.zeros(0))
    cfg = {**ksurf.config(), "f_inc_max_db": fmax}
    fm = F8.FormModel(prob, form, wet, cfg=cfg)
    t0 = time.time()
    z = fm.fit(fm.start(rk["fits"][name]["theta"][start_key], fit["x"][start_key]), ctx["use"])
    out = {"label": label, "fmax": fmax, "wet_gw": float(np.asarray(wet[0])[0]), "z": z, **fm.last, "minutes": (time.time() - t0) / 60}
    x = fm.xfull(z)
    m = fm.m
    nb = prob["nb"]
    iF, iP = x[m.sl["F"]].reshape(nb, -1), x[m.sl["P"]].reshape(nb, -1)
    out["bands"] = [c.band for c in prob["curves"]]
    out["F"] = {c.band: ksurf.full_curve(c, "F", iF[b], F_AT, cfg) for b, c in enumerate(prob["curves"])}
    out["P"] = {c.band: ksurf.full_curve(c, "P", iP[b], cfg["p_knots_mmh"], cfg) for b, c in enumerate(prob["curves"])}
    out["iF"], out["iP"], out["p_knots"], out["p_max"] = iF, iP, list(cfg["p_knots_mmh"]), cfg["p_inc_max_db_km"]
    P.KG_CACHE.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(out))
    return out


def theta_parts(th):
    c0, c1, c2 = (float(v) for v in th[:3])
    k_inf = c2 / c1
    w_half = np.log(-c1) / c0 if (c1 < 0 and c2 < 0) else np.nan
    return c0, c1, c2, 1.0 / k_inf, w_half


def main():
    t0 = time.time()
    log("=== split check, Step 3: k_wet x F-bound grid ===")
    S, prob, use, score, fold, fit = a8.setting()
    rk, rf, plug = a8.load("rank"), a8.load("refs"), a8.load("plug_0")
    assert plug["accepted"]
    name = plug["name"]
    ctx = {"prob": prob, "use": use, "fit": fit, "rk": rk, "rf": rf, "form": a8.make_form(plug["spec"]), "name": name}
    log(f"setting: {len(prob['le_n'])} link-events; form {name}; stored 1 / k_wet: gauge {1 / np.exp(rf['wet']['gauge'][0][0]):.4f}, "
        f"radar {1 / np.exp(rf['wet']['radar'][0][0]):.4f} min ({(time.time() - t0) / 60:.1f} min)")
    res = {}
    # the code check first: the two step 8 points
    checks = []
    for label, wk, sk in (KWET[0], KWET[2]):
        r = fit_point(ctx, label, wk, sk, 3.0)
        res[(label, 3.0)] = r
        ref = plug["est"][wk]
        dz = float(np.max(np.abs(r["z"] - ref["z"]) / np.maximum(1.0, np.abs(ref["z"]))))
        dl = abs(r["loss"] / ref["train_loss"] - 1)
        checks.append({"grid point": f"{label}, f_inc_max 3", "step 8 estimate": wk, "largest relative |dz|": dz, "relative |d loss|": dl,
                       "pass": dz <= RTOL and dl <= RTOL})
        log(f"   code check ({label}, 3): |dz| {dz:.1e}, |d loss| {dl:.1e} -> {'pass' if checks[-1]['pass'] else 'FAIL'} ({r['minutes']:.1f} min)")
    chk = pd.DataFrame(checks)
    save(chk, P.KG_CHECK, index=False)
    if not chk["pass"].all():
        C.record_time("kwet_grid", "code check (failed)", (time.time() - t0) / 60)
        log("=== CODE CHECK FAILED: STOP (the other grid points are not fitted) ===")
        sys.exit(2)
    for label, wk, sk in KWET:
        for fmax in FMAX:
            if (label, fmax) not in res:
                res[(label, fmax)] = fit_point(ctx, label, wk, sk, fmax)
                log(f"   ({label}, {fmax:g}): loss {res[(label, fmax)]['loss']:.6f}; converged {res[(label, fmax)]['converged']} "
                    f"({res[(label, fmax)]['minutes']:.1f} min)")
    rows, bounds = [], []
    for (label, fmax), r in res.items():
        c0, c1, c2, tinf, wh = theta_parts(r["z"])
        row = {"1/k_wet label (min)": label, "1/k_wet exact (min)": 1.0 / np.exp(r["wet_gw"]), "f_inc_max_db": fmax, "mean Huber loss (dB^2)": r["loss"],
               "RMS form sqrt(2 loss) (dB)": rms(r["loss"]), "converged": r["converged"], "iterations": r["nit"], "c0": c0, "c1": c1, "c2": c2,
               "1/k_inf (min)": tinf, "W_half (dB)": wh, "fit minutes": r["minutes"]}
        for band in r["bands"]:
            for R_, v in zip(F_AT, r["F"][band]):
                row[f"F {band} @{R_:g} (dB)"] = float(v)
            for R_, v in zip(r["p_knots"], r["P"][band]):
                row[f"P {band} @{R_:g} (dB/km)"] = float(v)
        rows.append(row)
        for kind, inc, hi, knots in (("F", r["iF"], fmax, F_AT), ("P", r["iP"], r["p_max"], r["p_knots"])):
            for b, band in enumerate(r["bands"]):
                for j, v in enumerate(inc[b]):
                    on = "lower (0)" if v <= ON_BOUND else ("upper" if v >= hi - ON_BOUND else "")
                    if on:
                        bounds.append({"1/k_wet label (min)": label, "f_inc_max_db": fmax, "curve": kind, "band": band,
                                       "increment": f"to knot {knots[j]:g} mm/h", "value": float(v), "bound": on, "upper bound": hi})
    t = pd.DataFrame(rows).sort_values(["f_inc_max_db", "1/k_wet exact (min)"]).reset_index(drop=True)
    save(t, P.KG_FITS, index=False)
    save(pd.DataFrame(bounds, columns=["1/k_wet label (min)", "f_inc_max_db", "curve", "band", "increment", "value", "bound", "upper bound"]),
         P.KG_BOUNDS, index=False)
    loss_range = float(t["RMS form sqrt(2 loss) (dB)"].max() - t["RMS form sqrt(2 loss) (dB)"].min())
    for band in res[(KWET[0][0], 3.0)]["bands"]:
        col = f"F {band} @20 (dB)"
        fr = float(t[col].max() - t[col].min())
        reading = "heavy-rain F not determined" if (fr > F20_DIFF_DB and loss_range < LOSS_DIFF_DB) else "heavy-rain F determined on this grid"
        log(f"   reading {band}: F(20) range {fr:.3f} dB, loss range {loss_range:.5f} dB -> {reading}")
    print(t.round(4).T.to_string())
    C.record_time("kwet_grid", "six fits", (time.time() - t0) / 60)
    log(f"=== Step 3 ended ({(time.time() - t0) / 60:.1f} min) ===")


if __name__ == "__main__":
    main()
