"""Pinned path, the real fits (decisions.md, "Pinned path", committed before this code was run).

    python -m research.waa_ksurface.pinned_path.fit             code checks (a), (b); the fits (cached); item 1 tables; product

The step 8 plug-back full fit (a8_name.setting(); a8_forms.FormModel with the accepted form; L-BFGS-B, maxiter 300; Huber
0.3 dB) with the path pinned at gamma_band x ITU and f_inc_max_db = 6, at 1 / k_wet = 1.74, 5, 10.92 min; sensitivity at
10.92 min: gamma = 1.0, the low ends, the high ends. v2 = the fit at 10.92 min with gamma = 0.833 / 0.901. TRAIN only.
The fake gate (fake_gate.py) must have passed: this script refuses to run otherwise.
"""
import json
import pickle
import sys
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import a8_forms as F8, a8_name as a8, ksurf
from research.waa_ksurface import paths as WP
from research.waa_ksurface.pinned_path import common as C, paths as P

TOL = 1e-9
log = C.log
# (label, stored wet estimate or None for 5 min, start estimate, gammas, role)
FITS = [("1.74 (gauge estimate)", "gauge", "gauge", C.GAMMA, "k_wet grid"),
        ("5", None, "radar", C.GAMMA, "k_wet grid"),
        ("10.92 (radar estimate)", "radar", "radar", C.GAMMA, "v2"),
        ("10.92 (radar estimate)", "radar", "radar", {b: 1.0 for b in C.BANDS}, "sensitivity: gamma = 1.0"),
        ("10.92 (radar estimate)", "radar", "radar", C.GAMMA_LO, "sensitivity: gamma low ends"),
        ("10.92 (radar estimate)", "radar", "radar", C.GAMMA_HI, "sensitivity: gamma high ends")]


def context():
    S, prob, use, score, fold, fit = a8.setting()
    rk, rf, plug = a8.load("rank"), a8.load("refs"), a8.load("plug_0")
    assert plug["accepted"]
    return {"S": S, "prob": prob, "use": use, "fit": fit, "rk": rk, "rf": rf, "plug": plug, "name": plug["name"], "form": a8.make_form(plug["spec"])}


def wet_of(ctx, key):
    return ctx["rf"]["wet"][key] if key else (np.array([np.log(1.0 / 5.0)]), np.zeros(0))


# =================================================================================================== code checks
def code_checks(ctx):
    S, prob, use, plug, form = ctx["S"], ctx["prob"], ctx["use"], ctx["plug"], ctx["form"]
    D, le = S["D"], S["le"]
    rows = []
    # (a) the pinned path through the kernel, W forced to 0, against numpy
    p0 = C.no_waa(C.pin(prob, D, le, C.GAMMA))
    fm = C.PinnedFormModel(p0, form, ctx["rf"]["wet"]["radar"], C.cfg6())
    out5 = fm.simulate(plug["est"]["radar"]["z"])[1]
    rep = np.repeat(np.arange(len(le)), D["le_n"])
    direct = (D["le_L"][rep] * C.itu_path(D, le, C.GAMMA)).reshape(-1, 5).mean(axis=1)
    dev = float(np.max(np.abs(out5 - direct)))
    rows.append({"check": "(a) pinned path, W = 0: kernel vs numpy (dB, 5 min, all link-events)", "value": dev, "tolerance": TOL, "pass": dev <= TOL})
    # (b) step 8's P (measured + its fitted extension) moved into Pfix: the loss at step 8's z must be its training loss
    est = plug["est"]["radar"]
    fm8 = F8.FormModel(prob, form, est["wet"])
    iP = fm8.xfull(est["z"])[fm8.m.sl["P"]].reshape(fm8.m.nb, -1)
    r = C.rain_minutes(D)
    bm = prob["band"][rep]
    pfix = np.empty(len(r))
    for b, c in enumerate(prob["curves"]):
        m = bm == b
        pfix[m] = ksurf.full_curve(c, "P", iP[b], r[m])
    pb = dict(prob)
    pb["Pfix"], pb["jP"] = pfix, np.full(len(r), -1, np.int64)
    fmb = F8.FormModel(pb, form, est["wet"])
    val = fmb.loss(est["z"], use)[0]
    dl = abs(val / est["train_loss"] - 1)
    rows.append({"check": "(b) step 8 P moved into Pfix: loss at step 8's z vs its stored training loss (relative)", "value": dl, "tolerance": TOL, "pass": dl <= TOL})
    for q in rows:
        log(f"   code check {q['check']}: {q['value']:.2e} -> {'pass' if q['pass'] else 'FAIL'}")
    t = pd.DataFrame(rows)
    save(t, P.FT_CHECK, index=False)
    return bool(t["pass"].all())


# =================================================================================================== one fit
def key_of(label, gammas):
    return f"kwet_{label.split()[0]}_g28_{gammas['28 GHz']:.3f}_g38_{gammas['38 GHz']:.3f}"


def fit_one(ctx, label, wet_key, start_key, gammas):
    f = P.FT_CACHE / f"{key_of(label, gammas)}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    S, prob, form, name = ctx["S"], ctx["prob"], ctx["form"], ctx["name"]
    wet = wet_of(ctx, wet_key)
    fm = C.PinnedFormModel(C.pin(prob, S["D"], S["le"], gammas), form, wet, C.cfg6())
    t0 = time.time()
    z0 = fm.start(ctx["rk"]["fits"][name]["theta"][start_key], ctx["fit"]["x"][start_key])
    z = fm.fit(z0, ctx["use"])
    Fv, iF = C.f_values(fm, z)
    out = {"label": label, "gammas": dict(gammas), "wet_gw": float(np.asarray(wet[0])[0]), "z": z, "z0": z0, **fm.last,
           "minutes": (time.time() - t0) / 60, "F": Fv, "iF": iF, "x": fm.xfull(z), "bands": [c.band for c in prob["curves"]]}
    P.FT_CACHE.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(out))
    return out


def frozen_row(ctx):
    """The frozen equation as a reference row (its stored vector and step 8 training loss at the radar estimate)."""
    eq = json.loads(WP.B_EQUATION.read_text(encoding="utf-8"))
    est = ctx["plug"]["est"]["radar"]
    c0, c1, c2, tinf, wh = C.theta_parts(eq["drying"]["theta"])
    row = {"fit": "frozen equation (reference)", "1/k_wet (min)": eq["tau_wet_min"], "gamma 28 GHz": np.nan, "gamma 38 GHz": np.nan,
           "f_inc_max_db": 3.0, "mean Huber loss (dB^2)": est["train_loss"], "RMS form sqrt(2 loss) (dB)": float(np.sqrt(2 * est["train_loss"])),
           "converged": est["converged"], "iterations": est["iterations"], "c0": c0, "c1": c1, "c2": c2, "1/k_inf (min)": tinf, "W_half (dB)": wh}
    for band in C.BANDS:
        v = eq["extensions_EFFECTIVE_R1"][band]["F_at_knots_db"]
        for R_, x in zip(C.F_AT, v):
            row[f"F {band} @{R_:g} (dB)"] = float(x)
    return row


def product(ctx, r):
    """a8_equation_v2_pinned_path.json: v2 (1 / k_wet = 10.92 min, gamma = 0.833 / 0.901)."""
    eq = json.loads(WP.B_EQUATION.read_text(encoding="utf-8"))
    th = r["z"][:ctx["form"].p]
    cfg = C.cfg6()
    out = {"written_by": "research/waa_ksurface/pinned_path/fit.py", "date": time.strftime("%Y-%m-%d"),
           "status": "v2 of the equation (decisions.md, 'Pinned path'); the frozen equation a8_equation_frozen.json is unchanged",
           "equation": eq["equation"], "path": "P(R) = gamma_band * a * R^b for all R, (a, b) = ITU-R P.838 at each sub-link's own frequency and polarization",
           "gamma_band": r["gammas"], "gamma_source": "split check 1b, gamma_data (all links), three decimals",
           "rain_input": eq["rain_input"], "bands": list(C.BANDS), "tau_wet_min": float(1.0 / np.exp(r["wet_gw"])),
           "drying": {"kind": "closed form (step 8, accepted)", "name": ctx["name"], "formula": eq["drying"]["formula"], "sympy": eq["drying"]["sympy"],
                      "theta": [float(v) for v in th], "theta_symbols": eq["drying"]["theta_symbols"],
                      "natural": {s: float(v) for s, v in zip(eq["drying"]["theta_symbols"], th)}, "kernel": eq["drying"]["kernel"]},
           "ksurf_parameter_vector": [float(v) for v in r["x"]], "parameter_vector_note": "the P increments are 0 and do not act: the path is pinned (Pfix, jP = -1)",
           "w_knots_dry_db": [float(v) for v in F8.GRID], "ksurf_config_a5": {k: v for k, v in cfg.items()},
           "F_measured": eq["F_P_measured"], "F_extension": {b: {"F_knots_mmh": list(C.F_AT), "F_at_knots_db": [float(v) for v in r["F"][b]]} for b in C.BANDS},
           "train_loss": r["loss"], "converged": r["converged"], "iterations": r["nit"]}
    P.PRODUCTS.mkdir(parents=True, exist_ok=True)
    P.PRODUCT.write_text(json.dumps(out, indent=1), encoding="utf-8")


def main():
    t0 = time.time()
    log("=== pinned path: the real fits ===")
    gate = pd.read_csv(P.FG_GATE) if P.FG_GATE.exists() else None
    if gate is None or not bool(gate["pass"].all()):
        log("=== the fake gate has not passed: the real fits are not run ===")
        sys.exit(3)
    ctx = context()
    log(f"setting: {len(ctx['prob']['le_n'])} link-events; form {ctx['name']}; {(time.time() - t0) / 60:.1f} min")
    if not code_checks(ctx):
        C.record_time("fit", "code checks (failed)", (time.time() - t0) / 60)
        log("=== CODE CHECK FAILED: STOP (no fit) ===")
        sys.exit(2)
    rows, bounds, res = [frozen_row(ctx)], [], {}
    for label, wk, sk, gam, role in FITS:
        r = fit_one(ctx, label, wk, sk, gam)
        res[role if role != "k_wet grid" else label] = r
        log(f"   {role} ({label}, gamma {gam['28 GHz']:.3f} / {gam['38 GHz']:.3f}): loss {r['loss']:.6f}; converged {r['converged']}; "
            f"{r['nit']} iterations; F(20) {r['F']['28 GHz'][2]:.3f} / {r['F']['38 GHz'][2]:.3f} dB ({r['minutes']:.1f} min)")
        c0, c1, c2, tinf, wh = C.theta_parts(r["z"])
        row = {"fit": role, "1/k_wet (min)": 1.0 / np.exp(r["wet_gw"]), "gamma 28 GHz": gam["28 GHz"], "gamma 38 GHz": gam["38 GHz"], "f_inc_max_db": C.F_INC_MAX,
               "mean Huber loss (dB^2)": r["loss"], "RMS form sqrt(2 loss) (dB)": float(np.sqrt(2 * r["loss"])), "converged": r["converged"],
               "iterations": r["nit"], "c0": c0, "c1": c1, "c2": c2, "1/k_inf (min)": tinf, "W_half (dB)": wh, "fit minutes": r["minutes"]}
        for b, band in enumerate(r["bands"]):
            for R_, v in zip(C.F_AT, r["F"][band]):
                row[f"F {band} @{R_:g} (dB)"] = float(v)
            for j, v in enumerate(r["iF"][b]):
                on = "lower (0)" if v <= C.ON_BOUND else ("upper" if v >= C.F_INC_MAX - C.ON_BOUND else "")
                if on:
                    bounds.append({"fit": role, "1/k_wet (min)": row["1/k_wet (min)"], "band": band, "increment": f"to knot {C.F_AT[j]:g} mm/h",
                                   "value": float(v), "bound": on, "upper bound": C.F_INC_MAX})
        rows.append(row)
    save(pd.DataFrame(rows), P.FT_FITS, index=False)
    save(pd.DataFrame(bounds, columns=["fit", "1/k_wet (min)", "band", "increment", "value", "bound", "upper bound"]), P.FT_BOUNDS, index=False)
    product(ctx, res["v2"])
    log(f"   product written: {P.PRODUCT.name}")
    print(pd.DataFrame(rows).round(4).T.to_string())
    C.record_time("fit", "code checks and fits", (time.time() - t0) / 60)
    log(f"=== fits ended ({(time.time() - t0) / 60:.1f} min) ===")


if __name__ == "__main__":
    main()
