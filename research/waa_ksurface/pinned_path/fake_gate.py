"""Pinned path, the fake gate (decisions.md, "Pinned path", committed before this code was run).

    python -m research.waa_ksurface.pinned_path.fake_gate        5 replicates x 2 pin factors (cached per fit), the gate table

The A6 fake world (fake6 pieces, in the random-number order of fake6.make) on the A7 setting of the fit: truth (a) of A6
(k_wet = 0.2, k_dry = 1/15 per min), F_true = 3 R / (R + 2) dB with its known extension, the A6 link shift, offset, white
noise and 0.3 dB grid, P_true = 1.0 x ITU on the true 1 min rain, the radar input with the T1 slow error (sigma_c 0.26).
The pinned fit with the path at 0.9 x and 1.0 x the truth, k_wet held at the truth. PASS (a6.judge) if F_full at 5 and
10 mm/h is within 25 % of the truth in at least 4 of 5 replicates, per band, knot and pin factor. A FAIL is a STOP (exit 1).
"""
import pickle
import sys
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import a8_name as a8, data, fake6, ksurf
from research.waa_ksurface.pinned_path import common as C, paths as P

A6 = data.branch_config()["a6"]
J = A6["judge"]
SEED, REPS = 9900, 5
PINS = [0.9, 1.0]
TRUTH = A6["truths"]["a"]
K_WET_TRUE = TRUTH["k_wet"]
JUDGED = [5.0, 10.0]
log = C.log


def make_itu(S, seed):
    """Fake A - c (5 min, c = 0) and the radar input, in the random-number order of fake6.make (no ghost, no gauge)."""
    D, le = S["D"], S["le"]
    N = A6["noise"]
    rng = np.random.default_rng(seed)
    n, rep = D["le_n"], np.repeat(np.arange(len(le)), D["le_n"])
    r1_pad = fake6.rain_per_minute(D, rng)
    r1 = r1_pad[C.window_idx(D)]
    band = le.band_name.map({c.band: i for i, c in enumerate(S["curves"])}).to_numpy()
    v = np.empty(len(r1))
    for b, c in enumerate(S["curves"]):
        m = band[rep] == b
        v[m] = ksurf.full_curve(c, "F", S["iF"][b], r1[m])
    p = C.itu_path(D, le, {b: 1.0 for b in C.BANDS}, r1_pad)     # P_true = 1.0 x ITU on the true 1 min rain
    link_shift = rng.normal(0, N["link_sd_db"], D["nl"])[D["le_link"]]
    v = np.where(r1 > 0, np.maximum(v + link_shift[rep], 0.0), 0.0)
    W = fake6._truth(fake6.KIND[TRUTH["kind"]], fake6._params(TRUTH), v, r1, n.astype(np.int64), D["le_boff1"].astype(np.int64))
    y = W + D["le_L"][rep] * p + rng.normal(0, N["offset_sd_db"], len(le))[rep] + N["white_1min_sd_db"] * rng.standard_normal(len(W))
    q, phase = N["quant_step_db"], rng.uniform(0, N["quant_step_db"], len(le))[rep]
    y = q * np.round((y + phase) / q) - phase
    Dk = dict(D)
    Dk["y1"], Dk["y5"] = y, y.reshape(-1, 5).mean(axis=1)
    Dk["le_c"] = np.zeros(len(le))
    Dk["rain"] = fake6.radar_seen(D, le, S["n_cells"], rng)
    return Dk, band


def fit_rep(ctx, rep, pin):
    f = P.FG_CACHE / f"rep{rep}_pin{pin:.1f}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    S, form = ctx["S"], ctx["form"]
    if ctx.get("rep") != rep:
        ctx["Dk"], ctx["band"] = make_itu(S, SEED + rep)
        ctx["rep"] = rep
    Dk = ctx["Dk"]
    prob = ksurf.prepare(Dk, ctx["band"], S["curves"], Dk["rain"], 0)
    prob["w5"] = np.asarray(ctx["fit"]["stage2_w5"], float)    # the scored values of the real fit (stage 2)
    prob = C.pin(prob, Dk, S["le"], {b: pin for b in C.BANDS})  # the path on the radar input the fit sees
    fm = C.PinnedFormModel(prob, form, (np.array([np.log(K_WET_TRUE)]), np.zeros(0)), C.cfg6())
    t0 = time.time()
    z = fm.fit(fm.start_held(ctx["theta0"], A6["extension"]["f_start_inc_db"]), ctx["use"])
    Fv, iF = C.f_values(fm, z, C.F_AT)
    out = {"rep": rep, "pin": pin, "z": z, **fm.last, "F": Fv, "iF": iF, "minutes": (time.time() - t0) / 60}
    P.FG_CACHE.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(out))
    return out


def main():
    t0 = time.time()
    log("=== pinned path: the fake gate ===")
    S, prob, use, score, fold, fit = a8.setting()
    rk, plug = a8.load("rank"), a8.load("plug_0")
    ctx = {"S": S, "use": use, "fit": fit, "form": a8.make_form(plug["spec"]), "theta0": rk["fits"][plug["name"]]["theta"]["radar"]}
    true_F = {c.band: ksurf.full_curve(c, "F", S["iF"][b], C.F_AT) for b, c in enumerate(S["curves"])}
    log(f"setting: {len(S['le'])} link-events ({int((use > 0).sum())} used); true F at 5 / 10 / 20 mm/h: "
        + "; ".join(f"{b} " + " / ".join(f"{v:.3f}" for v in true_F[b]) for b in true_F))
    rows = []
    for rep in range(REPS):
        for pin in PINS:
            r = fit_rep(ctx, rep, pin)
            c0, c1, c2, tinf, wh = C.theta_parts(r["z"])
            for band in C.BANDS:
                for R_, ft, tt in zip(C.F_AT, r["F"][band], true_F[band]):
                    rows.append({"rep": rep, "seed": SEED + rep, "pin factor": pin, "band": band, "knot (mm/h)": R_, "F true (dB)": tt, "F fitted (dB)": ft,
                                 "fitted / true": ft / tt, "within 25 %": bool(abs(ft / tt - 1) <= J["within"]), "loss": r["loss"],
                                 "converged": r["converged"], "iterations": r["nit"], "c0": c0, "c1": c1, "c2": c2, "1/k_inf (min)": tinf, "minutes": r["minutes"]})
            log(f"   rep {rep} pin {pin:.1f}: loss {r['loss']:.5f}, converged {r['converged']}; F/true at 5, 10, 20 mm/h: "
                + "; ".join(f"{b} " + " / ".join(f"{a / t:.3f}" for a, t in zip(r["F"][b], true_F[b])) for b in C.BANDS) + f" ({r['minutes']:.1f} min)")
    runs = pd.DataFrame(rows)
    save(runs, P.FG_RUNS, index=False)
    g = runs[runs["knot (mm/h)"].isin(JUDGED)].groupby(["band", "knot (mm/h)", "pin factor"]).agg(
        F_true=("F true (dB)", "first"), median_fitted_over_true=("fitted / true", "median"), min_ratio=("fitted / true", "min"),
        max_ratio=("fitted / true", "max"), within=("within 25 %", "sum"), reps=("rep", "size")).reset_index()
    g["share within"] = g.within / g.reps
    g["pass"] = g["share within"] >= J["min_share"]
    save(g, P.FG_GATE, index=False)
    print(g.round(3).to_string())
    ok = bool(g["pass"].all())
    C.record_time("fake_gate", "10 fits", (time.time() - t0) / 60)
    log(f"=== fake gate: {'PASS' if ok else 'FAIL -> STOP'} ({(time.time() - t0) / 60:.1f} min) ===")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
