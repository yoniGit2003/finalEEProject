"""Rain comparison, Step 1: the inversion is checked on TRAIN only (decisions.md, "Rain comparison on OpenMRG").

    python -m research.waa_ksurface.rain_cmp.fake_check               (a) and (b), every model
    python -m research.waa_ksurface.rain_cmp.fake_check --part1-only  (c) the rule change: Part 1 vs min(true, 40 mm/h)

(a) Forward code check: each model's one-minute step (models.py), run forward with the radar / g_e input, must give the
    same 5 min A - c as the official forward code that Block B and t_test used, to 1e-9 dB. Else STOP.
(b) Fake check: 5 TRAIN events (seed 4700). For each model, A - c = its OWN forward run from the real 1 min gauge rain,
    no noise; then inverted. PASS if every link-event with a gauge total >= 1 mm comes back within 2 % and the largest
    5 min rain error is below 0.1 mm/h, for every model. Else STOP.
No VAL or TEST data is read.
"""
import json
import time

import numpy as np
import pandas as pd

from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface import b_val as B, data, ksurf
from research.waa_ksurface import paths as WP
from research.waa_ksurface.rain_cmp import models as M, paths as P
from research.wet_antenna import system_id as sid

SEED = 4700
N_EVENTS = 5
MIN_TOTAL_MM = 1.0
TOL_TOTAL = 0.02
TOL_5MIN = 0.1
TOL_FORWARD = 1e-9


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


def train_gauge_set():
    """The TRAIN link-events of Step 2's kind: 28 / 38 GHz, a TRAIN link with a stored a_link, a City gauge within 1 km."""
    _, D1, le, _ = data.branch_train()
    keep = (le.gauge_id != "").to_numpy() & B.predictable(le)
    return sid.subset(D1, keep), le[keep].reset_index(drop=True)


def official(D, le):
    """The official forward code, 5 min A - c (as Block B / t_test call it)."""
    curves, band_idx = B.band_setting(le)
    prob = ksurf.prepare(D, band_idx, curves, D["rain"], 0)
    m, x = B.ours_model(prob)
    out = {"ours": m.simulate(x)[1]}
    for n, f in B.lit_fits().items():
        out[n] = B.lit_predict(D, le, f)
    if B.P1_EQ:                                                 # ksurface branch: skipped when the Part 1 equation is absent (B.P1_EQ; decisions.md, 2026-12-02)
        out["Part 1 equation"] = B.part1_predict(D, le)
    rec = json.loads(WP.B_RECIPES.read_text(encoding="utf-8"))
    for k in B.RECIPES:
        out[k] = B.recipe_predict(D, le, k, rec["recipes"][k]["increments"], curves, band_idx)
    return out


def gauge_totals(D):
    g = M.rain_minutes(D, D["rain_gauge"])                 # NaN -> 0 inside the window
    return np.nansum(g, axis=1) / 60.0


def score(name, m, Ds, les, true, cap):
    """One model's fake check: forward from the true rain, inverted, scored. cap = True (the rule change after Step 1, Part 1
    only): the truth it is scored against is min(true, R_hi). Clipped = minutes whose TRUE rain is above R_hi (the fixed
    counter), on the minutes the model retrieves."""
    n = Ds["le_n"]
    y = M.forward(m, M.rain_minutes(Ds, Ds["rain_gauge"], m.lag))
    R = M.unlag(M.invert(m, y, M.R_HI[name])[0], m.lag, n)
    tr = np.where(np.isfinite(R), true, np.nan)               # the truth on the minutes the model retrieves
    clip = int((tr > M.R_HI[name]).sum())
    if cap:
        tr = np.minimum(tr, M.R_HI[name])
    T_r, T_t = np.nansum(R, axis=1) / 60, np.nansum(tr, axis=1) / 60
    big = T_t >= MIN_TOTAL_MM
    e_all = np.abs(T_r / np.maximum(T_t, 1e-12) - 1)
    e_tot = e_all[big]
    e5 = np.abs(M.to5(R, n, 1) - M.to5(tr, n, 1))
    worst = int(np.argmax(np.where(big, e_all, -1)))
    return {"model": name + (" vs min(true, 40 mm/h)" if cap else ""), "link-events": len(les), "with total >= 1 mm": int(big.sum()),
            "largest total error (%)": 100 * float(e_tot.max()), "largest 5 min error (mm/h)": float(np.nanmax(e5)),
            "minutes true > R_hi": clip, "worst link-event": f"{les.cml_id[worst]} / {les.event_id[worst]}",
            "pass": bool(e_tot.max() <= TOL_TOTAL and np.nanmax(e5) < TOL_5MIN)}


def fake_set(D, le):
    """The 5 TRAIN events (seed 4700) and their link-events of Step 2's kind."""
    tot = gauge_totals(D)
    ev_ok = sorted(le.event_id[tot >= MIN_TOTAL_MM].unique())
    events = sorted(np.random.default_rng(SEED).choice(ev_ok, N_EVENTS, replace=False).tolist())
    keep = le.event_id.isin(events).to_numpy()
    return sid.subset(D, keep), le[keep].reset_index(drop=True), events, ev_ok


def part1_only():
    """The rule change after Step 1: Part 1's fake check rerun against min(true, 40 mm/h); the other models keep their results."""
    if not B.P1_EQ:                                             # ksurface branch: skipped when the Part 1 equation is absent (B.P1_EQ; decisions.md, 2026-12-02)
        log("   (skip) the Part 1 equation is not on this branch: nothing to rerun")
        return 0
    t0 = time.time()
    D, le = train_gauge_set()
    Ds, les, events, _ = fake_set(D, le)
    true = M.rain_minutes(Ds, Ds["rain_gauge"])
    row = score("Part 1 equation", M.Part1(les), Ds, les, true, cap=True)
    t = pd.DataFrame([row])
    save(t.round(6), P.FC_PART1, index=False)
    log(f"   (fake, Part 1 vs min(true, 40)) total {row['largest total error (%)']:.2e} %, 5 min {row['largest 5 min error (mm/h)']:.2e} mm/h, "
        f"minutes true > 40: {row['minutes true > R_hi']} -> {'PASS' if row['pass'] else 'FAIL'}")
    txt = P.FC_REPORT.read_text(encoding="utf-8")
    txt += ("\n## (c) Rule change after Step 1: Part 1 rerun against min(true, 40 mm/h) (decisions.md, logged before Step 2)\n\n"
            "The fake check must test the inversion, not the model's valid range; the Part 1 equation **retrieves at most 40 mm/h** and stays "
            f"in the comparison with that ceiling. Same events ({', '.join(events)}), same thresholds. The other five models keep their "
            "results above. The counter now counts the minutes whose TRUE rain is above R_hi.\n\n"
            + md_table(t.round(6)) + f"\n\n**Verdict (Part 1 vs min(true, 40 mm/h)): {'PASS' if row['pass'] else 'FAIL: STOP'}.** "
            f"Run time {(time.time() - t0) / 60:.1f} min.\n")
    save(txt, P.FC_REPORT)
    return 0 if row["pass"] else 1


def main():
    t0 = time.time()
    D, le = train_gauge_set()
    log(f"TRAIN gauge link-events: {len(le)} ({le.cml_id.nunique()} links, {le.event_id.nunique()} events)")

    # ---- (a) forward code check
    ref = official(D, le)
    mods = M.build(le)
    fw_rows = []
    for name, m in mods.items():
        own = M.to5(M.forward(m, M.rain_minutes(D, D["rain"], m.lag)), D["le_n"])
        dev = float(np.nanmax(np.abs(own - ref[name])))
        fw_rows.append({"model": name, "lag (min)": m.lag, "bins": len(own), "largest |own - official| (dB)": dev, "ok": dev <= TOL_FORWARD})
        log(f"   (forward) {name}: largest difference {dev:.2e} dB")
    fw = pd.DataFrame(fw_rows)
    save(fw, P.FC_FORWARD, index=False)
    if not fw.ok.all():
        log("=== STOP: a model's step does not reproduce its official forward code ===")
        write_report(fw, None, None, None, time.time() - t0)
        return 1

    # ---- (b) fake check
    Ds, les, events, ev_ok = fake_set(D, le)
    tot_s = gauge_totals(Ds)
    ev_tab = les.assign(gauge_mm=tot_s).groupby("event_id").agg(link_events=("cml_id", "size"), links=("cml_id", "nunique"),
                                                                  gauge_mm_max=("gauge_mm", "max")).reset_index()
    save(ev_tab, P.FC_EVENTS, index=False)
    log(f"fake check: events {events} ({len(les)} link-events; eligible events {len(ev_ok)})")
    true = M.rain_minutes(Ds, Ds["rain_gauge"])
    peak = float(np.nanmax(true))
    mods = M.build(les)
    rows = []
    for name, m in mods.items():
        rows.append(score(name, m, Ds, les, true, cap=False))
        log(f"   (fake) {name}: total {rows[-1]['largest total error (%)']:.4f} %, 5 min {rows[-1]['largest 5 min error (mm/h)']:.2e} mm/h, "
            f"minutes with true rain above R_hi {rows[-1]['minutes true > R_hi']} -> {'PASS' if rows[-1]['pass'] else 'FAIL'} "
            f"({(time.time() - t0) / 60:.1f} min)")
    sm = pd.DataFrame(rows)
    save(sm.round(6), P.FC_SUMMARY, index=False)
    ok = bool(sm["pass"].all())
    write_report(fw, sm, ev_tab, (events, peak, ok), time.time() - t0)
    log(f"=== fake check: {'PASS (every model)' if ok else 'FAIL: STOP'} ===")
    return 0 if ok else 1


def write_report(fw, sm, ev, info, secs):
    L = ["# Rain comparison, Step 1: forward code check and fake check (TRAIN only)\n",
         "Rules: `docs/waa_ksurface/decisions.md`, \"Rain comparison on OpenMRG\" (committed ce9eff8 before this code). "
         f"No VAL or TEST data read. Run time {secs / 60:.1f} min.\n",
         "## (a) Each model's one-minute step against its official forward code (radar / g_e input, TRAIN gauge link-events)\n",
         md_table(fw), ""]
    if sm is not None:
        events, peak, ok = info
        L += [f"## (b) Fake check: own forward model from the real 1 min gauge rain, no noise, inverted\n",
              f"Events (seed {SEED}): {', '.join(map(str, events))}. Largest gauge minute in them: {peak:.1f} mm/h. "
              f"PASS: every link-event with a gauge total >= {MIN_TOTAL_MM:g} mm within {100 * TOL_TOTAL:g} %, and every 5 min "
              f"error < {TOL_5MIN} mm/h. Inversion: {M.HALVINGS} halvings in [0, R_hi]; R_hi = 200 mm/h (Part 1: 40 mm/h).\n",
              md_table(ev), "", md_table(sm.round(6)), "",
              f"**Verdict: {'PASS for every model' if ok else 'FAIL: STOP'}.**\n"]
    else:
        L += ["**Verdict: STOP (forward code check failed); the fake check was not run.**\n"]
    save("\n".join(L), P.FC_REPORT)
    log(f"report: {rel(P.FC_REPORT)}")


if __name__ == "__main__":
    import sys
    raise SystemExit(part1_only() if "--part1-only" in sys.argv else main())
