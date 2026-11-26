"""Rain comparison, Step 1: the inversion is checked on TRAIN only (decisions.md, "Rain comparison on OpenMRG").

    python -m research.waa_ksurface.rain_cmp.fake_check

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
    out["Part 1 equation"] = B.part1_predict(D, le)
    rec = json.loads(WP.B_RECIPES.read_text(encoding="utf-8"))
    for k in B.RECIPES:
        out[k] = B.recipe_predict(D, le, k, rec["recipes"][k]["increments"], curves, band_idx)
    return out


def gauge_totals(D):
    g = M.rain_minutes(D, D["rain_gauge"])                 # NaN -> 0 inside the window
    return np.nansum(g, axis=1) / 60.0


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
    tot = gauge_totals(D)
    ev_ok = sorted(le.event_id[tot >= MIN_TOTAL_MM].unique())
    events = sorted(np.random.default_rng(SEED).choice(ev_ok, N_EVENTS, replace=False).tolist())
    keep = le.event_id.isin(events).to_numpy()
    Ds, les = sid.subset(D, keep), le[keep].reset_index(drop=True)
    tot_s = gauge_totals(Ds)
    ev_tab = les.assign(gauge_mm=tot_s).groupby("event_id").agg(link_events=("cml_id", "size"), links=("cml_id", "nunique"),
                                                                  gauge_mm_max=("gauge_mm", "max")).reset_index()
    save(ev_tab, P.FC_EVENTS, index=False)
    log(f"fake check: events {events} ({len(les)} link-events; eligible events {len(ev_ok)})")
    true = M.rain_minutes(Ds, Ds["rain_gauge"])
    peak = float(np.nanmax(true))
    mods = M.build(les)
    rows = []
    n = Ds["le_n"]
    for name, m in mods.items():
        y = M.forward(m, M.rain_minutes(Ds, Ds["rain_gauge"], m.lag))
        R_in, clip = M.invert(m, y, M.R_HI[name])
        R = M.unlag(R_in, m.lag, n)
        tr = np.where(np.isfinite(R), true, np.nan)           # the truth on the minutes the model retrieves
        T_r, T_t = np.nansum(R, axis=1) / 60, np.nansum(tr, axis=1) / 60
        big = T_t >= MIN_TOTAL_MM
        e_tot = np.abs(T_r[big] / T_t[big] - 1)
        e5 = np.abs(M.to5(R, n, 1) - M.to5(tr, n, 1))
        worst = int(np.argmax(np.where(big, np.abs(T_r / np.maximum(T_t, 1e-12) - 1), -1)))
        rows.append({"model": name, "link-events": len(les), "with total >= 1 mm": int(big.sum()),
                     "largest total error (%)": 100 * float(e_tot.max()), "largest 5 min error (mm/h)": float(np.nanmax(e5)),
                     "clipped minutes": int(clip.sum()), "worst link-event": f"{les.cml_id[worst]} / {les.event_id[worst]}",
                     "pass": bool(e_tot.max() <= TOL_TOTAL and np.nanmax(e5) < TOL_5MIN)})
        log(f"   (fake) {name}: total {100 * e_tot.max():.4f} %, 5 min {np.nanmax(e5):.2e} mm/h, clipped {int(clip.sum())} -> "
            f"{'PASS' if rows[-1]['pass'] else 'FAIL'} ({(time.time() - t0) / 60:.1f} min)")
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
    raise SystemExit(main())
