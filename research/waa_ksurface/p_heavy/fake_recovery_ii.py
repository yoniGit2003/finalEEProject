"""P heavy, Step 2 rerun: the same fake recovery, with bins chosen by the candidate (ii) label (decisions.md, "P heavy (ii)").

    python -m research.waa_ksurface.p_heavy.fake_recovery_ii            20 replicates, tables, report

The ONE change from fake_recovery.py: the rain class of a 5 min bin is chosen by the (ii) label of E4, not by the link's
own radar value. (ii) label = Z, the event's area-mean radar rain at that time (fakeworld.area_mean over all learning
link-events, 28 and 38 GHz), inside a class AND steady by Z under rule R2 (ltest._steady: each of the 30 min before within
[Z / 1.5, Z * 1.5]). The fake world, the seeds, W, the F shifts, the estimator, the cell placement (the links' own radar
rain) and the 20 % rule are those of the first run.

Labels computed in the same replicates (so they see the same fake storms):
    own        the link's own radar class, no steadiness (the first run; reproduction check against its committed table)
    ii         the (ii) label (gating)
    true       the link's own TRUE rain, class and R2 steadiness (the reference)
    ii_nost    Z class without steadiness (information)
    true_nost  true rain class without steadiness (information)
Fake data only; VAL and TEST are not opened.
"""
import time

import numpy as np
import pandas as pd

from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface import data, fake6, fakeworld as fw, ltest
from research.waa_ksurface.p_heavy import common as C, paths as P
from research.waa_ksurface.p_heavy import fake_recovery as FR

CFG = C.config()
FK = CFG["fake"]
RC = C.classes(CFG["rain_classes_mmh"])
N6 = fake6.A6["noise"]
EDGES = np.array([c[0] for c in RC] + [RC[-1][1]], float)             # the class edges of the P heavy classes
R2 = ltest.config()["rules"]["R2"]                                      # the adopted rule of E3 (e3_bin_rule_sizes.csv)
LABELS = ["own", "ii", "true", "ii_nost", "true_nost"]
GATE = [2, 3]                                                           # 5-10 and 10-20 mm/h must pass


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


def steady_class(sel, st):
    """Class of every bin that is steady by `sel` under R2 (ltest._steady, as E4), -1 otherwise."""
    D = st["D"]
    return ltest._steady(np.asarray(sel, float), np.asarray(st["scored"], bool), np.asarray(D["le_boff5"], np.int64),
                         np.asarray(D["le_n"] // 5, np.int64), EDGES, int(R2["t_pre_min"]) // 5, float(R2["q"]))


def replicate(st, ab, n_cells, rep):
    """One fake replicate, the random draws in the order of fake_recovery.replicate (the same fake storms)."""
    D, le = st["D"], st["le"]
    rng = np.random.default_rng(FK["seed"] + rep)
    r1_pad = fake6.rain_per_minute(D, rng)
    idx = C.window_idx(D)
    r1 = r1_pad[idx]
    rep1 = st["rep"]
    shift = rng.normal(0, N6["link_sd_db"], D["nl"])[D["le_link"]][rep1]
    W1, _ = C.frozen_W(st, r1_pad, f_add=shift)
    a, b = ab
    p_true = FK["p_factor"] * a[rep1] * np.power(np.maximum(r1, 0.0), b[rep1])
    y = W1 + st["L"][rep1] * p_true + rng.normal(0, N6["offset_sd_db"], len(le))[rep1] + N6["white_1min_sd_db"] * rng.standard_normal(len(W1))
    q = N6["quant_step_db"]
    phase = rng.uniform(0, q, len(le))[rep1]
    y = q * np.round((y + phase) / q) - phase
    y5 = y.reshape(-1, 5).mean(axis=1)
    radar = fake6.radar_seen(D, le, n_cells, rng)
    R5 = np.nan_to_num(radar[idx]).reshape(-1, 5).mean(axis=1)          # the link's own radar (cell placement, as E4)
    R5t = r1.reshape(-1, 5).mean(axis=1)                                # the true 5 min rain
    Z = fw.area_mean(R5, le)                                            # the (ii) instrument
    labels = {"own": C.class_of(R5, RC), "ii": steady_class(Z, st), "true": steady_class(R5t, st),
              "ii_nost": C.class_of(Z, RC), "true_nost": C.class_of(R5t, RC)}
    rows = []
    for s in FK["f_shifts_db"]:
        _, W5 = C.frozen_W(st, radar, f_shift=s, shift_from_mmh=FK["shift_from_mmh"])
        for lab, cls in labels.items():
            v = C.link_event_values(st, y5, W5, R5, st["scored"], FK["judged_band"], RC, cls=cls)
            for name, kind, lo, hi in FR.selections():
                if kind != "rule":
                    continue
                t = C.class_estimates(v, RC, lo, hi, floor=CFG["usable"])
                for r in t.itertuples():
                    truth = np.nan
                    if np.isfinite(r.f_median):
                        aa, bb = C.itu_p838(r.f_median, "v")
                        truth = FK["p_factor"] * aa * r.R_cell ** bb
                    rows.append({"rep": rep, "label": lab, "shift_db": s, "selection": name, "kind": kind, "lmin": lo, "lmax": hi, "cls": r.cls,
                                 "rain": r.rain, "estimated": r.estimated, "links": r.links, "events": r.events, "link_events": r.link_events,
                                 "R_cell": r.R_cell, "f_median": r.f_median, "P_hat": r.P_hat, "P_true": truth,
                                 "err_rel": (r.P_hat - truth) / truth if r.estimated else np.nan})
    return pd.DataFrame(rows)


def reproduction(summary):
    """The own label must reproduce the committed first-run medians (rule selections)."""
    old = pd.read_csv(P.FR_SUMMARY)
    old = old[old.kind == "rule"][["shift_db", "selection", "cls", "err_med", "P_hat", "reps"]]
    new = summary[summary.label == "own"][["shift_db", "selection", "cls", "err_med", "P_hat", "reps"]]
    m = old.merge(new, on=["shift_db", "selection", "cls"], how="outer", suffixes=("_first", "_now"), indicator=True)
    diff = np.nanmax(np.abs(m.err_med_first - m.err_med_now)) if len(m) else np.nan
    ok = bool((m._merge == "both").all() and (m.reps_first == m.reps_now).all() and diff <= 1e-9)
    return ok, float(diff), m


def compare(summary):
    s = summary[summary.selection == "L>=3"].pivot_table(index=["cls", "rain", "shift_db"], columns="label", values="err_med", sort=False).reset_index()
    for lab in LABELS:
        if lab not in s:
            s[lab] = np.nan
    s["share_removed"] = (s["own"] - s["ii"]) / (s["own"] - s["true"])
    return s[["cls", "rain", "shift_db"] + LABELS + ["share_removed"]]


def report(summary, choices, comp, gate_ok, repro, n_reps, minutes):
    ok, diff, _ = repro
    pc = lambda x: "" if not np.isfinite(x) else f"{x:+.1%}"
    tab = comp.copy()
    for lab in LABELS:
        tab[lab] = tab[lab].map(pc)
    tab["share_removed"] = comp.share_removed.map(lambda x: "" if not np.isfinite(x) else f"{x:.0%}")
    ch = pd.concat([c.assign(label=lab) for lab, c in choices.items()])[["label", "rain", "chosen_lmin_km", "passes", "detail"]]
    cnt = summary[(summary.selection == "L>=3") & (summary.shift_db == 0)][["label", "rain", "reps", "R_cell", "P_true", "P_hat", "links", "events"]]
    parts = ["# P heavy, Step 2 rerun: bins chosen by the candidate (ii) label\n",
             f"Rules: `docs/waa_ksurface/decisions.md`, \"P heavy (ii)\" (logged 2026-11-26 before the code). {n_reps} replicates, "
             f"{minutes:.1f} min. Fake data only, 28 GHz; VAL and TEST not opened.\n",
             f"Reproduction check (own label vs the committed first run, rule selections): **{'OK' if ok else 'FAILED'}** "
             f"(largest difference of the median error {diff:.1e}).\n",
             "## Median error at L >= 3 km per label and F shift; share of the bias removed by (ii) = (own - ii) / (own - true)\n",
             "Labels: own = link's own radar (first run); ii = area-mean radar Z, class + R2 steadiness (gating); true = link's own true "
             "rain, class + R2 steadiness (reference); *_nost = without steadiness (information).\n",
             md_table(tab), "",
             "## Chosen L_min per label and class (the 20 % rule at both shifts)\n", md_table(ch), "",
             f"**Gate (5-10 and 10-20 mm/h pass with the (ii) label): {'PASS' if gate_ok else 'FAIL'}.**\n",
             "## Counts and values at L >= 3 km, F 0 (median over replicates)\n", md_table(cnt.round(4)), "",
             f"Tables: `{rel(P.FR2_RUNS)}`, `{rel(P.FR2_SUMMARY)}`, `{rel(P.FR2_CHOICE)}`, `{rel(P.FR2_COMPARE)}`."]
    return "\n".join(parts)


def main():
    t0 = time.time()
    st = C.setting()
    d = data.open_release()
    n_cells = np.maximum(st["le"].cml_id.map(d.links().set_index("cml_id").n_cells).to_numpy(float), 1.0)
    ab = C.itu_ab(st["le"])
    log(f"setting: {len(st['le'])} link-events ({st['le'].band_name.value_counts().to_dict()}); rule R2 = {R2}; {FK['reps']} replicates")
    runs = []
    for rep in range(FK["reps"]):
        runs.append(replicate(st, ab, n_cells, rep))
        log(f"replicate {rep + 1} / {FK['reps']} done ({time.time() - t0:.0f} s)")
    runs = pd.concat(runs, ignore_index=True)
    save(runs, P.FR2_RUNS, index=False)
    summary = pd.concat([FR.summarize(runs[runs.label == lab]).assign(label=lab) for lab in LABELS], ignore_index=True)
    choices = {lab: FR.choose(summary[summary.label == lab], FK["reps"])[0] for lab in LABELS}
    repro = reproduction(summary)
    comp = compare(summary)
    gate_ok = bool(choices["ii"].set_index("cls").loc[GATE, "passes"].all())
    log(f"reproduction: {'OK' if repro[0] else 'FAILED'} (max diff {repro[1]:.1e}); gate: {'PASS' if gate_ok else 'FAIL'}")
    print(comp.round(4).to_string(), flush=True)
    save(summary, P.FR2_SUMMARY, index=False)
    save(pd.concat([c.assign(label=lab) for lab, c in choices.items()]), P.FR2_CHOICE, index=False)
    save(comp, P.FR2_COMPARE, index=False)
    save(report(summary, choices, comp, gate_ok, repro, FK["reps"], (time.time() - t0) / 60), P.FR2_REPORT)
    log("tables and report written")


if __name__ == "__main__":
    main()
