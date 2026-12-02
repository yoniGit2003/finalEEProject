"""P heavy, Step 2: does the long-link estimator recover a KNOWN P? Fake data only (decisions.md, "P heavy", Step 2).

    python -m research.waa_ksurface.p_heavy.fake_recovery            20 replicates, tables, figure, report
    python -m research.waa_ksurface.p_heavy.fake_recovery --reps 1   a quick smoke run (not a result)

Fake storms on the real TRAIN learning link-events: P_true = 0.8 x ITU-R P.838-3, W_true = the frozen k-surface equation
driven by the true rain (+ the A6 link shift), the A6 noise, the 0.3 dB grid, the T1 radar error (larger on short links).
The estimator reads the fake A - c and the fake radar, with W from the frozen equation driven by the radar and F shifted by
-0.5 / 0 / +0.5 dB wherever the radar is >= 1 mm/h, and returns P per rain class from long links.
Pass rule: in every usable 28 GHz class the median relative error over the replicates is within 20 % at both shifts, for
some L_min in 3-6 km. Nothing real is fitted; VAL and TEST are not opened.
"""
import argparse
import time

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface import data, fake6
from research.waa_ksurface.p_heavy import common as C, paths as P

CFG = C.config()
FK = CFG["fake"]
RC = C.classes(CFG["rain_classes_mmh"])
N6 = fake6.A6["noise"]


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


def selections():
    """(name, kind, lmin, lmax): the cumulative L_min selections of the rule and for information, and the length bins."""
    out = [(f"L>={l:g}", "rule", float(l), np.inf) for l in FK["rule_lmin_km"]]
    out += [(f"L>={l:g}", "info", float(l), np.inf) for l in FK["info_lmin_km"]]
    out += [(f"{lo:g}-{hi:g} km" if hi < 100 else f">={lo:g} km", "bin", float(lo), float(hi)) for lo, hi in FK["length_bins_km"]]
    return out


def replicate(st, ab, n_cells, rep, exact_radar=False):
    """One fake replicate: every estimator variant and length selection. Returns a DataFrame of class estimates.
    exact_radar = True: the code check (added after the smoke run, disclosed): the estimator sees the TRUE 5 min rain."""
    D, le = st["D"], st["le"]
    rng = np.random.default_rng(FK["seed"] + rep)
    r1_pad = fake6.rain_per_minute(D, rng)                           # true rain per minute (padded)
    idx = C.window_idx(D)
    r1 = r1_pad[idx]
    rep1 = st["rep"]
    shift = rng.normal(0, N6["link_sd_db"], D["nl"])[D["le_link"]][rep1]
    W1, _ = C.frozen_W(st, r1_pad, f_add=shift)                      # W_true
    a, b = ab
    p_true = FK["p_factor"] * a[rep1] * np.power(np.maximum(r1, 0.0), b[rep1])
    y = W1 + st["L"][rep1] * p_true + rng.normal(0, N6["offset_sd_db"], len(le))[rep1] + N6["white_1min_sd_db"] * rng.standard_normal(len(W1))
    q = N6["quant_step_db"]
    phase = rng.uniform(0, q, len(le))[rep1]
    y = q * np.round((y + phase) / q) - phase                        # the 0.3 dB grid
    y5 = y.reshape(-1, 5).mean(axis=1)                               # fake A - c (c = 0)
    radar = fake6.radar_seen(D, le, n_cells, rng)                    # what the estimator sees
    if exact_radar:
        radar = np.asarray(D["rain"], float).copy()                  # the true 5 min rain (as fake6 exact_radar)
    R5 = np.nan_to_num(radar[idx]).reshape(-1, 5).mean(axis=1)
    rows = []
    for s in FK["f_shifts_db"]:
        _, W5 = C.frozen_W(st, radar, f_shift=s, shift_from_mmh=FK["shift_from_mmh"])
        v = C.link_event_values(st, y5, W5, R5, st["scored"], FK["judged_band"], RC)
        a_med = {}
        for name, kind, lo, hi in selections():
            t = C.class_estimates(v, RC, lo, hi, floor=CFG["usable"])
            for r in t.itertuples():
                if np.isfinite(r.f_median):
                    if r.f_median not in a_med:
                        a_med[r.f_median] = C.itu_p838(r.f_median, "v")
                    aa, bb = a_med[r.f_median]
                    truth = FK["p_factor"] * aa * r.R_cell ** bb
                else:
                    truth = np.nan
                rows.append({"rep": rep, "shift_db": s, "selection": name, "kind": kind, "lmin": lo, "lmax": hi, "cls": r.cls, "rain": r.rain,
                             "estimated": r.estimated, "links": r.links, "events": r.events, "link_events": r.link_events, "R_cell": r.R_cell,
                             "f_median": r.f_median, "P_hat": r.P_hat, "P_true": truth, "err_rel": (r.P_hat - truth) / truth if r.estimated else np.nan})
    return pd.DataFrame(rows)


def summarize(runs):
    g = runs[runs.estimated].groupby(["shift_db", "selection", "kind", "lmin", "lmax", "cls", "rain"], sort=False)
    s = g.agg(reps=("rep", "nunique"), R_cell=("R_cell", "median"), P_true=("P_true", "median"), P_hat=("P_hat", "median"),
              err_med=("err_rel", "median"), err_lo=("err_rel", lambda x: np.percentile(x, 5)), err_hi=("err_rel", lambda x: np.percentile(x, 95)),
              links=("links", "median"), events=("events", "median")).reset_index()
    s["within"] = s.err_med.abs() <= FK["tolerance_rel"]
    return s


def choose(summary, n_reps):
    """Per class: the smallest rule L_min at which it is estimated in at least half the replicates and within 20 % at both
    shifts. The rule passes if every class has one; the heavy-only reading on the classes from heavy_from_mmh."""
    rows = []
    shifts = [s for s in FK["f_shifts_db"] if s != 0]
    for c in range(len(RC)):
        chosen, detail = None, []
        for l in FK["rule_lmin_km"]:
            sub = summary[(summary.selection == f"L>={l:g}") & (summary.cls == c) & summary.shift_db.isin(shifts)]
            ok = len(sub) == len(shifts) and (sub.reps >= np.ceil(n_reps / 2)).all() and sub.within.all()
            detail.append(f"{l:g} km: " + ", ".join(f"{r.shift_db:+.1f} -> {r.err_med:+.1%}" for r in sub.itertuples()) + (" ok" if ok else ""))
            if ok and chosen is None:
                chosen = l
        rows.append({"cls": c, "rain": C.cname(RC[c]), "heavy": RC[c][0] >= FK["heavy_from_mmh"], "chosen_lmin_km": chosen, "passes": chosen is not None,
                     "detail": "; ".join(detail)})
    ch = pd.DataFrame(rows)
    return ch, bool(ch.passes.all()), bool(ch[ch.heavy].passes.all())


def figure(summary):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    style = {-0.5: ("v", "--"), 0.0: ("o", "-"), 0.5: ("^", ":")}
    for ax, kind, title in ((axes[0], "bin", "each length bin alone"), (axes[1], "cum", "links of L >= L_min")):
        sub = summary[summary.kind == "bin"] if kind == "bin" else summary[summary.kind.isin(["rule", "info"])]
        for c in range(len(RC)):
            for s in FK["f_shifts_db"]:
                t = sub[(sub.cls == c) & (sub.shift_db == s)].sort_values("lmin")
                if not len(t):
                    continue
                x = t.lmin.to_numpy() + (0.5 if kind == "bin" else 0.0) + 0.06 * (c - 2)
                mk, ls = style[s]
                ax.plot(x, 100 * t.err_med, ls=ls, marker=mk, color=f"C{c}", lw=1.2, ms=4,
                        label=f"{C.cname(RC[c])} mm/h, F {s:+.1f} dB" if kind == "bin" else None)
        for y in (-100 * FK["tolerance_rel"], 100 * FK["tolerance_rel"]):
            ax.axhline(y, color="0.5", lw=0.8, ls=(0, (4, 2)))           # the +-20 % tolerance
        ax.axhline(0, color="0.4", lw=0.8)
        ax.set_xlabel("link length (km): bin start" if kind == "bin" else "L_min (km)")
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("median error of P (%), 20 replicates")
    axes[0].set_ylim(-150, 150)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=5, fontsize=7, frameon=False)
    fig.suptitle("P heavy, Step 2 (fake data, 28 GHz): P_true = 0.8 x ITU; W from the frozen equation with F shifted (marker / line style); dashed grey = +-20 %", fontsize=9)
    fig.tight_layout(rect=(0, 0.17, 1, 0.95))
    return fig


def report(summary, ch, passed, heavy_ok, n_reps, minutes, check):
    rule = summary[summary.kind == "rule"]
    tab = rule.pivot_table(index=["rain", "selection"], columns="shift_db", values="err_med", sort=False).reset_index()
    tab.columns = [str(c) if not isinstance(c, float) else f"err at F {c:+.1f} dB" for c in tab.columns]
    for c in tab.columns[2:]:
        tab[c] = tab[c].map(lambda x: f"{x:+.1%}")
    bins = summary[(summary.kind.isin(["bin", "info"])) & (summary.shift_db != 0)]
    btab = bins.pivot_table(index=["rain"], columns=["selection", "shift_db"], values="err_med", sort=False)
    btab.columns = [f"{a} {b:+.1f}" for a, b in btab.columns]
    btab = btab.map(lambda x: f"{x:+.0%}").reset_index()
    s0 = summary[(summary.selection == "L>=3") & (summary.shift_db == 0)][["rain", "R_cell", "P_true", "P_hat", "err_med", "err_lo", "err_hi", "links", "events"]]
    parts = ["# P heavy, Step 2: fake recovery of a known P\n",
             f"Rules: `docs/waa_ksurface/decisions.md`, \"P heavy\", Step 2 (logged 2026-11-26 before the code). {n_reps} replicates, "
             f"run time {(f"{minutes:.1f} min" if minutes == minutes else "4.1 min (16:02-16:06, see the terminal log; tables, figure and report rebuilt with --report after a matplotlib DLL crash of the plain shell, fixed by the activated env PATH)")}. Fake data only; VAL and TEST not opened. Judged band: {FK['judged_band']}.\n",
             "## Rule: median relative error per class, links of L >= L_min, both F shifts\n", md_table(tab), "",
             "## Chosen L_min per class (the rule) and the heavy-only reading\n", md_table(ch), "",
             f"**Rule (every usable class): {'PASS' if passed else 'FAIL'}.** Non-gating heavy-only reading (classes from "
             f"{FK['heavy_from_mmh']:g} mm/h): {'passes' if heavy_ok else 'fails'}.\n",
             "## No shift (information): L >= 3 km\n", md_table(s0.round(4)), "",
             "## Code check (added after the smoke run, disclosed; not part of the rule): replicate 0, the estimator sees the TRUE rain, L >= 3 km\n",
             md_table(check[["shift_db", "rain", "R_cell", "P_true", "P_hat", "err_rel", "links", "events"]].round(4)), "",
             "## Error against link length (information): each length bin alone, and L_min = 1, 2 km\n", md_table(btab), "",
             f"Figure: `{rel(P.FR_FIGURE)}.png`. Tables: `{rel(P.FR_RUNS)}`, `{rel(P.FR_SUMMARY)}`, `{rel(P.FR_CHOICE)}`."]
    return "\n".join(parts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=FK["reps"])
    ap.add_argument("--report", action="store_true", help="tables, figure and report from the saved runs and code check")
    args = ap.parse_args()
    t0 = time.time()
    if args.report:
        runs, check = pd.read_csv(P.FR_RUNS), pd.read_csv(P.FR_CHECK)
        summary = summarize(runs)
        ch, passed, heavy_ok = choose(summary, FK["reps"])
        return finish(runs, summary, ch, passed, heavy_ok, check, float("nan"))
    st = C.setting()
    d = data.open_release()
    n_cells = np.maximum(st["le"].cml_id.map(d.links().set_index("cml_id").n_cells).to_numpy(float), 1.0)
    ab = C.itu_ab(st["le"])
    log(f"setting: {len(st['le'])} link-events; {args.reps} replicates")
    runs = []
    for rep in range(args.reps):
        runs.append(replicate(st, ab, n_cells, rep))
        log(f"replicate {rep + 1} / {args.reps} done ({time.time() - t0:.0f} s)")
    runs = pd.concat(runs, ignore_index=True)
    if args.reps >= FK["reps"]:
        save(runs, P.FR_RUNS, index=False)
    check = replicate(st, ab, n_cells, 0, exact_radar=True)
    check = check[check.selection == "L>=3"]
    summary = summarize(runs)
    ch, passed, heavy_ok = choose(summary, args.reps)
    log(f"rule: {'PASS' if passed else 'FAIL'}; heavy-only reading: {'passes' if heavy_ok else 'fails'}")
    print(ch.to_string())
    if args.reps < FK["reps"]:
        log("smoke run: nothing saved")
        return
    save(check, P.FR_CHECK, index=False)
    finish(runs, summary, ch, passed, heavy_ok, check, (time.time() - t0) / 60)


def finish(runs, summary, ch, passed, heavy_ok, check, minutes):
    save(summary, P.FR_SUMMARY, index=False)
    save(ch, P.FR_CHOICE, index=False)
    fig = figure(summary)
    save(fig, P.FR_FIGURE.with_suffix(".png"), dpi=300)
    save(fig, P.FR_FIGURE.with_suffix(".pdf"))
    save(report(summary, ch, passed, heavy_ok, FK["reps"], minutes, check), P.FR_REPORT)
    log("tables, figure and report written")


if __name__ == "__main__":
    main()
