"""Split check: the one report, outputs/split_check/reports/split_check.md, from the saved tables (no data read, no fit).

    python -m research.waa_ksurface.split_check.report

A step whose tables are missing is reported as "not run". NOTES holds what did not go as written (filled by hand after
the runs, from the logs).
"""
import numpy as np
import pandas as pd

from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface.split_check import paths as P

NOTES = [
    "**First run (1e287da): the 1a gate failed on a defect of this check's own code.** `totals()` summed S_A without the "
    "factor 5/60 h, so every gamma was 12 times too large (diagnostic case A: 11.98 / 11.96 for a true 1). STOP, reported; "
    "the fix was approved by the user and logged before the rerun (e3c60f9) as a code correction, with two new code checks "
    "(a hand-computed unit test of `totals()` and the synthetic regression routed through `totals()`; the old code would "
    "fail the unit test: S_A 1.8 instead of 0.15) and the >= 3 km usability rule. **Disclosure:** the gate values divided by "
    "12 (0.915-0.948) were seen before the rerun.",
    "Everything below is the rerun from 1a, as pre-registered, through Step 3.",
]
EXTRA_NOTES = [
    "**A second code defect, found in the rerun's output by reading it (no check caught it).** `storm_totals.real()` stored the "
    "regressions by quantity name only, so the >= 3 km gamma_data overwrote the all-links gamma_data before the 1c "
    "differences were taken: the two \"gamma_data − gamma_model (frozen equation)\" rows came out 0.719 (28 GHz) and 1.354 "
    "(38 GHz) instead of 0.255 and 0.337. Logged before the fix (9f2b6d9); fixed by keying on (quantity, link set); Step 1 "
    "rerun in full (14:30-14:34). Only those two rows changed (every other value identical to 1e-12); their reading "
    "(\"model path too small\") is the same before and after. Steps 2 and 3 do not use this code and were not rerun.",
    "1a: the 38 GHz >= 3 km subset has 4 links (94 link-events); its fake median is 0.69 / 0.64, so its 1b gamma is marked "
    "\"not usable\" (information only), per the addition. 28 GHz >= 3 km (51 links) is usable (0.965 / 0.958).",
    "1c: the Part 1 equation file is present and all 4 563 link-events have a stored a_link, so its \"subset\" is all link-events "
    "and its gamma_data equals the all-links gamma_data.",
    "1d / Step 2 gauge reference: no 38 GHz gauge link-event is >= 3 km (row n = 0); 28 GHz has 4 links >= 3 km.",
    "Step 2: every scored bin was retrieved by every variant (1 354 791 of 1 354 791); minutes clipped at 200 mm/h: "
    "(i) 123, (ii) 12, (iii) 43, (iv) 271; 1 min A − c from the 1 min value in 6 762 809 minutes, from the 5 min bin in 13 234.",
    "Step 3: `a8_name.setting()` holds 8 836 link-events (the A7 setting); the fit uses the learning events through `use`, "
    "exactly as step 8. Two fits did not converge: (1.74, 3), which is step 8's own gauge fit (recorded non-converged in "
    "step 8 too; reproduced exactly), and (5, 6), stopped at maxiter 300. The 3 dB bound is reached by the F increment "
    "10 → 20 mm/h in both bands in the fits (5, 3) and (10.92, 3); no increment is on a bound at 6 dB.",
    "Step 3 reading as written: F(20) varies by 1.80 / 2.76 dB (28 / 38 GHz) across the six fits, but the loss (RMS form) "
    "varies by 0.00575 dB, not below 0.0029, so the rule returns \"determined on this grid\". The per-k_wet table in the summary is "
    "information only (no reading).",
]


V_NOTES = [   # filled by hand after the (v) run, from rain_totals_terminal.log
    "(v): 26 minutes clipped at 200 mm/h; every scored bin retrieved by all five variants (1 354 791 of 1 354 791).",
    "**What did not go as written.** The first run (18:50-18:55; forward check and inversion) stopped at the code check (exit 3): "
    "a defect in the check itself (pandas 3.1 StringDtype labels compared with `DataFrame.equals` against an object copy). "
    "Every label and number of the (i)-(iv) rows was identical. The fix (labels compared as plain text, numbers to 1e-9) was "
    "approved by the user and logged before the rerun (c2caf24); the rerun is the table step only, from the saved retrievals "
    "(`--add-v --table`, 18:57): code check pass, and `rain_totals_v.csv` identical to the first run's. The report section's "
    "own code (committed in 86cba03 with broken string literals, never run) was repaired before this report was written.",
]


def addition_v():
    """The Step 2 addition: variant (v), path gamma_band x ITU (decisions.md, "Pinned path (v2) dropped; split check Step 2
    variant (v)", 74002ba, logged before the run)."""
    t, fc = opt(P.RT_TABLE_V), opt(P.RT_FORWARD_V)
    L = ["## Step 2 addition: variant (v), the frozen WAA with the path gamma_band × ITU\n",
         "Rule: `docs/waa_ksurface/decisions.md`, \"Pinned path (v2) dropped; split check Step 2 variant (v)\" (74002ba, before "
         "the run; the code-check fix c2caf24). (v) = the frozen WAA (as (ii)) with the path gamma · L · a · R^b, gamma = 0.833 "
         "(28 GHz) and 0.901 (38 GHz). Same inversion code, bins and draws (seed 4800) as Step 2; (i)-(iv) read from the Step 2 "
         "cache. TRAIN only.\n"]
    if t is None:
        return L + ["Not run.\n"]
    keep = ["(i) frozen equation", "(ii) frozen WAA, ITU path", "(v) frozen WAA, gamma x ITU path"]
    r = t[t.variant.isin(keep)].copy()
    r["value"] = r.apply(lambda x: "" if not np.isfinite(x["ratio - 1"]) else f"{x['ratio - 1']:+.2f} ({x['90 % lo']:+.2f} to {x['90 % hi']:+.2f}) n={x.link_events}", axis=1)
    piv = r.pivot_table(index=["reference", "band", "length class"], columns="variant", values="value", aggfunc="first", sort=False).reset_index()
    key = t[(t.variant == keep[2]) & (t.reference == "radar / g_e") & (t.band == "28 GHz") & (t["length class"] == ">= 3 km")].iloc[0]
    closes = key["90 % lo"] <= 0 <= key["90 % hi"]
    reading = "the storm-total path closes the long-link rain bias" if closes else "the storm-total path does not close the long-link rain bias"
    L += [f"**Reading: \"{reading}\"** (28 GHz, >= 3 km, radar / g_e: (v) {key['ratio - 1']:+.3f}, 90 % interval "
          f"{key['90 % lo']:+.3f} to {key['90 % hi']:+.3f}, {int(key.links)} links, n = {int(key.link_events)} link-events). "
          "The 38 GHz >= 3 km row (4 links) and the gauge rows are information only.\n",
          "Σ retrieved / Σ reference − 1 (90 % event-bootstrap interval, n = link-events):\n", md_table(piv), ""]
    if fc is not None:
        L += ["Forward code check (5 min, all 4 563 link-events, all five variants):\n", md_table(fc), ""]
    L += [f"Code check: the (i)-(iv) rows recomputed by the extended table code equal the committed `{rel(P.RT_TABLE)}` (labels as "
          "plain text, numbers to 1e-9): pass (the run stops otherwise; see the log).\n"]
    L += [f"- {n}" for n in V_NOTES] + ([""] if V_NOTES else [])
    L += [f"Full table (all five variants): `{rel(P.RT_TABLE_V)}`.\n"]
    return L


def opt(path):
    return pd.read_csv(path) if path.exists() else None


def f3(v):
    return "" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.3f}"


def main():
    gate, gam, rt, kg = opt(P.ST_FAKE_GATE), opt(P.ST_GAMMA), opt(P.RT_TABLE), opt(P.KG_FITS)
    L = ["# Split check: is the path ITU-size over whole storms, and is the heavy-rain WAA determined?\n",
         "Rules: `docs/waa_ksurface/decisions.md`, \"Split check\" (f8a7d5e, before any code; the diagnostic 4ba5de4; the code "
         "correction and additions e3c60f9, before the rerun). TRAIN only (14 learning events, 4 563 link-events, 28 and "
         "38 GHz); VAL and TEST not opened; no frozen file edited. Code `research/waa_ksurface/split_check/`.\n",
         "## Summary\n"]
    # ---- Step 1 summary
    if gate is not None:
        g = gate[gate.variant == "T1"]
        rows = [{"links": r.links, "band": r.band, "sigma_c": r.sigma_c, "fake median gamma": f3(r["median"]), "5-95 %": f"{r.p5:.3f} to {r.p95:.3f}",
                 "links (n)": int(r.n_links), "gate / use": ("gate: " + ("pass" if r["within_0.85_1.15"] else "FAIL")) if r.gating
                 else ("usable" if r.usable_in_1b else "not usable")} for _, r in g.iterrows()]
        ok = bool(gate[gate.gating]["within_0.85_1.15"].all())
        L += [f"### Step 1a: fake gate (P_true = 1.0 × ITU), 10 replicates: **{'PASS' if ok else 'FAIL → STOP'}**\n", md_table(pd.DataFrame(rows)), ""]
    if gam is not None:
        show = gam[["step", "band", "quantity", "links", "value", "90 % lo", "90 % hi", "links_n", "link_events", "reading"]].copy()
        for c in ("value", "90 % lo", "90 % hi"):
            show[c] = show[c].map(f3)
        L += ["### Step 1b-1d: gamma (storm-total path loss / ITU, part growing with L), 90 % event-bootstrap interval\n", md_table(show), ""]
    else:
        L += ["### Step 1b-1d: not run\n"]
    if rt is not None:
        r = rt.copy()
        r["value"] = r.apply(lambda x: "" if not np.isfinite(x["ratio - 1"]) else f"{x['ratio - 1']:+.2f} ({x['90 % lo']:+.2f} to {x['90 % hi']:+.2f}) n={x.link_events}", axis=1)
        piv = r.pivot_table(index=["reference", "band", "length class"], columns="variant", values="value", aggfunc="first", sort=False).reset_index()
        L += ["### Step 2: rain totals, Σ retrieved / Σ reference − 1 (90 % event-bootstrap interval, n = link-events)\n", md_table(piv), ""]
    else:
        L += ["### Step 2: not run\n"]
    if kg is not None:
        cols = ["1/k_wet label (min)", "f_inc_max_db", "RMS form sqrt(2 loss) (dB)", "converged"] + [c for c in kg.columns if c.startswith("F ")]
        k = kg[cols].copy()
        L += ["### Step 3: k_wet × F-bound grid (F at the extension knots; loss in its RMS form)\n", md_table(k.round(4)), ""]
        lr = float(kg["RMS form sqrt(2 loss) (dB)"].max() - kg["RMS form sqrt(2 loss) (dB)"].min())
        rd = []
        for band in ("28 GHz", "38 GHz"):
            c = f"F {band} @20 (dB)"
            fr = float(kg[c].max() - kg[c].min())
            rd.append({"band": band, "F(20) range over the grid (dB)": round(fr, 3), "loss range (dB)": round(lr, 5),
                       "reading": "heavy-rain F not determined" if (fr > 1.0 and lr < 0.0029) else "heavy-rain F determined on this grid"})
        L += [md_table(pd.DataFrame(rd)), ""]
        inf = []
        for lab, g in kg.groupby("1/k_wet label (min)", sort=False):
            a3, a6 = g[g.f_inc_max_db == 3.0].iloc[0], g[g.f_inc_max_db == 6.0].iloc[0]
            inf.append({"1/k_wet (min)": lab, "loss(6) − loss(3), RMS form (dB)": round(a6["RMS form sqrt(2 loss) (dB)"] - a3["RMS form sqrt(2 loss) (dB)"], 5),
                        "F 28 GHz @20: 3 → 6 dB bound": f"{a3['F 28 GHz @20 (dB)']:.2f} → {a6['F 28 GHz @20 (dB)']:.2f}",
                        "F 38 GHz @20: 3 → 6 dB bound": f"{a3['F 38 GHz @20 (dB)']:.2f} → {a6['F 38 GHz @20 (dB)']:.2f}"})
        L += ["Information only (no reading): the bound change at each fixed k_wet.\n", md_table(pd.DataFrame(inf)), ""]
    else:
        L += ["### Step 3: not run\n"]
    L += ["## What did not go as written\n"] + [f"{i + 1}. {n}" for i, n in enumerate(NOTES + EXTRA_NOTES)] + [""]
    # ---- details
    L += ["## Details\n"]
    cc = opt(P.ST_CODECHECK)
    if cc is not None:
        L += ["### Code checks of Step 1 (unit test of totals(); regression through totals(), known gamma 0.73)\n", md_table(cc), ""]
    if gate is not None:
        L += ["### 1a: every variant and subset (median over 10 replicates)\n", md_table(gate.round(4)), "", f"Every replicate: `{rel(P.ST_FAKE_RUNS)}`.\n"]
    co = opt(P.ST_COEF)
    if co is not None:
        L += ["### 1b-1d: every coefficient (point value and 90 % interval)\n", md_table(co.round(4)), ""]
    gl = opt(P.ST_GAUGE_LINKS)
    if gl is not None:
        L += ["### 1d: gauge link-events per band and length class\n", md_table(gl), ""]
    fc = opt(P.RT_FORWARD)
    if fc is not None:
        L += ["### Step 2: forward code check (5 min, all 4 563 link-events)\n", md_table(fc), ""]
    if rt is not None:
        L += ["### Step 2: full table\n", md_table(rt.round(4)), ""]
    kc = opt(P.KG_CHECK)
    if kc is not None:
        L += ["### Step 3: code check (reproduction of step 8's stored fits)\n", md_table(kc), ""]
    if kg is not None:
        L += ["### Step 3: every fit\n", md_table(kg.round(5).T.reset_index().rename(columns={"index": "quantity"})), ""]
    kb = opt(P.KG_BOUNDS)
    if kb is not None:
        L += ["### Step 3: increments that end on their bound (within 1e-6)\n", md_table(kb) if len(kb) else "none", ""]
    dg = opt(P.TABLES / "gate_diagnostic.csv")
    if dg is not None:
        L += ["### First run's diagnostic (before the fix; S_A 12x too large)\n", md_table(dg.round(4)), ""]
    rtm = opt(P.RUNTIMES)
    if rtm is not None:
        L += ["### Run times\n", md_table(rtm), ""]
    if (P.FIGURES / "storm_totals_gamma.png").exists():
        L += [f"Figure: `{rel(P.ST_FIGURE)}.png`.\n"]
    L += ["Logs: `research/waa_ksurface/outputs/split_check/reports/*_terminal.log`.\n"]
    L += addition_v()
    save("\n".join(L) + "\n", P.REPORT)
    print(f"report written: {rel(P.REPORT)}")


if __name__ == "__main__":
    main()
