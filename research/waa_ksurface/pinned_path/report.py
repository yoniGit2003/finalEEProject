"""Pinned path: the one report (outputs/pinned_path/reports/pinned_path.md), written from the saved tables.

    python -m research.waa_ksurface.pinned_path.report
"""
import pandas as pd

from research.common.report import md_table
from research.waa_ksurface.pinned_path import paths as P


def main():
    g = pd.read_csv(P.FG_GATE)
    runs = pd.read_csv(P.FG_RUNS)
    rt = pd.read_csv(P.RUNTIMES) if P.RUNTIMES.exists() else pd.DataFrame()
    ok = bool(g["pass"].all())
    s = g.copy()
    s["fitted / true: median (min to max)"] = s.apply(lambda r: f"{r.median_fitted_over_true:.3f} ({r.min_ratio:.3f} to {r.max_ratio:.3f})", axis=1)
    s["replicates within 25 %"] = s.apply(lambda r: f"{int(r.within)} of {int(r.reps)}", axis=1)
    s = s[["band", "knot (mm/h)", "pin factor", "F_true", "fitted / true: median (min to max)", "replicates within 25 %", "pass"]]
    s["F_true"] = s.F_true.round(3)
    per = runs.pivot_table(index=["rep", "pin factor"], columns=["band", "knot (mm/h)"], values="fitted / true").round(3)
    per.columns = [f"{b} @{k:g}" for b, k in per.columns]
    info = runs.groupby(["rep", "pin factor"]).agg(loss=("loss", "first"), converged=("converged", "first"), iterations=("iterations", "first"),
                                                   c0=("c0", "first"), c1=("c1", "first"), c2=("c2", "first")).round(5)
    per = per.join(info).reset_index()
    L = ["# Pinned path: v2 of the equation (path held at gamma x ITU)", "",
         "Rules: `docs/waa_ksurface/decisions.md`, \"Pinned path\" (committed be9abb9 before any code was run). TRAIN only; VAL and TEST "
         "not opened; no frozen file edited. Code `research/waa_ksurface/pinned_path/`.", "",
         "## Summary", "",
         "| part | result |", "|---|---|",
         f"| fake gate (A6 world, P_true = 1.0 x ITU, T1 error; pin 0.9 x and 1.0 x; 5 replicates) | **{'PASS' if ok else 'FAIL → STOP'}** |",
         "| code checks (a), (b) of the fit | not run (STOP at the gate) |",
         "| item 1: the fits at 1 / k_wet = 1.74, 5, 10.92 min and the sensitivity fits | not run |",
         "| item 2: leave-one-storm-out RMSE | not run |",
         "| item 3: rain totals | not run |",
         "| item 4: gamma_model (v2) | not run |",
         "| product `a8_equation_v2_pinned_path.json` | not written |",
         "| reading | none (needs items 2 and 3) |", "",
         "### The gate (PASS per band, knot and pin factor: within 25 % of the true F in at least 4 of 5 replicates)", "",
         md_table(s), "",
         "## What did not go as written", "",
         "1. **The fake gate failed** at 10 mm/h with the path pinned at the truth (1.0 x): 0 of 5 replicates within 25 % at 28 GHz, "
         "1 of 5 at 38 GHz (fitted / true 0.739-0.777). At 5 mm/h, and at both knots with the 0.9 x pin, it passes. By the rules "
         "this is a STOP: the real fits, the comparison and the product are not run. `fit.py` and `compare.py` are written but have "
         "never been run; `fit.py` refuses to run while the gate table shows a FAIL.",
         "2. In 5 of the 10 fits (pin 1.0 x in replicates 0, 1, 2, 4; pin 0.9 x in replicate 0), every F increment above the measured range ends at 0 (F held at its value at the measured top, "
         "about 1.85 dB, against the true 2.14 / 2.50 / 2.73 dB at 5 / 10 / 20 mm/h); the per-fit table below shows it. "
         "**Fact, for comparison only (read from an existing table, no new run):** the branch's earlier fake recovery of the A7 "
         "procedure (`outputs/tables/s3_recovery_extension.csv`, truth c, the same F truth) shows the same values: F held at "
         "its measured top, fitted / true 0.862 / 0.739 (28 GHz) and 0.869 / 0.745 (38 GHz) at 5 / 10 mm/h.",
         "3. No diagnostic was run (none is logged). The fits are cached in `research/.cache/waa_ksurface/pinned_path/fake_gate/`.", "",
         "## Details", "",
         "### Every gate fit (fitted / true F at the knots; loss; theta)", "",
         md_table(per), "",
         "Fake world: truth (a) of A6 (k_wet 0.2, k_dry 1/15 per min), F_true = 3R/(R + 2) dB with its known extension, A6 link "
         "shift, offset, white noise, 0.3 dB grid; P_true = 1.0 x ITU on the true 1 min rain; radar input with the T1 slow error "
         "(sigma_c 0.26). Seeds 9900-9904. Fit: the step 8 plug-back fit (form `pysr_gauge_c8`) on the A7 setting (4 563 link-events "
         "used), path pinned on the radar input, k_wet held at the truth (5 min), f_inc_max_db 6, start theta = step 8's radar theta, "
         "F increments 0.01 dB.", ""]
    if len(rt):
        L += ["### Run times", "", md_table(rt), ""]
    P.REPORT.write_text("\n".join(L), encoding="utf-8")
    print(f"report written: {P.REPORT}")


if __name__ == "__main__":
    main()
