"""Split check: the one report, outputs/split_check/reports/split_check.md, from the saved tables (no data read, no fit).

    python -m research.waa_ksurface.split_check.report

A step whose tables are missing is reported as "not run". NOTES holds what did not go as written (filled by hand after
the runs, from the logs).
"""
import pandas as pd

from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface.split_check import paths as P

NOTES = [
    "**The 1a fake gate FAILED, and the cause is a defect in this check's own code (found by the one logged diagnostic).** "
    "`split_check/common.py`, `totals()`, sums S_A = Σ (A − c) over the scored bins WITHOUT the factor 5/60 h that S_ITU, "
    "S_sqrt and T carry (the rule says S_A = Σ (A − c) · 5/60). S_A is therefore 12 times too large and every gamma comes out "
    "12 times too large. Diagnostic case A (S_A = the path alone, no noise, the true rain, so gamma must be 1) returns "
    "11.98 / 11.96 (28 / 38 GHz), i.e. 12 × 0.998 / 0.996. The synthetic code check did not catch it because it builds "
    "S_A directly, not through `totals()`.",
    "**By the rules this is a STOP:** a failed gate is not patched to continue. The defect is NOT fixed. Steps 1b-1d, 2 and "
    "3 were not run; no real gamma, no rain total and no grid fit exists. The code of Steps 2 and 3 "
    "(`rain_totals.py`, `kwet_grid.py`) is written and committed but has never been run.",
    "**Information only (arithmetic on the saved gate table, not a pass):** the Huber regression with a MAD scale is "
    "scale-equivariant, so multiplying S_A by 5/60 divides every gamma by exactly 12. The gating medians would then be "
    "0.946 / 0.948 (28 / 38 GHz, sigma_c 0.18) and 0.915 / 0.948 (sigma_c 0.26), inside 0.85-1.15. The fake gamma of "
    "38 GHz links >= 3 km would be 0.65-0.70 (5-95 % down to 0.14-0.19). Whether to apply the one-line fix and rerun "
    "Step 1 from 1a is the user's decision.",
    "The gate run is otherwise as written: 10 replicates (seeds 9800-9809), sigma_c 0.18 and 0.26 with the same random "
    "numbers, the per-bin sd 0.7 variant; 2.8 min. The diagnostic (logged and committed before it was run, 4ba5de4) "
    "also shows (all on the ×12 scale): case C (S_A = the frozen-equation W alone) gives gamma 0.08 / 0.15 (28 / 38 GHz); "
    "from case B (full fake A − c, true rain) to case D (the same with the T1 radar error) gamma moves by −0.46 / +1.29.",
]


def opt(path):
    return pd.read_csv(path) if path.exists() else None


def main():
    L = ["# Split check: is the path ITU-size over whole storms, and is the heavy-rain WAA determined?\n",
         "Rules: `docs/waa_ksurface/decisions.md`, \"Split check\" (committed f8a7d5e before any code was run; the diagnostic entry "
         "4ba5de4 before the diagnostic). TRAIN only (14 learning events, 4 563 link-events, 28 and 38 GHz); VAL and TEST not "
         "opened; no frozen file edited. Code `research/waa_ksurface/split_check/`.\n",
         "## Summary\n"]
    gate = opt(P.ST_FAKE_GATE)
    gam = opt(P.ST_GAMMA)
    rt = opt(P.RT_TABLE)
    kg = opt(P.KG_FITS)
    status = []
    if gate is not None:
        g = gate[gate.gating]
        ok = bool(g["within_0.85_1.15"].all())
        status.append({"part": "1a fake gate (P_true = 1.0 x ITU)", "result": "PASS" if ok else "**FAIL → STOP**",
                       "numbers": "; ".join(f"{r.band} sigma_c {r.sigma_c}: median gamma {r.median:.3f}" for r in g.itertuples())})
    status.append({"part": "1b gamma_data (all links, >= 3 km)", "result": "done" if gam is not None else "not run (STOP at 1a)", "numbers": ""})
    status.append({"part": "1c gamma_model, differences", "result": "done" if gam is not None else "not run (STOP at 1a)", "numbers": ""})
    status.append({"part": "1d gauge link-events", "result": "done" if gam is not None else "not run (STOP at 1a)", "numbers": ""})
    status.append({"part": "Step 2 rain totals", "result": "done" if rt is not None else "not run (STOP at 1a)", "numbers": ""})
    status.append({"part": "Step 3 k_wet x F-bound grid", "result": "done" if kg is not None else "not run (STOP at 1a)", "numbers": ""})
    L += [md_table(pd.DataFrame(status)), "",
          "**Readings:** none. Every reading of the rules (path ITU-size / small / undecided; model path too small; heavy-rain "
          "F determined or not) needs a step that was not run.\n",
          "## What did not go as written\n"]
    L += [f"{i + 1}. {n}" for i, n in enumerate(NOTES)] + [""]
    L += ["## Details\n", "### Code check of the regression (synthetic data, known gamma 0.73)\n"]
    cc = opt(P.ST_CODECHECK)
    if cc is not None:
        L += [md_table(cc), ""]
    if gate is not None:
        L += ["### 1a fake gate: median gamma over 10 replicates (as computed, i.e. with the 12x defect)\n",
              md_table(gate.round(4)), "", f"Every replicate: `{rel(P.ST_FAKE_RUNS)}`.\n"]
    dg = opt(P.TABLES / "gate_diagnostic.csv")
    if dg is not None:
        L += ["### The one diagnostic (replicate 0; as computed, with the 12x defect)\n",
              "A = path only (L × 1.0 ITU on the true 1 min rain, no noise), true 5 min rain; B = full fake A − c, true rain; "
              "C = W only; D = full fake A − c, radar with the T1 error (sigma_c 0.26).\n", md_table(dg.round(4)), ""]
    rtm = opt(P.RUNTIMES)
    if rtm is not None:
        L += ["### Run times\n", md_table(rtm), ""]
    L += ["Logs: `research/waa_ksurface/outputs/split_check/reports/storm_totals_terminal.log`, `gate_diagnostic_terminal.log`.\n"]
    save("\n".join(L) + "\n", P.REPORT)
    print(f"report written: {rel(P.REPORT)}")


if __name__ == "__main__":
    main()
