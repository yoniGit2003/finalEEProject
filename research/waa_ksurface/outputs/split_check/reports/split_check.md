# Split check: is the path ITU-size over whole storms, and is the heavy-rain WAA determined?

Rules: `docs/waa_ksurface/decisions.md`, "Split check" (committed f8a7d5e before any code was run; the diagnostic entry 4ba5de4 before the diagnostic). TRAIN only (14 learning events, 4 563 link-events, 28 and 38 GHz); VAL and TEST not opened; no frozen file edited. Code `research/waa_ksurface/split_check/`.

## Summary

| part | result | numbers |
|---|---|---|
| 1a fake gate (P_true = 1.0 x ITU) | **FAIL → STOP** | 28 GHz sigma_c 0.18: median gamma 11.351; 38 GHz sigma_c 0.18: median gamma 11.380; 28 GHz sigma_c 0.26: median gamma 10.975; 38 GHz sigma_c 0.26: median gamma 11.373 |
| 1b gamma_data (all links, >= 3 km) | not run (STOP at 1a) |  |
| 1c gamma_model, differences | not run (STOP at 1a) |  |
| 1d gauge link-events | not run (STOP at 1a) |  |
| Step 2 rain totals | not run (STOP at 1a) |  |
| Step 3 k_wet x F-bound grid | not run (STOP at 1a) |  |

**Readings:** none. Every reading of the rules (path ITU-size / small / undecided; model path too small; heavy-rain F determined or not) needs a step that was not run.

## What did not go as written

1. **The 1a fake gate FAILED, and the cause is a defect in this check's own code (found by the one logged diagnostic).** `split_check/common.py`, `totals()`, sums S_A = Σ (A − c) over the scored bins WITHOUT the factor 5/60 h that S_ITU, S_sqrt and T carry (the rule says S_A = Σ (A − c) · 5/60). S_A is therefore 12 times too large and every gamma comes out 12 times too large. Diagnostic case A (S_A = the path alone, no noise, the true rain, so gamma must be 1) returns 11.98 / 11.96 (28 / 38 GHz), i.e. 12 × 0.998 / 0.996. The synthetic code check did not catch it because it builds S_A directly, not through `totals()`.
2. **By the rules this is a STOP:** a failed gate is not patched to continue. The defect is NOT fixed. Steps 1b-1d, 2 and 3 were not run; no real gamma, no rain total and no grid fit exists. The code of Steps 2 and 3 (`rain_totals.py`, `kwet_grid.py`) is written and committed but has never been run.
3. **Information only (arithmetic on the saved gate table, not a pass):** the Huber regression with a MAD scale is scale-equivariant, so multiplying S_A by 5/60 divides every gamma by exactly 12. The gating medians would then be 0.946 / 0.948 (28 / 38 GHz, sigma_c 0.18) and 0.915 / 0.948 (sigma_c 0.26), inside 0.85-1.15. The fake gamma of 38 GHz links >= 3 km would be 0.65-0.70 (5-95 % down to 0.14-0.19). Whether to apply the one-line fix and rerun Step 1 from 1a is the user's decision.
4. The gate run is otherwise as written: 10 replicates (seeds 9800-9809), sigma_c 0.18 and 0.26 with the same random numbers, the per-bin sd 0.7 variant; 2.8 min. The diagnostic (logged and committed before it was run, 4ba5de4) also shows (all on the ×12 scale): case C (S_A = the frozen-equation W alone) gives gamma 0.08 / 0.15 (28 / 38 GHz); from case B (full fake A − c, true rain) to case D (the same with the T1 radar error) gamma moves by −0.46 / +1.29.

## Details

### Code check of the regression (synthetic data, known gamma 0.73)

| case | gamma_true | gamma | tolerance | error | pass |
|---|---|---|---|---|---|
| exact | 0.73 | 0.7299999999999989 | 1e-06 | 1.1102230246251565e-15 | True |
| noise 0.01 + 5 % gross outliers | 0.73 | 0.729988344573107 | 0.01 | 1.1655426892964726e-05 | True |

### 1a fake gate: median gamma over 10 replicates (as computed, i.e. with the 12x defect)

| variant | links | band | sigma_c | median | p5 | p95 | reps | gating | within_0.85_1.15 |
|---|---|---|---|---|---|---|---|---|---|
| T1 | all links | 28 GHz | 0.18 | 11.3506 | 8.1376 | 13.9199 | 10 | True | False |
| T1 | >= 3 km | 28 GHz | 0.18 | 11.5819 | 7.9481 | 14.5853 | 10 | False | False |
| T1 | all links | 38 GHz | 0.18 | 11.3801 | 8.0524 | 14.4278 | 10 | True | False |
| T1 | >= 3 km | 38 GHz | 0.18 | 8.3353 | 2.2534 | 14.4619 | 10 | False | False |
| T1 + per-bin sd 0.7 | all links | 28 GHz | 0.18 | 11.182 | 8.2017 | 13.8697 | 10 | False | False |
| T1 + per-bin sd 0.7 | >= 3 km | 28 GHz | 0.18 | 11.6511 | 7.5089 | 14.6712 | 10 | False | False |
| T1 + per-bin sd 0.7 | all links | 38 GHz | 0.18 | 11.7126 | 8.3166 | 14.6767 | 10 | False | False |
| T1 + per-bin sd 0.7 | >= 3 km | 38 GHz | 0.18 | 7.329 | 1.875 | 12.8502 | 10 | False | False |
| T1 | all links | 28 GHz | 0.26 | 10.9751 | 7.8395 | 13.6915 | 10 | True | False |
| T1 | >= 3 km | 28 GHz | 0.26 | 11.4999 | 7.3858 | 14.5947 | 10 | False | False |
| T1 | all links | 38 GHz | 0.26 | 11.3729 | 7.9892 | 14.3499 | 10 | True | False |
| T1 | >= 3 km | 38 GHz | 0.26 | 7.7367 | 1.9592 | 13.0594 | 10 | False | False |
| T1 + per-bin sd 0.7 | all links | 28 GHz | 0.26 | 10.9361 | 7.9454 | 13.6853 | 10 | False | False |
| T1 + per-bin sd 0.7 | >= 3 km | 28 GHz | 0.26 | 11.4057 | 6.9756 | 14.6446 | 10 | False | False |
| T1 + per-bin sd 0.7 | all links | 38 GHz | 0.26 | 11.6953 | 8.2424 | 14.5667 | 10 | False | False |
| T1 + per-bin sd 0.7 | >= 3 km | 38 GHz | 0.26 | 7.5475 | 1.711 | 12.1315 | 10 | False | False |

Every replicate: `research/waa_ksurface/outputs/split_check/tables/storm_totals_fake_runs.csv`.

### The one diagnostic (replicate 0; as computed, with the 12x defect)

A = path only (L × 1.0 ITU on the true 1 min rain, no noise), true 5 min rain; B = full fake A − c, true rain; C = W only; D = full fake A − c, radar with the T1 error (sigma_c 0.26).

| case | band | gamma Huber | gamma least squares | w2 Huber | u Huber | w1 Huber | link_events | median S_A | median L S_ITU | median T (h) |
|---|---|---|---|---|---|---|---|---|---|---|
| A path only, true rain | 28 GHz | 11.9762 | 11.9758 | 0.0018 | -0.0003 | -0.0016 | 2899 | 33.4314 | 2.7927 | 19.6667 |
| A path only, true rain | 38 GHz | 11.9568 | 11.9552 | 0.0019 | -0.001 | -0.0021 | 1664 | 40.332 | 3.3748 | 20.5 |
| B full fake A - c, true rain | 28 GHz | 12.2033 | 12.3214 | 4.1461 | 1.1456 | 9.7672 | 2899 | 130.3063 | 2.7927 | 19.6667 |
| B full fake A - c, true rain | 38 GHz | 11.5131 | 11.4994 | 5.3562 | 1.213 | 12.012 | 1664 | 167.8684 | 3.3748 | 20.5 |
| C W only, true rain | 28 GHz | 0.0777 | 0.1256 | 4.3859 | 1.0679 | 10.7246 | 2899 | 82.1261 | 2.7927 | 19.6667 |
| C W only, true rain | 38 GHz | 0.1523 | 0.1958 | 3.6373 | 0.8703 | 12.3936 | 1664 | 102.7539 | 3.3748 | 20.5 |
| D full fake A - c, radar sigma_c 0.26 | 28 GHz | 11.7402 | 12.6659 | -27.0324 | 1.5602 | 21.1606 | 2899 | 130.3063 | 2.3907 | 19.6667 |
| D full fake A - c, radar sigma_c 0.26 | 38 GHz | 12.8025 | 13.1554 | -12.573 | 2.2945 | 18.373 | 1664 | 167.8684 | 2.945 | 20.5 |

### Run times

| script | part | minutes | finished |
|---|---|---|---|
| storm_totals | code check | 0.0 | 2026-12-14 13:37 |
| storm_totals | 1a fake gate | 2.79 | 2026-12-14 13:40 |
| gate_diagnostic | replicate 0, four cases | 0.54 | 2026-12-14 13:41 |

Logs: `research/waa_ksurface/outputs/split_check/reports/storm_totals_terminal.log`, `gate_diagnostic_terminal.log`.

