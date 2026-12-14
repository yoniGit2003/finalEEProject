# Pinned path: v2 of the equation (path held at gamma x ITU)

Rules: `docs/waa_ksurface/decisions.md`, "Pinned path" (committed be9abb9 before any code was run). TRAIN only; VAL and TEST not opened; no frozen file edited. Code `research/waa_ksurface/pinned_path/`.

## Summary

| part | result |
|---|---|
| fake gate (A6 world, P_true = 1.0 x ITU, T1 error; pin 0.9 x and 1.0 x; 5 replicates) | **FAIL → STOP** |
| code checks (a), (b) of the fit | not run (STOP at the gate) |
| item 1: the fits at 1 / k_wet = 1.74, 5, 10.92 min and the sensitivity fits | not run |
| item 2: leave-one-storm-out RMSE | not run |
| item 3: rain totals | not run |
| item 4: gamma_model (v2) | not run |
| product `a8_equation_v2_pinned_path.json` | not written |
| reading | none (needs items 2 and 3) |

### The gate (PASS per band, knot and pin factor: within 25 % of the true F in at least 4 of 5 replicates)

| band | knot (mm/h) | pin factor | F_true | fitted / true: median (min to max) | replicates within 25 % | pass |
|---|---|---|---|---|---|---|
| 28 GHz | 5.0 | 0.9 | 2.143 | 0.917 (0.862 to 0.969) | 5 of 5 | True |
| 28 GHz | 5.0 | 1.0 | 2.143 | 0.862 (0.862 to 0.866) | 5 of 5 | True |
| 28 GHz | 10.0 | 0.9 | 2.5 | 0.786 (0.739 to 0.831) | 4 of 5 | True |
| 28 GHz | 10.0 | 1.0 | 2.5 | 0.739 (0.739 to 0.743) | 0 of 5 | False |
| 38 GHz | 5.0 | 0.9 | 2.143 | 0.919 (0.869 to 1.011) | 5 of 5 | True |
| 38 GHz | 5.0 | 1.0 | 2.143 | 0.869 (0.869 to 0.907) | 5 of 5 | True |
| 38 GHz | 10.0 | 0.9 | 2.5 | 0.788 (0.745 to 0.867) | 4 of 5 | True |
| 38 GHz | 10.0 | 1.0 | 2.5 | 0.745 (0.745 to 0.777) | 1 of 5 | False |

## What did not go as written

1. **The fake gate failed** at 10 mm/h with the path pinned at the truth (1.0 x): 0 of 5 replicates within 25 % at 28 GHz, 1 of 5 at 38 GHz (fitted / true 0.739-0.777). At 5 mm/h, and at both knots with the 0.9 x pin, it passes. By the rules this is a STOP: the real fits, the comparison and the product are not run. `fit.py` and `compare.py` are written but have never been run; `fit.py` refuses to run while the gate table shows a FAIL.
2. In 5 of the 10 fits (pin 1.0 x in replicates 0, 1, 2, 4; pin 0.9 x in replicate 0), every F increment above the measured range ends at 0 (F held at its value at the measured top, about 1.85 dB, against the true 2.14 / 2.50 / 2.73 dB at 5 / 10 / 20 mm/h); the per-fit table below shows it. **Fact, for comparison only (read from an existing table, no new run):** the branch's earlier fake recovery of the A7 procedure (`outputs/tables/s3_recovery_extension.csv`, truth c, the same F truth) shows the same values: F held at its measured top, fitted / true 0.862 / 0.739 (28 GHz) and 0.869 / 0.745 (38 GHz) at 5 / 10 mm/h.
3. No diagnostic was run (none is logged). The fits are cached in `research/.cache/waa_ksurface/pinned_path/fake_gate/`.

## Details

### Every gate fit (fitted / true F at the knots; loss; theta)

| rep | pin factor | 28 GHz @5 | 28 GHz @10 | 28 GHz @20 | 38 GHz @5 | 38 GHz @10 | 38 GHz @20 | loss | converged | iterations | c0 | c1 | c2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.9 | 0.862 | 0.739 | 0.677 | 0.869 | 0.745 | 0.683 | 0.05039 | True | 42 | -9.4688 | -3.11995 | -0.1784 |
| 0 | 1.0 | 0.862 | 0.739 | 0.677 | 0.869 | 0.745 | 0.683 | 0.05111 | True | 39 | -8.20408 | -3.06265 | -0.17882 |
| 1 | 0.9 | 0.922 | 0.79 | 0.725 | 0.922 | 0.79 | 0.747 | 0.03866 | True | 40 | -4.59434 | -2.94526 | -0.18365 |
| 1 | 1.0 | 0.862 | 0.739 | 0.677 | 0.869 | 0.745 | 0.683 | 0.03926 | True | 23 | -4.58011 | -3.20477 | -0.20068 |
| 2 | 0.9 | 0.917 | 0.786 | 0.721 | 0.919 | 0.788 | 0.722 | 0.0289 | True | 51 | -9.05232 | -233.89883 | -15.88966 |
| 2 | 1.0 | 0.862 | 0.739 | 0.677 | 0.869 | 0.745 | 0.683 | 0.03014 | True | 39 | -8.4051 | -104.43136 | -7.16659 |
| 3 | 0.9 | 0.969 | 0.831 | 0.761 | 1.011 | 0.867 | 0.795 | 0.04634 | True | 47 | -4.60347 | -4.10446 | -0.21577 |
| 3 | 1.0 | 0.866 | 0.743 | 0.681 | 0.907 | 0.777 | 0.713 | 0.04589 | True | 41 | -4.66506 | -9.83964 | -0.50227 |
| 4 | 0.9 | 0.896 | 0.768 | 0.704 | 0.878 | 0.753 | 0.69 | 0.03716 | True | 46 | -11.33472 | -85.13658 | -4.45126 |
| 4 | 1.0 | 0.862 | 0.739 | 0.677 | 0.869 | 0.745 | 0.683 | 0.03725 | True | 33 | -5.91255 | -51.5373 | -2.73011 |

Fake world: truth (a) of A6 (k_wet 0.2, k_dry 1/15 per min), F_true = 3R/(R + 2) dB with its known extension, A6 link shift, offset, white noise, 0.3 dB grid; P_true = 1.0 x ITU on the true 1 min rain; radar input with the T1 slow error (sigma_c 0.26). Seeds 9900-9904. Fit: the step 8 plug-back fit (form `pysr_gauge_c8`) on the A7 setting (4 563 link-events used), path pinned on the radar input, k_wet held at the truth (5 min), f_inc_max_db 6, start theta = step 8's radar theta, F increments 0.01 dB.

### Run times

| script | part | minutes | finished |
|---|---|---|---|
| fake_gate | 10 fits | 2.4 | 2026-12-14 15:51 |
