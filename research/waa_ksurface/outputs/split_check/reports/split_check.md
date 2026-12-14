# Split check: is the path ITU-size over whole storms, and is the heavy-rain WAA determined?

Rules: `docs/waa_ksurface/decisions.md`, "Split check" (f8a7d5e, before any code; the diagnostic 4ba5de4; the code correction and additions e3c60f9, before the rerun). TRAIN only (14 learning events, 4 563 link-events, 28 and 38 GHz); VAL and TEST not opened; no frozen file edited. Code `research/waa_ksurface/split_check/`.

## Summary

### Step 1a: fake gate (P_true = 1.0 × ITU), 10 replicates: **PASS**

| links | band | sigma_c | fake median gamma | 5-95 % | links (n) | gate / use |
|---|---|---|---|---|---|---|
| all links | 28 GHz | 0.18 | 0.946 | 0.678 to 1.160 | 113 | gate: pass |
| >= 3 km | 28 GHz | 0.18 | 0.965 | 0.662 to 1.215 | 51 | usable |
| all links | 38 GHz | 0.18 | 0.948 | 0.671 to 1.202 | 74 | gate: pass |
| >= 3 km | 38 GHz | 0.18 | 0.695 | 0.188 to 1.205 | 4 | not usable |
| all links | 28 GHz | 0.26 | 0.915 | 0.653 to 1.141 | 113 | gate: pass |
| >= 3 km | 28 GHz | 0.26 | 0.958 | 0.615 to 1.216 | 51 | usable |
| all links | 38 GHz | 0.26 | 0.948 | 0.666 to 1.196 | 74 | gate: pass |
| >= 3 km | 38 GHz | 0.26 | 0.645 | 0.163 to 1.088 | 4 | not usable |

### Step 1b-1d: gamma (storm-total path loss / ITU, part growing with L), 90 % event-bootstrap interval

| step | band | quantity | links | value | 90 % lo | 90 % hi | links_n | link_events | reading |
|---|---|---|---|---|---|---|---|---|---|
| 1b | 28 GHz | gamma_data | all links | 0.833 | 0.662 | 1.020 | 113.0 | 2899 | undecided |
| 1b | 28 GHz | gamma_data | >= 3 km | 1.297 | 0.928 | 1.544 | 51.0 | 1285 | usable (fake median 0.965, 0.958) |
| 1c | 28 GHz | gamma_model (frozen equation) | all links | 0.578 | 0.571 | 0.587 | 113.0 | 2899 |  |
| 1d | 28 GHz | gamma_data, City gauge rain | gauge link-events | 0.753 | 0.594 | 0.852 | 18.0 | 462 |  |
| 1c | 28 GHz | gamma_data (Part 1 subset) | all links, a_link stored | 0.833 | 0.662 | 1.020 | 113.0 | 2899 |  |
| 1c | 28 GHz | gamma_model (Part 1 equation) | all links, a_link stored | 0.623 | 0.601 | 0.649 | 113.0 | 2899 |  |
| 1c | 28 GHz | gamma_data - gamma_model (frozen equation) | all links | 0.255 | 0.085 | 0.441 |  | 2899 | model path too small |
| 1c | 28 GHz | gamma_data - gamma_model (Part 1 equation) | all links, a_link stored | 0.210 | 0.036 | 0.405 |  | 2899 | model path too small |
| 1b | 38 GHz | gamma_data | all links | 0.901 | 0.766 | 1.056 | 74.0 | 1664 | undecided |
| 1b | 38 GHz | gamma_data | >= 3 km | 1.918 | 1.102 | 2.896 | 4.0 | 94 | not usable (fake median 0.695, 0.645 outside 0.85-1.15): information only |
| 1c | 38 GHz | gamma_model (frozen equation) | all links | 0.564 | 0.555 | 0.573 | 74.0 | 1664 |  |
| 1d | 38 GHz | gamma_data, City gauge rain | gauge link-events | 1.425 | 1.213 | 1.681 | 23.0 | 511 |  |
| 1c | 38 GHz | gamma_data (Part 1 subset) | all links, a_link stored | 0.901 | 0.766 | 1.056 | 74.0 | 1664 |  |
| 1c | 38 GHz | gamma_model (Part 1 equation) | all links, a_link stored | 0.711 | 0.674 | 0.745 | 74.0 | 1664 |  |
| 1c | 38 GHz | gamma_data - gamma_model (frozen equation) | all links | 0.337 | 0.202 | 0.492 |  | 1664 | model path too small |
| 1c | 38 GHz | gamma_data - gamma_model (Part 1 equation) | all links, a_link stored | 0.190 | 0.051 | 0.352 |  | 1664 | model path too small |

### Step 2: rain totals, Σ retrieved / Σ reference − 1 (90 % event-bootstrap interval, n = link-events)

| reference | band | length class | (i) frozen equation | (ii) frozen WAA, ITU path | (iii) F held above 3.2 mm/h, frozen k, ITU path | (iv) no WAA, ITU path |
|---|---|---|---|---|---|---|
| radar / g_e | 28 GHz | < 1 km | +1.70 (+1.41 to +2.03) n=429 | +0.96 (+0.80 to +1.19) n=429 | +2.37 (+2.14 to +2.67) n=429 | +12.48 (+11.01 to +15.44) n=429 |
| radar / g_e | 28 GHz | 1-3 km | +0.96 (+0.79 to +1.19) n=1185 | +0.35 (+0.25 to +0.52) n=1185 | +0.61 (+0.50 to +0.78) n=1185 | +3.36 (+2.90 to +4.17) n=1185 |
| radar / g_e | 28 GHz | >= 3 km | +0.76 (+0.61 to +0.96) n=1285 | +0.15 (+0.05 to +0.30) n=1285 | +0.23 (+0.13 to +0.37) n=1285 | +1.40 (+1.14 to +1.84) n=1285 |
| radar / g_e | 28 GHz | all lengths | +1.01 (+0.83 to +1.23) n=2899 | +0.38 (+0.27 to +0.54) n=2899 | +0.76 (+0.64 to +0.93) n=2899 | +4.15 (+3.67 to +5.12) n=2899 |
| radar / g_e | 38 GHz | < 1 km | +1.11 (+0.89 to +1.38) n=497 | +0.56 (+0.43 to +0.74) n=497 | +1.77 (+1.61 to +1.97) n=497 | +8.99 (+7.95 to +10.74) n=497 |
| radar / g_e | 38 GHz | 1-3 km | +0.81 (+0.69 to +0.98) n=1073 | +0.21 (+0.14 to +0.33) n=1073 | +0.47 (+0.39 to +0.58) n=1073 | +2.12 (+1.88 to +2.60) n=1073 |
| radar / g_e | 38 GHz | >= 3 km | +0.73 (+0.55 to +0.95) n=94 | +0.07 (-0.04 to +0.22) n=94 | +0.18 (+0.06 to +0.34) n=94 | +0.97 (+0.78 to +1.27) n=94 |
| radar / g_e | 38 GHz | all lengths | +0.90 (+0.76 to +1.09) n=1664 | +0.31 (+0.23 to +0.45) n=1664 | +0.86 (+0.78 to +0.99) n=1664 | +4.21 (+3.75 to +5.06) n=1664 |
| City gauge (total >= 1 mm) | 28 GHz | < 1 km | +1.41 (+1.16 to +1.71) n=125 | +0.75 (+0.61 to +0.93) n=125 | +1.74 (+1.53 to +1.96) n=125 | +8.20 (+7.34 to +9.48) n=125 |
| City gauge (total >= 1 mm) | 28 GHz | 1-3 km | +0.97 (+0.83 to +1.18) n=182 | +0.39 (+0.29 to +0.54) n=182 | +0.71 (+0.61 to +0.86) n=182 | +3.94 (+3.42 to +4.74) n=182 |
| City gauge (total >= 1 mm) | 28 GHz | >= 3 km | +0.97 (+0.80 to +1.18) n=81 | +0.31 (+0.18 to +0.48) n=81 | +0.39 (+0.27 to +0.55) n=81 | +1.77 (+1.38 to +2.31) n=81 |
| City gauge (total >= 1 mm) | 28 GHz | all lengths | +1.15 (+0.97 to +1.38) n=388 | +0.53 (+0.41 to +0.68) n=388 | +1.10 (+0.94 to +1.29) n=388 | +5.43 (+4.72 to +6.37) n=388 |
| City gauge (total >= 1 mm) | 38 GHz | < 1 km | +1.07 (+0.87 to +1.35) n=218 | +0.54 (+0.41 to +0.72) n=218 | +1.78 (+1.58 to +2.00) n=218 | +8.06 (+7.32 to +9.28) n=218 |
| City gauge (total >= 1 mm) | 38 GHz | 1-3 km | +0.97 (+0.85 to +1.12) n=253 | +0.34 (+0.28 to +0.45) n=253 | +0.70 (+0.63 to +0.80) n=253 | +2.84 (+2.55 to +3.32) n=253 |
| City gauge (total >= 1 mm) | 38 GHz | >= 3 km |  |  |  |  |
| City gauge (total >= 1 mm) | 38 GHz | all lengths | +1.02 (+0.87 to +1.21) n=471 | +0.44 (+0.35 to +0.55) n=471 | +1.22 (+1.13 to +1.35) n=471 | +5.37 (+4.89 to +6.10) n=471 |

### Step 3: k_wet × F-bound grid (F at the extension knots; loss in its RMS form)

| 1/k_wet label (min) | f_inc_max_db | RMS form sqrt(2 loss) (dB) | converged | F 28 GHz @5 (dB) | F 28 GHz @10 (dB) | F 28 GHz @20 (dB) | F 38 GHz @5 (dB) | F 38 GHz @10 (dB) | F 38 GHz @20 (dB) |
|---|---|---|---|---|---|---|---|---|---|
| 1.74 (gauge estimate) | 3.0 | 0.4544 | False | 2.3727 | 3.0721 | 5.8464 | 2.5349 | 3.4741 | 6.436 |
| 5 | 3.0 | 0.4502 | True | 2.6551 | 2.7573 | 5.7573 | 2.9013 | 3.3217 | 6.3217 |
| 10.92 (radar estimate) | 3.0 | 0.4487 | True | 2.639 | 2.9432 | 5.9432 | 3.2151 | 4.2825 | 7.2825 |
| 1.74 (gauge estimate) | 6.0 | 0.4544 | True | 2.3316 | 3.1027 | 5.7802 | 2.4707 | 3.257 | 6.6358 |
| 5 | 6.0 | 0.4504 | False | 2.6309 | 2.6916 | 5.8235 | 2.8983 | 3.3388 | 7.4238 |
| 10.92 (radar estimate) | 6.0 | 0.4487 | True | 2.6149 | 2.8327 | 7.5563 | 3.2144 | 4.2144 | 9.08 |

| band | F(20) range over the grid (dB) | loss range (dB) | reading |
|---|---|---|---|
| 28 GHz | 1.799 | 0.00575 | heavy-rain F determined on this grid |
| 38 GHz | 2.758 | 0.00575 | heavy-rain F determined on this grid |

Information only (no reading): the bound change at each fixed k_wet.

| 1/k_wet (min) | loss(6) − loss(3), RMS form (dB) | F 28 GHz @20: 3 → 6 dB bound | F 38 GHz @20: 3 → 6 dB bound |
|---|---|---|---|
| 1.74 (gauge estimate) | 8e-05 | 5.85 → 5.78 | 6.44 → 6.64 |
| 5 | 0.00022 | 5.76 → 5.82 | 6.32 → 7.42 |
| 10.92 (radar estimate) | -3e-05 | 5.94 → 7.56 | 7.28 → 9.08 |

## What did not go as written

1. **First run (1e287da): the 1a gate failed on a defect of this check's own code.** `totals()` summed S_A without the factor 5/60 h, so every gamma was 12 times too large (diagnostic case A: 11.98 / 11.96 for a true 1). STOP, reported; the fix was approved by the user and logged before the rerun (e3c60f9) as a code correction, with two new code checks (a hand-computed unit test of `totals()` and the synthetic regression routed through `totals()`; the old code would fail the unit test: S_A 1.8 instead of 0.15) and the >= 3 km usability rule. **Disclosure:** the gate values divided by 12 (0.915-0.948) were seen before the rerun.
2. Everything below is the rerun from 1a, as pre-registered, through Step 3.
3. **A second code defect, found in the rerun's output by reading it (no check caught it).** `storm_totals.real()` stored the regressions by quantity name only, so the >= 3 km gamma_data overwrote the all-links gamma_data before the 1c differences were taken: the two "gamma_data − gamma_model (frozen equation)" rows came out 0.719 (28 GHz) and 1.354 (38 GHz) instead of 0.255 and 0.337. Logged before the fix (9f2b6d9); fixed by keying on (quantity, link set); Step 1 rerun in full (14:30-14:34). Only those two rows changed (every other value identical to 1e-12); their reading ("model path too small") is the same before and after. Steps 2 and 3 do not use this code and were not rerun.
4. 1a: the 38 GHz >= 3 km subset has 4 links (94 link-events); its fake median is 0.69 / 0.64, so its 1b gamma is marked "not usable" (information only), per the addition. 28 GHz >= 3 km (51 links) is usable (0.965 / 0.958).
5. 1c: the Part 1 equation file is present and all 4 563 link-events have a stored a_link, so its "subset" is all link-events and its gamma_data equals the all-links gamma_data.
6. 1d / Step 2 gauge reference: no 38 GHz gauge link-event is >= 3 km (row n = 0); 28 GHz has 4 links >= 3 km.
7. Step 2: every scored bin was retrieved by every variant (1 354 791 of 1 354 791); minutes clipped at 200 mm/h: (i) 123, (ii) 12, (iii) 43, (iv) 271; 1 min A − c from the 1 min value in 6 762 809 minutes, from the 5 min bin in 13 234.
8. Step 3: `a8_name.setting()` holds 8 836 link-events (the A7 setting); the fit uses the learning events through `use`, exactly as step 8. Two fits did not converge: (1.74, 3), which is step 8's own gauge fit (recorded non-converged in step 8 too; reproduced exactly), and (5, 6), stopped at maxiter 300. The 3 dB bound is reached by the F increment 10 → 20 mm/h in both bands in the fits (5, 3) and (10.92, 3); no increment is on a bound at 6 dB.
9. Step 3 reading as written: F(20) varies by 1.80 / 2.76 dB (28 / 38 GHz) across the six fits, but the loss (RMS form) varies by 0.00575 dB, not below 0.0029, so the rule returns "determined on this grid". The per-k_wet table in the summary is information only (no reading).

## Details

### Code checks of Step 1 (unit test of totals(); regression through totals(), known gamma 0.73)

| case | gamma_true | gamma | tolerance | error | pass |
|---|---|---|---|---|---|
| unit test of totals(): S_A |  |  | 1e-12 | 0.0 | True |
| unit test of totals(): S_ITU |  |  | 1e-12 | 0.0 | True |
| unit test of totals(): S_sqrt |  |  | 1e-12 | 0.0 | True |
| unit test of totals(): T |  |  | 1e-12 | 0.0 | True |
| regression through totals(): exact | 0.73 | 0.7300000000000009 | 1e-06 | 8.881784197001252e-16 | True |
| regression through totals(): noise 0.01 + 5 % gross outliers | 0.73 | 0.7299609672585372 | 0.01 | 3.903274146277447e-05 | True |

### 1a: every variant and subset (median over 10 replicates)

| variant | links | band | sigma_c | median | p5 | p95 | reps | n_links | link_events | gating | within_0.85_1.15 | usable_in_1b |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T1 | all links | 28 GHz | 0.18 | 0.9459 | 0.6781 | 1.16 | 10 | 113 | 2899 | True | True | True |
| T1 | >= 3 km | 28 GHz | 0.18 | 0.9652 | 0.6623 | 1.2154 | 10 | 51 | 1285 | False | True | True |
| T1 | all links | 38 GHz | 0.18 | 0.9483 | 0.671 | 1.2023 | 10 | 74 | 1664 | True | True | True |
| T1 | >= 3 km | 38 GHz | 0.18 | 0.6946 | 0.1878 | 1.2052 | 10 | 4 | 94 | False | False | False |
| T1 + per-bin sd 0.7 | all links | 28 GHz | 0.18 | 0.9318 | 0.6835 | 1.1558 | 10 | 113 | 2899 | False | True | True |
| T1 + per-bin sd 0.7 | >= 3 km | 28 GHz | 0.18 | 0.9709 | 0.6257 | 1.2226 | 10 | 51 | 1285 | False | True | True |
| T1 + per-bin sd 0.7 | all links | 38 GHz | 0.18 | 0.9761 | 0.6931 | 1.2231 | 10 | 74 | 1664 | False | True | True |
| T1 + per-bin sd 0.7 | >= 3 km | 38 GHz | 0.18 | 0.6107 | 0.1563 | 1.0708 | 10 | 4 | 94 | False | False | False |
| T1 | all links | 28 GHz | 0.26 | 0.9146 | 0.6533 | 1.141 | 10 | 113 | 2899 | True | True | True |
| T1 | >= 3 km | 28 GHz | 0.26 | 0.9583 | 0.6155 | 1.2162 | 10 | 51 | 1285 | False | True | True |
| T1 | all links | 38 GHz | 0.26 | 0.9477 | 0.6658 | 1.1958 | 10 | 74 | 1664 | True | True | True |
| T1 | >= 3 km | 38 GHz | 0.26 | 0.6447 | 0.1633 | 1.0883 | 10 | 4 | 94 | False | False | False |
| T1 + per-bin sd 0.7 | all links | 28 GHz | 0.26 | 0.9113 | 0.6621 | 1.1404 | 10 | 113 | 2899 | False | True | True |
| T1 + per-bin sd 0.7 | >= 3 km | 28 GHz | 0.26 | 0.9505 | 0.5813 | 1.2204 | 10 | 51 | 1285 | False | True | True |
| T1 + per-bin sd 0.7 | all links | 38 GHz | 0.26 | 0.9746 | 0.6869 | 1.2139 | 10 | 74 | 1664 | False | True | True |
| T1 + per-bin sd 0.7 | >= 3 km | 38 GHz | 0.26 | 0.629 | 0.1426 | 1.011 | 10 | 4 | 94 | False | False | False |

Every replicate: `research/waa_ksurface/outputs/split_check/tables/storm_totals_fake_runs.csv`.

### 1b-1d: every coefficient (point value and 90 % interval)

| step | band | quantity | links | coefficient | value | 90 % lo | 90 % hi |
|---|---|---|---|---|---|---|---|
| 1b | 28 GHz | gamma_data | all links | u (T) | 0.0877 | -0.0164 | 0.2072 |
| 1b | 28 GHz | gamma_data | all links | w1 (S_sqrt) | 2.3122 | 1.7763 | 3.176 |
| 1b | 28 GHz | gamma_data | all links | w2 (S_ITU) | -3.1647 | -5.2689 | -1.9659 |
| 1b | 28 GHz | gamma_data | all links | gamma (L S_ITU) | 0.8326 | 0.6618 | 1.0203 |
| 1b | 28 GHz | gamma_data | >= 3 km | u (T) | 0.1754 | 0.0282 | 0.3781 |
| 1b | 28 GHz | gamma_data | >= 3 km | w1 (S_sqrt) | 1.7471 | 0.9285 | 2.6146 |
| 1b | 28 GHz | gamma_data | >= 3 km | w2 (S_ITU) | -3.7084 | -5.574 | -1.8652 |
| 1b | 28 GHz | gamma_data | >= 3 km | gamma (L S_ITU) | 1.2971 | 0.9281 | 1.5445 |
| 1c | 28 GHz | gamma_model (frozen equation) | all links | u (T) | 0.08 | 0.069 | 0.0908 |
| 1c | 28 GHz | gamma_model (frozen equation) | all links | w1 (S_sqrt) | 1.0389 | 0.9854 | 1.1191 |
| 1c | 28 GHz | gamma_model (frozen equation) | all links | w2 (S_ITU) | -0.056 | -0.2489 | 0.0784 |
| 1c | 28 GHz | gamma_model (frozen equation) | all links | gamma (L S_ITU) | 0.5779 | 0.5707 | 0.5869 |
| 1d | 28 GHz | gamma_data, City gauge rain | gauge link-events | u (T) | 0.3286 | 0.2369 | 0.5404 |
| 1d | 28 GHz | gamma_data, City gauge rain | gauge link-events | w1 (S_sqrt) | 1.5187 | 0.3772 | 2.809 |
| 1d | 28 GHz | gamma_data, City gauge rain | gauge link-events | w2 (S_ITU) | -1.02 | -3.5153 | 1.2791 |
| 1d | 28 GHz | gamma_data, City gauge rain | gauge link-events | gamma (L S_ITU) | 0.7533 | 0.5937 | 0.8523 |
| 1c | 28 GHz | gamma_data (Part 1 subset) | all links, a_link stored | u (T) | 0.0877 | -0.0164 | 0.2072 |
| 1c | 28 GHz | gamma_data (Part 1 subset) | all links, a_link stored | w1 (S_sqrt) | 2.3122 | 1.7763 | 3.176 |
| 1c | 28 GHz | gamma_data (Part 1 subset) | all links, a_link stored | w2 (S_ITU) | -3.1647 | -5.2689 | -1.9659 |
| 1c | 28 GHz | gamma_data (Part 1 subset) | all links, a_link stored | gamma (L S_ITU) | 0.8326 | 0.6618 | 1.0203 |
| 1c | 28 GHz | gamma_model (Part 1 equation) | all links, a_link stored | u (T) | 0.028 | 0.0073 | 0.0643 |
| 1c | 28 GHz | gamma_model (Part 1 equation) | all links, a_link stored | w1 (S_sqrt) | 1.4088 | 1.2245 | 1.5829 |
| 1c | 28 GHz | gamma_model (Part 1 equation) | all links, a_link stored | w2 (S_ITU) | -0.273 | -0.6962 | 0.2729 |
| 1c | 28 GHz | gamma_model (Part 1 equation) | all links, a_link stored | gamma (L S_ITU) | 0.6227 | 0.6013 | 0.649 |
| 1b | 38 GHz | gamma_data | all links | u (T) | 0.0756 | -0.0097 | 0.1746 |
| 1b | 38 GHz | gamma_data | all links | w1 (S_sqrt) | 2.2337 | 1.7238 | 2.6993 |
| 1b | 38 GHz | gamma_data | all links | w2 (S_ITU) | -1.3395 | -1.9369 | -0.4948 |
| 1b | 38 GHz | gamma_data | all links | gamma (L S_ITU) | 0.9007 | 0.7664 | 1.056 |
| 1b | 38 GHz | gamma_data | >= 3 km | u (T) | 0.1522 | -0.4331 | 0.8343 |
| 1b | 38 GHz | gamma_data | >= 3 km | w1 (S_sqrt) | 1.7436 | -0.9231 | 3.9749 |
| 1b | 38 GHz | gamma_data | >= 3 km | w2 (S_ITU) | -3.4975 | -5.6355 | -0.3925 |
| 1b | 38 GHz | gamma_data | >= 3 km | gamma (L S_ITU) | 1.918 | 1.1017 | 2.8958 |
| 1c | 38 GHz | gamma_model (frozen equation) | all links | u (T) | 0.0823 | 0.0646 | 0.0937 |
| 1c | 38 GHz | gamma_model (frozen equation) | all links | w1 (S_sqrt) | 1.0575 | 0.9903 | 1.1716 |
| 1c | 38 GHz | gamma_model (frozen equation) | all links | w2 (S_ITU) | 0.2689 | 0.0906 | 0.3785 |
| 1c | 38 GHz | gamma_model (frozen equation) | all links | gamma (L S_ITU) | 0.5638 | 0.5552 | 0.5731 |
| 1d | 38 GHz | gamma_data, City gauge rain | gauge link-events | u (T) | 0.3792 | 0.218 | 0.5358 |
| 1d | 38 GHz | gamma_data, City gauge rain | gauge link-events | w1 (S_sqrt) | -1.8449 | -3.0144 | -0.5005 |
| 1d | 38 GHz | gamma_data, City gauge rain | gauge link-events | w2 (S_ITU) | 2.0696 | 0.2543 | 3.9379 |
| 1d | 38 GHz | gamma_data, City gauge rain | gauge link-events | gamma (L S_ITU) | 1.425 | 1.2129 | 1.681 |
| 1c | 38 GHz | gamma_data (Part 1 subset) | all links, a_link stored | u (T) | 0.0756 | -0.0097 | 0.1746 |
| 1c | 38 GHz | gamma_data (Part 1 subset) | all links, a_link stored | w1 (S_sqrt) | 2.2337 | 1.7238 | 2.6993 |
| 1c | 38 GHz | gamma_data (Part 1 subset) | all links, a_link stored | w2 (S_ITU) | -1.3395 | -1.9369 | -0.4948 |
| 1c | 38 GHz | gamma_data (Part 1 subset) | all links, a_link stored | gamma (L S_ITU) | 0.9007 | 0.7664 | 1.056 |
| 1c | 38 GHz | gamma_model (Part 1 equation) | all links, a_link stored | u (T) | 0.0493 | 0.0206 | 0.0965 |
| 1c | 38 GHz | gamma_model (Part 1 equation) | all links, a_link stored | w1 (S_sqrt) | 1.3498 | 1.1448 | 1.555 |
| 1c | 38 GHz | gamma_model (Part 1 equation) | all links, a_link stored | w2 (S_ITU) | -0.0455 | -0.3082 | 0.2222 |
| 1c | 38 GHz | gamma_model (Part 1 equation) | all links, a_link stored | gamma (L S_ITU) | 0.7107 | 0.6735 | 0.7452 |

### 1d: gauge link-events per band and length class

| band | length class | links | link_events |
|---|---|---|---|
| 28 GHz | 1-3 km | 8 | 216 |
| 28 GHz | < 1 km | 6 | 140 |
| 28 GHz | >= 3 km | 4 | 106 |
| 38 GHz | 1-3 km | 11 | 274 |
| 38 GHz | < 1 km | 12 | 237 |

### Step 2: forward code check (5 min, all 4 563 link-events)

| variant | largest |own step - official| (dB, 5 min) | pass |
|---|---|---|
| (i) frozen equation | 4.440892098500626e-16 | True |
| (ii) frozen WAA, ITU path | 1.4210854715202004e-14 | True |
| (iii) F held above 3.2 mm/h, frozen k, ITU path | 7.105427357601002e-15 | True |
| (iv) no WAA, ITU path | 7.105427357601002e-15 | True |

### Step 2: full table

| reference | variant | band | length class | link_events | links | events | retrieved (mm) | reference (mm) | ratio - 1 | 90 % lo | 90 % hi |
|---|---|---|---|---|---|---|---|---|---|---|---|
| radar / g_e | (i) frozen equation | 28 GHz | < 1 km | 429 | 17 | 14 | 14381.0718 | 5331.2735 | 1.6975 | 1.4111 | 2.0285 |
| radar / g_e | (i) frozen equation | 28 GHz | 1-3 km | 1185 | 45 | 14 | 26139.7416 | 13347.2965 | 0.9584 | 0.7873 | 1.1902 |
| radar / g_e | (i) frozen equation | 28 GHz | >= 3 km | 1285 | 51 | 14 | 21674.5153 | 12295.6461 | 0.7628 | 0.6076 | 0.9631 |
| radar / g_e | (i) frozen equation | 28 GHz | all lengths | 2899 | 113 | 14 | 62195.3288 | 30974.2162 | 1.008 | 0.8295 | 1.2271 |
| radar / g_e | (i) frozen equation | 38 GHz | < 1 km | 497 | 24 | 14 | 12890.4863 | 6123.1359 | 1.1052 | 0.8917 | 1.3751 |
| radar / g_e | (i) frozen equation | 38 GHz | 1-3 km | 1073 | 46 | 14 | 22690.1873 | 12507.1166 | 0.8142 | 0.6899 | 0.9849 |
| radar / g_e | (i) frozen equation | 38 GHz | >= 3 km | 94 | 4 | 14 | 1679.4387 | 972.5647 | 0.7268 | 0.5457 | 0.9529 |
| radar / g_e | (i) frozen equation | 38 GHz | all lengths | 1664 | 74 | 14 | 37260.1122 | 19602.8173 | 0.9008 | 0.7599 | 1.0926 |
| radar / g_e | (ii) frozen WAA, ITU path | 28 GHz | < 1 km | 429 | 17 | 14 | 10471.1576 | 5331.2735 | 0.9641 | 0.8049 | 1.1918 |
| radar / g_e | (ii) frozen WAA, ITU path | 28 GHz | 1-3 km | 1185 | 45 | 14 | 18066.1561 | 13347.2965 | 0.3535 | 0.2479 | 0.5183 |
| radar / g_e | (ii) frozen WAA, ITU path | 28 GHz | >= 3 km | 1285 | 51 | 14 | 14183.1666 | 12295.6461 | 0.1535 | 0.0515 | 0.3005 |
| radar / g_e | (ii) frozen WAA, ITU path | 28 GHz | all lengths | 2899 | 113 | 14 | 42720.4804 | 30974.2162 | 0.3792 | 0.2705 | 0.5386 |
| radar / g_e | (ii) frozen WAA, ITU path | 38 GHz | < 1 km | 497 | 24 | 14 | 9574.7838 | 6123.1359 | 0.5637 | 0.4281 | 0.7374 |
| radar / g_e | (ii) frozen WAA, ITU path | 38 GHz | 1-3 km | 1073 | 46 | 14 | 15136.18 | 12507.1166 | 0.2102 | 0.1384 | 0.3254 |
| radar / g_e | (ii) frozen WAA, ITU path | 38 GHz | >= 3 km | 94 | 4 | 14 | 1041.3046 | 972.5647 | 0.0707 | -0.04 | 0.2178 |
| radar / g_e | (ii) frozen WAA, ITU path | 38 GHz | all lengths | 1664 | 74 | 14 | 25752.2684 | 19602.8173 | 0.3137 | 0.2304 | 0.4512 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | < 1 km | 429 | 17 | 14 | 17957.5515 | 5331.2735 | 2.3683 | 2.1355 | 2.6736 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | 1-3 km | 1185 | 45 | 14 | 21512.3949 | 13347.2965 | 0.6117 | 0.4958 | 0.7782 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | >= 3 km | 1285 | 51 | 14 | 15131.5829 | 12295.6461 | 0.2306 | 0.1261 | 0.3733 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | all lengths | 2899 | 113 | 14 | 54601.5293 | 30974.2162 | 0.7628 | 0.6448 | 0.9264 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | < 1 km | 497 | 24 | 14 | 16942.1986 | 6123.1359 | 1.7669 | 1.6092 | 1.9695 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | 1-3 km | 1073 | 46 | 14 | 18389.2068 | 12507.1166 | 0.4703 | 0.3911 | 0.5817 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | >= 3 km | 94 | 4 | 14 | 1149.8257 | 972.5647 | 0.1823 | 0.0587 | 0.335 |
| radar / g_e | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | all lengths | 1664 | 74 | 14 | 36481.2312 | 19602.8173 | 0.861 | 0.7803 | 0.9903 |
| radar / g_e | (iv) no WAA, ITU path | 28 GHz | < 1 km | 429 | 17 | 14 | 71874.1738 | 5331.2735 | 12.4816 | 11.011 | 15.4421 |
| radar / g_e | (iv) no WAA, ITU path | 28 GHz | 1-3 km | 1185 | 45 | 14 | 58252.5669 | 13347.2965 | 3.3644 | 2.9031 | 4.1737 |
| radar / g_e | (iv) no WAA, ITU path | 28 GHz | >= 3 km | 1285 | 51 | 14 | 29520.07 | 12295.6461 | 1.4009 | 1.1375 | 1.8443 |
| radar / g_e | (iv) no WAA, ITU path | 28 GHz | all lengths | 2899 | 113 | 14 | 159646.8108 | 30974.2162 | 4.1542 | 3.6711 | 5.1177 |
| radar / g_e | (iv) no WAA, ITU path | 38 GHz | < 1 km | 497 | 24 | 14 | 61156.6856 | 6123.1359 | 8.9878 | 7.9487 | 10.7436 |
| radar / g_e | (iv) no WAA, ITU path | 38 GHz | 1-3 km | 1073 | 46 | 14 | 39019.0084 | 12507.1166 | 2.1197 | 1.8801 | 2.6013 |
| radar / g_e | (iv) no WAA, ITU path | 38 GHz | >= 3 km | 94 | 4 | 14 | 1913.886 | 972.5647 | 0.9679 | 0.7758 | 1.2705 |
| radar / g_e | (iv) no WAA, ITU path | 38 GHz | all lengths | 1664 | 74 | 14 | 102089.58 | 19602.8173 | 4.2079 | 3.7512 | 5.06 |
| City gauge (total >= 1 mm) | (i) frozen equation | 28 GHz | < 1 km | 125 | 6 | 14 | 4526.8257 | 1878.4 | 1.4099 | 1.1609 | 1.7075 |
| City gauge (total >= 1 mm) | (i) frozen equation | 28 GHz | 1-3 km | 182 | 8 | 14 | 3857.3501 | 1959.0 | 0.969 | 0.8284 | 1.1791 |
| City gauge (total >= 1 mm) | (i) frozen equation | 28 GHz | >= 3 km | 81 | 4 | 14 | 1225.5928 | 623.1 | 0.9669 | 0.8038 | 1.1811 |
| City gauge (total >= 1 mm) | (i) frozen equation | 28 GHz | all lengths | 388 | 18 | 14 | 9609.7686 | 4460.5 | 1.1544 | 0.9746 | 1.3784 |
| City gauge (total >= 1 mm) | (i) frozen equation | 38 GHz | < 1 km | 218 | 12 | 14 | 6211.0801 | 2993.4 | 1.0749 | 0.8723 | 1.3516 |
| City gauge (total >= 1 mm) | (i) frozen equation | 38 GHz | 1-3 km | 253 | 11 | 14 | 6273.5884 | 3183.3 | 0.9708 | 0.8536 | 1.1245 |
| City gauge (total >= 1 mm) | (i) frozen equation | 38 GHz | >= 3 km | 0 | 0 | 0 |  |  |  |  |  |
| City gauge (total >= 1 mm) | (i) frozen equation | 38 GHz | all lengths | 471 | 23 | 14 | 12484.6685 | 6176.7 | 1.0213 | 0.8712 | 1.2053 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 28 GHz | < 1 km | 125 | 6 | 14 | 3285.3295 | 1878.4 | 0.749 | 0.6078 | 0.9344 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 28 GHz | 1-3 km | 182 | 8 | 14 | 2713.6739 | 1959.0 | 0.3852 | 0.2883 | 0.536 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 28 GHz | >= 3 km | 81 | 4 | 14 | 816.3747 | 623.1 | 0.3102 | 0.1782 | 0.477 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 28 GHz | all lengths | 388 | 18 | 14 | 6815.3781 | 4460.5 | 0.5279 | 0.4132 | 0.6798 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 38 GHz | < 1 km | 218 | 12 | 14 | 4600.4468 | 2993.4 | 0.5369 | 0.4146 | 0.7165 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 38 GHz | 1-3 km | 253 | 11 | 14 | 4274.1111 | 3183.3 | 0.3427 | 0.2753 | 0.4468 |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 38 GHz | >= 3 km | 0 | 0 | 0 |  |  |  |  |  |
| City gauge (total >= 1 mm) | (ii) frozen WAA, ITU path | 38 GHz | all lengths | 471 | 23 | 14 | 8874.558 | 6176.7 | 0.4368 | 0.3512 | 0.5538 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | < 1 km | 125 | 6 | 14 | 5155.6268 | 1878.4 | 1.7447 | 1.5336 | 1.9617 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | 1-3 km | 182 | 8 | 14 | 3354.0512 | 1959.0 | 0.7121 | 0.6111 | 0.8637 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | >= 3 km | 81 | 4 | 14 | 868.1143 | 623.1 | 0.3932 | 0.2689 | 0.5517 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 28 GHz | all lengths | 388 | 18 | 14 | 9377.7923 | 4460.5 | 1.1024 | 0.9413 | 1.2857 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | < 1 km | 218 | 12 | 14 | 8311.0047 | 2993.4 | 1.7764 | 1.5813 | 2.0023 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | 1-3 km | 253 | 11 | 14 | 5412.7675 | 3183.3 | 0.7004 | 0.6295 | 0.7978 |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | >= 3 km | 0 | 0 | 0 |  |  |  |  |  |
| City gauge (total >= 1 mm) | (iii) F held above 3.2 mm/h, frozen k, ITU path | 38 GHz | all lengths | 471 | 23 | 14 | 13723.7722 | 6176.7 | 1.2219 | 1.1274 | 1.3467 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 28 GHz | < 1 km | 125 | 6 | 14 | 17284.2391 | 1878.4 | 8.2016 | 7.3435 | 9.4796 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 28 GHz | 1-3 km | 182 | 8 | 14 | 9685.3453 | 1959.0 | 3.944 | 3.4178 | 4.7414 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 28 GHz | >= 3 km | 81 | 4 | 14 | 1729.069 | 623.1 | 1.7749 | 1.3786 | 2.3059 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 28 GHz | all lengths | 388 | 18 | 14 | 28698.6535 | 4460.5 | 5.434 | 4.7191 | 6.368 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 38 GHz | < 1 km | 218 | 12 | 14 | 27126.3593 | 2993.4 | 8.0621 | 7.3186 | 9.2773 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 38 GHz | 1-3 km | 253 | 11 | 14 | 12211.987 | 3183.3 | 2.8363 | 2.5528 | 3.3194 |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 38 GHz | >= 3 km | 0 | 0 | 0 |  |  |  |  |  |
| City gauge (total >= 1 mm) | (iv) no WAA, ITU path | 38 GHz | all lengths | 471 | 23 | 14 | 39338.3463 | 6176.7 | 5.3688 | 4.8921 | 6.1006 |

### Step 3: code check (reproduction of step 8's stored fits)

| grid point | step 8 estimate | largest relative |dz| | relative |d loss| | pass |
|---|---|---|---|---|
| 1.74 (gauge estimate), f_inc_max 3 | gauge | 0.0 | 0.0 | True |
| 10.92 (radar estimate), f_inc_max 3 | radar | 0.0 | 0.0 | True |

### Step 3: every fit

| quantity | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| 1/k_wet label (min) | 1.74 (gauge estimate) | 5 | 10.92 (radar estimate) | 1.74 (gauge estimate) | 5 | 10.92 (radar estimate) |
| 1/k_wet exact (min) | 1.74216 | 5.0 | 10.92299 | 1.74216 | 5.0 | 10.92299 |
| f_inc_max_db | 3.0 | 3.0 | 3.0 | 6.0 | 6.0 | 6.0 |
| mean Huber loss (dB^2) | 0.10322 | 0.10134 | 0.10068 | 0.10326 | 0.10144 | 0.10066 |
| RMS form sqrt(2 loss) (dB) | 0.45437 | 0.45021 | 0.44873 | 0.45444 | 0.45043 | 0.44869 |
| converged | False | True | True | True | False | True |
| iterations | 261 | 225 | 146 | 224 | 300 | 182 |
| c0 | -18.13226 | -21.41213 | -20.4854 | -16.63469 | -17.79342 | -20.16734 |
| c1 | -0.004 | -0.00295 | -0.00384 | -0.00527 | -0.00541 | -0.0038 |
| c2 | -0.00061 | -0.00037 | -0.0004 | -0.0008 | -0.00069 | -0.0004 |
| 1/k_inf (min) | 6.59513 | 7.97608 | 9.6919 | 6.58682 | 7.84 | 9.39116 |
| W_half (dB) | 0.30451 | 0.27215 | 0.27159 | 0.3154 | 0.29337 | 0.27632 |
| fit minutes | 1.08058 | 0.85797 | 0.65458 | 0.81994 | 1.07523 | 0.71513 |
| F 28 GHz @5 (dB) | 2.37271 | 2.65515 | 2.63904 | 2.33158 | 2.63093 | 2.6149 |
| F 28 GHz @10 (dB) | 3.07207 | 2.75733 | 2.94322 | 3.1027 | 2.69164 | 2.83271 |
| F 28 GHz @20 (dB) | 5.84642 | 5.75733 | 5.94322 | 5.78016 | 5.82354 | 7.55633 |
| P 28 GHz @2 (dB/km) | 0.13547 | 0.2114 | 0.24265 | 0.16612 | 0.12548 | 0.25255 |
| P 28 GHz @5 (dB/km) | 0.50057 | 0.45922 | 0.564 | 0.47524 | 0.60049 | 0.54842 |
| P 28 GHz @10 (dB/km) | 0.80432 | 0.93497 | 0.94127 | 0.81195 | 0.80281 | 0.93328 |
| P 28 GHz @20 (dB/km) | 1.11835 | 1.38466 | 1.7209 | 1.15776 | 1.62878 | 1.61061 |
| F 38 GHz @5 (dB) | 2.53491 | 2.90132 | 3.21508 | 2.47065 | 2.89827 | 3.21442 |
| F 38 GHz @10 (dB) | 3.4741 | 3.32169 | 4.28249 | 3.257 | 3.33883 | 4.21436 |
| F 38 GHz @20 (dB) | 6.43603 | 6.32169 | 7.28249 | 6.63581 | 7.4238 | 9.07996 |
| P 38 GHz @2 (dB/km) | 0.33231 | 0.37162 | 0.45753 | 0.42236 | 0.43024 | 0.49787 |
| P 38 GHz @5 (dB/km) | 0.99906 | 0.97113 | 0.95976 | 0.94448 | 0.92845 | 0.94952 |
| P 38 GHz @10 (dB/km) | 1.47659 | 1.72513 | 1.33674 | 1.53426 | 1.62804 | 1.26866 |
| P 38 GHz @20 (dB/km) | 2.16967 | 2.81612 | 2.65456 | 2.19823 | 2.16618 | 2.50318 |

### Step 3: increments that end on their bound (within 1e-6)

| 1/k_wet label (min) | f_inc_max_db | curve | band | increment | value | bound | upper bound |
|---|---|---|---|---|---|---|---|
| 10.92 (radar estimate) | 3.0 | F | 28 GHz | to knot 20 mm/h | 3.0 | upper | 3.0 |
| 10.92 (radar estimate) | 3.0 | F | 38 GHz | to knot 20 mm/h | 3.0 | upper | 3.0 |
| 5 | 3.0 | F | 28 GHz | to knot 20 mm/h | 3.0 | upper | 3.0 |
| 5 | 3.0 | F | 38 GHz | to knot 20 mm/h | 2.999999892704247 | upper | 3.0 |

### First run's diagnostic (before the fix; S_A 12x too large)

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
| gate_diagnostic | replicate 0, four cases | 0.54 | 2026-12-14 13:41 |
| rain_totals | forward check | 0.39 | 2026-12-14 14:09 |
| rain_totals | inversion | 15.28 | 2026-12-14 14:24 |
| kwet_grid | six fits | 5.3 | 2026-12-14 14:29 |
| storm_totals | code check | 0.0 | 2026-12-14 14:30 |
| storm_totals | 1a fake gate | 1.03 | 2026-12-14 14:31 |
| storm_totals | 1b-1d data | 2.79 | 2026-12-14 14:33 |
| rain_totals | (v) forward check | 0.7 | 2026-12-14 18:51 |
| rain_totals | (v) inversion | 3.36 | 2026-12-14 18:55 |

Figure: `research/waa_ksurface/outputs/split_check/figures/storm_totals_gamma.png`.

Logs: `research/waa_ksurface/outputs/split_check/reports/*_terminal.log`.

## Step 2 addition: variant (v), the frozen WAA with the path gamma_band × ITU

Rule: `docs/waa_ksurface/decisions.md`, "Pinned path (v2) dropped; split check Step 2 variant (v)" (74002ba, before the run; the code-check fix c2caf24). (v) = the frozen WAA (as (ii)) with the path gamma · L · a · R^b, gamma = 0.833 (28 GHz) and 0.901 (38 GHz). Same inversion code, bins and draws (seed 4800) as Step 2; (i)-(iv) read from the Step 2 cache. TRAIN only.

**Reading: "the storm-total path does not close the long-link rain bias"** (28 GHz, >= 3 km, radar / g_e: (v) +0.324, 90 % interval +0.209 to +0.487, 51 links, n = 1285 link-events). The 38 GHz >= 3 km row (4 links) and the gauge rows are information only.

Σ retrieved / Σ reference − 1 (90 % event-bootstrap interval, n = link-events):

| reference | band | length class | (i) frozen equation | (ii) frozen WAA, ITU path | (v) frozen WAA, gamma x ITU path |
|---|---|---|---|---|---|
| radar / g_e | 28 GHz | < 1 km | +1.70 (+1.41 to +2.03) n=429 | +0.96 (+0.80 to +1.19) n=429 | +1.16 (+0.98 to +1.41) n=429 |
| radar / g_e | 28 GHz | 1-3 km | +0.96 (+0.79 to +1.19) n=1185 | +0.35 (+0.25 to +0.52) n=1185 | +0.52 (+0.40 to +0.70) n=1185 |
| radar / g_e | 28 GHz | >= 3 km | +0.76 (+0.61 to +0.96) n=1285 | +0.15 (+0.05 to +0.30) n=1285 | +0.32 (+0.21 to +0.49) n=1285 |
| radar / g_e | 28 GHz | all lengths | +1.01 (+0.83 to +1.23) n=2899 | +0.38 (+0.27 to +0.54) n=2899 | +0.55 (+0.43 to +0.73) n=2899 |
| radar / g_e | 38 GHz | < 1 km | +1.11 (+0.89 to +1.38) n=497 | +0.56 (+0.43 to +0.74) n=497 | +0.66 (+0.51 to +0.85) n=497 |
| radar / g_e | 38 GHz | 1-3 km | +0.81 (+0.69 to +0.98) n=1073 | +0.21 (+0.14 to +0.33) n=1073 | +0.31 (+0.23 to +0.43) n=1073 |
| radar / g_e | 38 GHz | >= 3 km | +0.73 (+0.55 to +0.95) n=94 | +0.07 (-0.04 to +0.22) n=94 | +0.17 (+0.05 to +0.33) n=94 |
| radar / g_e | 38 GHz | all lengths | +0.90 (+0.76 to +1.09) n=1664 | +0.31 (+0.23 to +0.45) n=1664 | +0.41 (+0.32 to +0.55) n=1664 |
| City gauge (total >= 1 mm) | 28 GHz | < 1 km | +1.41 (+1.16 to +1.71) n=125 | +0.75 (+0.61 to +0.93) n=125 | +0.93 (+0.77 to +1.14) n=125 |
| City gauge (total >= 1 mm) | 28 GHz | 1-3 km | +0.97 (+0.83 to +1.18) n=182 | +0.39 (+0.29 to +0.54) n=182 | +0.55 (+0.45 to +0.72) n=182 |
| City gauge (total >= 1 mm) | 28 GHz | >= 3 km | +0.97 (+0.80 to +1.18) n=81 | +0.31 (+0.18 to +0.48) n=81 | +0.50 (+0.35 to +0.68) n=81 |
| City gauge (total >= 1 mm) | 28 GHz | all lengths | +1.15 (+0.97 to +1.38) n=388 | +0.53 (+0.41 to +0.68) n=388 | +0.70 (+0.58 to +0.88) n=388 |
| City gauge (total >= 1 mm) | 38 GHz | < 1 km | +1.07 (+0.87 to +1.35) n=218 | +0.54 (+0.41 to +0.72) n=218 | +0.63 (+0.49 to +0.83) n=218 |
| City gauge (total >= 1 mm) | 38 GHz | 1-3 km | +0.97 (+0.85 to +1.12) n=253 | +0.34 (+0.28 to +0.45) n=253 | +0.44 (+0.37 to +0.56) n=253 |
| City gauge (total >= 1 mm) | 38 GHz | >= 3 km |  |  |  |
| City gauge (total >= 1 mm) | 38 GHz | all lengths | +1.02 (+0.87 to +1.21) n=471 | +0.44 (+0.35 to +0.55) n=471 | +0.53 (+0.44 to +0.66) n=471 |

Forward code check (5 min, all 4 563 link-events, all five variants):

| variant | largest |own step - official| (dB, 5 min) | pass |
|---|---|---|
| (i) frozen equation | 4.440892098500626e-16 | True |
| (ii) frozen WAA, ITU path | 1.4210854715202004e-14 | True |
| (iii) F held above 3.2 mm/h, frozen k, ITU path | 7.105427357601002e-15 | True |
| (iv) no WAA, ITU path | 7.105427357601002e-15 | True |
| (v) frozen WAA, gamma x ITU path | 2.1316282072803006e-14 | True |

Code check: the (i)-(iv) rows recomputed by the extended table code equal the committed `research/waa_ksurface/outputs/split_check/tables/rain_totals.csv` (labels as plain text, numbers to 1e-9): pass (the run stops otherwise; see the log).

- (v): 26 minutes clipped at 200 mm/h; every scored bin retrieved by all five variants (1 354 791 of 1 354 791).
- **What did not go as written.** The first run (18:50-18:55; forward check and inversion) stopped at the code check (exit 3): a defect in the check itself (pandas 3.1 StringDtype labels compared with `DataFrame.equals` against an object copy). Every label and number of the (i)-(iv) rows was identical. The fix (labels compared as plain text, numbers to 1e-9) was approved by the user and logged before the rerun (c2caf24); the rerun is the table step only, from the saved retrievals (`--add-v --table`, 18:57): code check pass, and `rain_totals_v.csv` identical to the first run's. The report section's own code (committed in 86cba03 with broken string literals, never run) was repaired before this report was written.

Full table (all five variants): `research/waa_ksurface/outputs/split_check/tables/rain_totals_v.csv`.

