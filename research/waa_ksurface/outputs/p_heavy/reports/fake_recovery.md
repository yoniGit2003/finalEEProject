# P heavy, Step 2: fake recovery of a known P

Rules: `docs/waa_ksurface/decisions.md`, "P heavy", Step 2 (logged 2026-11-26 before the code). 20 replicates, run time 4.1 min (16:02-16:06, see the terminal log; tables, figure and report rebuilt with --report after a matplotlib DLL crash of the plain shell, fixed by the activated env PATH). Fake data only; VAL and TEST not opened. Judged band: 28 GHz.

## Rule: median relative error per class, links of L >= L_min, both F shifts

| rain | selection | err at F -0.5 dB | err at F +0.0 dB | err at F +0.5 dB |
|---|---|---|---|---|
| 1-2 | L>=3 | +51.0% | +20.8% | -8.0% |
| 1-2 | L>=4 | +43.7% | +18.5% | -6.1% |
| 2-5 | L>=3 | +32.9% | +13.8% | -5.0% |
| 2-5 | L>=4 | +28.1% | +12.2% | -3.7% |
| 5-10 | L>=3 | +5.7% | -5.2% | -15.7% |
| 5-10 | L>=4 | +1.5% | -7.7% | -16.6% |
| 10-20 | L>=3 | -11.1% | -17.1% | -23.0% |
| 10-20 | L>=4 | -14.2% | -19.3% | -24.3% |
| >=20 | L>=3 | -18.6% | -21.7% | -25.0% |
| >=20 | L>=4 | -20.4% | -23.3% | -25.8% |

## Chosen L_min per class (the rule) and the heavy-only reading

| cls | rain | heavy | chosen_lmin_km | passes | detail |
|---|---|---|---|---|---|
| 0 | 1-2 | False |  | False | 3 km: -0.5 -> +51.0%, +0.5 -> -8.0%; 4 km: -0.5 -> +43.7%, +0.5 -> -6.1%; 5 km: ; 6 km:  |
| 1 | 2-5 | False |  | False | 3 km: -0.5 -> +32.9%, +0.5 -> -5.0%; 4 km: -0.5 -> +28.1%, +0.5 -> -3.7%; 5 km: ; 6 km:  |
| 2 | 5-10 | True | 3.0 | True | 3 km: -0.5 -> +5.7%, +0.5 -> -15.7% ok; 4 km: -0.5 -> +1.5%, +0.5 -> -16.6% ok; 5 km: ; 6 km:  |
| 3 | 10-20 | True |  | False | 3 km: -0.5 -> -11.1%, +0.5 -> -23.0%; 4 km: -0.5 -> -14.2%, +0.5 -> -24.3%; 5 km: ; 6 km:  |
| 4 | >=20 | True |  | False | 3 km: -0.5 -> -18.6%, +0.5 -> -25.0%; 4 km: -0.5 -> -20.4%, +0.5 -> -25.8%; 5 km: ; 6 km:  |

**Rule (every usable class): FAIL.** Non-gating heavy-only reading (classes from 5 mm/h): fails.

## No shift (information): L >= 3 km

| rain | R_cell | P_true | P_hat | err_med | err_lo | err_hi | links | events |
|---|---|---|---|---|---|---|---|---|
| 1-2 | 1.4183 | 0.2376 | 0.2851 | 0.2083 | -0.2277 | 0.5056 | 51.0 | 14.0 |
| 2-5 | 3.0532 | 0.4807 | 0.5427 | 0.1382 | -0.2583 | 0.4013 | 51.0 | 14.0 |
| 5-10 | 6.6511 | 0.9832 | 0.9354 | -0.0521 | -0.3048 | 0.2129 | 51.0 | 13.0 |
| 10-20 | 12.8272 | 1.7979 | 1.4741 | -0.1709 | -0.4311 | 0.0398 | 50.0 | 11.0 |
| >=20 | 25.5109 | 3.3605 | 2.61 | -0.217 | -0.5119 | 0.0227 | 38.0 | 8.0 |

## Code check (added after the smoke run, disclosed; not part of the rule): replicate 0, the estimator sees the TRUE rain, L >= 3 km

| shift_db | rain | R_cell | P_true | P_hat | err_rel | links | events |
|---|---|---|---|---|---|---|---|
| -0.5 | 1-2 | 1.4263 | 0.2389 | 0.2934 | 0.2282 | 51 | 14 |
| -0.5 | 2-5 | 3.1711 | 0.4978 | 0.5536 | 0.1122 | 51 | 14 |
| -0.5 | 5-10 | 6.4679 | 0.9583 | 1.0091 | 0.053 | 51 | 13 |
| -0.5 | 10-20 | 12.5745 | 1.7653 | 1.8365 | 0.0403 | 49 | 12 |
| -0.5 | >=20 | 25.7858 | 3.4153 | 3.5561 | 0.0412 | 29 | 8 |
| 0.0 | 1-2 | 1.4263 | 0.2389 | 0.2181 | -0.0868 | 51 | 14 |
| 0.0 | 2-5 | 3.1711 | 0.4978 | 0.4587 | -0.0785 | 51 | 14 |
| 0.0 | 5-10 | 6.4679 | 0.9583 | 0.9018 | -0.0589 | 51 | 13 |
| 0.0 | 10-20 | 12.5745 | 1.7653 | 1.736 | -0.0166 | 49 | 12 |
| 0.0 | >=20 | 25.7858 | 3.4153 | 3.4503 | 0.0102 | 29 | 8 |
| 0.5 | 1-2 | 1.4263 | 0.2389 | 0.1481 | -0.3801 | 51 | 14 |
| 0.5 | 2-5 | 3.1711 | 0.4978 | 0.3669 | -0.2629 | 51 | 14 |
| 0.5 | 5-10 | 6.4679 | 0.9583 | 0.7973 | -0.168 | 51 | 13 |
| 0.5 | 10-20 | 12.5745 | 1.7653 | 1.6337 | -0.0745 | 49 | 12 |
| 0.5 | >=20 | 25.7858 | 3.4153 | 3.3531 | -0.0182 | 29 | 8 |

## Error against link length (information): each length bin alone, and L_min = 1, 2 km

| rain | L>=1 -0.5 | L>=2 -0.5 | 1-2 km -0.5 | 2-3 km -0.5 | 3-4 km -0.5 | 4-6 km -0.5 | L>=1 +0.5 | L>=2 +0.5 | 1-2 km +0.5 | 2-3 km +0.5 | 3-4 km +0.5 | 4-6 km +0.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1-2 | +71% | +56% | +137% | +73% | +69% | +45% | -17% | -11% | -39% | -18% | -2% | -6% |
| 2-5 | +45% | +36% | +86% | +53% | +45% | +29% | -12% | -7% | -22% | -6% | +0% | -4% |
| 5-10 | +14% | +9% | +33% | +14% | +12% | +2% | -20% | -16% | -27% | -19% | -13% | -17% |
| 10-20 | -10% | -13% | +0% | -12% | -5% | -13% | -29% | -26% | -32% | -30% | -19% | -24% |
| >=20 | -19% | -19% | -23% | -23% | -16% | -22% | -30% | -26% | -38% | -32% | -22% | -28% |

Figure: `research/waa_ksurface/outputs/p_heavy/figures/fake_recovery_error_vs_length.png`. Tables: `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_runs.csv`, `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_summary.csv`, `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_choice.csv`.