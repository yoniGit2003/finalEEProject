# P heavy, Step 2 rerun: bins chosen by the candidate (ii) label

Rules: `docs/waa_ksurface/decisions.md`, "P heavy (ii)" (logged 2026-11-26 before the code). 20 replicates, 12.3 min. Fake data only, 28 GHz; VAL and TEST not opened.

Reproduction check (own label vs the committed first run, rule selections): **OK** (largest difference of the median error 0.0e+00).

## Median error at L >= 3 km per label and F shift; share of the bias removed by (ii) = (own - ii) / (own - true)

Labels: own = link's own radar (first run); ii = area-mean radar Z, class + R2 steadiness (gating); true = link's own true rain, class + R2 steadiness (reference); *_nost = without steadiness (information).

| cls | rain | shift_db | own | ii | true | ii_nost | true_nost | share_removed |
|---|---|---|---|---|---|---|---|---|
| 0 | 1-2 | -0.5 | +51.0% | +57.1% | +66.4% | +14.4% | +53.5% | 40% |
| 0 | 1-2 | 0.0 | +20.8% | +23.7% | +21.0% | -11.7% | +26.6% | 1660% |
| 0 | 1-2 | 0.5 | -8.0% | -6.6% | -23.0% | -36.1% | +0.2% | -10% |
| 1 | 2-5 | -0.5 | +32.9% | +30.7% | +44.4% | +7.5% | +42.8% | -19% |
| 1 | 2-5 | 0.0 | +13.8% | +4.8% | +15.2% | -13.1% | +22.4% | -644% |
| 1 | 2-5 | 0.5 | -5.0% | -20.8% | -13.9% | -33.1% | +2.5% | 177% |
| 2 | 5-10 | -0.5 | +5.7% | -13.1% | +48.2% | -27.4% | +34.3% | -44% |
| 2 | 5-10 | 0.0 | -5.2% | -28.3% | +30.8% | -40.3% | +21.4% | -64% |
| 2 | 5-10 | 0.5 | -15.7% | -43.5% | +13.4% | -52.4% | +8.9% | -96% |
| 3 | 10-20 | -0.5 | -11.1% |  |  |  | +20.8% |  |
| 3 | 10-20 | 0.0 | -17.1% |  |  |  | +14.4% |  |
| 3 | 10-20 | 0.5 | -23.0% |  |  |  | +7.9% |  |
| 4 | >=20 | -0.5 | -18.6% |  |  |  | +17.4% |  |
| 4 | >=20 | 0.0 | -21.7% |  |  |  | +14.4% |  |
| 4 | >=20 | 0.5 | -25.0% |  |  |  | +11.3% |  |

## Chosen L_min per label and class (the 20 % rule at both shifts)

| label | rain | chosen_lmin_km | passes | detail |
|---|---|---|---|---|
| own | 1-2 |  | False | 3 km: -0.5 -> +51.0%, +0.5 -> -8.0%; 4 km: -0.5 -> +43.7%, +0.5 -> -6.1%; 5 km: ; 6 km:  |
| own | 2-5 |  | False | 3 km: -0.5 -> +32.9%, +0.5 -> -5.0%; 4 km: -0.5 -> +28.1%, +0.5 -> -3.7%; 5 km: ; 6 km:  |
| own | 5-10 | 3.0 | True | 3 km: -0.5 -> +5.7%, +0.5 -> -15.7% ok; 4 km: -0.5 -> +1.5%, +0.5 -> -16.6% ok; 5 km: ; 6 km:  |
| own | 10-20 |  | False | 3 km: -0.5 -> -11.1%, +0.5 -> -23.0%; 4 km: -0.5 -> -14.2%, +0.5 -> -24.3%; 5 km: ; 6 km:  |
| own | >=20 |  | False | 3 km: -0.5 -> -18.6%, +0.5 -> -25.0%; 4 km: -0.5 -> -20.4%, +0.5 -> -25.8%; 5 km: ; 6 km:  |
| ii | 1-2 |  | False | 3 km: -0.5 -> +57.1%, +0.5 -> -6.6%; 4 km: -0.5 -> +49.8%, +0.5 -> -6.5%; 5 km: ; 6 km:  |
| ii | 2-5 |  | False | 3 km: -0.5 -> +30.7%, +0.5 -> -20.8%; 4 km: -0.5 -> +26.4%, +0.5 -> -20.2%; 5 km: ; 6 km:  |
| ii | 5-10 |  | False | 3 km: -0.5 -> -13.1%, +0.5 -> -43.5%; 4 km: -0.5 -> -9.1%, +0.5 -> -37.2%; 5 km: ; 6 km:  |
| ii | 10-20 |  | False | 3 km: ; 4 km: ; 5 km: ; 6 km:  |
| ii | >=20 |  | False | 3 km: ; 4 km: ; 5 km: ; 6 km:  |
| true | 1-2 |  | False | 3 km: -0.5 -> +66.4%, +0.5 -> -23.0%; 4 km: -0.5 -> +58.2%, +0.5 -> -16.3%; 5 km: ; 6 km:  |
| true | 2-5 |  | False | 3 km: -0.5 -> +44.4%, +0.5 -> -13.9%; 4 km: -0.5 -> +38.2%, +0.5 -> -12.3%; 5 km: ; 6 km:  |
| true | 5-10 |  | False | 3 km: -0.5 -> +48.2%, +0.5 -> +13.4%; 4 km: -0.5 -> +42.3%, +0.5 -> +13.2%; 5 km: ; 6 km:  |
| true | 10-20 |  | False | 3 km: ; 4 km: ; 5 km: ; 6 km:  |
| true | >=20 |  | False | 3 km: ; 4 km: ; 5 km: ; 6 km:  |
| ii_nost | 1-2 |  | False | 3 km: -0.5 -> +14.4%, +0.5 -> -36.1%; 4 km: -0.5 -> +14.8%, +0.5 -> -29.8%; 5 km: ; 6 km:  |
| ii_nost | 2-5 |  | False | 3 km: -0.5 -> +7.5%, +0.5 -> -33.1%; 4 km: -0.5 -> +6.8%, +0.5 -> -28.9%; 5 km: ; 6 km:  |
| ii_nost | 5-10 |  | False | 3 km: -0.5 -> -27.4%, +0.5 -> -52.4%; 4 km: -0.5 -> -24.4%, +0.5 -> -46.0%; 5 km: ; 6 km:  |
| ii_nost | 10-20 |  | False | 3 km: ; 4 km: ; 5 km: ; 6 km:  |
| ii_nost | >=20 |  | False | 3 km: ; 4 km: ; 5 km: ; 6 km:  |
| true_nost | 1-2 |  | False | 3 km: -0.5 -> +53.5%, +0.5 -> +0.2%; 4 km: -0.5 -> +45.3%, +0.5 -> +1.1%; 5 km: ; 6 km:  |
| true_nost | 2-5 |  | False | 3 km: -0.5 -> +42.8%, +0.5 -> +2.5%; 4 km: -0.5 -> +38.9%, +0.5 -> +4.1%; 5 km: ; 6 km:  |
| true_nost | 5-10 |  | False | 3 km: -0.5 -> +34.3%, +0.5 -> +8.9%; 4 km: -0.5 -> +27.6%, +0.5 -> +7.1%; 5 km: ; 6 km:  |
| true_nost | 10-20 | 4.0 | True | 3 km: -0.5 -> +20.8%, +0.5 -> +7.9%; 4 km: -0.5 -> +19.2%, +0.5 -> +8.3% ok; 5 km: ; 6 km:  |
| true_nost | >=20 | 3.0 | True | 3 km: -0.5 -> +17.4%, +0.5 -> +11.3% ok; 4 km: -0.5 -> +21.2%, +0.5 -> +15.1%; 5 km: ; 6 km:  |

**Gate (5-10 and 10-20 mm/h pass with the (ii) label): FAIL.**

## Counts and values at L >= 3 km, F 0 (median over replicates)

| label | rain | reps | R_cell | P_true | P_hat | links | events |
|---|---|---|---|---|---|---|---|
| own | 1-2 | 20 | 1.4183 | 0.2376 | 0.2851 | 51.0 | 14.0 |
| own | 2-5 | 20 | 3.0532 | 0.4807 | 0.5427 | 51.0 | 14.0 |
| own | 5-10 | 20 | 6.6511 | 0.9832 | 0.9354 | 51.0 | 13.0 |
| own | 10-20 | 20 | 12.8272 | 1.7979 | 1.4741 | 50.0 | 11.0 |
| own | >=20 | 20 | 25.5109 | 3.3605 | 2.61 | 38.0 | 8.0 |
| ii | 1-2 | 20 | 1.2895 | 0.2177 | 0.2628 | 51.0 | 8.0 |
| ii | 2-5 | 20 | 2.736 | 0.4346 | 0.4437 | 51.0 | 7.0 |
| ii | 5-10 | 2 | 5.2411 | 0.7898 | 0.5673 | 49.5 | 6.0 |
| true | 1-2 | 20 | 1.31 | 0.2209 | 0.2699 | 49.0 | 9.0 |
| true | 2-5 | 20 | 2.7423 | 0.4356 | 0.4997 | 51.0 | 9.0 |
| true | 5-10 | 20 | 4.8625 | 0.7373 | 0.9641 | 45.0 | 7.0 |
| ii_nost | 1-2 | 20 | 1.2303 | 0.2085 | 0.1815 | 51.0 | 11.0 |
| ii_nost | 2-5 | 20 | 2.5486 | 0.4072 | 0.3505 | 51.0 | 9.0 |
| ii_nost | 5-10 | 13 | 4.8109 | 0.7301 | 0.4604 | 51.0 | 6.0 |
| true_nost | 1-2 | 20 | 1.1561 | 0.1969 | 0.2498 | 51.0 | 14.0 |
| true_nost | 2-5 | 20 | 2.5466 | 0.4069 | 0.493 | 51.0 | 14.0 |
| true_nost | 5-10 | 20 | 5.1846 | 0.782 | 0.9431 | 51.0 | 13.0 |
| true_nost | 10-20 | 20 | 10.7955 | 1.5344 | 1.7686 | 49.0 | 12.0 |
| true_nost | >=20 | 20 | 23.2863 | 3.1097 | 3.523 | 29.0 | 8.0 |

Tables: `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_ii_runs.csv`, `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_ii_summary.csv`, `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_ii_choice.csv`, `research/waa_ksurface/outputs/p_heavy/tables/fake_recovery_ii_compare.csv`.