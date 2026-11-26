# P heavy, Step 1: inventory

Rules: `docs/waa_ksurface/decisions.md`, "P heavy", Step 1 (logged 2026-11-26 before the code). Data: the 14 learning TRAIN events, rain = radar / g_e, scored 5 min bins. No fitting; VAL and TEST not opened. 32 GHz is information only (rule A1e).

## 28 GHz: rainy minutes / links / events per rain class (mm/h) and length class (km)

| R (mm/h) | 0-1 | 1-2 | 2-4 | >=4 |
|---|---|---|---|---|
| 1-2 | 28435 / 17 / 14 | 44650 / 25 / 14 | 72135 / 48 / 14 | 26940 / 23 / 14 |
| 2-5 | 28845 / 17 / 14 | 44020 / 25 / 14 | 73625 / 48 / 14 | 26995 / 23 / 14 |
| 5-10 | 13890 / 17 / 12 | 21205 / 25 / 13 | 30570 / 48 / 13 | 10685 / 23 / 12 |
| 10-20 | 2510 / 17 / 9 | 4640 / 25 / 9 | 6825 / 47 / 12 | 1845 / 22 / 10 |
| >=20 | 645 / 17 / 4 | 675 / 24 / 7 | 1050 / 30 / 8 | 275 / 13 / 7 |

## 32 GHz: rainy minutes / links / events per rain class (mm/h) and length class (km)

| R (mm/h) | 0-1 | 1-2 | 2-4 | >=4 |
|---|---|---|---|---|
| 1-2 | 0 / 0 / 0 | 14190 / 8 / 14 | 9480 / 7 / 14 | 3590 / 4 / 14 |
| 2-5 | 0 / 0 / 0 | 12195 / 8 / 14 | 9170 / 7 / 14 | 2395 / 4 / 12 |
| 5-10 | 0 / 0 / 0 | 6370 / 8 / 12 | 4170 / 7 / 12 | 645 / 4 / 8 |
| 10-20 | 0 / 0 / 0 | 1275 / 8 / 9 | 580 / 6 / 8 | 20 / 1 / 1 |
| >=20 | 0 / 0 / 0 | 235 / 8 / 5 | 110 / 4 / 4 | 0 / 0 / 0 |

## 38 GHz: rainy minutes / links / events per rain class (mm/h) and length class (km)

| R (mm/h) | 0-1 | 1-2 | 2-4 | >=4 |
|---|---|---|---|---|
| 1-2 | 34950 / 24 / 14 | 37045 / 25 / 14 | 36055 / 24 / 14 | 1080 / 1 / 14 |
| 2-5 | 33655 / 24 / 14 | 37810 / 25 / 14 | 37095 / 24 / 14 | 910 / 1 / 12 |
| 5-10 | 16415 / 24 / 12 | 15930 / 25 / 13 | 15215 / 24 / 12 | 405 / 1 / 9 |
| 10-20 | 2775 / 24 / 9 | 3785 / 25 / 11 | 3645 / 24 / 10 | 10 / 1 / 2 |
| >=20 | 565 / 24 / 6 | 825 / 24 / 8 | 560 / 21 / 7 | 5 / 1 / 1 |

## Links of >= 3 km (the pass-rule set)

| band | rain | minutes | links | events | usable | heavy |
|---|---|---|---|---|---|---|
| 28 GHz | 1-2 | 70420 | 51 | 14 | True | False |
| 28 GHz | 2-5 | 72420 | 51 | 14 | True | False |
| 28 GHz | 5-10 | 29120 | 51 | 13 | True | True |
| 28 GHz | 10-20 | 5945 | 49 | 12 | True | True |
| 28 GHz | >=20 | 865 | 29 | 8 | True | True |
| 32 GHz | 1-2 | 6345 | 7 | 14 | True | False |
| 32 GHz | 2-5 | 4860 | 7 | 14 | True | False |
| 32 GHz | 5-10 | 1520 | 7 | 11 | True | True |
| 32 GHz | 10-20 | 140 | 3 | 8 | False | True |
| 32 GHz | >=20 | 5 | 1 | 1 | False | True |
| 38 GHz | 1-2 | 5600 | 4 | 14 | False | False |
| 38 GHz | 2-5 | 5690 | 4 | 14 | False | False |
| 38 GHz | 5-10 | 2140 | 4 | 10 | False | True |
| 38 GHz | 10-20 | 565 | 4 | 7 | False | True |
| 38 GHz | >=20 | 85 | 4 | 5 | False | True |

## Frequency mix per length class

| length | kind | links | <15 GHz | 15-25 GHz | 25-30.5 GHz (28) | 30.5-35 GHz (32) | 35-40 GHz (38) | sublinks | f_min | f_median | f_max | share_vertical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0-1 km | release TRAIN links | 52 | 0.0 | 0.0 | 19.0 | 0.0 | 33.0 |  |  |  |  |  |
| 1-2 km | release TRAIN links | 75 | 0.0 | 0.0 | 32.0 | 10.0 | 33.0 |  |  |  |  |  |
| 2-4 km | release TRAIN links | 94 | 0.0 | 0.0 | 55.0 | 10.0 | 29.0 |  |  |  |  |  |
| >=4 km | release TRAIN links | 64 | 7.0 | 19.0 | 29.0 | 6.0 | 3.0 |  |  |  |  |  |
| 0-1 km | learning sub-links 28 GHz | 17 |  |  |  |  |  | 31.0 | 28.178 | 29.1865 | 29.2705 | 1.0 |
| 1-2 km | learning sub-links 28 GHz | 25 |  |  |  |  |  | 49.0 | 28.1785 | 28.2625 | 29.2705 | 1.0 |
| 2-4 km | learning sub-links 28 GHz | 48 |  |  |  |  |  | 93.0 | 28.1785 | 28.2625 | 29.2705 | 0.956989247311828 |
| >=4 km | learning sub-links 28 GHz | 23 |  |  |  |  |  | 39.0 | 28.1785 | 29.1865 | 29.2705 | 1.0 |
| 0-1 km | learning sub-links 38 GHz | 24 |  |  |  |  |  | 36.0 | 37.058 | 38.43 | 38.584 | 1.0 |
| 1-2 km | learning sub-links 38 GHz | 25 |  |  |  |  |  | 41.0 | 37.156 | 37.324 | 38.584 | 1.0 |
| 2-4 km | learning sub-links 38 GHz | 24 |  |  |  |  |  | 45.0 | 37.212 | 38.318 | 38.682 | 1.0 |
| >=4 km | learning sub-links 38 GHz | 1 |  |  |  |  |  | 1.0 | 38.528 | 38.528 | 38.528 | 1.0 |

## Verdict

PASS: usable classes above 3 mm/h: 28 GHz 5-10, 28 GHz 10-20, 28 GHz >=20. Usable classes in all: 28 GHz 1-2, 28 GHz 2-5, 28 GHz 5-10, 28 GHz 10-20, 28 GHz >=20.

Tables: `research/waa_ksurface/outputs/p_heavy/tables/inventory_cells.csv`, `research/waa_ksurface/outputs/p_heavy/tables/inventory_long.csv`, `research/waa_ksurface/outputs/p_heavy/tables/inventory_frequency.csv`.