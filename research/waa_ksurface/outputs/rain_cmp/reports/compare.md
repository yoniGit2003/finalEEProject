# Rain comparison: every frozen model inverted to rain, against the City gauges

**Disclosure.** VAL has been read by this branch (Block B, twice: Deviation 16) and TEST twice (Part 1's S8, then this branch's final TEST read). This comparison reads both again, after the attenuation verdicts are known. **It is therefore not a blind test.** It is protected only by: frozen models, no refitting, and the rules written and committed before any VAL or TEST data was loaded (commit ce9eff8, "rain_cmp: rules frozen").

Written by `research/waa_ksurface/rain_cmp/compare.py` under the rules of `docs/waa_ksurface/decisions.md` ("Rain comparison on OpenMRG"). Nothing refitted; the frozen hashes of `t_test_freeze.json` were checked before the data was read. Inversion: per minute, the smallest R in [0, R_hi] whose forward step reaches the measured 1 min A - c (the 5 min value where a minute is missing), W carried as in the forward model. Reference: the nearest City gauge within 1 km of the path, 1 min summed to 5 min. Paired event bootstrap, 1000 draws, seed 4700, 90 % = 5-95 %. Readings: lower is better; "tie" unless the interval of (X - ours) excludes zero. Run time 8.4 min.

## Data

| set | link-events built (all bands, all links) | links | link-events | events | 28 / 38 GHz | scored 5 min bins | M1 windows | M2 link-events (gauge >= 1 mm) | minutes: 1 min A - c / from the 5 min bin / total |
|---|---|---|---|---|---|---|---|---|---|
| VAL | 3250 | 41 | 624 | 14 | 313 / 311 | 86904 | 1117 | 311 | 434494 / 40 / 435745 |
| TEST | 3355 | 41 | 643 | 15 | 312 / 331 | 104835 | 1136 | 309 | 536617 / 243 / 539000 |

| set | model | minutes with gauge rain above R_hi | R_hi (mm/h) |
|---|---|---|---|
| VAL | ours | 0 | 200.0 |
| VAL | Schleiss b | 0 | 200.0 |
| VAL | Pastorek b | 0 | 200.0 |
| VAL | Part 1 equation (retrieves at most 40 mm/h) | 40 | 40.0 |
| VAL | no WAA | 0 | 200.0 |
| VAL | no memory | 0 | 200.0 |
| TEST | ours | 0 | 200.0 |
| TEST | Schleiss b | 0 | 200.0 |
| TEST | Pastorek b | 0 | 200.0 |
| TEST | Part 1 equation (retrieves at most 40 mm/h) | 94 | 40.0 |
| TEST | no WAA | 0 | 200.0 |
| TEST | no memory | 0 | 200.0 |

## VAL

### M1 false rain after rain (the main metric)

| model | windows | events | false rain per window (mm) [90 %] | share of bins > 0.1 mm/h [90 %] | reading (mm) | reading (share) |
|---|---|---|---|---|---|---|
| ours | 1117 | 12 | 0.137 [0.104, 0.174] | 0.204 [0.131, 0.278] | - | - |
| Schleiss b | 1117 | 12 | 0.196 [0.161, 0.247] | 0.178 [0.154, 0.206] | ours better than Schleiss b | tie |
| Pastorek b | 1117 | 12 | 0.131 [0.096, 0.173] | 0.251 [0.184, 0.324] | tie | ours better than Pastorek b |
| Part 1 equation (retrieves at most 40 mm/h) | 1117 | 12 | 0.100 [0.071, 0.138] | 0.175 [0.115, 0.242] | Part 1 equation (retrieves at most 40 mm/h) better than ours | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| no WAA | 1117 | 12 | 1.023 [0.821, 1.263] | 0.600 [0.519, 0.682] | ours better than no WAA | ours better than no WAA |
| no memory | 1117 | 12 | 0.149 [0.113, 0.194] | 0.259 [0.184, 0.341] | ours better than no memory | ours better than no memory |
| radar (raw, context) | 1117 | 12 | 0.132 [0.078, 0.188] | 0.163 [0.116, 0.206] | context, no reading | context, no reading |

### M2 event totals

| model | link-events | pooled relative bias [90 %] | median |relative bias| [90 %] | reading (median |bias|) |
|---|---|---|---|---|
| ours | 311 | 1.408 [1.195, 1.736] | 1.385 [1.126, 1.657] | - |
| Schleiss b | 311 | 2.060 [1.693, 2.653] | 1.773 [1.461, 2.217] | ours better than Schleiss b |
| Pastorek b | 311 | 0.606 [0.490, 0.719] | 0.576 [0.453, 0.707] | Pastorek b better than ours |
| Part 1 equation (retrieves at most 40 mm/h) | 311 | 0.703 [0.576, 0.858] | 0.702 [0.587, 0.790] | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| no WAA | 311 | 6.241 [5.578, 6.921] | 4.826 [4.296, 5.630] | ours better than no WAA |
| no memory | 311 | 0.942 [0.764, 1.159] | 0.820 [0.693, 1.142] | no memory better than ours |
| radar (raw, context) | 311 | 0.622 [0.241, 0.926] | 0.693 [0.503, 0.964] | context, no reading |

### M3 rain rate by gauge class

| gauge class (mm/h) | model | bins | events | RMSE (mm/h) [90 %] | reading |
|---|---|---|---|---|---|
| 0.1-1 | ours | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | Schleiss b | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | Pastorek b | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | Part 1 equation (retrieves at most 40 mm/h) | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | no WAA | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | no memory | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | radar (raw, context) | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 1-5 | ours | 4953 | 12 | 4.38 [3.33, 5.68] | - |
| 1-5 | Schleiss b | 4953 | 12 | 5.31 [4.14, 6.98] | ours better than Schleiss b |
| 1-5 | Pastorek b | 4953 | 12 | 2.11 [1.82, 2.70] | Pastorek b better than ours |
| 1-5 | Part 1 equation (retrieves at most 40 mm/h) | 4953 | 12 | 2.57 [2.18, 3.23] | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| 1-5 | no WAA | 4953 | 12 | 11.42 [9.64, 14.14] | ours better than no WAA |
| 1-5 | no memory | 4953 | 12 | 3.30 [2.56, 4.54] | no memory better than ours |
| 1-5 | radar (raw, context) | 4953 | 12 | 2.96 [2.33, 3.72] | context, no reading |
| > 5 | ours | 438 | 7 | 22.06 [11.84, 26.56] | - |
| > 5 | Schleiss b | 438 | 7 | 14.06 [9.43, 17.26] | Schleiss b better than ours |
| > 5 | Pastorek b | 438 | 7 | 10.32 [4.63, 12.65] | Pastorek b better than ours |
| > 5 | Part 1 equation (retrieves at most 40 mm/h) | 438 | 7 | 7.55 [5.12, 8.80] | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| > 5 | no WAA | 438 | 7 | 30.64 [22.06, 35.94] | ours better than no WAA |
| > 5 | no memory | 438 | 7 | 21.24 [9.57, 26.05] | tie |
| > 5 | radar (raw, context) | 438 | 7 | 10.16 [7.15, 13.99] | context, no reading |

### M4 dry periods (information only)

| model | dry bins | link-events | retrieved total (mm) | mean per bin (mm) [90 %] |
|---|---|---|---|---|
| ours | 12915 | 450 | 72.34438705396134 | 0.0056 [0.0021, 0.0091] |
| Schleiss b | 12915 | 450 | 125.42545711304294 | 0.0097 [0.0038, 0.0164] |
| Pastorek b | 12915 | 450 | 50.47565026582289 | 0.0039 [0.0017, 0.0063] |
| Part 1 equation (retrieves at most 40 mm/h) | 12915 | 450 | 61.16682446813084 | 0.0047 [0.0022, 0.0077] |
| no WAA | 12915 | 450 | 602.7289750094817 | 0.0467 [0.0296, 0.0630] |
| no memory | 12915 | 450 | 51.642780490429814 | 0.0040 [0.0019, 0.0062] |
| radar (raw, context) | 12915 | 450 | 70.22452463019786 | 0.0054 [0.0028, 0.0094] |

## TEST

### M1 false rain after rain (the main metric)

| model | windows | events | false rain per window (mm) [90 %] | share of bins > 0.1 mm/h [90 %] | reading (mm) | reading (share) |
|---|---|---|---|---|---|---|
| ours | 1136 | 12 | 0.214 [0.160, 0.278] | 0.280 [0.209, 0.342] | - | - |
| Schleiss b | 1136 | 12 | 0.300 [0.214, 0.388] | 0.234 [0.196, 0.269] | ours better than Schleiss b | Schleiss b better than ours |
| Pastorek b | 1136 | 12 | 0.207 [0.151, 0.269] | 0.338 [0.263, 0.402] | tie | ours better than Pastorek b |
| Part 1 equation (retrieves at most 40 mm/h) | 1136 | 12 | 0.156 [0.108, 0.220] | 0.228 [0.165, 0.294] | Part 1 equation (retrieves at most 40 mm/h) better than ours | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| no WAA | 1136 | 12 | 1.351 [1.073, 1.611] | 0.649 [0.580, 0.704] | ours better than no WAA | ours better than no WAA |
| no memory | 1136 | 12 | 0.214 [0.161, 0.271] | 0.339 [0.263, 0.404] | tie | ours better than no memory |
| radar (raw, context) | 1136 | 12 | 0.060 [0.025, 0.093] | 0.119 [0.054, 0.173] | context, no reading | context, no reading |

### M2 event totals

| model | link-events | pooled relative bias [90 %] | median |relative bias| [90 %] | reading (median |bias|) |
|---|---|---|---|---|
| ours | 309 | 1.148 [0.615, 1.620] | 1.133 [0.634, 1.816] | - |
| Schleiss b | 309 | 1.859 [1.091, 2.648] | 1.597 [0.848, 2.510] | ours better than Schleiss b |
| Pastorek b | 309 | 0.821 [0.447, 1.078] | 0.794 [0.513, 1.072] | Pastorek b better than ours |
| Part 1 equation (retrieves at most 40 mm/h) | 309 | 0.792 [0.509, 1.112] | 0.861 [0.581, 1.282] | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| no WAA | 309 | 5.837 [4.966, 7.540] | 4.374 [3.337, 5.474] | ours better than no WAA |
| no memory | 309 | 0.989 [0.459, 1.265] | 0.915 [0.566, 1.441] | no memory better than ours |
| radar (raw, context) | 309 | -0.200 [-0.469, -0.079] | 0.314 [0.151, 0.580] | context, no reading |

### M3 rain rate by gauge class

| gauge class (mm/h) | model | bins | events | RMSE (mm/h) [90 %] | reading |
|---|---|---|---|---|---|
| 0.1-1 | ours | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | Schleiss b | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | Pastorek b | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | Part 1 equation (retrieves at most 40 mm/h) | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | no WAA | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | no memory | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 0.1-1 | radar (raw, context) | 0 | 0 | nan [nan, nan] | n/a (no bins) |
| 1-5 | ours | 10944 | 12 | 3.34 [2.20, 4.07] | - |
| 1-5 | Schleiss b | 10944 | 12 | 4.41 [2.70, 5.31] | ours better than Schleiss b |
| 1-5 | Pastorek b | 10944 | 12 | 2.12 [1.45, 2.51] | Pastorek b better than ours |
| 1-5 | Part 1 equation (retrieves at most 40 mm/h) | 10944 | 12 | 2.23 [1.64, 2.57] | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| 1-5 | no WAA | 10944 | 12 | 12.38 [8.89, 14.47] | ours better than no WAA |
| 1-5 | no memory | 10944 | 12 | 3.19 [1.67, 4.00] | tie |
| 1-5 | radar (raw, context) | 10944 | 12 | 1.58 [1.44, 1.69] | context, no reading |
| > 5 | ours | 762 | 6 | 9.95 [7.80, 15.89] | - |
| > 5 | Schleiss b | 762 | 6 | 8.93 [8.13, 12.67] | tie |
| > 5 | Pastorek b | 762 | 6 | 6.91 [6.02, 9.94] | Pastorek b better than ours |
| > 5 | Part 1 equation (retrieves at most 40 mm/h) | 762 | 6 | 7.16 [6.13, 10.15] | Part 1 equation (retrieves at most 40 mm/h) better than ours |
| > 5 | no WAA | 762 | 6 | 22.42 [19.19, 30.06] | ours better than no WAA |
| > 5 | no memory | 762 | 6 | 10.75 [9.20, 14.51] | tie |
| > 5 | radar (raw, context) | 762 | 6 | 8.24 [7.08, 12.90] | context, no reading |

### M4 dry periods (information only)

| model | dry bins | link-events | retrieved total (mm) | mean per bin (mm) [90 %] |
|---|---|---|---|---|
| ours | 19521 | 416 | 137.23766955762116 | 0.0070 [0.0027, 0.0117] |
| Schleiss b | 19521 | 416 | 215.2161603344417 | 0.0110 [0.0050, 0.0175] |
| Pastorek b | 19521 | 416 | 88.92160347992046 | 0.0046 [0.0020, 0.0074] |
| Part 1 equation (retrieves at most 40 mm/h) | 19521 | 416 | 106.47742484315259 | 0.0055 [0.0026, 0.0084] |
| no WAA | 19521 | 416 | 827.3176422689987 | 0.0424 [0.0296, 0.0554] |
| no memory | 19521 | 416 | 89.37466626979047 | 0.0046 [0.0023, 0.0071] |
| radar (raw, context) | 19521 | 416 | 79.10977420914605 | 0.0041 [0.0029, 0.0064] |

## INFORMATION (no reading, no claim): M2 and M3 without the link-events with any gauge minute above 40 mm/h

Rule change after Step 1, item 3. Left out: VAL 34 link-events, TEST 28 link-events. Same bootstrap draws. The readings come only from the main metrics above.

| model | link-events | pooled relative bias [90 %] | median |relative bias| [90 %] | set |
|---|---|---|---|---|
| ours | 277 | 1.424 [1.188, 1.828] | 1.397 [1.136, 1.716] | VAL |
| Schleiss b | 277 | 2.175 [1.754, 2.900] | 1.881 [1.540, 2.380] | VAL |
| Pastorek b | 277 | 0.638 [0.495, 0.787] | 0.603 [0.453, 0.769] | VAL |
| Part 1 equation (retrieves at most 40 mm/h) | 277 | 0.766 [0.642, 0.966] | 0.751 [0.671, 0.855] | VAL |
| no WAA | 277 | 6.444 [5.906, 7.280] | 4.996 [4.334, 6.020] | VAL |
| no memory | 277 | 0.915 [0.751, 1.123] | 0.811 [0.692, 1.154] | VAL |
| radar (raw, context) | 277 | 0.698 [0.393, 0.980] | 0.710 [0.522, 1.028] | VAL |
| ours | 281 | 1.285 [0.615, 1.808] | 1.174 [0.655, 1.893] | TEST |
| Schleiss b | 281 | 2.054 [1.096, 2.954] | 1.615 [0.902, 2.571] | TEST |
| Pastorek b | 281 | 0.928 [0.493, 1.232] | 0.829 [0.513, 1.220] | TEST |
| Part 1 equation (retrieves at most 40 mm/h) | 281 | 0.903 [0.552, 1.306] | 0.922 [0.586, 1.390] | TEST |
| no WAA | 281 | 6.275 [5.153, 8.083] | 4.603 [3.535, 6.003] | TEST |
| no memory | 281 | 1.127 [0.491, 1.478] | 0.942 [0.546, 1.486] | TEST |
| radar (raw, context) | 281 | -0.142 [-0.421, -0.035] | 0.272 [0.145, 0.538] | TEST |

| gauge class (mm/h) | model | bins | events | RMSE (mm/h) [90 %] | set |
|---|---|---|---|---|---|
| 0.1-1 | ours | 0 | 0 | nan [nan, nan] | VAL |
| 0.1-1 | Schleiss b | 0 | 0 | nan [nan, nan] | VAL |
| 0.1-1 | Pastorek b | 0 | 0 | nan [nan, nan] | VAL |
| 0.1-1 | Part 1 equation (retrieves at most 40 mm/h) | 0 | 0 | nan [nan, nan] | VAL |
| 0.1-1 | no WAA | 0 | 0 | nan [nan, nan] | VAL |
| 0.1-1 | no memory | 0 | 0 | nan [nan, nan] | VAL |
| 0.1-1 | radar (raw, context) | 0 | 0 | nan [nan, nan] | VAL |
| 1-5 | ours | 4555 | 12 | 4.53 [3.53, 5.79] | VAL |
| 1-5 | Schleiss b | 4555 | 12 | 5.46 [4.30, 7.04] | VAL |
| 1-5 | Pastorek b | 4555 | 12 | 2.18 [1.88, 2.80] | VAL |
| 1-5 | Part 1 equation (retrieves at most 40 mm/h) | 4555 | 12 | 2.64 [2.25, 3.27] | VAL |
| 1-5 | no WAA | 4555 | 12 | 11.67 [9.88, 14.36] | VAL |
| 1-5 | no memory | 4555 | 12 | 3.40 [2.63, 4.72] | VAL |
| 1-5 | radar (raw, context) | 4555 | 12 | 3.05 [2.41, 3.77] | VAL |
| > 5 | ours | 378 | 7 | 18.50 [10.97, 23.50] | VAL |
| > 5 | Schleiss b | 378 | 7 | 11.92 [9.33, 13.49] | VAL |
| > 5 | Pastorek b | 378 | 7 | 8.55 [4.62, 11.10] | VAL |
| > 5 | Part 1 equation (retrieves at most 40 mm/h) | 378 | 7 | 6.84 [5.11, 7.98] | VAL |
| > 5 | no WAA | 378 | 7 | 28.06 [22.06, 31.84] | VAL |
| > 5 | no memory | 378 | 7 | 17.24 [9.46, 22.16] | VAL |
| > 5 | radar (raw, context) | 378 | 7 | 9.92 [6.60, 14.22] | VAL |
| 0.1-1 | ours | 0 | 0 | nan [nan, nan] | TEST |
| 0.1-1 | Schleiss b | 0 | 0 | nan [nan, nan] | TEST |
| 0.1-1 | Pastorek b | 0 | 0 | nan [nan, nan] | TEST |
| 0.1-1 | Part 1 equation (retrieves at most 40 mm/h) | 0 | 0 | nan [nan, nan] | TEST |
| 0.1-1 | no WAA | 0 | 0 | nan [nan, nan] | TEST |
| 0.1-1 | no memory | 0 | 0 | nan [nan, nan] | TEST |
| 0.1-1 | radar (raw, context) | 0 | 0 | nan [nan, nan] | TEST |
| 1-5 | ours | 10337 | 12 | 3.38 [2.18, 4.12] | TEST |
| 1-5 | Schleiss b | 10337 | 12 | 4.45 [2.62, 5.43] | TEST |
| 1-5 | Pastorek b | 10337 | 12 | 2.13 [1.46, 2.53] | TEST |
| 1-5 | Part 1 equation (retrieves at most 40 mm/h) | 10337 | 12 | 2.25 [1.63, 2.60] | TEST |
| 1-5 | no WAA | 10337 | 12 | 12.42 [8.65, 14.83] | TEST |
| 1-5 | no memory | 10337 | 12 | 3.25 [1.68, 4.10] | TEST |
| 1-5 | radar (raw, context) | 10337 | 12 | 1.57 [1.43, 1.69] | TEST |
| > 5 | ours | 541 | 6 | 8.76 [6.85, 14.11] | TEST |
| > 5 | Schleiss b | 541 | 6 | 7.95 [7.42, 10.70] | TEST |
| > 5 | Pastorek b | 541 | 6 | 4.89 [3.85, 6.96] | TEST |
| > 5 | Part 1 equation (retrieves at most 40 mm/h) | 541 | 6 | 5.07 [4.03, 7.17] | TEST |
| > 5 | no WAA | 541 | 6 | 23.70 [21.49, 28.12] | TEST |
| > 5 | no memory | 541 | 6 | 10.21 [8.79, 12.91] | TEST |
| > 5 | radar (raw, context) | 541 | 6 | 6.32 [5.30, 8.47] | TEST |

## Figures

- `research/waa_ksurface/outputs/rain_cmp/figures/compare_m1_false_rain.png`: M1 per model, VAL and TEST.
- `research/waa_ksurface/outputs/rain_cmp/figures/compare_example_event.png`: TEST example, link 10044, event E20150602_0335, L = 0.49 km, gauge total 26.1 mm (the L < 1 km TEST link-event with the largest gauge total).
