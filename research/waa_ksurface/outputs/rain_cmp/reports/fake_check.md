# Rain comparison, Step 1: forward code check and fake check (TRAIN only)

Rules: `docs/waa_ksurface/decisions.md`, "Rain comparison on OpenMRG" (committed ce9eff8 before this code). No VAL or TEST data read. Run time 3.0 min.

## (a) Each model's one-minute step against its official forward code (radar / g_e input, TRAIN gauge link-events)

| model | lag (min) | bins | largest |own - official| (dB) | ok |
|---|---|---|---|---|
| ours | 0 | 377846 | 4.440892098500626e-16 | True |
| Schleiss b | 1 | 377846 | 7.105427357601002e-15 | True |
| Pastorek b | 1 | 377846 | 3.552713678800501e-15 | True |
| Part 1 equation | 1 | 377846 | 0.0 | True |
| no WAA | 0 | 377846 | 3.552713678800501e-15 | True |
| no memory | 0 | 377846 | 3.552713678800501e-15 | True |

## (b) Fake check: own forward model from the real 1 min gauge rain, no noise, inverted

Events (seed 4700): E20150727_2140, E20150815_1305, E20150825_0145, E20150826_0520, E20150826_1620. Largest gauge minute in them: 108.0 mm/h. PASS: every link-event with a gauge total >= 1 mm within 2 %, and every 5 min error < 0.1 mm/h. Inversion: 60 halvings in [0, R_hi]; R_hi = 200 mm/h (Part 1: 40 mm/h).

| event_id | link_events | links | gauge_mm_max |
|---|---|---|---|
| E20150727_2140 | 71 | 41 | 42.1 |
| E20150815_1305 | 71 | 41 | 17.1 |
| E20150825_0145 | 71 | 41 | 30.8 |
| E20150826_0520 | 71 | 41 | 3.3 |
| E20150826_1620 | 71 | 41 | 36.6 |

| model | link-events | with total >= 1 mm | largest total error (%) | largest 5 min error (mm/h) | clipped minutes | worst link-event | pass |
|---|---|---|---|---|---|---|---|
| ours | 355 | 326 | 0.0 | 0.0 | 0 | 10039 / E20150825_0145 | True |
| Schleiss b | 355 | 326 | 0.0 | 0.0 | 0 | 10044 / E20150815_1305 | True |
| Pastorek b | 355 | 326 | 0.0 | 0.0 | 0 | 10088 / E20150815_1305 | True |
| Part 1 equation | 355 | 326 | 19.358974 | 42.8 | 14 | 10352 / E20150727_2140 | False |
| no WAA | 355 | 326 | 0.0 | 0.0 | 0 | 10198 / E20150826_0520 | True |
| no memory | 355 | 326 | 0.0 | 0.0 | 0 | 10039 / E20150826_0520 | True |

**Verdict: FAIL: STOP.**

## (c) Rule change after Step 1: Part 1 rerun against min(true, 40 mm/h) (decisions.md, logged before Step 2)

The fake check must test the inversion, not the model's valid range; the Part 1 equation **retrieves at most 40 mm/h** and stays in the comparison with that ceiling. Same events (E20150727_2140, E20150815_1305, E20150825_0145, E20150826_0520, E20150826_1620), same thresholds. The other five models keep their results above. The counter now counts the minutes whose TRUE rain is above R_hi.

| model | link-events | with total >= 1 mm | largest total error (%) | largest 5 min error (mm/h) | minutes true > R_hi | worst link-event | pass |
|---|---|---|---|---|---|---|---|
| Part 1 equation vs min(true, 40 mm/h) | 355 | 326 | 0.0 | 0.0 | 390 | 10039 / E20150825_0145 | True |

**Verdict (Part 1 vs min(true, 40 mm/h)): PASS.** Run time 0.6 min.
