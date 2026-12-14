# WAA k-surface branch: decisions log

One entry per step, written **before** the step runs (what, why, dated pass rule) and completed **after** it (result,
verdict). A choice made after seeing a result is marked **DEVIATION** with its reason. The rules are in `plan.md`.

---

## Step 0: set up the branch and find the Part 1 inputs (2026-11-11)

**What.** Create the branch `waa-ksurface` from `main` (`fde431c`), the three branch folders, `plan.md` and this log. List the
Part 1 files the branch will reuse and confirm that each exists and loads. No analysis.

**Why.** The branch must reuse the Part 1 baseline, offset, rain input, selection and split unchanged, so that any difference
in its result comes from the model and not from different data. That needs a fixed list of what is reused, checked before
anything is built on it.

**Pass rule (2026-11-11).** Every file on the list exists and loads (read-only, in the `cmlpipe` conda env); no file outside the
branch folders is changed; nothing is run beyond the load check.

**Result.** Load check run with `C:\Users\yonic\miniconda3\envs\cmlpipe\python.exe` (the base miniconda Python has no `numba`
or `xarray`, so the research libraries do not import there). Every file below loaded, except the fit cache, which is not on
this machine.

| what | path | loads |
|---|---|---|
| baseline v2 (frozen), one row per (event, sub-link) | `research/baseline/outputs/products/baselines.csv` | yes (40 186 rows) |
| baseline uncertainty (`offset_std`, used by the selection) | `research/baseline/outputs/products/baseline_uncertainty.csv` | yes (566 rows) |
| baseline code | `research/baseline/baseline.py` | yes |
| TEST baselines (written in S8 with the frozen code) | `research/wet_antenna/outputs/products/test_s8_baselines.csv` | yes (12 744 rows) |
| link-event builder: selection rules + offset c (`build_dataset`) | `research/wet_antenna/system_id.py` | yes |
| selection and offset settings (`data` blocks of each step) | `research/config.yaml` (section `wet_antenna`) | yes |
| selection funnel of the frozen fit (S6) | `research/wet_antenna/outputs/tables/tighten_s6_funnel.csv` | yes |
| link-events per length class (S6) | `research/wet_antenna/outputs/tables/tighten_s6_lengths.csv` | yes |
| g_e per event, TRAIN / VAL (S4.3, column `g_path`) | `research/wet_antenna/outputs/tables/conditions_s4c_g_e.csv` | yes (51 TRAIN, 18 VAL events) |
| g_e per event, TEST (S8) | `research/wet_antenna/outputs/tables/test_s8_g_e.csv` | yes (15 events) |
| R = R_radar / g_e (`rescaled`) | `research/wet_antenna/event_factors.py` | yes |
| length test library (`steady_table`, `length_fits`) | `research/wet_antenna/length_test.py` | yes |
| length test through the S5a model (example output) | `research/wet_antenna/outputs/tables/final_s5a_length_test.csv` | yes |
| frozen equation (numbers, intervals, `fit_sha256`) | `research/wet_antenna/outputs/products/waa_equation_final.json` | yes |
| frozen equation code (`WAAEquation`) | `research/wet_antenna/waa_equation.py` | yes (runs) |
| reference link-events for the unit test | `research/wet_antenna/outputs/products/waa_equation_reference.json` | yes |
| unit test of the frozen equation | `research/wet_antenna/tests/test_waa_equation.py` | exists (not run) |
| S8 freeze hashes | `research/wet_antenna/outputs/products/test_s8_freeze.json` | yes |
| event table, event split, link split, event-links | `data/work/openmrg/tables/{events,split_events,split_links,event_links}.csv` | yes |
| release (radar along links, link state, 1 min CML, City gauges) | `data/release/openmrg_v1` (via `cmlpipe.api.CMLData`) | yes |
| fit cache (frozen fit `tighten_s6/plug_shared_FP_F_and_P.pkl`, S3 datasets `data_*_all.npz`) | `research/.cache/wet_antenna/` | **no: folder missing** |

Event split: 53 TRAIN, 18 VAL, 18 TEST events. Link split: 285 TRAIN links, 71 TEST links (unseen), 8 excluded.

**g_e coverage (checked 2026-11-11 against the files).**
- TRAIN: `conditions_s4c_g_e.csv` has 51 of the 53 TRAIN events, so the statement "51/53 TRAIN events, 2 events have no usable
  link-event" matches. The two missing events are E20150601_0000 and E20150601_0755. Every one of their 1 132 (event,
  sub-link) pairs in `baselines.csv` has `missing = True`: they are the first events of the record (1 June 2015), with no 24 h
  of dry data before them. Of the 51 events, 14 use the gauge ratio and 37 have g_e = 1 (too little gauge rain).
- VAL: 18 of 18 events; 5 use the gauge ratio, 13 have g_e = 1.
- TEST: `test_s8_g_e.csv` has 15 of the 18 TEST events. The 3 missing events (E20150616_1020, E20150722_1200,
  E20150723_1355, all light) are the "three storms without a ratio" of the overview (`docs/WAA_research_overview.tex`,
  section "The test rules"). They had no gauge links and get the fallback g_e = 1. This matches the statement, but
  "15/18 with 3 fallbacks" undercounts the fallback: of the 15 events in the table, only 4 use the gauge ratio. The
  other 11 also have g_e = 1. One of these, E20150603_1500, has a ratio of 0 (radar sum 0), which was fixed to 1 after
  the TEST read. So 14 of 18 TEST events run on g_e = 1.

**Verdict.** Pass, with one open item: the fit cache is missing (see Step 0b). It is not needed to read the frozen
equation, which is fully in `waa_equation_final.json`.

---

## Step 0b: fixes to the setup (2026-11-11)

**What.**
1. Commit the two pending docs edits on `main`, then rebase `waa-ksurface` onto that commit.
2. Move the branch layout to the repo convention.
3. Record the Python environment in `plan.md`.
4. Fetch the fit cache.
5. Run the Part 1 unit test.
6. Copy the load check into `research/waa_ksurface/check_part1.py`.
7. Check the g_e coverage (above).

**Why.** To keep the branch history clean of unrelated edits, to follow the repo layout and its import boundary, and to
confirm that the frozen equation and its fit can be read before anything is built on them.

**Pass rule (2026-11-11).** `main` gets one commit with only the two docs files. The old folders are gone. The unit test
passes. The cache files load. `check_part1.py` runs from the repo. Only `docs/waa_ksurface/` and `research/waa_ksurface/` are
committed on the branch.

### Deviation 1: branch layout (2026-11-11)

The Step 0 folders `pipeline/waa_ksurface/` and `data_processed/waa_ksurface/` are replaced:

| what | new folder |
|---|---|
| code | `research/waa_ksurface/` |
| small tables and figures (tracked) | `research/waa_ksurface/outputs/` |
| large arrays (git-ignored) | `research/.cache/waa_ksurface/` |
| docs (unchanged) | `docs/waa_ksurface/` |

**Reason:** `pipeline/` is the data layer and must not import `research`, but the branch code reuses `research.wet_antenna`
and `research.baseline`. Also, `data_processed/` was not git-ignored, so its large arrays would have been committed.

**Result.**
- `main`: commit `e2cf9a0` holds only the two docs files; the branch is rebased onto it.
- Layout: moved as above.
- Fit cache: **not fetched**. `get_caches.py` exits with "The fit caches are not published yet". Its `TAG` and `SHA256` are
  empty. Its list of folders also leaves out `tighten_s6` and `system_id_s3`, which hold the files the branch needs. Those
  are `tighten_s6/plug_shared_FP_F_and_P.pkl` and `system_id_s3/data_{train,val}_all.npz`.
- Unit test `research/wet_antenna/tests/test_waa_equation.py`: 1 passed. The reference implementation reproduces the
  stored W and path term of 3 TEST link-events within 1e-6 dB.
- `check_part1.py`: rerun from the repo. Every file loads except the fit cache folder.

**Verdict.** Fail on task 4 (the cache cannot be fetched). Per the stop rule this is reported and not patched. Every other
task passes.

---

# Block A (2026-11-11, unattended)

## Step A0: rules frozen (2026-11-11)

The core idea, the Block A rules A1–A6 and the Block B rules B1–B6 were written to `plan.md` and committed as `f8f076f`
(2026-11-11 12:49 +02:00), before any analysis.

## Step A1: data audit and reproduction gate (2026-11-11)

**Question served.** Q1 (can F and P be trusted?): F and P come from the length test on the Part 1 TRAIN dataset, so the
dataset and the test must first be shown to be the same as in Part 1.

**What.**
- (a) Rebuild the Part 1 TRAIN dataset with the Part 1 code (`system_id.build_dataset`, called exactly as
  `system_id_s3.dataset` calls it: bands from `merged_bands`, all link lengths, `event_split="train"`), saved in
  `research/.cache/waa_ksurface/`.
- (b) Run the Part 1 length test (`length_test.steady_table` + `length_fits`, config `system_id_s3.length_test`) on TRAIN, for
  both rain inputs (V0 = radar, V1 = radar / g_e), and compare I and s with the TRAIN rows of
  `research/wet_antenna/outputs/tables/final_s5a_length_test.csv`.
- (c) Count the TRAIN data. (d) Locate the stored comparison fits. (e) Apply the 32 GHz rule.

**Why.** The fit cache with the Part 1 datasets is missing, so the dataset is rebuilt. A rebuilt dataset that differs from
Part 1 would make every later number incomparable with Part 1 (statistical reason: same sample).

**Pass rule (2026-11-11).** (a) exactly 206 links and 9 780 TRAIN link-events, else STOP. (b) every I and s within 0.01 dB
(dB/km) of the stored value, else STOP. (c), (d): report. (e) 32 GHz is excluded from the branch if it has no eligible cell.

**Note on isolation.** The branch settings go in `research/waa_ksurface/config.yaml`, not in `research/config.yaml`, because
files outside the branch folders must not change. `build_dataset` loads the 1 min store of the kept sub-links for the whole
summer and blanks the minutes inside VAL and TEST events (Part 1 behaviour, unchanged); no VAL or TEST link-event is built.

**Result (2026-11-11).** Script `research/waa_ksurface/a1_audit.py`, report `research/waa_ksurface/outputs/reports/a1_audit.md`.
- (a) **PASS.** 206 links, 9 780 TRAIN link-events (51 events). Every row of the selection funnel equals the Part 1 funnel.
- (b) **PASS.** The stored table holds 15 TRAIN cells (input V1 = radar / g_e). Largest difference: I 0.00005 dB, s 0.00005
  dB/km, interval ends 0.00005 (rounding of the stored table).
- Steady-rain 5 min value (Part 1): a 5 min bin with valid A (3 of 5 minutes) and radar, R in a rain class, the 20 min before
  it all wet (R >= 0.3 mm/h), and the mean R of the 15 min before it within 0.5–2 times the bin's R. Per link-event and class:
  the median of (A − c) and of R.
- Eligible cell (Part 1): a band x rain-class cell with at least 10 link-event values and 3 distinct lengths (so it is
  fitted), and at least 8 distinct links shorter than 1 km.
- (c) Counts: in the report. Gauge-input set: 50 links, 2 425 link-events (18 links and 749 link-events below 1 km). Gauge
  ratio used in 14 events (5 047 link-events); g_e = 1 in 37 events (4 733 link-events).
- (d) Schleiss b, Pastorek b (`literature_s8c_fits.json`) and the Part 1 equation (`waa_equation_final.json`) load, each with
  the a_link of 206 links. **The no-memory fit (B2) and the no-WAA fit (B0) of S8 are missing**: they exist only in the Part 1
  fit cache (`research/.cache/wet_antenna/test_s8/fit_B{2,0}.pkl`), which is not on this machine. Not refitted (rule).
  This does not block Block A; it is an open item for B6.
- (e) 32 GHz has 0 eligible cells (no link below 1 km); 28 GHz and 38 GHz have 5 each. **32 GHz is excluded from this branch
  for every model.** The branch dataset is 187 links and 8 836 link-events (28 and 38 GHz).

**Verdict.** PASS (gates a and b). 32 GHz excluded by rule (e).

**Environment note.** Without the conda env activated, `numpy.linalg.lstsq` crashed natively (Windows exception 0xc06d007f, a
DLL that fails to load). Every script of the branch is therefore run with the env folders (`Library\bin` etc.) first on PATH,
which is what `conda activate cmlpipe` does. No code was changed for this.

## Step A2: theory note (2026-11-11)

**Question served.** Q2 (what is k?): the note fixes what k means, when the rewrite dW/dt = k·(a_link·F − W) is exact, and
what the one-state model cannot represent, before any k is fitted.

**What.** Write `docs/waa_ksurface/theory.md` (no code).

**Why.** The claim "k·(F − W) is a rewrite, not an assumed form" holds only under stated conditions. They must be written
before the fits, so that a later result (for example a k that falls towards the target) is read against a condition fixed
in advance and not explained after the fact.

**Pass rule (2026-11-11).** The note covers every item of rule A2: the one-state assumption; the steady state and the sign
conditions; the factorization with its exact conditions and the degenerate case; the wetting / drying split and the jump of
k; where a_link enters; constant k = the Part 1 fast store, the two-store model not a special case; the list of what is
assumed and what is not.

**Result (2026-11-11).** `docs/waa_ksurface/theory.md` written: 10 sections, every item of rule A2 covered (sections 2, 3, 4,
5, 6, 8, 10). One choice is made explicit there: k is evaluated at the link's own W (dB), not at W / a_link, as rule A5
writes it; the two differ only when k depends on W.

**Verdict.** PASS.

## Step A3: F(R) and P(R) from the length test (2026-11-11)

**Question served.** Q1 (can F and P be trusted?).

**What.** On TRAIN, 28 and 38 GHz, rain input V1 (radar / g_e): (a) the length test per band and rain class with 200
event-bootstrap draws; (b) the intercept against the rain duration; (c) the intercept on gauge-ratio events against g_e = 1
events; (d) an errors-in-variables fake check of the length test; (e) the curves F(R) and P(R) per band.

**Why.** F and P are fixed inputs of every later fit (rule A3f). A biased F would be absorbed by k (a target that is too
high looks like slow wetting), so F must be shown to be steady (b), not driven by the rain reference (c), and not an artefact
of a rain error that depends on the link length (d), before k is learned.

**Choices fixed before the run (2026-11-11), where the rule leaves room.**
1. *Classes (a).* The seven classes 0.1–0.25, 0.25–0.5, 0.5–1, 1–2, 2–5, 5–10, 10–20 mm/h. The Part 1 steady rule is used
   unchanged for all of them (wet = R >= 0.3 mm/h in the 20 min before; previous 15 min mean within 0.5–2 times the bin's R).
   Known consequence, stated now: a bin of the class 0.1–0.25 needs wetter bins before it, so its values come from rain that
   is falling off. A new class enters the curves only if it is eligible by the Part 1 rule (fitted, and >= 8 links below
   1 km).
2. *Duration (b).* The duration of a steady bin = 5 min times the number of consecutive bins ending at it whose R is in the
   same class. "At least 5 / 15 / 30 / 60 min" = at least 1 / 3 / 6 / 12 such bins. Paired interval: the same 200 event
   draws for both durations, 90 % interval of I(30) − I(5). A cell whose 30 min fit is not possible counts in the
   denominator (eligible cells) and not in the numerator. If the rule fires, ONE common duration is used for all cells: the
   longest of 5 / 15 / 30 / 60 min at which every eligible cell is still fitted with >= 8 links below 1 km.
3. *Rain-input diagnostic (c).* Two separate length tests: the link-events of the 14 events with a gauge ratio, and those of
   the 37 events with g_e = 1; 200 event draws inside each group. Report only.
4. *Errors-in-variables check (d).*
   - True rain = the real V1 rain of each link-event (5 min). Known truth, independent of this step's results: the Part 1
     closed forms F_true = A_band·(R / 5)^0.542 (A_band 2.57 / 2.77 dB) and P_true = c_band·R (0.105 / 0.194 dB/km per mm/h).
   - Fake A − c = a_link·F_true(R_true) + L·P_true(R_true) + noise: ln a_link normal with sd 0.19 (the Part 1 spread, 80 % of
     links within 0.77–1.24), independent of L; white noise of sd 0.2 dB per 5 min value; an offset error per link-event with
     the sd of the sub-link's `offset_std`.
   - Observed rain = R_true·exp(e), a classical error. e is AR(1) in time per link-event with the sd σ_1 / √n_pix and the
     lag-1 correlation ρ, n_pix = max(1, L / 2 km) (the radar pixels along the path). σ_1 and ρ are measured on the
     gauge-input set: σ_1 = 1.4826·MAD of ln(radar / gauge) over the 5 min bins with both >= 0.5 mm/h, ρ = the lag-1
     correlation of that log ratio inside link-events. The whole scatter is given to the radar (conservative: part of it is
     the point gauge).
   - The length test runs on the observed rain exactly as on real data. Truth of a cell = F_true and P_true at the cell's
     R_cell (the median observed R), because that is where the cell value is placed on the curve. 20 replicates; the number
     judged is the median over the replicates. PASS if in every eligible cell |I − F_true| <= 0.15 dB and
     |s − P_true| / P_true <= 20 %. Else STOP.
5. *Curves (e).* Per band: the points (R_cell, I) and (R_cell, s) of the eligible cells plus (0, 0). If the cell values do
   not rise with R, they are first made monotone by pooling adjacent violators (weights 1 / bootstrap variance). Monotone
   cubic interpolation (PCHIP). Interval: the same construction on each bootstrap draw, 5–95 % per R. Valid range: from the
   lowest to the highest eligible R_cell. Above it F is held constant and P continues with its last slope; both are marked
   as extrapolation. If (b) fires, the cell values are those of the chosen duration.

**Pass rule (2026-11-11).** (d) as stated, else STOP. (a), (b), (c), (e): report; (b) decides the duration by its rule.

**Result (2026-11-11).** Script `research/waa_ksurface/a3_length_test.py`, report `outputs/reports/a3_length_test.md`.
- (a) All 14 cells (7 classes x 2 bands) are eligible, including the two added classes (28 GHz 0.1–0.25: 12 links below
  1 km; 38 GHz 0.1–0.25: 9). Intercepts rise from 0.57 / 0.59 dB (0.1–0.25 mm/h) to 3.09 / 3.45 dB (10–20 mm/h).
- (b) I(30 min) − I(5 min) excludes zero in 0 of 14 eligible cells. The rule does not fire: F from all steady values.
- (c) Reported in the table `a3_length_test_rain_input.csv`.
- (d) **FAIL.** Measured radar-vs-gauge scatter: σ_1 = 0.708, ρ = 0.403 (14 949 bins). With this rain error the length test
  does not return the truth: the intercept is outside ±0.15 dB in 14 of 14 cells (from +0.19 to +0.36 dB at 0.1–5 mm/h,
  −0.35 dB at 5–10 mm/h, −1.30 / −1.37 dB at 10–20 mm/h), and the slope is outside ±20 % in 5 of 14 cells (largest −60 %,
  28 GHz 0.25–0.5 mm/h). The recovered F is flatter than the true F (too high in light rain, too low in heavy rain).
- (e) The curves were written by the script before the stop (`a3_length_test_curves.csv`). **They are not approved**: by
  rule (d) they must not be used.
- Detail fixed in the code before the run and not written in the entry above: the fake rain error has mean one
  (E[exp(e)] = 1), so the observed rain is unbiased on average.

**Verdict.** STOP at A3d (rule: "PASS if the length test returns the true intercept within 0.15 dB and the true slope within
20 % in every eligible cell. Else STOP").

### The one diagnostic allowed after a failed check (2026-11-11, written before it is run)

**What.** The same fake check with the rain error scaled by 0, 0.25, 0.5 and 1 (σ = scale·σ_1 / √n_pix), 5 replicates each,
everything else unchanged (`a3_eiv_diagnostic.py`).

**Why.** To locate the cause: if the errors vanish at scale 0, the cause is the rain error itself (selecting bins by a noisy
R pulls the true R of a class towards the middle of the rain distribution), and not the noise, a_link, the steady rule or the
Huber line. The scales in between show how small the rain error must be for the test to pass. Nothing is changed or patched
on the basis of this diagnostic; Block A stops after it.

**Result of the diagnostic (2026-11-11).** `outputs/reports/a3_eiv_diagnostic.md`, 5 replicates per scale.

| rain error scale | σ_1 | largest intercept error (dB) | cells with intercept inside ±0.15 dB | largest slope error | cells with slope inside ±20 % |
|---|---|---|---|---|---|
| 0 | 0 | 0.11 | 14 of 14 | 59 % | 13 of 14 |
| 0.25 | 0.18 | 0.16 | 13 of 14 | 34 % | 13 of 14 |
| 0.5 | 0.35 | 0.66 | 10 of 14 | 40 % | 11 of 14 |
| 1 | 0.71 | 1.23 | 0 of 14 | 65 % | 8 of 14 |

- **The cause is the rain error.** Without it the length test returns every intercept within 0.11 dB. The one slope miss at
  scale 0 is 28 GHz 0.1–0.25 mm/h, where the true slope is 0.024 dB/km (an error of 0.014 dB/km).
- The error grows with the size of the rain error and has one shape: too high below about 5 mm/h, too low above. This is the
  flattening expected when bins are sorted into rain classes by a noisy R.
- The check would pass only with a rain error of about a quarter of the measured radar-vs-gauge scatter or less.
- What the diagnostic does not say: how much of σ_1 = 0.71 is radar error. The scatter was all given to the radar (choice 4,
  conservative); part of it is the point gauge against the path mean. No number in this step separates the two.

**Block A stops here (2026-11-11).** A3e curves are not approved; A4, A5 and A6 were not run. Nothing was patched.

**Side observation, not pursued (report only, rule A3c).** The intercepts on the g_e = 1 events are far below those on the
gauge-ratio events (for example 28 GHz 2–5 mm/h: 0.36 dB against 2.04 dB), with few short links in the g_e = 1 cells (0 to 17).

---

# The A3 rescue (2026-11-11, unattended)

## Deviation 2: Detachment correction (2026-11-11)

**What changed.** This branch is redefined as a fresh research effort that inherits nothing from Part 1 except a whitelist
(W1 the data layer and its quality rules; W2 the 0.3 dB quantization step; W3 Part 1's stored fits as competitors only;
W4 Part 1's warnings as things to test). The full rule is at the top of `plan.md`.

**Reason.** The Block A rules copied Part 1 definitions and numbers into what was meant to be an independent measurement.
An independent result cannot rest on the definitions of the work it is later compared with.

**Audit: violations found and what replaces them.**

| file | inherited item | replacement and justification |
|---|---|---|
| `plan.md` core idea | a_link in the dynamics; "compared with Schleiss" | rewritten: dW/dt = k(R, W)·(F(R) − W); "compared with the existing models". A per-link factor only if E4's own test demands it. |
| `plan.md` rule A1b | reproduction of the Part 1 length test as a gate | kept as a one-off data-loading sanity check, diagnostic only. |
| `plan.md` rules A3a, A1e | Part 1 rain classes, steady-rain rule, eligibility rule | re-derived in E3 from this branch's needs, tested on fake data. The 32 GHz exclusion is re-decided there. |
| `plan.md` rule A3d (as run) | fake truth = Part 1 closed forms; a_link spread 0.19 | E2 / E3 use a generic round-number truth and this branch's own measured noise and link spread. |
| `plan.md` rules A3f, A5 | a_link scaling F; weak prior on ln a_link | removed. |
| `plan.md` rule A5 | the 1 min lag | not inherited: measured before A5, 0 until then. |
| `plan.md` rule A5 | "loss as in Part 1" | Huber threshold 0.3 dB justified by the instrument (one RSL quantization step, W2). |
| `plan.md` rule A5 | unit test against the Part 1 store and constants | unit test against the closed-form step response with round-number constants. |
| `plan.md` rule A6 | Part 1 noise; truths with 2.6 / 10.3 min and the Part 1 two-store equation | noise measured in this branch; round-number constant k; a generic two-store truth. |
| `plan.md` rule B2 | Part 1 rising-tail flags | the flag is defined in this branch before use; dew-risk hours come from the baseline module (W1). |
| `plan.md` rule B6 | stored no-WAA and no-memory fits | defined by recipe here and fitted on TRAIN at Block B time. |
| `theory.md` §1, §5–§10 | the 1 min lag; a_link; the Part 1 fast store and two-store model with their numbers; "wet for 20 min, stable for 15 min" | lag d measured, 0 until then; no per-link parameter; a generic first-order store and a generic two-store argument without numbers; steadiness to be derived in E3. |
| `research/waa_ksurface/lt.py` | Part 1 length-test settings (`data.LT`: classes, 0.3 mm/h wet threshold, 20 / 15 min windows, min 10 link-events, min 8 short links, Huber settings) and the Part 1 `huber_fit` code | superseded. New library `ltest.py` with its own Huber line and its settings in `research/waa_ksurface/config.yaml`, each justified in E3. |
| `research/waa_ksurface/a3_length_test.py`, `a3_eiv_diagnostic.py` | the above, and the Part 1 closed forms as fake truth | superseded; kept for the record. |
| `research/waa_ksurface/config.yaml`, section `a3` | Part 1 numbers (2.57, 2.77, 0.542, 0.105, 0.194, 0.19) | section marked superseded; not read by the rescue code. |
| `research/waa_ksurface/data.py` | `system_id.build_dataset`, `merged_bands`, `rescaled`, the g_e table | **kept, logged as inherited data layer (W1):** the link-event selection rules, the offset c, the nominal frequency bands of the radios, and R = R_radar / g_e. `data.LT` stays only for the A1b diagnostic. |

**A3 outputs that depended on a violation: all of them.** They are listed in `research/waa_ksurface/outputs/SUPERSEDED.md`.
The A3a intercepts are kept only for the comparison asked for in the rescue report. The A1b reproduction stands as a
diagnostic.

**Inherited data layer, logged once for the rescue (W1):** the release tables and time series (radar along links, radar at
gauges, City and SMHI gauges, link state), the baseline v2 and the offset c, the event split and link split, the link-event
selection rules of `system_id.build_dataset`, the frequency bands, the g_e table and R = R_radar / g_e.

## Step E1: partition the rain error (2026-11-11)

**Question served.** Q1 (can F and P be trusted?): A3d showed that the answer depends on how large the radar's own error
is. E1 measures it.

**What.** With rain data only (radar at the gauges, City gauges, the SMHI gauge; no attenuation), inside the TRAIN events:
(a) triple collocation, (b) gauge pairs against separation, (c) the binning reversal, (d) the synthesis [σ_lo, σ_hi].

**Why.** A3d gave ALL of the radar-vs-gauge scatter to the radar (σ_1 = 0.71). Part of that scatter is not radar error. In
particular a weighing gauge with 0.1 mm resolution resolves a 5 min rate only in steps of 1.2 mm/h, and a tipping bucket in
steps of 2.4 mm/h. A method that needs no "true" sensor is required to split the scatter (statistical reason).

**Data and matching rules (fixed before the run; inherited data layer, W1).**
- Time: only bins inside the 53 TRAIN events ([start, end) of the event table).
- Radar: `radar_at_gauges_5min`, `R_pixel` (the 2 km pixel over the gauge; raw radar, before g_e). 15 min radar = the mean
  of its three 5 min values, all valid.
- Gauges: `gauges_city_5min` and `gauges_city_15min` (rate, all minutes valid), `gauges_smhi_15min`. All time stamps are
  interval starts.
- The error is measured as a multiplicative error: on ln(rate). A log needs rain in every sensor of the comparison, so log
  statistics use the bins where all sensors involved read at least 0.5 mm/h. This truncation is a known limit; the linear
  version (on the rates, bins where any sensor reads >= 0.1 mm/h) is reported next to it.
- "Event-centred" = the mean of each sensor's ln(rate) over the event's used bins is removed first, so that what is left is
  the per-bin part; the degrees of freedom are corrected for the removed means.
- Intervals: 200 event-bootstrap draws, 90 %.

**(a) Triple collocation, 15 min.** Triplets (the three errors are assumed independent of each other):
- T1: radar pixel at GbgA, City gauge Drakeg, SMHI gauge GbgA (same radar pixel, 1.1 km apart);
- T2: radar pixel at GbgA, City gauge Lbom, SMHI gauge GbgA (1.5 km);
- T3: mean radar of the two pixels, Drakeg, Lbom (1.8 km);
- T4: mean radar of the two pixels, Jarn, Askim (1.5 km).
Estimator: error variance of sensor 1 = C11 − C12·C13 / C23 (and cyclic), on ln(rate), raw (total error) and event-centred
(per-bin part). 15 min is used because the SMHI gauge is 15 min and the gauge resolution is too coarse at 5 min.

**(b) Gauge pairs.** The 45 City pairs (1.5–17.7 km). Per pair, 15 min: the correlation of the rates, and the semivariance
½·var(ln g_i − ln g_j) on bins with both >= 0.5 mm/h. A line γ(h) = n + s·h is fitted over the pairs up to 8 km. n (the
value at h = 0) is the gauge's own error (two gauges). The point-vs-pixel representativeness variance is s × 1.04 km (the
mean distance between two random points of a 2 km square is 1.04 km; for a linear variogram this is the variance between a
point and the pixel mean).

**(c) Binning reversal, 5 min and 15 min, weighing City gauges.** The mean gauge rate per radar class and the mean radar rate
per gauge class (classes 0.1–0.2–0.5–1–2–5–10–20 mm/h). The split uses the same asymmetry in numbers: with unit gain,
radar error variance = var(ln r) − cov(ln r, ln g), gauge error variance = var(ln g) − cov(ln r, ln g), event-centred.

**(d) Synthesis (fixed before the run).**
- Per-bin part of the radar error at 5 min, one pixel, as the sd of ln(R_obs / R_true):
  est_TC = the median over the triplets of the event-centred radar error (15 min), converted to 5 min by
  σ_5² = σ_15² · 9 / (3 + 4ρ + 2ρ²), ρ = the lag-1 correlation of the event-centred 5 min ln(radar / gauge);
  est_rev = the 5 min radar error of (c).
  **σ_lo = the lower 5 % bound of the smaller estimate, σ_hi = the upper 95 % bound of the larger estimate.** An estimate
  with a negative variance counts as 0 and is reported as "not constrained".
- Reference upper limit (all scatter to the radar): the event-centred sd of ln(radar / gauge) at 5 min.
- The representativeness part of (b) is reported but NOT subtracted: a short link is also smaller than a pixel, so for a
  short link the pixel-vs-point difference is part of the radar's error.
- Scale part (common per event): σ_s = the sd over the TRAIN events of ln(Σ radar / Σ gauge), City gauges pooled, events
  with a mean gauge total >= 1 mm. For events with a gauge ratio the rain input is already divided by this ratio; what is
  left is σ_s,res = the sd over (event, gauge) of the gauge's own event log-ratio minus the pooled one (gauges with >= 1 mm).
  For g_e = 1 events the scale part is not corrected: σ_s applies, as a lower limit (those events have too little gauge rain
  to measure it).
- Shared-in-space share of the per-bin part: the mean over the City pairs of cov(d_i, d_j), d = event-centred
  ln(radar / gauge) at 15 min. Gauge errors at two sites are independent, so this covariance belongs to the radar.
- The length dependence of the independent part stays as in rule A3d (this branch's own rule): sd ∝ 1 / √max(1, L / 2 km).

**Pass rule (2026-11-11).** E1 is a measurement, not a gate: it passes if it returns [σ_lo, σ_hi] with σ_lo < σ_hi and the
scale part, or states plainly that the data do not constrain the split and gives the conservative range (σ_lo = 0 or
σ_hi = the all-to-radar limit).

**Result (2026-11-11).** Script `research/waa_ksurface/e1_rain_error.py`, report `outputs/reports/e1_rain_error.md`. 53 TRAIN
events, 6 112 five-minute bins. No attenuation data was read.

- **(a) Triple collocation (15 min, sd of ln rate, event-centred = the per-bin part).** Radar: 0.56 (T1), 0.62 (T2), 0.45 (T3),
  0.53 (T4). Gauges: Drakeg 0.28 / 0.21, Lbom 0.43 / 0.44, SMHI GbgA 0.38 / 0.40, Jarn 0.37, Askim 0.28. Raw (scale part
  included) the radar is at 0.56–0.71. 127–154 bins and 13–15 events per triplet. **The radar is the noisiest of the three
  sensors in every triplet.**
- **(b) Gauge pairs.** Semivariance of ln(rate) at 15 min, line up to 8 km, extrapolated to 0–2 km (closest pair 1.5 km):
  the gauge's own error sd is 0.32, the point-vs-pixel representativeness sd is 0.17. Representativeness is the small part.
- **(c) Binning reversal and the unit-gain split (5 min, weighing gauges).** Radar error sd 0.545 [0.481, 0.608]; gauge error
  sd 0.536 (at 5 min the gauge resolves only steps of 1.2 mm/h); sd of ln(radar / gauge) 0.764.
- **(d) Result.**
  - Per-bin part at 5 min, one pixel: est_TC = 0.760 [0.604, 0.872] (15 min value converted with ρ = 0.349), est_rev = 0.545
    [0.481, 0.608]. **[σ_lo, σ_hi] = [0.48, 0.87].** σ_hi lies above the all-to-radar limit of 0.76; it is kept as the rule
    wrote it (the conversion from 15 to 5 min is approximate), so the upper end is conservative.
  - Scale part: σ_s = 0.70 (sd over 14 events of ln(Σ radar / Σ gauge), median −0.10). After the division by g_e:
    σ_s,res = 0.43 per (event, gauge). This is an upper limit, because it still holds the per-bin errors that do not average
    out over an event's rain at one gauge.
  - Shared in space: the covariance of ln(radar / gauge) between two City sites is 0.138 at 15 min, against a radar per-bin
    variance of 0.298 there: **about 46 % of the per-bin radar error is shared between sites kilometres apart.**
- **The g_e = 1 events (the A3c collapse).** In the 39 TRAIN events without a gauge ratio the radar at the gauges gives 5.8 mm
  per gauge in total and the gauges 2.3 mm: the radar reads about 2.5 times the gauges, against 0.9 times (median) in the
  events with a ratio. So in those events the scale part is not a zero-mean scatter, it is a large one-sided error that
  nothing corrects: a bin sorted into "2–5 mm/h" by the radar holds much less rain there, and its attenuation is low. This
  is the direction and the order of size of the collapse seen in A3c. Part of the factor is selection (an event has no gauge
  ratio because its gauges caught little). Consequence for E2: the g_e = 1 events cannot enter a test that sorts by radar
  rain.

**What the data do not constrain.** The split of the per-bin part between its two estimates (0.55 and 0.76) is not resolved;
the log statistics use only bins where all sensors read >= 0.5 mm/h, so the error in lighter rain is not measured at all;
the 0–2 km behaviour of the gauge pairs is an extrapolation.

**Verdict.** PASS (a measurement): [σ_lo, σ_hi] = [0.48, 0.87], σ_s,res = 0.43, shared share 0.46, ρ = 0.35. The radar's own
error is not small: the A3d value of 0.71 was inside this range.

## Steps E3 and E2: the bin definitions, and a length test that survives the measured error (2026-11-11)

E3 is written first because the E2 fake world needs its definitions. Both entries are fixed before any of their runs.

**Question served.** Q1 (can F and P be trusted?).

### E3: the definitions, each with its reason (nothing taken from Part 1)

1. **Rain classes: 0.1–0.2–0.5–1–2–5–10–20 mm/h (7 classes).** Reason: rain rates span more than two decades and F is
   expected to change with the order of size of R, so the classes are equal steps in log R (the 1-2-5 series). Lower end
   0.1 mm/h: the data layer calls a radar value wet from 0.1 mm/h. Upper end 20 mm/h: above it lie under 0.1 % of the valid
   minutes of the short links (A1c).
2. **Steady rain.** A 5 min bin is kept if
   - it has a valid A (data layer: 3 of 5 minutes) and a radar value R inside a class, and
   - every bin of the T_pre minutes before it has a radar value within [R / q, R·q].
   Reasons: (i) W must have had time to reach its level, so the rain must have been near R for T_pre; (ii) the band is
   symmetric in log R and has no absolute wet threshold, so a bin is not entered systematically from heavier rain (an
   absolute threshold above a class forces exactly that, the bias named in the rescue rules); (iii) q about one class
   width keeps the past of the bin inside roughly its own class.
   Ordered candidates, the first that passes the fake test below is adopted: **R1: T_pre = 20 min, q = 2;
   R2: T_pre = 30 min, q = 1.5.** R1 comes first because it keeps more data.
3. **One value per link-event and class:** the median of (A − c) and the median of R over the kept bins. Reason: the storm
   is the unit that is independent, so a long storm must not count many times; the median resists single bad bins.
4. **The line:** (A − c) = I + s·L per band and class, Huber regression with k = 1.345 (the standard constant: 95 %
   efficiency for normal errors), scale = MAD / 0.6745, own code.
5. **A cell (band x class) is fitted** if it has values from at least 5 events (an event bootstrap of fewer events means
   nothing; the same number as the 5-event rule of A4).
6. **A cell is eligible** if it also has at least n_short distinct links below 1 km and at least n_short distinct links of
   1 km or more. Reasons: the intercept is an extrapolation to L = 0 and is pinned by the short links; the slope needs
   long links; "below 1 km" is the shortest length class of the data layer's link split. **n_short is derived, not
   chosen:** n_short = ceil((σ_link / 0.15 dB)²), where σ_link is the between-link sd of the short links' residuals from the
   cell line (TRAIN, events with a gauge ratio, variance components over links and storms), so that the mean over the short
   links is known to 0.15 dB (the tolerance of the fake tests) at one sd. n_short is at least 5.
7. **32 GHz** is re-decided by rule 6 (it has no link below 1 km, so it cannot be eligible).

### The fake world (E3 and E2)

- Links, events and true rain: the real TRAIN link-events of 28 and 38 GHz in the events with a gauge ratio; true rain = their
  real rain input (5 min, held over the 5 minutes).
- Truth, generic and round: F_true = 3·R / (R + 2) dB; P_true = 0.1·R dB/km (28 GHz) and 0.2·R dB/km (38 GHz).
- Memory: one store, dW/dt = (F_true(R) − W) / τ, τ = 5 min while W is below its target and 15 min while above (round
  numbers, generic), run per minute, W = 0 at the start of the window.
- Noise, measured in this branch on the dry minutes of the TRAIN link-events: white noise per 5 min value (the median over
  link-events of the sd of the 5 min means of A − c in the offset window), an offset error per link-event (the sd over
  link-events of the mean of A − c over the dry bins of the 30 min before the first wet bin), and a persistent offset per
  link with sd σ_link (rule 6).
- Rain error (E1 model), observed = true·exp(s + c_t + e), every term with mean one:
  s per link-event, sd σ_s,res = 0.43 (the scale part left after g_e);
  c_t per event and time, shared by all links, variance 0.46·σ²; e per link-event and bin, variance 0.54·σ² / n_cells
  (n_cells = the number of radar cells along the link, data layer); c and e are AR(1) with ρ = 0.35;
  σ = σ_lo = 0.48 and σ = σ_hi = 0.87.
- A cell's truth is F_true and P_true at the cell's own R_cell. 5 replicates; the judged number is the median.

### E3 fake test of the bin rule (isolated from the rain error)

The fake world with memory and noise but WITHOUT rain error (σ = 0, s = 0), plain length test. **PASS for a rule (R1, then
R2) if the intercept is within 0.15 dB and the slope within 20 % in all eligible cells but at most one. If neither rule
passes: STOP.**

### E2: the candidates (all on the events with a gauge ratio, all with the adopted bin rule)

- **(i) Gauge-ratio events only.** The plain length test, bins selected by each link's own radar rain. (Simplest.)
- **(ii) Instrument binning.** The bin is selected (class and steadiness) by Z = the mean radar rain over all link-events of
  the event at that time, the same for every link; each link's own L stays in the regression; the cell is placed at the mean
  of the links' own rain. The event-gauge version is not testable in this fake world (it has no true rain at the gauge
  points), so the wide-area radar version is the one tested.
- **(iii) Forward-bias correction.** Start from the plain cells of (i). Repeat 4 times: build the curves F, P through the
  current cell values; make a proxy of the true rain by shrinking the observed ln R about its link-event mean and the
  link-event means about their event mean, so that proxy + error has the observed variances; simulate A − c = F(R) + L·P(R)
  (no memory, no noise) with the rain error of the assumed σ; run the same length test on it; move each cell value by
  (observed value − simulated value). 4 simulations per step. The correction knows the error model and σ, not the truth.
- Simplicity order for the adoption: (i), (ii), (iii).

**PASS rule per candidate (2026-11-11):** intercept within 0.15 dB and slope within 20 % in at least 13 of 14 cells (if
fewer than 14 cells are eligible: in all eligible cells but at most one), at BOTH σ_lo and σ_hi. The simplest passing
candidate is adopted; if several pass, the one with the narrowest F intervals on real data; **if none passes, STOP** and
report which cells fail and why.

**Result of E3 (2026-11-11).** Script `research/waa_ksurface/e3_bin_rule.py`, report `outputs/reports/e3_bin_rule.md`.
4 563 TRAIN link-events of 187 links in the 14 events with a gauge ratio.

- Sizes measured on real data: white noise of a 5 min value 0.054 dB; offset error of a link-event 0.136 dB; between-link sd
  of the short links' residuals 0.241 dB (41 links); storm-to-storm sd inside a link 0.592 dB.
- n_short = max(5, ceil((0.241 / 0.15)²)) = **5** (the floor decides: the formula alone gives 3).
- 32 GHz has 0 links below 1 km: no eligible cell by rule 6, so it stays excluded from the branch for every model.
- **Fake test of the bin rules (memory and noise, NO rain error): both rules FAIL.**
  - R1 (20 min, factor 2): 14 cells judged, 7 outside. The intercept is too high in every cell but one (+0.05 to +0.17 dB);
    3 cells exceed 0.15 dB (28 GHz 0.5–1 and 2–5 mm/h, 38 GHz 10–20 mm/h). The slope is outside ±20 % in 5 cells, all below
    1 mm/h, all too low (−25 % to −104 %).
  - R2 (30 min, factor 1.5): 12 cells judged (the two 10–20 mm/h cells are no longer eligible), 4 outside. Every intercept
    is inside ±0.15 dB (largest +0.13 dB). The 4 failures are slopes below 1 mm/h (−79 %, −53 %, +49 %, +77 %).
  - The failing slopes are small numbers: the true slope there is 0.013–0.14 dB/km, so the errors are 0.01–0.07 dB/km.

**Verdict.** STOP at E3 (rule: "If neither rule passes: STOP"). E2 and E4 are not run. Nothing is patched.

### The one diagnostic allowed after the failed check (2026-11-11, written before it is run)

**What.** The same fake test for R1 and R2 with the two ingredients of the fake world switched on and off: memory (the store)
on / off, noise (white noise, offset error, link offset) on / off; still no rain error. 5 replicates per combination
(`e3_diagnostic.py`).

**Why.** To locate the cause of (1) the intercept that is too high and (2) the slope errors in light rain: the memory of
the store (the bin is still entered from heavier rain more often than from lighter rain, and drying is slower than
wetting), the noise, or the method itself (a class holds a range of R while the cell is placed at one R_cell; with neither
memory nor noise only this is left). Nothing is changed on the basis of this diagnostic; the rescue stops after it.

**Result of the diagnostic (2026-11-11).** `outputs/reports/e3_diagnostic.md`, 5 replicates per row, no rain error.

| rule | memory | noise | cells | cells outside | median intercept error (dB) | intercepts outside | slopes outside | largest slope error (dB/km) |
|---|---|---|---|---|---|---|---|---|
| R1 | on | on | 14 | 7 | +0.10 | 3 | 5 | 0.10 |
| R1 | on | off | 14 | 1 | +0.08 | 0 | 1 | 0.10 |
| R1 | off | on | 14 | 4 | +0.03 | 1 | 3 | 0.13 |
| R1 | off | off | 14 | 1 | 0.00 | 1 | 0 | 0.14 |
| R2 | on | on | 12 | 4 | +0.07 | 0 | 4 | 0.06 |
| R2 | on | off | 12 | 5 | +0.04 | 0 | 5 | 0.07 |
| R2 | off | on | 12 | 4 | +0.03 | 0 | 4 | 0.05 |
| R2 | off | off | 12 | 5 | 0.00 | 0 | 5 | 0.06 |

- **The intercept.** The method itself is unbiased (median 0.00 dB without memory and noise). The memory of the store lifts
  the intercept by about 0.07 dB under R1 and 0.04 dB under R2: even with a symmetric band a bin is still more often entered
  from heavier rain, and the store dries more slowly than it wets. The noise adds about 0.03 dB. Together they reach
  +0.10 dB under R1, and three cells cross 0.15 dB. Under R2 no intercept is outside in any combination.
- **The slope in light rain.** Under R2 four or five slopes are outside ±20 % in every combination, also with neither memory
  nor noise. So this failure is not caused by the bin rule, the memory or the noise. The errors are 0.01–0.07 dB/km in
  absolute size; they fail because the true slope below 1 mm/h is itself only 0.013–0.14 dB/km, so 20 % of it is a few
  thousandths of a dB/km. A probable mechanism, not tested further (one diagnostic only): inside one rain class the links'
  R differs a little with their length, and in light rain F changes fast with R, so a small part of F leaks into the slope.
- The one cell that fails without memory and noise under R1 is 38 GHz 10–20 mm/h (intercept +0.22 dB, 6 short links).

**What this says about the stop.** Neither rule passes the criterion as written. Under R2 the intercept (the quantity F is
taken from) is inside the tolerance in every cell; what fails is the relative slope criterion in light rain, where it asks
for an accuracy of thousandths of a dB/km. Whether the slope criterion should be absolute in light rain, or whether P below
1 mm/h should be declared not measurable, is a decision for the review. It is not taken here.

**The rescue stops here (2026-11-11).** E2 (the candidates) and E4 (the re-measurement of F and P) were not run. Nothing was
patched. The E2 code (candidates (i)–(iii)) is not written; the libraries `ltest.py` and `fakeworld.py` hold the bin rule,
the line, the fake world and the E1 error model that E2 needs.

---

# E2–E4 after the E3 stop (2026-11-11, unattended)

## Deviation 3: the slope criterion becomes absolute (2026-11-11, logged before any run)

**What changes.** In the fake tests of E3 and E2 the slope criterion "within 20 % of the true slope" is replaced by an
absolute tolerance:

    |s − P_true| <= 0.15 dB / L_med

L_med = the median length of the links in the TRAIN length-test dataset (the distinct links of 28 and 38 GHz in the events
with a gauge ratio). It is computed and recorded below, before the re-evaluation. No other rule changes: the intercept
tolerance stays 0.15 dB, "all judged cells but at most one" stays, the two bin rules and their order stay, the E2 candidates
and the E1 error model stay.

**Reason.** A relative tolerance is undefined for slopes near zero. In the E3 diagnostic it failed with neither memory nor
noise, on errors of 0.01–0.07 dB/km, because the true slope below 1 mm/h is only 0.013–0.14 dB/km. The absolute form is the
intercept tolerance (0.15 dB) applied to the path term L·s of a median link, so the intercept and the slope are held to one
standard.

**This is a choice made after seeing a result** (the E3 fake test and its diagnostic), which is why it is a deviation. The
E3 numbers already seen: under R2 the largest absolute slope error was 0.065 dB/km and no intercept was outside.

**L_med (2026-11-11).** The median length of the 187 distinct links of the TRAIN length-test dataset (28 and 38 GHz, events
with a gauge ratio) is **2.113 km**. The slope tolerance is 0.15 dB / 2.113 km = **0.0710 dB/km**.

## Step E3 re-evaluated under Deviation 3 (2026-11-11)

Same rules, same order, same fake world and seeds (`e3_bin_rule.py`, report `outputs/reports/e3_bin_rule.md`).

- R1 (20 min, factor 2): 14 cells judged, 3 outside (intercepts +0.152, +0.166, +0.164 dB; one of them also on the slope).
  FAIL.
- **R2 (30 min, factor 1.5): 12 cells judged, 0 outside. PASS.** Largest intercept error +0.129 dB (28 GHz, 2–5 mm/h); largest
  slope error 0.065 dB/km (38 GHz, 0.5–1 mm/h) against the tolerance 0.071.
- **Adopted: R2.** Steady rain = every bin of the 30 min before the bin within [R / 1.5, 1.5·R].
- **Consequence, recorded:** under R2 the two 10–20 mm/h cells are not eligible (on real data: 28 GHz 4 events and 0 short
  links, 38 GHz 3 events and 0 short links). **F and P are measured up to the 5–10 mm/h class only** (R_cell about 6.3 mm/h).
- The intercept is still slightly high in the fake world with memory (median about +0.07 dB): inside the tolerance, not zero.

**Verdict.** PASS with R2.

## The g_e = 1 exclusion, formalized (2026-11-11)

**Rule.** Events with g_e = 1 (no gauge ratio) do not enter the length test. **Reason:** E1 measured the radar at about 2.5
times the gauges in them, an uncorrected one-sided scale error; a test that sorts bins by radar rain cannot use them.
(This is a property of the rain reference, so it is a data-quality rule of this branch, not a choice by the fit of any
model.)

**What is left (TRAIN, 28 and 38 GHz, rule R2):** 14 events, 4 563 link-events, 187 links, 41 of them below 1 km. 12 of 14
cells are eligible. Per eligible cell: short links min 7, median 17; events min 7, median 9; link-events 103 to 565
(`outputs/tables/e3_bin_rule_adopted_real_cells.csv`).

## Step E2: addendum to the pre-registration (2026-11-11, before the E2 code is run)

- The definitions are those adopted in E3 (rule R2, classes, n_short = 5); the criteria are those of Deviation 3 (intercept
  within 0.15 dB, slope within 0.0710 dB/km). 12 cells are eligible, so "at least 13 of 14" reads, as written: all judged
  cells but at most one.
- The fake world, the three candidates and the adoption rule are unchanged from the entry "Steps E3 and E2".
- Details of candidate (iii) fixed now: the proxy of the true rain is x' = M + b·(m − M) + a·(x − m) + v / 2, with x = ln R of
  the wet bins of a link-event, m their mean, M the mean of m over the event's link-events, a² = 1 − (per-bin error
  variance of the link) / (pooled variance of x inside link-events), b² = 1 − (error variance of m) / (pooled variance of m
  inside events), both floored at 0.2², and v the total error variance (the errors have mean one, so the observed logs sit
  v / 2 below the true ones). The curves inside the correction are the monotone curves through (0, 0) and the current cell
  values. The simulation inside the correction uses the same error model as the fake world (it knows σ, not the truth).
- **The error-size sweep (asked for in the E2–E4 instructions):** every candidate is also run with the whole rain error
  scaled by f = 0, 0.25, 0.5, 0.75 (per-bin sd f·0.48, scale part f·0.43), to report the largest rain error at which it
  still passes. f = 1 is the σ_lo run. Report only; it does not change the adoption rule.

**Result of E2 (2026-11-11).** Script `research/waa_ksurface/e2_candidates.py` (library `candidates.py`), report
`outputs/reports/e2_candidates.md`. Fake data only: 4 563 link-events, 187 links, 14 events; rule R2; n_short = 5; 5
replicates.

| candidate | low end (σ = 0.48): cells inside / judged | high end (σ = 0.87) | largest intercept error at the low end | passes |
|---|---|---|---|---|
| (i) gauge-ratio events, plain | 2 / 11 | 0 / 0 | 0.52 dB | no |
| (ii) instrument binning (area-mean radar) | 6 / 8 | 0 / 0 | 0.17 dB | no |
| (iii) forward-bias correction | 3 / 11 | 0 / 0 | 0.80 dB | no |

- **At the high end no cell can be judged for any candidate.** The steady-rain rule R2 asks for 30 min of rain within a
  factor 1.5; with a per-bin rain error of sd 0.87 the observed rain almost never stays that close. One fake replicate keeps
  136 steady bins (8 539 without rain error, 1 285 at the low end) and has no eligible cell.
- **(i) at the low end:** the intercept is too high by 0.28–0.52 dB from 0.2 to 2 mm/h in both bands and by 0.17 dB at
  38 GHz 2–5 mm/h (9 cells outside). The rule keeps the bins whose noisy rain happened to look steady, and their true rain is
  on average not what the class says.
- **(ii) at the low end:** intercepts within 0.14 dB except 38 GHz 2–5 mm/h (+0.17 dB), but only 8 cells can be judged (no
  5–10 mm/h cell), and the slope is too low at 2–5 mm/h in both bands (−0.12 and −0.16 dB/km). It fails already WITHOUT rain
  error (6 of 10 cells): the slopes at 1–5 mm/h are too low by 0.08–0.11 dB/km. The links of one event do not share one
  rain, so sorting by the area mean mixes links with different rain, and part of the path term is lost.
- **(iii) at the low end:** the correction does not converge to the truth: errors from −0.21 to +0.80 dB (8 cells outside).
  With the steady rule this strict and the rain error this large, each simulated test keeps few bins, so the correction
  chases noise.

**The largest rain error at which each candidate still passes** (the whole error scaled by f; f = 1 is the low end):

| candidate | f = 0 | f = 0.25 | f = 0.5 | f = 0.75 | largest error passed |
|---|---|---|---|---|---|
| (i) | 12 / 12 | 11 / 12 | 8 / 12 | 4 / 12 | f = 0.25: per-bin sd 0.12, scale part 0.11 |
| (ii) | 6 / 10 | 8 / 10 | 7 / 10 | 8 / 10 | none (fails without rain error) |
| (iii) | 12 / 12 | 12 / 12 | 11 / 12 | 6 / 12 | f = 0.5: per-bin sd 0.24, scale part 0.21 |

The measured radar error (per-bin sd 0.48–0.87, scale part 0.43) is two to four times larger than what the best candidate
can take.

**Verdict.** STOP at E2 (rule: "if none passes, STOP and report which cells fail and why"). No candidate is adopted. **E4
was not run**; the per-link residual criterion was therefore not written and the spread not computed for it. Nothing was
patched.

**What this means for Q1 (can F and P be trusted?).** With radar as the rain input, at 5 min and with the radar error
measured in E1, the length test of this branch cannot return F(R) to 0.15 dB. This holds for the plain test, for area-mean
binning and for the forward correction as designed here. The A3a intercepts (superseded) and the E3 real cells carry this
error and its size is not known cell by cell.

---

# The conditional rain error (2026-11-11, unattended): steps T1–T4

**Why this block.** E2 failed with the UNCONDITIONAL rain error of E1 (every 5 min bin, sd 0.48–0.87). The length test uses
only steady windows, and labels a window by a median. The error that matters is the error of that label in such windows,
and for the line against L only the part that is independent between links tilts it. That error was not measured in E1.

## Step T1: the conditional rain error (2026-11-11, written before the run)

**Question served.** Q1 (can F and P be trusted?).

**(a) Primary: radar label against gauge rain in steady windows (rain data only).**
- Where and when: the 10 City gauges, inside the 14 TRAIN events with a gauge ratio. Radar = the pixel over the gauge
  (`radar_at_gauges_5min`, `R_pixel`) divided by the event's g_e, i.e. the rain input of the length test (inherited data
  layer). Gauge = the 1 min City series.
- A window = a 5 min bin that passes the adopted steadiness rule on the radar series (R inside 0.1–20 mm/h and every bin of
  the 30 min before it within [R / 1.5, 1.5·R]) together with those 30 min: 35 min. Label = the median of the 7 radar values.
  Gauge rain = the mean gauge rate over the same 35 min, all minutes valid.
- Used windows: label >= 1 mm/h and gauge rain > 0. Reason: below 1 mm/h a 35 min window holds under 0.6 mm, a handful of
  0.1 mm (weighing) or 0.2 mm (tipping) steps, so the gauge cannot serve as a reference there. The windows dropped for a
  zero gauge are counted and reported. **Consequence, stated now: the conditional error is not measured below 1 mm/h; the
  number found is applied to all classes.**
- d = ln(label / gauge). Reported: the sd of d; the split by variance components (method of moments, events as groups) into
  the per-event scale part σ_ev (between events) and the within-event part σ_w.
- **σ_cond = √0.54 · σ_w** : the link-independent, window-level part, with the E1 estimate that 46 % of the per-bin radar
  error is shared in space. The shared part is √0.46 · σ_w. The gauge's own error and the point-vs-pixel difference are NOT
  subtracted (conservative: σ_cond is an upper estimate of the radar's part).
- **[σc_lo, σc_hi] = the 5 % and 95 % points of σ_cond over 200 event-bootstrap draws.**
- Reference, same windows without the steadiness rule (every 35 min window with label >= 1 mm/h): the sd of d, to show what
  the conditioning changes.

**(b) Secondary: the steady-window count (TRAIN link-events of the gauge-ratio events).**
- As instructed: fake replicates whose true rain is the observed radar, with a per-bin error added on a grid
  (sd 0, 0.05, 0.1, 0.2, 0.3, 0.48; E1 structure: 46 % shared at one time, lag-1 correlation 0.35), and the count of steady
  bins per event compared with the real count. **Caveat, verbatim: the σ that matches the real count is an EFFECTIVE bound,
  biased low because the fake truth (the observed radar) already carries error.** Known before the run: with the observed
  radar as the truth the count at added error 0 IS the real count, so the match can only be at 0; what the grid shows is
  how fast the count falls with added error.
- A second reading that can give a number, added here: the share of rainy bins that are steady in the real data, compared
  with the same share for a truth that is perfectly constant in time plus a per-bin error (lag-1 correlation 0.35). The σ at
  which a constant truth gives the real share is an UPPER bound on the fast per-bin error of a link's own label: any real
  change of the rain uses up part of the allowed unsteadiness.

**(c) Fallback.** If (a) cannot be computed (fewer than 30 used windows or fewer than 5 events), σc_hi = the upper bound of
the second reading of (b), with its caveat, and σc_lo = 0.

**Pass rule (2026-11-11).** T1 is a measurement. It passes if (a) returns [σc_lo, σc_hi] from at least 30 windows in at least
5 events, or the fallback (c) is used and said so.

**Result of T1 (2026-11-11).** Script `research/waa_ksurface/t1_conditional_error.py`, report
`outputs/reports/t1_conditional_error.md`.

- **(a)** 175 steady windows with a label >= 1 mm/h at the 10 City gauges; 3 dropped for a zero gauge; **172 used, in 8 of
  the 14 events.** sd of ln(label / gauge) = 0.50 (median +0.20: the label is about 22 % above the gauge).
  - per-event scale part σ_ev = **0.45** (between events; it is there although the radar is already divided by g_e);
  - within events σ_w = 0.30, of which shared in space √0.46·σ_w = 0.20 and **link-independent σ_cond = √0.54·σ_w = 0.22**;
  - **[σc_lo, σc_hi] = [0.18, 0.26]** (200 event draws).
  - Reference, every 35 min window with a label >= 1 mm/h (4 097 windows, 13 events): sd 0.79, within events 0.71. **The
    steadiness rule cuts the within-event error from 0.71 to 0.30.**
  - By class the sd is 0.59 (1–2 mm/h, 57 windows), 0.62 (2–5, 38 windows), 0.24 (5–10, 77 windows in 4 events). Not
    measured below 1 mm/h.
- **(b)** Real data: 8 551 steady bins in 14 events. With the observed radar as the truth and a per-bin error added, the
  count falls to 96 % (sd 0.05), 87 % (0.10), 64 % (0.20), 43 % (0.30), 18 % (0.48). **Caveat, verbatim: the σ that matches
  the real count is an EFFECTIVE bound, biased low because the fake truth (the observed radar) already carries error.** The
  match is at 0 by construction. Second reading: 2.5 % of the rainy bins with 30 min of history are steady; a perfectly
  constant rain gives that share at a per-bin sd of 0.51. This upper bound is too loose to be of use (most rain is simply
  not steady).
- (c) not needed: (a) is computable (172 windows, 8 events).

**Verdict.** PASS (a measurement). [σc_lo, σc_hi] = [0.18, 0.26] for the link-independent window-level part; shared part
0.17–0.24 (the same ratio); per-event scale part 0.45. **Limits: 8 events; nothing below 1 mm/h; the gauge's own error is
inside these numbers.**

## Steps T2 and T3: candidate (iv), and E2 rerun at the conditional error (2026-11-11, written before any run)

**Question served.** Q1.

### The rain error of the T3 fake world for candidates (i), (ii), (iii)

The fake world of E3 / E2 is kept (links, events, true rain = the observed rain input, F_true = 3·R / (R + 2), P_true =
0.1·R and 0.2·R, one store with 5 / 15 min, the measured noise, rule R2, n_short = 5, 5 replicates, Deviation 3 criteria).
Only the rain error changes, to the one T1 measured for steady windows:

    ln(R_obs / R_true) = E_event + c_t + e_link,t      (shifted so that the mean of R_obs / R_true is one)

- E_event: one value per event, shared by all its links, sd σ_ev = 0.45.
- e_link,t: the link's own part, sd σ_c / √n_cells, σ_c = σc_lo = 0.18 and σc_hi = 0.26 (the two ends of the range).
- c_t: shared by all links of the event at one time, sd √(0.46 / 0.54)·σ_c (0.17 and 0.24).
- c and e change slowly: AR(1) per 5 min bin with ρ = 0.9^(1/6) = 0.983, so that the error is 0.9-correlated over the 30 min
  of a window. Reason: T1 measured the error of a window label, and an error that jumped inside a window would break the
  steadiness that defines the window.
- No extra fast per-bin error. Reason (the T1b caveat): the fake truth is the observed radar, which already carries the
  radar's fast error; adding more only removes steady windows that the real data do have.
- Candidate (iii) is given this model (it knows the sizes, not the truth). Its stand-in for the true rain shrinks at three
  levels: bins about the link-event mean, link-event means about the event mean, event means about the overall mean, each by
  the share of the variance that the model's error explains (floor 0.2).

### Candidate (iv): the gauge-binned length test (T2)

- Links: the TRAIN link-events of 28 and 38 GHz whose link has a City gauge within 1 km of its path (the pairing of the
  data layer), in ALL TRAIN events. Reason for all events: this test never uses the radar, so the g_e = 1 exclusion (a radar
  problem) does not apply to it.
- Gauge series: 5 min means of the gauge's 1 min rates (all 5 minutes valid).
- Window: the 30 min before a bin plus the bin (7 bins). Label = the mean gauge rate of the 7 bins; it must lie in a class.
- **Steadiness with the written rule for zeros and steps:** the 30 min before the bin are cut into three 10 min means a, b,
  c. The window is steady if max(a, b, c) − δ <= 1.5·(min(a, b, c) + δ), where δ is one gauge step in a 10 min rate
  (0.6 mm/h for a 0.1 mm weighing gauge, 1.2 mm/h for a 0.2 mm tipping bucket). Reason: a gauge reports whole steps, so two
  10 min sums of the same rain can differ by a step; single zero minutes are absorbed in the sums, and a 10 min sum of zero
  passes only if the others are within one step of zero. Known consequence, stated now: below about 1 mm/h the rule passes
  almost every window, so there the gauge cannot show steadiness.
- Line and eligibility: as E3 (Huber line over the links' lengths; values from >= 5 events; >= 5 links below 1 km and >= 5 of
  1 km or more). **If the floor of 5 short links leaves no eligible cell on real data: report the counts and the floor at
  which cells would exist, and STOP for this candidate. The floor is not lowered here.**
- **Its fake world:** the same truth, memory and noise; the fake gauge rate = the true path rain × exp(e_own + e_rep),
  then turned into whole gauge steps (running total, 0.1 or 0.2 mm).
  - e_own: the gauge's own error, white per 5 min bin, sd 0.32·√3 = 0.55, so that a 15 min mean has the E1 value 0.32.
  - e_rep: point-vs-path representativeness, AR(1) with ρ = 0.35. **Rule for the link length:** E1 gave a variogram that
    rises linearly with distance, slope s = 0.17² / 1.04 km = 0.028 per km (the point-vs-pixel sd 0.17 over the mean
    distance 1.04 km). For a gauge at distance d from a path of length L the variance between the point and the path mean is
    taken as s·(d + L / 3): d to reach the path, L / 3 the mean distance between two random points of the path. sd at
    15 min = √(s·(d + L / 3)), per bin = that / √0.516 (the E1 factor).
  - Normal end: as above. **Pessimistic end: the representativeness sd doubled.**
  - The steps are applied on top of e_own, which already holds some step error: conservative.

### T3: verdicts per cell, and the adoption rule (written before running)

- A cell of a candidate is **valid** if it is judged (eligible in at least 3 of the 5 replicates) at BOTH ends and its
  fake-world intercept error (<= 0.15 dB) and slope error (<= 0.0710 dB/km) are inside tolerance at BOTH ends. The ends are
  σc_lo and σc_hi for (i), (ii), (iii), and normal and doubled representativeness for (iv).
- **Adoption: the single candidate with the most valid cells, if it has at least 8 valid cells of which at least 3 lie
  below 2 mm/h (classes 0.1–0.2, 0.2–0.5, 0.5–1, 1–2). Ties are broken by the narrower bootstrap intervals of F on real
  data. No mixing of candidates per cell. If no candidate qualifies: go to T4.**
- If a candidate is adopted, F and P are taken only from its valid cells.

**Result of T2 and T3 (2026-11-11).** Script `research/waa_ksurface/t3_rerun.py`, report `outputs/reports/t3_rerun.md`.
Fake data only; real data read for the counts of (iv).

- **T2, candidate (iv) on real data:** 1 983 TRAIN link-events of 41 links of 28 and 38 GHz with a City gauge within 1 km
  (18 below 1 km), in 43 events (all TRAIN events). (Corrected 2026-11-12: this line first gave 2 425 link-events of 50
  links, which is the A1 gauge-input set over all bands; the numbers of the T3 report are the right ones. No result
  changes.) 11 of 14 cells are eligible with the floor of 5 short links (28 GHz 0.1–0.2 mm/h has 4; the two 10–20 cells
  are not fitted). Short links per eligible cell: 6 (28 GHz) and 6–12 (38 GHz). The floor did not need to be touched.
- **T3, valid cells (inside tolerance at both ends):**

| candidate | cells judged at both ends | valid cells | of them below 2 mm/h | largest intercept error | qualifies |
|---|---|---|---|---|---|
| (i) gauge-ratio events, plain | 12 | 4 | 2 | 0.42 dB | no |
| (ii) instrument binning (area-mean radar) | 10 | **8** | **8** | 0.09 dB | **yes** |
| (iii) forward-bias correction | 12 | 5 | 5 | 0.54 dB | no |
| (iv) gauge-binned | 12 | 3 | 3 | 1.68 dB | no |

  - (i): the intercept is too high by 0.25–0.42 dB from 0.2 to 2 mm/h in both bands. The per-event scale error (sd 0.45,
    shared by all links) and the link's own slow error still move bins between classes.
  - (ii): every intercept is inside 0.09 dB. The 8 cells from 0.1 to 2 mm/h are valid in both bands. The two 2–5 mm/h cells
    fail on the slope (−0.05 to −0.14 dB/km, 28 GHz just at the limit), and no 5–10 mm/h cell can be judged.
  - (iii): unstable (errors from −0.24 to +0.54 dB).
  - (iv): the intercept is too high by 0.16–0.30 dB at 1–5 mm/h; several 38 GHz slopes are too low.
- **Adopted by the written rule: candidate (ii), instrument binning.** 8 valid cells, all 8 below 2 mm/h. No tie.
- **Consequence, recorded: F and P are measured only in the four classes 0.1–0.2, 0.2–0.5, 0.5–1 and 1–2 mm/h of each band.
  Above about 1.5 mm/h nothing is measured.**

**Verdict.** PASS: (ii) adopted. T4 is not run.

## Step E4: F(R) and P(R) re-measured with candidate (ii) (2026-11-11, written before the run)

**Question served.** Q1.

**What.** On the real TRAIN data of the 14 events with a gauge ratio (28 and 38 GHz): bins selected by Z = the event's
area-mean radar rain with rule R2; per link-event and class the median of (A − c) and the mean of the link's own rain; the
Huber line over L per band and class; the cell sits at the mean of the links' own rain. Only the 8 cells that T3 found
valid are used.

**Intervals.**
- Bootstrap: 200 event draws, 90 %.
- Error range: the fake-world error of the cell at the two ends of the T1 range (σc_lo, σc_hi), taken as a possible bias of
  the real value. Error-range interval = [value − max(e_lo, e_hi, 0), value − min(e_lo, e_hi, 0)]. The value itself is not
  shifted. The combined interval is the bootstrap interval widened by this range.
- Curves: per band a monotone cubic through (0, 0) and the 4 valid cells (made non-decreasing first if needed); intervals
  from the bootstrap draws. Valid range = from the lowest to the highest valid R_cell; below it the curve is an
  interpolation to zero, above it an extrapolation (F held, P with its last slope), both marked.

**The per-link criterion (written 2026-11-11, before the spread is computed for it).**
- Quantity: for the links below 1 km, the residual of every link-event value from its cell line (the 8 valid cells),
  averaged per link and storm; then variance components over links: the between-link sd σ_link and the storm-to-storm sd.
- **A per-link factor is needed if BOTH hold: (1) σ_link >= 0.15 dB (the tolerance to which F is held), and (2) the
  between-link variance is significant: p < 0.05 in a permutation test (the link labels of the link-storm values shuffled
  inside each band, 1 000 times, statistic = σ_link).** Otherwise it is not needed.
- Disclosure: a number of this kind has already been seen. E3 measured, for sizing the fake world, a between-link sd of
  0.24 dB on the short links with the plain test and rule R1 (all 14 cells). The criterion above is therefore not blind to
  the likely outcome; its threshold is the tolerance used everywhere else in this branch, not a number tuned to it.
- Report only (no criterion): whether a link's mean residual grows with the level of F (a factor) or not (an offset): the
  correlation between its mean residual in the two lower classes and in the two upper classes.

**Pass rule (2026-11-11).** E4 is a measurement. It passes if all 8 valid cells are eligible on real data and give F and P
with both intervals. A valid cell that is not eligible on real data is dropped and reported; with fewer than 2 cells in a
band there is no curve for that band. Then STOP for review; A4 is not started.

**Result of E4 (2026-11-11).** Script `research/waa_ksurface/e4_remeasure.py`, report `outputs/reports/e4_remeasure.md`.
TRAIN, 4 563 link-events of 187 links in the 14 events with a gauge ratio. All 8 valid cells are eligible on real data.

| band | class (mm/h) | R_cell | F (dB) [bootstrap 90 %] [error range] | P (dB/km) [bootstrap 90 %] [error range] | short links | events |
|---|---|---|---|---|---|---|
| 28 GHz | 0.1–0.2 | 0.14 | 0.375 [0.198, 0.574] [0.369, 0.375] | 0.045 [0.020, 0.078] [0.042, 0.046] | 17 | 11 |
| 28 GHz | 0.2–0.5 | 0.37 | 0.525 [0.211, 0.928] [0.488, 0.526] | 0.062 [0.001, 0.094] [0.057, 0.067] | 17 | 7 |
| 28 GHz | 0.5–1 | 0.64 | 0.725 [0.619, 0.826] [0.725, 0.808] | 0.093 [0.058, 0.140] [0.093, 0.119] | 17 | 9 |
| 28 GHz | 1–2 | 1.44 | 1.406 [1.189, 1.624] [1.321, 1.406] | 0.098 [0.015, 0.172] [0.098, 0.144] | 17 | 8 |
| 38 GHz | 0.1–0.2 | 0.13 | 0.350 [0.212, 0.501] [0.327, 0.350] | 0.075 [0.041, 0.126] [0.074, 0.076] | 24 | 11 |
| 38 GHz | 0.2–0.5 | 0.29 | 0.619 [0.272, 1.196] [0.577, 0.619] | 0.096 [−0.007, 0.142] [0.092, 0.100] | 24 | 7 |
| 38 GHz | 0.5–1 | 0.65 | 0.863 [0.716, 0.966] [0.863, 0.936] | 0.122 [0.047, 0.222] [0.122, 0.163] | 24 | 9 |
| 38 GHz | 1–2 | 1.41 | 1.660 [1.189, 2.101] [1.587, 1.660] | 0.179 [−0.019, 0.388] [0.179, 0.245] | 24 | 8 |

- **Valid range: 28 GHz 0.14–1.44 mm/h, 38 GHz 0.13–1.41 mm/h.** Below it the curves are an interpolation to zero; above it
  nothing is measured (F held, P with its last slope, marked as extrapolation). Curves: `outputs/tables/e4_remeasure_curves.csv`.
- **The statistical interval is the wide one.** The bootstrap intervals (7 to 11 events per cell) are 0.2–0.9 dB wide for F;
  the error range from the fake world is under 0.09 dB.
- F rises with R in every band; the monotone step changes nothing. P at 0.2–0.5 and 1–2 mm/h has intervals that reach zero.
- Against the superseded A3a curve at the same R: shifts from −0.21 dB (28 GHz, 0.5–1 mm/h) to +0.08 dB.

**The per-link criterion (as written above, 2026-11-11): verdict NOT NEEDED.** 41 short links, 533 link-storm values.
Between-link sd 0.088 dB (threshold 0.15 dB); storm-to-storm sd inside a link 0.557 dB; permutation p = 0.098 (null: median
0.016 dB, 95 % point 0.102 dB). Both conditions fail. Note: with the plain test in E3 the same quantity was 0.24 dB; with
instrument binning it is 0.09 dB. Report only: the mean residual in the two upper classes against the two lower classes has
correlation 0.68 over the 41 links.

**Verdict.** PASS (a measurement). F and P exist for 0.13–1.44 mm/h. **STOP for review; A4 is not started.**

**What the review should know.**
1. The measured range ends at about 1.4 mm/h. Most of the WAA dynamics of interest (heavier showers) lie above it.
2. The method was adopted on a fake world whose rain error model rests on T1: 172 windows in 8 events, nothing below
   1 mm/h, and a slow-error form (0.9 correlated over 30 min) that is a modelling choice.
3. The cell sits at the MEAN of the links' own rain, and the bins are chosen by the area mean; inside one bin the links have
   different rain. The fake test covers this with the real rain fields, but only for the generic truth used there.
4. The per-link result (no factor needed) holds for 0.13–1.44 mm/h and the short links only.

---

# After the E4 review (2026-11-12, unattended): Deviation 4, then A4, A5, A6

The review accepted E4. This block logs one deviation, then runs A4 (coverage), A5 (the model, no real fit) and A6 (fake-data
recovery). **The real fit (A7) is not run.**

## Deviation 4: per-cell validity is split by quantity (2026-11-12, logged before anything else)

**What changes.** In T3 a cell of the adopted candidate (ii) was valid only if BOTH its fake-world intercept error and its
slope error were inside tolerance at both ends of [σc_lo, σc_hi]. From now on validity attaches to the quantity taken from
the cell:

- a cell is **F-valid** if it is judged at both ends and its fake-world INTERCEPT error is within 0.15 dB at both ends;
- a cell is **P-valid** if it is judged at both ends and its fake-world SLOPE error is within 0.0710 dB/km at both ends.

F(R) is taken from all F-valid cells, P(R) from all P-valid cells. Nothing else changes: the candidate (ii), the adoption,
the bin rule R2, the tolerances, the intervals machinery of E4 (bootstrap, error range), the curve construction.

**Reason (given by the review).** Validity must attach to the quantity that is extracted. A cell whose slope fails the fake
test says nothing against its intercept, and the other way round. The committed T3 fake results already hold both errors
per cell, so no new fit is needed.

**This is post hoc**, which is why it is a deviation. It was decided by the review before the stored numbers were re-read,
and it is applied mechanically: the script reads `outputs/tables/t3_rerun_valid_cells.csv` (committed, candidate (ii)) and
applies the two inequalities; no cell is judged by hand. Disclosure: the T3 report with these numbers was open in the
working session of 2026-11-12 (it was read to restate the previous check report) before this entry was written. The rule
itself was not written by that session.

**What is done.** (1) List every judged cell of candidate (ii) with its intercept and slope error at both ends and its
F- and P-validity (`e4_remeasure_validity.csv`). (2) Rerun `e4_remeasure.py` with F from the F-valid cells and P from the
P-valid cells. No fake fit is rerun. (3) Report the valid R range of F and of P separately.

**What is kept as it was.** The per-link criterion of E4 was written for the 8 cells that are valid in both quantities, and
the review accepted its verdict. It is still computed on those 8 cells (the cells whose whole line is trusted), so that the
accepted verdict is not re-opened by this deviation.

**Pass rule (2026-11-12).** The rerun passes if (a) the 8 cells of the accepted E4 table keep their values (same data, same
seeds: every number equal), (b) every F-valid or P-valid cell that is eligible on real data gets its value with both
intervals. A newly valid cell that is not eligible on real data is dropped and reported.

**Result of Deviation 4 (2026-11-12).** `research/waa_ksurface/e4_remeasure.py` rerun; report
`outputs/reports/e4_remeasure.md`; the re-read table `outputs/tables/e4_remeasure_validity.csv`. No fake fit was rerun.

Candidate (ii), fake-world errors at the two ends (σc_lo / σc_hi), tolerances 0.15 dB and 0.0710 dB/km:

| band | class (mm/h) | intercept error (dB) | slope error (dB/km) | F-valid | P-valid |
|---|---|---|---|---|---|
| 28 GHz | 0.1–0.2 | +0.006 / +0.004 | −0.001 / +0.003 | yes | yes |
| 28 GHz | 0.2–0.5 | −0.002 / +0.036 | +0.005 / −0.005 | yes | yes |
| 28 GHz | 0.5–1 | −0.083 / −0.010 | −0.026 / −0.026 | yes | yes |
| 28 GHz | 1–2 | +0.063 / +0.086 | −0.044 / −0.046 | yes | yes |
| 28 GHz | 2–5 | +0.079 / +0.026 | −0.0714 / −0.053 | **yes** | no (0.0714 > 0.0710 at the low end) |
| 38 GHz | 0.1–0.2 | +0.012 / +0.023 | +0.000 / −0.001 | yes | yes |
| 38 GHz | 0.2–0.5 | +0.021 / +0.042 | +0.004 / −0.005 | yes | yes |
| 38 GHz | 0.5–1 | −0.072 / −0.053 | −0.041 / −0.031 | yes | yes |
| 38 GHz | 1–2 | +0.043 / +0.073 | −0.052 / −0.065 | yes | yes |
| 38 GHz | 2–5 | +0.065 / −0.029 | −0.138 / −0.111 | **yes** | no |

No 5–10 or 10–20 mm/h cell of (ii) was judged in T3, so none can be valid for anything.

- **F-valid: 10 cells (was 8). P-valid: 8 cells (unchanged).** The two 2–5 mm/h cells are added to F only.
- New F cells on real data: 28 GHz 2–5 mm/h, R_cell 3.20, F = 1.962 dB [bootstrap 1.589, 2.288] [error range 1.882, 1.962];
  38 GHz 2–5 mm/h, R_cell 3.28, F = 2.029 dB [1.653, 2.407] [1.964, 2.059]. Both eligible (17 and 24 short links, 8 events).
- **Valid R range of F: 28 GHz 0.14–3.20 mm/h, 38 GHz 0.13–3.28 mm/h. Valid R range of P: 28 GHz 0.14–1.44 mm/h, 38 GHz
  0.13–1.41 mm/h (unchanged).**
- Pass rule (a): the 8 cells of the accepted table are equal in every column (largest difference 0); the per-link test is
  equal (σ_link 0.088 dB, p = 0.098, not needed). Pass rule (b): both new cells have their values and both intervals.
- The curves product has now one measured-range column per quantity (`F_measured`, `P_measured`).
- Seen and recorded, not acted on: above its valid range the E4 rule continues P with the slope of its last segment. At
  28 GHz that slope is 0.006 dB/km per mm/h (the cells 0.093 and 0.098 dB/km), far below the slope of the 2–5 mm/h cell
  that is not P-valid (0.29 dB/km at 3.2 mm/h). The continuation of P is not a measurement; A4 treats it accordingly.

**Verdict.** PASS.

## Step A4: coverage of the (R, W) plane and the learning domain (2026-11-12, written before the run)

**Question served.** Q2 (what is k?): k(R, W) can only be learned and judged where the data visit the (R, W) plane.

**What.** On the TRAIN links below 1 km (28 and 38 GHz), per minute: Ŵ = (A − c) − L·P̂(R). The number of minutes in every
cell of the (R, W) plane, wetting and drying apart, per band and pooled. The learning domain = the cells with enough
minutes from enough events. **Ŵ is used for this map only. It is never a target of a fit.**

**Definitions, each with its reason (fixed before the run).**

1. **Events: the 14 TRAIN events with a gauge ratio.** Reason: F and P were measured on these events only, and E1 found the
   radar at about 2.5 times the gauges in the g_e = 1 events, an uncorrected one-sided scale error of the rain input. A
   model that reads its target F(R) and its path term P(R) from R meets the same error as the length test did. The same
   data-quality rule therefore applies to learning k (inherited from this branch's own "g_e = 1 exclusion"). The g_e = 1
   events are counted and reported, not mapped into the domain. **This fixes the learning set of A5–A7: flagged for the
   review.**
2. **A minute counts** if its 1 min A is valid and its 5 min radar value is valid (data layer, W1). R of the minute = the
   radar value of its 5 min bin divided by g_e.
3. **P̂ (map only).** Inside P's valid range: the measured E4 curve. Below the lowest cell: its interpolation to zero. Above
   the valid range P is not measured, and a continuation must be assumed. Two linear continuations are computed:
   (L1) the E4 rule, the slope of the last measured segment; (L2) the line through the origin and the last P-valid cell
   (P proportional to R). Reason for two: the result of Deviation 4 showed that the last-segment slope is a difference of
   two cells with overlapping intervals (at 28 GHz it is nearly zero). The map is drawn with L2 (the larger path term at
   high R, so the smaller Ŵ). **A cell enters the domain only if it passes the floors under BOTH continuations**, so no
   domain cell depends on which continuation is assumed.
4. **Wetting / drying.** A minute is "wetting" if Ŵ < F̂(R) and "drying" if Ŵ >= F̂(R), F̂ = the measured E4 curve of the
   band (10 F-valid cells). Above F's measured range F̂ is held at its last value: there the label is an assumption, and
   those cells are marked in the table and hatched in the figure.
5. **The grid.** R: one column "below 0.1 mm/h" (not wet by the data layer; this is where drying happens) and the seven
   rain classes of step E3 (0.1–0.2–0.5–1–2–5–10–20 mm/h). W: bins of 0.3 dB from −0.3 dB upward. Reason for 0.3 dB: one
   RSL quantization step (W2); a single reading does not place W more finely. Minutes with Ŵ < −0.3 dB or R >= 20 mm/h
   are outside the plane and counted.
6. **Floor on events: 5.** Reason (the event bootstrap): intervals come from resampling the N = 14 events. A cell fed by
   n events is empty in a bootstrap draw with probability (1 − n / N)^N: 0.9 % for n = 4 (1.8 of 200 draws), 0.2 % for
   n = 5 (0.4 of 200 draws). 5 is the smallest number of events for which fewer than one of the 200 draws is expected to
   leave the cell without data. It is also the floor of a fitted length-test cell (E3, rule 5).
7. **Floor on minutes: n_min = 5 · ceil((σ_1 / δ)²)**, with
   - σ_1 = the sd of a single 1 min value of A − c on dry minutes (the median over the short-link link-events of the sd
     inside the offset window; it contains the 0.3 dB quantization), not smaller than 0.3 / √12 = 0.087 dB;
   - δ = 0.0375 dB. Reason: k in a cell is a rate divided by the distance F − W. The smallest distance the instrument
     resolves is one step, 0.3 dB. For k to be within 25 % there (the tolerance of A6), the mean Ŵ of the cell must be
     known to 25 % of 0.3 dB = 0.075 dB at two standard deviations, so to 0.0375 dB at one;
   - the factor 5: the 5 minutes of a radar bin share one R, so they count as one value.
   **The formula is fixed now; σ_1 is computed by the script.** The number of A4 in `plan.md` (200 link-minutes) is not
   used: it was not derived.
8. **Domain edges for A5.** The R edge of the domain = the upper edge of the highest rain class that holds a domain cell
   (either regime); the W edge = the upper edge of the highest domain W bin.
9. **Reported besides:** the same counts for the gauge-input set (short links with a City gauge within 1 km); the share
   of the rainy minutes (R >= 0.1 mm/h) with R above F's measured range, and above P's; the minutes of the g_e = 1 events.

**Pass rule (2026-11-12).** A4 is a measurement. It passes if the domain holds at least one cell in each regime and the
frozen table is written. The domain is frozen by this run: `outputs/tables/a4_coverage_domain.csv`.

**Result of A4 (2026-11-12).** Script `research/waa_ksurface/a4_coverage.py` (library `fp.py` = the measured curves),
report `outputs/reports/a4_coverage.md`, figure `outputs/figures/a4_coverage_map.png`.

- **Data.** Learning set: 14 events, 41 links below 1 km, 926 link-events, 1 497 827 valid minutes, 377 161 of them rainy
  (R >= 0.1 mm/h). The g_e = 1 events (not used): 28 events, 792 link-events, 337 981 valid minutes, 43 570 rainy: **the
  exclusion costs 10 % of the rainy minutes of the short links.** Gauge-input set inside the learning set: 18 links, 377
  link-events, 616 121 minutes, 154 832 rainy.
- **Floors.** σ_1 = 0.072 dB (870 link-events), below the quantization limit, so σ_1 = 0.087 dB is used:
  n_min = 5·ceil((0.087 / 0.0375)²) = **30 minutes**; events floor **5**.
- **The frozen domain (pooled bands): 46 wetting cells and 174 drying cells** (`outputs/tables/a4_coverage_domain.csv`,
  column `in_domain`). Two cells pass under one continuation of P only and are left out.
  - Wetting: every R column, from "below 0.1" to 10–20 mm/h; W from −0.3 dB up to F (0.6 dB at 0.1–0.2 mm/h, 2.1 dB from
    2 mm/h on). 412 386 minutes.
  - Drying: every R column; W from F up to 5.4–9.0 dB. 1 045 175 minutes, of which 849 739 in the column below 0.1 mm/h.
  - **R edge of the domain: 20 mm/h. W edge: 9.0 dB** (the top of the plane; drying only. Wetting ends at 2.1 dB.)
- **Rain above the measured ranges (rainy minutes of the short links): 17.7 % have R above F's measured range (18.4 % at
  28 GHz, 17.1 % at 38 GHz); 34.2 % have R above P's.**
- Gauge-input set, same floors: 41 wetting cells and 135 drying cells (pooled), R up to 20 mm/h, W up to 7.8 dB.

**What the map does not say (recorded for the review).**
1. In the columns above 3.2 mm/h (hatched) F̂ is held at its last value (about 2.0 dB). "Wetting" there means Ŵ below
   2.0–2.1 dB and "drying" above it; both labels are an assumption. 63 of the 220 domain cells lie in the classes 5–10 and
   10–20 mm/h.
2. Above 1.4 mm/h Ŵ depends on the assumed continuation of P. On links below 1 km the two continuations differ by less
   than L·ΔP; the domain keeps only cells that pass under both, but the POSITION of the minutes inside the domain above
   1.4 mm/h is not a measurement.
3. The drying column below 0.1 mm/h holds minutes with Ŵ of 3–8.7 dB (about 15 000 minutes above 3 dB). A wet antenna
   level of that size with no radar rain is rain the radar did not see, or a signal disturbance, more likely than WAA. It
   is the kind of data warning W4 names (unseen water). Not pursued here (side question); A6 truth (f) tests what it does
   to k_dry.
4. The floor of 30 minutes is low compared with the 200 of the frozen rule A4. It is what the pre-written formula gives
   once σ_1 is measured. A stricter floor would remove the thin cells at high W; the frozen table keeps the counts so
   that a different floor can be applied without a rerun.

**Verdict.** PASS (a measurement). The domain is frozen.

## Step A5: build the model (2026-11-12, written before the code is run; no real attenuation is fitted)

**Question served.** Q2 (what is k?): the model in which k is learned, and the proof that its code computes what is written.

**The model (per link-event, one step per minute, W = 0 at the start of the window).**

    v      = F_full(R(t))                                  the steady WAA at the rain of this minute (per band)
    regime = wetting if v > W, else drying
    k      = exp( g_regime(R(t)) + h_regime(W) )           per minute, always positive
    W      <- v + (W − v)·exp(−k·1 min)                    one exact exponential step
    A − c  = W + L·P_full(R(t − d))                        the model output of the minute

The fit compares the 5 min mean of the model output with the 5 min mean of the measured A − c (the measured signal is
never differentiated). No per-link factor (E4 verdict). Learning set: the 14 TRAIN events with a gauge ratio (A4, rule 1).

**F_full and P_full.** Inside the valid range of the quantity: the measured E4 curve, fixed. Above it: a free extension,
continuous at the end of the valid range, monotone (non-decreasing), linear in R between fixed knots:

- **F knots at R = 5, 10, 20 mm/h; P knots at R = 2, 5, 10, 20 mm/h** (per band). Reason: the rain-class edges of step E3
  that lie above the valid range (F to 3.2 mm/h, P to 1.4 mm/h), up to the R edge of the A4 domain (20 mm/h).
- The parameters are the INCREMENTS from one knot to the next, each >= 0 (bounds [0, 3] dB for F, [0, 6] dB/km for P), so
  the curve cannot fall. Above 20 mm/h F is held and P continues with its last slope.
- **The extension parameters are fitted together with k, never alone.** A fit with every k parameter held is not allowed
  to move them.

**The ladder for k (wetting and drying apart).** ln k is piecewise linear between knots, held outside them:
- K0: a constant. K1: a function of W. K2: a function of R. K3: (function of R)·(function of W), i.e. ln k = g(R) + h(W).
- R knots: 0, 0.5, 2, 5, 20 mm/h, linear in ln(1 + R). W knots: 0, 0.5, 1, 2 dB for wetting (the A4 wetting domain ends at
  2.1 dB), 0, 0.5, 1, 2, 4, 9 dB for drying (the A4 drying domain ends at 9.0 dB).
- Bounds: 1 / k between 20 s and 10 h (faster than the 1 min step cannot be told from "at once"; slower than the 3 h of
  data after the rain cannot be seen).
- Smoothness: penalty λ·Σ (second differences of the knot values)², λ from the grid 1e-4, 1e-3, 1e-2 by the CV below.
- **K4 (a free surface) of rule A5 is not built**: the instructions of this block give the ladder as constant → W → R →
  both, and K3 is "both". Recorded as a narrowing of the frozen rule.

**Loss.** The mean over the valid 5 min values of all link-events of Huber(residual; 0.3 dB), plus the smoothness penalty.
0.3 dB = one RSL quantization step (W2). Whole events; minimised with L-BFGS-B and an exact gradient (reverse pass).

**CV and selection (rule B1, inside TRAIN).** 5 folds, grouped by event: the 14 events sorted by start time and dealt
round-robin. (The rule asks for stratification by `intensity_class`; all 14 learning events are "heavy", so there is
nothing to stratify.) CV error = the mean Huber loss of the held-out 5 min values. λ per rung = the one with the smallest
CV error. Selected rung = the simplest (order K0, K1, K2, K3) whose CV error differs from the best rung's by a paired
90 % interval that contains zero (1 000 event-bootstrap draws of the per-event held-out losses).

**Rain timing (rule A5).** Stage 1: the gauge-input set (links with a City gauge within 1 km, all lengths), rain = the
1 min gauge rate; the wetting rung is selected with drying at K1 (a nuisance there); k_wet is kept. A 5 min value with a
missing gauge minute is left out of the loss, and the rain of a missing minute is the radar value. Stage 2: all links,
rain = the radar (5 min, held over its 5 minutes); k_wet held; the drying rung is selected. The extension is free in both
stages; the final extension is that of stage 2.

**The rule for d (written 2026-11-12, before any fit):**

> d is a whole number of minutes from 0 to 5: the path term reads the rain of d minutes earlier (5 min is one radar bin;
> a longer lag cannot be placed with this input). d is chosen once per rain input (radar; gauge), with the K0 model
> (constant k_wet and k_dry, extension free) on the TRAIN learning set: the d with the smallest loss. If the paired 90 %
> event-bootstrap interval of loss(d = 0) − loss(d_best) contains zero, the lag is not resolved and d = 0. d is then
> held for every rung, fold and refit. It is never chosen per link or per event.

**Unit tests (pass rule, 2026-11-12). A5 passes if all three pass:**
1. **Gradient.** On a small set of real link-events with a fake target, rung K3 in both regimes and a free extension:
   the exact gradient against central finite differences, every parameter. PASS if the largest relative difference
   (relative to the largest gradient entry) is below 1e-5.
2. **Step response.** Constant k, R stepping from 0 to a constant and back to 0, round numbers: W(t) against the analytic
   F·(1 − e^(−k_wet·t)) and then W_0·e^(−k_dry·t). PASS if the largest difference is below 1e-9 dB.
3. **Extension.** With the extension knots set to the values of the measured E4 curve (F held, P with its last slope),
   F_full and P_full against the E4 curve on a dense grid of R from 0 to 30 mm/h. PASS if the largest difference is below
   1e-9.

Rule A5's reference to the amendment table ("within 1e-6 dB") is met by the stricter 1e-9 of test 2.

**Result of A5 (2026-11-12).** Library `research/waa_ksurface/ksurf.py`, script `research/waa_ksurface/a5_build.py`,
report `outputs/reports/a5_build.md`. No real attenuation was fitted.

| unit test | number | tolerance | verdict |
|---|---|---|---|
| 1 gradient against finite differences (K3 / K3, extension free, 32 parameters, 40 real link-events, 68 185 minutes, d = 2) | 4.2e-10 (relative) | 1e-5 | PASS |
| 2 constant-k step response (0 → 4 mm/h for 120 min → 0; 1 / k = 5 min wetting, 20 min drying) | 4.4e-16 dB | 1e-9 dB | PASS |
| 3 extension with its knots at the measured values against the E4 curve (2 000 values of R to 30 mm/h) | 4.4e-16 | 1e-9 | PASS |

- **A bug found by test 2 and fixed (recorded, not hidden):** on the first run test 2 failed by 1.06 dB. Cause: with a
  constant rung (K0, K1) the code read the knot value at the R-knot index of the minute instead of the single constant.
  Test 1 had not seen it because it uses K3. The line was corrected and all three tests rerun. This is a correction of
  new code that its own unit test caught, before any fit; no pass rule was changed. Beyond the written test 1, the
  gradient is now also checked for K0 / K0, K1 / K2 and K2 / K1 (relative differences 2e-10 to 6e-10).
- Extension knots: F at 5, 10, 20 mm/h; P at 2, 5, 10, 20 mm/h (per band). Parameters of k: 2 (K0 / K0) to 22 (K3 / K3);
  extension: 14 (two bands).
- Speed: one loss with its gradient on the whole learning set (4 563 link-events, 6.8 million minutes) takes 0.07–0.11 s.
- Disclosure: for that timing the loss was EVALUATED once on the real learning set at the starting values (no
  minimisation, no parameter chosen from it). Nothing was fitted to real attenuation.

**Verdict.** PASS.

## Step A6: fake-data recovery, the gates for A7 (2026-11-12, written before any A6 run)

**Question served.** Q2 (what is k?): which statements about k may A7 make. No real attenuation is used as a target.

### The fake world of A6

- **Links, events, rain:** the learning set (4 563 TRAIN link-events of 187 links, 14 events with a gauge ratio). The true
  5 min rain of a link-event is its real rain input.
- **True rain per minute.** The attenuation is made from 1 min rain: the 5 min values joined by straight lines between bin
  centres, multiplied by a lognormal AR(1) fluctuation (sd 0.3, correlation 0.7 from one minute to the next), then every
  bin rescaled so that its mean is the 5 min value. The two numbers are generic and round: the variability of rain inside
  5 min cannot be measured here (a gauge resolves 6–12 mm/h in one minute).
- **F and P of the fake world** (generic, as in E3): F_true = 3·R / (R + 2) dB, P_true = 0.1·R (28 GHz) and 0.2·R (38 GHz)
  dB/km. They are handed to the model the way the real ones will be: as "measured" cells at the R of the real F-valid and
  P-valid cells, with the extension knots above. The truth of the fake world IS that curve (cells + knots at the true
  values), so "F known" is exact. The fit uses the measured part as fixed, as in A7.
- **Noise:** an offset error per link-event (sd 0.136 dB, E3); a level shift per link, sd 0.088 dB (E4), added to the
  target F while it rains (never below zero); white noise per 1 min value, sd 0.072 dB (A4); then every 1 min value is
  rounded to the 0.3 dB grid with a random phase per link-event. The 5 min value is the mean of its 5 minutes; the real
  pattern of missing values is kept. (σ_1 already holds the quantization, so the rounding on top is the conservative side.)
- **What the fit sees.** Radar input: the true 5 min rain × the T1 error at its high end (per event sd 0.45; inside an
  event shared part and the link's own part with σ_c = 0.26, 0.9 correlated over 30 min), held over the 5 minutes.
  Gauge input (gauge-input set): the true 1 min path rain × exp(own error + representativeness) with the T2 model at its
  normal end (own error white per 5 min bin, sd 0.55; representativeness variance 0.028·(d + L / 3) at 15 min), turned
  into whole gauge steps (0.1 or 0.2 mm) per minute.
- **d:** the truth has d = 0 and the fit uses d = 0, except in the lag run below.
- **One replicate per truth** (seeds in the config). Stated limit: every verdict below rests on one draw of the noise.

### The truths (round numbers), the fit and the PASS rules

The fit is the A5 procedure: stage 1 (gauge-input set, gauge rain, wetting rung selected with drying at K1), stage 2 (all
links, radar rain, k_wet held, drying rung selected), λ and rung by the 5-fold event CV and rule B1. "Within 25 %" for a
surface = |k_fit / k_true − 1| <= 0.25 at the centre of a cell; "on the domain" = the cells of the frozen A4 domain of that
regime, each weighted by the minutes the fake world's true state spends in it (short links; R as the fit sees it). A
constant is judged as a number.

| truth | k | F, P above the measured range | PASS rule | if not |
|---|---|---|---|---|
| (a) | k_wet = 1/5, k_dry = 1/15 per min | known (held at the truth) | K0 selected in both regimes AND both k within 25 % | **STOP** |
| (a-lag) | as (a), truth with d = 2 min | known | report: the d the rule returns per input, and k with it | report |
| (b) | as (a) | truth as above; the fit STARTS from F held and P at half its true increments, extension free | "identified" if every F knot value is within 25 % of the truth, no increment sits at its upper bound or at 0 where the truth is above 0.05, and both k within 25 % | restriction: A7 may claim k only inside F's measured range, plus drying |
| (c) | k_wet = 1/5; k_dry = (1 + W) / 30 | known | drying K1 and wetting K0 selected; k within 25 % on at least 80 % of the domain weight in each regime | **STOP** |
| (d) | k_wet = 0.1·(1 + R / 2); k_dry = 0.1 / (1 + R / 2) | known | K2 selected in both regimes; within 25 % on at least 80 % of the domain weight in each | **STOP** |
| (e) | two stores, each half of F: fast 1/5 (wetting), 1/10 (drying); slow 1/60 | known | report only: the rungs the one-state ladder returns, its k, and the residual in the 30 min after rain by preceding rain (highest minus lowest third, at matched W ±0.15 dB), next to the same number for (a) | report |
| (f) | as (a); in 3 of the 14 events (20 %) the rain goes on at 1 mm/h for 30 min after the link's last wet bin, unseen by the rain input | known | "spurious" if drying is not K0 or k_dry is outside 25 %. Then the flagged events are excluded and the fit repeated: "restored" if K0 and within 25 % | restriction recorded |
| (g) | as (a); level shift per link sd 0.24 dB (E3) instead of 0.088 | known | "corrupted" if either regime is not K0 or a k is outside 25 % | the per-link question reopens, with this as the reason |

- **The flag of (f), defined here before use (W4: tested, not assumed; model-free).** For a link-event of a short link:
  a0 = the mean of A − c from 5 min before to 5 min after the end of its last wet bin; a1 = the mean from 10 to 20 min
  after it. It qualifies if a0 >= 0.6 dB (two quantization steps). Its tail "waits or rises" if a1 >= a0 − 0.15 dB. An
  event is flagged if it has at least 5 qualifying link-events and at least half of them wait or rise. The exclusion uses
  the FLAG, not the knowledge of which events were changed; how well the flag finds them is reported.
- **Rungs allowed in A7 (the frozen rule A6: the ladder holds only recovered rungs).** A rung is allowed for a regime only
  if a truth with that rung was recovered for that regime here. Truths exist for: wetting K0 (a), K2 (d); drying K0 (a),
  K1 (c), K2 (d). **Wetting K1 and K3 in either regime are given no truth in this block, so they are not allowed in A7
  until tested.** Stated now, flagged for the review.
- **Claims domain for A7** = the A4 domain, cut by the restrictions that (b), (f) and (g) produce.
- (c)–(g) hold the extension at the truth so that each question is tested alone; only (b) frees it. Stated limit: A7 frees
  the extension in every rung, which (c) and (d) do not test.
- Any FAIL on (a), (c) or (d) is a STOP: reported, not patched. After the report: STOP for review. A7 is not run.

**Result of A6 (2026-11-12).** Script `research/waa_ksurface/a6_recovery.py` (libraries `fake6.py`, `ladder.py`), report
`outputs/reports/a6_recovery.md`. Fake data only.

**Truth (a) FAILS. By the rule this is a STOP; truths (a-lag) to (g) were not run.**

| regime | true rung | rung returned (lowest held-out loss) | 1 / k at R = 0, W = 0 | share of the domain weight within 25 % |
|---|---|---|---|---|
| wetting (stage 1, gauge input) | K0 | **K3** (K3) | 45.5 min (truth 5.0) | 14 % |
| drying (stage 2, radar input, k_wet held) | K0 | **K1** (K3) | 23.0 min (truth 15.0) | 12 % |

- Stage 1, held-out loss: K0 0.02914, K1 0.02890, K2 0.02881, K3 0.02853. The gains are small (2 % of the loss) but the
  paired event-bootstrap intervals of every simpler rung against K3 exclude zero, so rule B1 returns K3. λ is at the
  lowest value of the grid in every rung.
- Stage 2 inherits the wrong k_wet and then also prefers a rung above K0 (K0 0.03760, K1 0.03667, K3 0.03655).
- So on a constant-k truth, with the measured input errors, the procedure "finds" a dependence of k on R and W that is
  not there. By rule B5 this would have been reported as new dynamics.

**Verdict.** FAIL on (a): **STOP.** Nothing is patched. (b)–(g) and the rungs allowed in A7 are not decided.

### The one diagnostic allowed after the failed check (2026-11-12, written before it is run)

**What.** Truth (a) again, same seed, with the ingredients of the fake world switched (`a6_diagnostic.py`):

| run | gauge input | radar input | noise and quantization |
|---|---|---|---|
| D0 | exact (the true 1 min rain) | exact (the true 5 min rain) | off |
| D1 | exact | exact | on |
| D2 | with its error (as in A6) | exact | on |
| D3 | exact | with its error (as in A6) | on |
| (A6 run) | with its error | with its error | on |

For every run: the rungs the two stages return, and what a plain K0 / K0 fit gives for 1 / k (on the gauge-input set with
the gauge input, and on all links with the radar input, both regimes free).

**Why.** To locate the cause: the procedure or code itself (D0 must return K0 and the true k, else the fault is there),
the noise and the quantization (D1), the error of the gauge input (D2), the error of the radar input (D3). The plain K0
fit shows whether the constant itself is still recovered when no richer rung is offered. Nothing is changed on the basis
of this diagnostic; the block stops after it.

**Result of the diagnostic (2026-11-12).** `outputs/reports/a6_diagnostic.md`. Truth (a), same seed, one replicate per row.

| run | gauge input | radar input | noise | wetting rung | drying rung | wetting: weight within 25 % | drying: weight within 25 % |
|---|---|---|---|---|---|---|---|
| D0 | exact | exact | off | K0 | K1 | 100 % | 100 % |
| D1 | exact | exact | on | K3 | K1 | 69 % | 100 % |
| D2 | with error | exact | on | K3 | K3 | 10 % | 18 % |
| D3 | exact | with error | on | K3 | K0 | 70 % | 100 % |
| A6 run | with error | with error | on | K3 | K1 | 14 % | 12 % |

A plain K0 / K0 fit, 1 / k in minutes (truth 5 and 15):

| run | gauge-input set, gauge rain: wetting / drying | all links, radar rain: wetting / drying |
|---|---|---|
| D0 | 5.0 / 15.0 | 5.1 / 14.8 |
| D1 | 5.5 / 14.4 | 5.2 / 14.8 |
| D2 | 3.8 / 20.8 | 5.2 / 14.8 |
| D3 | 5.5 / 14.4 | 9.9 / 14.5 |
| A6 run | 3.8 / 20.8 | 9.9 / 14.5 |

What it locates:
1. **The code and the model are not the cause.** With exact inputs and no noise (D0) the constants come back exactly
   (5.0 and 15.0 min) and wetting returns K0.
2. **The selection rule B1 is one cause.** It has no smallest effect: in D1 (exact inputs, only noise and quantization)
   K3 beats K0 by 0.2 % of the held-out loss (0.010903 against 0.010924), the gain has the same sign in most events, the
   paired interval excludes zero, and K3 is returned. In D0 drying returns K1 on a difference in the fifth decimal (the
   5 min radar input against the 1 min truth), although its k is within 25 % everywhere. A rule that asks only "is the
   difference distinguishable from zero" selects structure whenever the data are many.
3. **The error of the gauge input is the other cause, and the larger one.** With it (D2, A6 run) the returned k_wet is
   within 25 % on only 10–14 % of the domain weight, and even the plain constant moves (3.8 min for 5, and 20.8 min for
   15 in drying). The gauge resolves 6–12 mm/h per minute, so its 1 min series is spikes; the fit bends k(R, W) to absorb
   them. A wrong k_wet, held, then spoils stage 2.
4. **What survives:** the constant k_dry from all links with the radar input is 14.5–14.8 min in every run (truth 15),
   also with the full radar error. The constant k_wet from the radar input is right with an exact radar (5.2) and wrong
   with the radar error (9.9).

**The block stops here (2026-11-12).** Truths (a-lag), (b)–(g) were not run; the restrictions of (b), (f), (g), the rungs
allowed in A7 and the claims domain for A7 are not decided. Nothing was patched. Decisions for the review: whether B1 gets
a smallest effect (and which), and whether k_wet can be learned from the 1 min gauge input at all.

---

# The A6 rescue (2026-11-12, unattended): Deviations 5 and 6, then A6 again

The review read the A6 stop and its diagnostic. This block logs two deviations, reruns truth (a), and if it passes runs
(a-lag) and (b)–(g). **A7 (the real fit) is not run.**

## Deviation 5: the selection rule B1 gains a smallest effect (2026-11-12, logged before any run)

**What changes.** A richer rung is selected only if its grouped-CV error improves on the simpler rung by MORE than
**0.005 dB** AND the paired 90 % event-bootstrap interval of the difference excludes zero.

**Reason (given by the review).** With about 1.5 million minutes, negligible improvements are significant (diagnostic D0,
D1: K3 selected for 0.2 % of the loss). 0.005 dB is the materiality margin already frozen in rule B4, so one standard
governs both structure (B1) and closed forms (B4).

**How it is computed (fixed now, where the rule leaves room).**
- **The CV error in dB.** The loss of the fit is a mean Huber loss (dB², not dB). The CV error is
  e = √(2 · mean held-out Huber loss): it equals the RMS residual when the residuals are below the Huber threshold, and it
  keeps the Huber protection against the large path-term residuals of long links. The 0.005 dB margin and the paired
  interval are both taken on e (the interval: 1 000 event-bootstrap draws of e_simpler − e_richer).
- **"The simpler rung."** The ladder is walked once from K0: the selection starts at K0; each rung K1, K2, K3 in turn
  replaces the current selection only if it beats the CURRENT selection by more than the margin with an interval that
  excludes zero. (K1 and K2 are not nested; each is compared with what is selected when its turn comes.)
- λ per rung stays the one with the lowest held-out loss.

**This is a choice made after seeing a result** (the A6 run and its diagnostic). Disclosure: on the numbers already seen,
the stage-1 gain of K3 over K0 in the A6 run is 0.0025 dB on this scale (0.2414 against 0.2389 dB), and in D1 0.0001 dB;
so it is known in advance that the wetting ladder of those two runs returns K0 under the new rule. The conversion to dB
was not tuned to that: it is the plain reading of "dB" for a squared-error loss.

## Deviation 6: k_wet is handled by a sensitivity gate (2026-11-12, logged before any run)

**What changes.** The diagnostic showed that a constant k_wet is not recovered to 25 % from either input (3.8 min from the
gauge input, 9.9 min from the radar input, truth 5). Instead of a claim on k_wet, a gate decides whether k_wet matters:

- **(a) The gate, on truth (a)** (the A6 fake world, same seed): all links, radar input, K0 in both regimes, 1 / k_wet HELD
  at 2.5, 5 and 10 min (half the truth, the truth, twice the truth); k_dry and the F / P extension free (the extension
  started as in truth (b): F held, P at half its true increments). Reported per value: the grouped-CV error (dB), and
  1 / k_dry.
- **(b) PASS = "bounded nuisance"** if the CV error changes by less than 0.005 dB across the three values (largest minus
  smallest) AND 1 / k_dry is within 25 % of the truth at all three. Then, on real data, **k_wet is reported as the
  interval between its gauge-input estimate and its radar-input estimate, carried through every refit (k_dry is fitted at
  both ends), and never claimed as a discovery.** This is recorded as a claims restriction.
- **(c) FAIL** (k_wet matters): STOP and report. The rescue (an input-error-aware fit, or a simulation-based bias
  correction with its own fake check) is a decision for the review.

**How the procedure changes if the gate passes (fixed now).**
- Stage 1 (gauge-input set, gauge rain) still walks the wetting ladder, now under Deviation 5.
- If stage 1 returns K0: k_wet,gauge = its constant; k_wet,radar = the constant of a plain K0 / K0 fit on all links with
  the radar input. Stage 2 walks the drying ladder with k_wet held at k_wet,gauge, and the selected drying rung is refitted
  with k_wet held at k_wet,radar. **k_dry must be within 25 % at BOTH ends** to count as recovered.
- If stage 1 returns a rung above K0, that rung is held in stage 2 as before (no interval), and it is judged as a surface.
- In the PASS rules of A6, "k_wet within 25 %" for a truth whose wetting rung is K0 becomes "k_wet within 25 %, or governed
  by the gate" (the rung must still be K0).

**Reason.** A quantity that cannot be measured must not be claimed; but if the result of interest (k_dry) does not depend
on it inside the range it can lie in, it can be carried as a bounded nuisance.

**This is a choice made after seeing a result.** Disclosure: the diagnostic already showed 1 / k_dry of 14.5 min from the
radar input with 1 / k_wet at 9.9 min (a K0 fit, extension held), so one point of the gate is roughly known.

## A6 again under Deviations 5 and 6 (2026-11-12, written before any run)

**Question served.** Q2.

- **Order.** The gate; truth (a); then, only if (a) passes, (a-lag) and (b)–(g) exactly as written in the A6 entry (same
  fake world, same seeds, same truths, same flag, same extension start), with the selection of Deviation 5 and the k_wet
  handling of Deviation 6.
- **PASS of (a):** K0 returned in both regimes; 1 / k_dry within 25 % (at both ends of the k_wet interval); k_wet within
  25 % or governed by the gate. Else STOP, with one diagnostic.
- **(c), (d):** as written, with the rung now having to beat the margin. FAIL at the written size is a STOP. For (c) the
  wetting side passes with K0 and "within 25 % or governed by the gate". For (d) wetting is a surface (K2) and is judged
  as one.
- **Detectability (asked by the review; report only, fixed now).** The size of the dependence is scaled by a factor a, a = 1
  being the written truth:
  - k(W), drying: k_dry = (1/15)·(1 + a·W) / (1 + a), so that 1 / k_dry is 15 min at W = 1 dB for every a (a = 1 is truth
    (c)). Grid a = 0.1, 0.25, 0.5. k_wet = 1/5.
  - k(R), both regimes: k_wet = 0.1·(1 + a·R / 2), k_dry = 0.1 / (1 + a·R / 2) (a = 1 is truth (d)). Grid a = 0.1, 0.25, 0.5.
  "Detected" = the ladder returns the true rung for that regime. Reported: the smallest a detected per regime, with the
  ratio of k across the domain that it stands for (k(W = 2 dB) / k(W = 0); k(R = 5 mm/h) / k(R = 0)). One replicate per
  point; a gap in the grid (detected at a small a but not at a larger one) is reported as such.
- **The outputs of the first A6 run and of its diagnostic are superseded** (they were made with the old selection rule);
  they stay in the history at commits `e0e7b4d` and `28f15d9` and are listed in `outputs/SUPERSEDED.md`.
- Then STOP for review. A7 is not started.

**Result of the gate and of truth (a) under Deviations 5 and 6 (2026-11-12).** Script `a6_recovery.py`, report
`outputs/reports/a6_recovery.md`. Fake data only.

**The k_wet gate: PASS (k_wet is a bounded nuisance), but narrowly.**

| 1 / k_wet held (min) | CV error (dB) | 1 / k_dry (min, truth 15) | within 25 % |
|---|---|---|---|
| 2.5 | 0.24383 | 12.55 | yes |
| 5.0 | 0.24002 | 13.88 | yes |
| 10.0 | 0.24296 | 16.24 | yes |

CV error changes by 0.0038 dB across the three values (margin 0.005). 1 / k_dry moves from 12.5 to 16.2 min: it is NOT
independent of k_wet, it stays inside 25 % (the limits are 12.0 and 20.0 min).

**Truth (a): FAIL.**

| regime | rung returned (lowest CV) | gain of the best richer rung over K0 | 1 / k (min) | verdict |
|---|---|---|---|---|
| wetting | **K0** (K3) | 0.0026 dB (K3), under the margin | 3.7 (gauge input) / 9.9 (radar input), truth 5: governed by the gate | ok |
| drying | **K0** (K3) | 0.0028 dB (K3), under the margin | **11.6** with k_wet at its gauge estimate / 14.5 at its radar estimate, truth 15 | **11.6 is outside 25 %** (limit 12.0) |

- Deviation 5 does what it was written for: both ladders return K0 (no richer rung gains more than 0.0028 dB).
- The failure is the second half of the rule of Deviation 6: k_dry must be within 25 % at BOTH ends of the k_wet interval.
  With k_wet held at the gauge-input estimate (3.7 min) the drying constant is 11.6 min, 23 % too fast in time, 29 % too
  large in k.
- Noted, not explained yet: in the gate, k_wet held at 2.5 min (further from the truth) gave 12.5 min. The gate fits the
  F / P extension; truth (a) holds it at the truth.

**Verdict.** FAIL on (a): **STOP.** (a-lag), (b)–(g), the detectability sweep and the optional step 5 were not run.
Nothing is patched.

### The one diagnostic allowed after the failed check (2026-11-12, written before it is run)

**What.** On the same fake data of truth (a): all links, radar input, K0 in both regimes, 1 / k_wet HELD at 2.5, 3.73, 5,
7.5, 9.91 min, each once with the F / P extension held at the truth and once with it free (started as in truth (b)).
Per fit: 1 / k_dry, the grouped-CV error (dB), and for the free fits the fitted F knot values against the truth
(`a6_diagnostic2.py`).

**Why.** To locate the cause of the 11.6 min: (i) how 1 / k_dry depends on the held k_wet (smooth and one-sided, or
erratic); (ii) whether the free extension absorbs the error of k_wet (which would explain why the gate saw less
sensitivity than truth (a)), and at what cost to the F knots. Nothing is changed on the basis of this diagnostic; the
block stops after it.

**Result of the diagnostic (2026-11-12).** `outputs/reports/a6_diagnostic2.md`. Truth (a), the fake data of the A6 run,
all links, radar input, K0 in both regimes. 1 / k_dry in minutes (truth 15; within 25 % = 12.0 to 20.0):

| 1 / k_wet held (min) | extension held at the truth: 1 / k_dry | CV error (dB) | extension free: 1 / k_dry | CV error (dB) | free F knots, fitted / true |
|---|---|---|---|---|---|
| 2.5 | 10.9 (outside) | 0.2779 | 12.5 | 0.2438 | 0.77–0.89 |
| 3.73 (the gauge-input estimate) | **11.6 (outside)** | 0.2733 | 13.2 | 0.2412 | 0.77–0.92 |
| 5.0 (the truth) | 12.3 | 0.2700 | 13.9 | 0.2400 | 0.78–0.92 |
| 7.5 | 13.5 | 0.2667 | 15.1 | 0.2406 | 0.75–0.93 |
| 9.91 (the radar-input estimate) | 14.5 | 0.2659 | 16.2 | 0.2429 | 0.73–0.92 |

What it locates:
1. **1 / k_dry depends on the held k_wet smoothly and in one direction** (about +0.45 min per minute of 1 / k_wet), with
   or without a free extension. k_wet is a nuisance that shifts k_dry by a known, bounded amount; it is not harmless.
2. **The failure comes from holding the extension at the truth.** With the "true" F and P above the measured range, the
   drying constant is 18 % too fast even at the TRUE k_wet (12.3 min), and the CV error is 0.03 dB worse than with a free
   extension. The rain the fit sees carries the radar error, and F evaluated at a noisy R is not the F the data follow on
   average: the free extension settles 8–27 % below the true knots and the fit is better for it. So "F known everywhere"
   is not the easy case it was written as in truth (a): it is a harder case than the one A7 will run.
3. **With the extension free (the A7 configuration), 1 / k_dry is 13.2 min at the gauge-input end and 16.2 min at the
   radar-input end of the k_wet interval: inside 25 % at both.** This is a diagnostic, not a pass: the pre-registered
   truth (a) holds the extension, and it failed.
4. The free F knots are 8–27 % below the truth at every k_wet. This is what truth (b) was written to judge; it was not
   run, but these numbers say that a knot above the measured range of F will not be recovered to 25 % at every knot.

**The block stops here (2026-11-12).** Not run: (a-lag), (b)–(g), the detectability sweep, the optional step 5. Not
decided: the rungs allowed in A7, the claims domain. Nothing was patched. Decision for the review: whether the gating
truths (a), (c), (d) should free the extension (as A7 does), given that holding it at the truth is biased by the rain
error; and whether the bias of the F knots is then a stated restriction (no claim on F above its measured range).

---

# A6, final form (2026-11-13, unattended): Deviation 7, then the truths on fresh seeds

The review read the stop at truth (a) and diagnostic 2. **A7 (the real fit) is not run in this block.**

## Deviation 7: every gating truth runs the procedure exactly as A7 will (2026-11-13, logged before any run)

**What changes.** In every truth of A6 the F and P extensions above their measured ranges are FREE and fitted jointly with
k (started as written for truth (b): F held, P at half its true increments). No truth holds the extension at the truth.

**Reason (given by the review).** A fake check validates the procedure that will be applied. Holding the extension at the
truth is a different procedure, and diagnostic 2 showed it is also the harder and biased one (F evaluated at a rain that
carries the radar error).

**Disclosure.** The free-extension result on the fake data of the failed run is already known (diagnostic 2: 1 / k_dry of
13.2 and 16.2 min at the two ends of the k_wet interval, truth 15; F knots 8–27 % below the truth). So this deviation is
made knowing that it turns that failure into a pass on those data. For that reason **the old fake data are not used for
any verdict**: every truth below is drawn with a fresh seed (base 2200 instead of 1200).

**Consequences, recorded as claims restrictions for A7:**

- **R1.** F and P above their measured ranges are EFFECTIVE quantities for this rain input; no physical claim is made on
  them.
- **R2.** A dependence of k on R is claimed only inside F's measured range (up to about 3.2 mm/h); above it, k(R) and the
  free extension are not separable.
- **R3.** k_dry is reported with an interval that includes its spread across the k_wet interval (from the gauge-estimate
  end to the radar-estimate end), on top of the bootstrap.

**This is a choice made after seeing a result**, hence a deviation.

## A6 final: the truths, amended (2026-11-13, written before any run)

**Question served.** Q2.

Everything not named here stays as written in the entries "Step A6", "Deviation 5" and "Deviation 6": the fake world, the
truths and their numbers, the two stages, the selection with the 0.005 dB margin, k_wet as an interval when the wetting
ladder returns K0, the tail flag, one replicate per truth. The k_wet gate is not repeated (it passed, with a free
extension, and its verdict is not tied to the failed run's held extension).

- **Seeds.** Base 2200; every truth and every replicate has its own seed.
- **(a)** PASS: K0 in both regimes AND 1 / k_dry within 25 % at both ends of the k_wet interval (k_wet: governed by the
  gate). Else STOP, with one diagnostic.
- **(a-lag)** as written (truth with d = 2 min), extension free. Report.
- **(b)** (amended by the review): its criterion is now the rung and the recovery of k_dry, not the extension: "k_dry
  recovered" if K0 / K0 and 1 / k_dry within 25 % at both ends. The error of every extension knot is reported as
  information; it feeds R1. With Deviation 7, (b) is the same procedure as (a) on another draw: it is a second replicate
  of (a) that also prints the knots.
- **(c)** PASS: drying K1, wetting K0, k_dry within 25 % on at least 80 % of the domain weight at both ends of the k_wet
  interval. FAIL is a STOP.
- **(d)** PASS: K2 in both regimes, each within 25 % on at least 80 % of the domain weight. **Amendment, written now and
  following from R2:** the weight is taken over the domain cells inside F's measured range (the R columns up to the class
  2–5 mm/h, whose centre 3.16 mm/h is inside 3.2). Above it k(R) is not claimed, so it is not judged. The share on the
  whole domain is reported next to it. FAIL is a STOP.
- **(d-high)** (new, asked by the review; tests R2): k depends on R only ABOVE 3.2 mm/h, with the form of (d):
  k_wet = 0.1·(1 + max(R − 3.2, 0) / 2), k_dry = 0.1 / (1 + max(R − 3.2, 0) / 2). Report only: the rung each ladder returns
  (K2 = the dependence is detected; K0 = it is not), the recovery of k inside the measured range (where the truth is the
  constant 0.1), and the extension knots (does the extension absorb the dependence).
- **(e), (f), (g)** as written, extension free (also in the refit of (f) without the flagged events).
- **Detectability (asked by the review; replaces the sweep of the previous block).** Two forms, size a:
  - k_dry(W): k_dry = (1/15)·(1 + a·W) / (1 + a), k_wet = 1/5. Ratio of k at the domain ends: k(W = 2 dB) / k(W = 0) = 1 + 2a.
  - k(R) inside the measured range: k_wet = 0.1·(1 + a·min(R, 3.2) / 2), k_dry = 0.1 / (1 + a·min(R, 3.2) / 2) (constant
    above 3.2 mm/h). Ratio: k(3.2) / k(0) = 1 + 1.6a for wetting, its inverse for drying.
  - Sizes a = 1, 0.5, 0.25, 0.1, tried from the largest; 5 replicates per size. "Detected" at a size = the ladder returns
    the true rung (K1 for k_dry(W); K2 for k(R), wetting and drying counted apart) in at least 4 of the 5 replicates.
    To save time, written now: the replicates of a size stop as soon as the outcome is decided for every regime of the form
    (4 hits or 2 misses), and a form's sweep ends at the first size at which no regime is detected. The answer per regime =
    the smallest size detected, given as the ratio of k.
- **Rungs allowed in A7:** a rung is allowed for a regime if its truth passed here: wetting K0 (a), K2 (d); drying K0 (a),
  K1 (c), K2 (d). Wetting K1 and K3 in either regime have no truth and stay not allowed.
- FAIL on (c) or (d) is a STOP. (b), (f), (g), (d-high) give restrictions. Then STOP for review; A7 is not started.

**Result of A6 final (2026-11-13).** Script `a6_recovery.py`, report `outputs/reports/a6_recovery.md`. Fake data only,
fresh seeds (base 2200), extension free in every truth.

| truth | regime | true rung | rung returned | recovery | verdict |
|---|---|---|---|---|---|
| (a) | wetting | K0 | K0 (best richer rung +0.0013 dB) | 1 / k_wet 3.3 (gauge) / 3.1 (radar) min, truth 5: governed by the gate | PASS |
| (a) | drying | K0 | K0 (best richer rung +0.0013 dB) | 1 / k_dry 17.2 / 17.0 min at the two ends, truth 15 | PASS |
| (a-lag) | | | | the rule returns d = 2 for the radar input and d = 2 for the gauge input (truth 2) | report: the rule works |
| (b) | wetting | K0 | K0 | 1 / k_wet 3.3 / 3.3 min: governed by the gate | k_dry recovered |
| (b) | drying | K0 | K0 | 1 / k_dry 16.7 / 16.7 min, truth 15 | k_dry recovered |
| (c) | wetting | K0 | K0 | 1 / k_wet 3.5 / 3.7 min: governed by the gate | ok |
| (c) | drying | K1 | **K0** | 18 % of the domain weight within 25 % (needs 80 %) | **FAIL** |

- **Truth (a) PASSES on fresh data**, and (b), the same procedure on another draw, agrees: K0 in both regimes, 1 / k_dry
  11–15 % too long (17.2 and 16.7 min for 15), the same at both ends of the k_wet interval.
- k_wet: both inputs give 3.1–3.7 min for a true 5 in three draws. In these draws the two estimates agree with each other
  and are both about 30 % too fast: **the interval between them does not contain the truth.** (In the first fake set
  they were 3.7 and 9.9.) Recorded as a fact about the nuisance interval, not acted on.
- (a-lag): the loss has its minimum at d = 2 for both inputs and the paired interval of loss(0) − loss(2) excludes zero.
- (b), extension knots: listed in the report and in `a6_recovery_extension.csv` (information for R1).
- **Truth (c) FAILS.** The true rung K1 has the lowest held-out error, and its gain over K0 has an interval that excludes
  zero (0.0002 to 0.0036 dB), but the gain is **0.0019 dB, below the 0.005 dB margin** of Deviation 5. So the ladder
  returns K0, and a constant (16.8 min) is within 25 % of the true k_dry on only 18 % of the domain weight. The written
  dependence is not small: k_dry triples from W = 0 to W = 2 dB.

**Verdict.** FAIL on (c): **STOP.** Not run: (d), (d-high), (e), (f), (g), the detectability study, the optional step.
Nothing is patched. One finding already follows without a further run: **at the 0.005 dB margin the ladder cannot return
a k_dry that triples across the drying domain**, so the smallest detectable k_dry(W) ratio is above 3.

### The one diagnostic allowed after the failed check (2026-11-13, written before it is run)

**What.** On the fake data of truth (c): all links, radar input, k_wet held at its gauge-input estimate, extension free;
drying K0 and drying K1 (λ = 1e-4, the one the CV chose) fitted on all events (`a6_diagnostic3.py`). Reported:
(i) the fitted K1 curve against the true k_dry(W) at the W knots, and the share of the domain weight within 25 % that K1
WOULD have had; (ii) the error √(2·mean Huber loss) of both fits, in sample, on: all 5 min values; the links below 1 km;
the links below 1 km in the 60 min after the last wet bin; and the same three sets with the rainy part of the event left
out.

**Why.** To locate why a threefold change of k_dry is worth only 0.002 dB: is the K1 fit itself good (then the margin is
simply larger than the footprint of the dependence in the loss), and is the footprint diluted by where the loss is
measured (all links and all minutes, most of them unaffected by k_dry)? Nothing is changed on the basis of this
diagnostic; the block stops after it.

**Result of the diagnostic (2026-11-14).** Script `a6_diagnostic3.py`, report `outputs/reports/a6_diagnostic3.md`. Fake
data only. The stage 1 fit was repeated and gives the 1 / k_wet of the A6 final run (3.5387 min), so these are the fits
of that run.

| W (dB) | true 1 / k_dry (min) | K1 fit (min) | K0 fit (min) | share of the domain minutes from this knot to the next |
|---|---|---|---|---|
| 0 | 30 | 34.3 | 16.8 | 86 % |
| 0.5 | 20 | 21.5 | 16.8 | 4 % |
| 1 | 15 | 14.3 | 16.8 | 8 % |
| 2 | 10 | 7.8 | 16.8 | 1 % |

| in-sample error √(2·mean Huber loss) | share of all values | K0 (dB) | K1 (dB) | gain (dB) | share of the total loss drop |
|---|---|---|---|---|---|
| all 5 min values | 100 % | 0.2344 | 0.2319 | 0.0025 | 100 % |
| links below 1 km | 22 % | 0.2111 | 0.2073 | 0.0038 | 30 % |
| links below 1 km, 60 min after the last wet bin | 0.8 % | 0.1679 | 0.1614 | 0.0065 | 1.4 % |
| all, after the last wet bin | 9.8 % | 0.1514 | 0.1491 | 0.0023 | 5.9 % |
| links below 1 km, after the last wet bin | 2.3 % | 0.1534 | 0.1508 | 0.0027 | 1.6 % |

(The sixth set of the written plan, the 60 min tail with the rainy part left out, is the third set again by construction.)

- **The K1 fit itself is good.** It follows the true k_dry(W) within 25 % up to W = 1 dB and would have had **97 %** of the
  domain weight within 25 % (the rule needs 80 %); K0 has 18 %. The failure is in the selection, not in the fit.
- **The footprint of the dependence in the loss is small everywhere, not only diluted.** Even on the most favourable
  part, the short links in the 60 min after rain, K1 gains 0.0065 dB in sample; on all values 0.0025 dB in sample and
  0.0019 dB held out. The margin of 0.005 dB is larger than what a threefold k_dry(W) is worth on the whole-event loss.
- **Most of the drop is inside the rain, not in the tails:** 94 % of the loss drop comes from the bins up to the last wet
  bin, 6 % from the bins after it. The tails after the last wet bin are 10 % of the values.
- 86 % of the true drying minutes of the domain lie below W = 0.5 dB, where a constant fitted to everything (16.8 min)
  is about twice too fast against the true 30 min.

**STOP for review.** Nothing was changed on the basis of this diagnostic: the margin, the loss and the rule for (c) stand
as written. Not run: (d), (d-high), (e), (f), (g), the detectability study, the optional step. A7 is not started.
One code correction, with no effect on any number already reported: `a6_recovery.gain_of` read the column `select` as
`cv.select`, which in pandas 3.1 is a DataFrame method; it now reads `cv["select"]`. The function is only used by the
detectability study, which has not run.

---

# S1: signal against spurious gain under targeted losses (2026-11-14, unattended)

The review read the stop at truth (c) and diagnostic 3. **A7 (the real fit) is not run in this block.**

## Review note on the failure of truth (c) (2026-11-14, logged before any run)

The failure of (c) is accepted as diagnosed. The whole-series loss cannot separate a k_dry(W) that triples (held-out gain
0.0019 dB) from the gains that noise alone makes on a constant truth (0.0026–0.0028 dB in the first fake set, 0.0013 dB
in the fresh one). Nothing is changed retroactively: the verdicts of A6 final stand as written.

## Deviation 8: R3 revised, k_wet is not identified (2026-11-14, logged before any run)

**What changes.** In the fresh draws of A6 final both estimators of 1 / k_wet gave 3.1–3.7 min for a true 5: the interval
between the gauge-input and the radar-input estimate did not contain the truth. So that interval is not a bound.
**R3 (revised):** k_wet is NOT IDENTIFIED. k_dry is reported as a function of an ASSUMED 1 / k_wet over 2.5–10 min (the
range over which the gate of Deviation 6 showed the CV error to be insensitive), plus the bootstrap. No claim is made on
k_wet. **This is a choice made after seeing a result**, hence a deviation.

## S1: definitions and the adoption rule (2026-11-14, written before any code is run)

**Question served.** Q2 (what is k?): is there a held-out loss on which a real dependence of k_dry on W gains more than
noise does?

**Fake world.** That of A6 (fake6.py), fresh seeds (base 3200; every truth and replicate its own). Truth (a): k_wet = 1/5,
k_dry = 1/15. Truth (c): k_wet = 1/5, k_dry = (1 + W) / 30. Five replicates each. Extension free (Deviation 7).

**The fits (the same for every loss; only the held-out SCORE differs).** Per replicate:
- k_wet: one fit on the gauge-input set of the learning set with the gauge input, wetting K0, drying K1, λ = 1e-4,
  started as in A6 final (the fit the wetting ladder returned in every A6 final truth). 1 / k_wet is held at this estimate;
  the extension of this fit is the start of the next ones. The wetting ladder is not walked (it is not the question).
- Drying K0, and drying K1 at λ = 1e-4, 1e-3, 1e-2 (K1 started from the K0 fit): all links, radar input, trained on the
  loss of A5 (Huber 0.3 dB on the counted 5 min values), 5 folds grouped by event (events sorted by start, dealt
  round-robin), fold refits started from the fit on all events. Exactly the steps of stage 2 of `ladder.py`.
- Error on a set of held-out 5 min values = √(2 · mean Huber loss) in dB. **Gain = error(K0) − error(K1)**, K1 at the λ
  with the lowest held-out error ON THAT SAME SET (as the ladder chooses λ).

**The three losses (sets of held-out 5 min values).**
- **L-all:** every counted held-out 5 min value (the current rule).
- **L-dry:** the counted held-out 5 min values of a link-event from the bin after its last wet bin (`last_bin` of the
  data layer) to 120 min after it (24 bins), in which the path is dry by the rain reference: the radar input of the
  link-event, as the fit sees it, is below 0.1 mm/h in that bin (the wet threshold of the data layer, A4 rule 5). All
  links (with a dry path the length does not enter).
- **L-dryhigh:** L-dry restricted to the segments (one per link-event) whose level at the end of the rain is at least
  1 dB. W is not observed, so the level is defined model-free: the measured A − c of the first 5 min bin after the last
  wet bin (the path is dry there, so A − c = W + noise); that bin must be counted and radar-dry, else the segment is left
  out. Stated limit: the segments are chosen on a noisy reading that is also one of the scored values; both rungs are
  scored on the same values, and what this does to a constant truth is exactly what the (a) replicates measure.

**The two variants.**
- **current:** the learning set (the 14 TRAIN events with a gauge ratio).
- **extended:** the learning set plus the dry-path windows of the other TRAIN events (g_e = 1; the branch dataset holds 51
  of the 53 TRAIN events: 14 + 37). Of an added link-event only the L-dry values count in the training loss and in every
  score; the model is still run through its rain with the radar input, to arrive at a level at the end of the rain.
  Folds: all events, dealt the same way. Stage 1 (k_wet) does not use the added events.
  **In the fake world the radar of an added event reads 2.5 times the true rain** (E1; on top of the T1 error): the true
  rain of an added link-event is its radar value / 2.5, and the fit sees the radar value.
- **The fake check of the extension (its own rule):** on the 5 replicates of truth (a), extended variant, the drying
  constant of the K0 fit must be within 25 % of the truth (1 / k_dry in 12.0–20.0 min) in 5 of 5. If not, the extended
  variant is NOT ELIGIBLE for adoption, whatever its ratio. Reported besides: 1 / k_dry of the current variant on the same
  data, and the coverage gain = the number of L-dryhigh segments and values, extended against current (fake world, mean of
  the (c) replicates; real attenuation is not opened for this).

**Separability and adoption (the rule, written now).** For each of the 6 combinations (loss, variant):
min_c = the smallest of the 5 gains on (c); max_a = the largest of the 5 gains on (a). **Separable if min_c > max_a**
(so all 5 of 5 (c) gains exceed every (a) gain). Ratio = min_c / max_a (if max_a <= 0 and min_c > 0: ratio = infinite,
ties broken by the larger min_c; if min_c <= 0: not separable). **Adopted: the eligible combination with the largest
ratio, if that ratio is above 1.** Nothing else decides.

**Deviation 9 (comes into force ONLY if a combination is adopted).** The drying rung selection uses the adopted loss (and
the adopted variant as the learning set of stage 2): a richer drying rung replaces the current one only if its gain on
the adopted loss is above **margin = max_a on that loss** (not below 0; a measured noise floor, not a chosen number) and
the paired 90 % event-bootstrap interval of the gain excludes zero. The same margin serves every step of the drying
ladder (measured for K1 over K0 only: a stated limit). Wetting keeps the rule of Deviation 5.

**If nothing is separable.** Truth (c) is run at larger sizes in the family of the detectability study,
k_dry = (1/15)·(1 + a·W) / (1 + a): ratio k(W = 2 dB) / k(W = 0) = 5 (a = 2) and 10 (a = 4.5), 5 fresh replicates each,
against the same (a) gains. Reported: the smallest ratio that separates on the best loss (the combination with the
largest ratio at that size, eligible ones only). Then STOP: that is the detection limit and the answer to Q2.

**If adopted (step 3, fresh seeds, base 3300).** (c) again under Deviation 9 (PASS as written in A6 final: drying K1,
wetting K0, k_dry within 25 % on at least 80 % of the domain weight; with Deviation 8 the drying fit is judged with k_wet
at its gauge-input estimate and at its radar-input estimate as before, both must hold); then (d), (d-high), (e), (f), (g)
and the detectability study as written in A6 final, with the drying selection of Deviation 9. For (f) the spurious gain
on the adopted loss is reported against the margin. FAIL on (c), (d) or (f) (spurious k_dry) at the written sizes is a
STOP. Then STOP for review before A7.

**S1, interruption and resume (2026-11-14, written before the resume).** The first S1 run was stopped by the machine
(low memory) after truth (a), replicates 0–2 were cached; replicate 3 was cut off and is made again from scratch. The
resume changes only how the run is executed, no seed, setting, loss or rule: every replicate runs in its own process, one
at a time, so its arrays are freed when its numbers are saved; inside a replicate the arrays of stage 1 and of each
variant are released when no longer needed; the peak memory of every replicate is logged; before a replicate starts the
free memory is checked and, if it is below 2 GB or below the largest peak seen, the run stops cleanly with what is cached.
Check that no number moved: the "current" gains of (a) replicate 3 printed by the interrupted run (L-all +0.00004, L-dry
+0.00017, L-dryhigh +0.00291 dB; 1 / k_dry 13.9 min) must come back the same.

**Result of S1 (2026-11-14).** Script `s1_separability.py`, report `outputs/reports/s1_separability.md`. Fake data only.
The run was finished in a terminal by the students after two stops by the machine; checked afterwards: the code and the
config are identical to commit `8a6fa71`, 60 rows (2 truths × 5 replicates × 2 variants × 3 losses), seeds 3200–3204 for
(a) and 3210–3214 for (c). Peak memory per replicate 2.20 GB (logged from (a) replicate 3 on).

Held-out gain of drying K1 over K0 (dB), smallest to largest of 5 replicates:

| loss | variant | (c) gains | (a) gains | ratio | separable |
|---|---|---|---|---|---|
| L-all | current | −0.00015 to 0.00144 | −0.00011 to 0.00014 | below 0 | no (4 of 5) |
| L-dry | current | 0.00076 to 0.00311 | −0.00027 to 0.00017 | 4.56 | yes |
| L-dryhigh | current | 0.01327 to 0.01904 | 0.00050 to 0.00291 | 4.55 | yes |
| L-all | extended | 0.00056 to 0.00175 | −0.00012 to 0.00012 | 4.65 | yes |
| L-dry | extended | −0.00063 to 0.00079 | −0.00061 to 0.00000 | below 0 | no (3 of 5) |
| **L-dryhigh** | **extended** | **0.01337 to 0.01785** | **0.00046 to 0.00195** | **6.86** | **yes** |

- **Fake check of the extension (radar of the added events 2.5 times too high): PASS.** 1 / k_dry of the K0 fit on (a):
  15.4, 16.9, 14.5, 13.7, 15.0 min (truth 15), 5 of 5 within 25 %; 0.2–0.3 min below the current variant on the same data.
- **Coverage gain at a level of at least 1 dB is small:** L-dryhigh has 101 link-events of 10 events (2 207 values) in the
  current variant and 106 of 13 events (2 322 values) in the extended one (fake world, mean of the (c) replicates). L-dry
  itself doubles (88 611 → 189 039 values, 14 → 51 events). The added events hold little water at the end of their rain in
  the fake world, because their true rain is the radar / 2.5.
- On L-dryhigh the gains on (c) are about ten times those on L-all, but so is the noise floor: on a constant truth K1
  always gains there (0.0005–0.0029 dB), the effect of choosing the segments on a noisy reading that is also scored.
- Stated limits: the adopted combination is ahead of three others (ratios 4.55–4.65) by a margin that rests on the largest
  of five (a) gains; and L-dryhigh rests on about 100 link-events of 10–13 events.

**Verdict by the rule written before the run: ADOPTED, L-dryhigh in the extended variant. Deviation 9 is in force:
margin = 0.00195 dB.**

## Step 3 under Deviation 9: what is fixed before the code is written (2026-11-14)

**Question served.** Q2. Everything is as written in "A6 final" and in the S1 entry; the points below settle what those
texts leave open now that the learning set of stage 2 is the extended one.

- **Fake world.** All TRAIN events of the branch (51), as in S1: the radar of the 37 added events reads 2.5 times the
  true rain. Seeds: base 3300 (+ position of the truth; detectability as in A6 final with this base).
- **Stage 1 (wetting):** unchanged, gauge-input set of the 14 learning events, selection of Deviation 5 (0.005 dB on the
  whole-series loss).
- **Stage 2 (drying):** all links, radar input, the learning set plus the L-dry values of the added events (training
  loss as in S1). Every rung and λ gets its held-out error on L-dryhigh (5 folds over all events); λ per rung = the
  lowest of these; the ladder is walked from K0 with margin 0.00195 dB on L-dryhigh and the paired 90 % event-bootstrap
  interval excluding zero. k_wet as an interval as before (the selected rung is refitted with k_wet at its radar-input
  estimate, which is a plain K0 / K0 fit on the same stage-2 data).
- **Judging stays on the learning set:** the domain weight (minutes of the true state, short links), the after-rain
  residual of (e) and the tail flag of (f) use the link-events of the 14 learning events, as written.
- **(f):** the 3 events with unseen rain are drawn among the 14 learning events (20 %, as written). Reported: the gain of
  the best richer drying rung on L-dryhigh against the margin. STOP if the verdict is "spurious k_dry" (drying not K0, or
  1 / k_dry outside 25 %).
- **Execution:** one process per truth or replicate, cached, peak memory logged, clean stop on low memory (as in S1).

**Step 3, first attempt (2026-11-14).** The run was stopped by the machine (low memory) inside truth (c), before its
selection and judging; nothing of step 3 is cached and there is no verdict. Its log shows the drying ladder of (c) on
L-dryhigh up to the second λ of K3: gain over K0 of K1 0.0135 dB, K2 0.0059 dB, K3 0.0136 dB (margin 0.00195 dB); the
wetting ladder returned K0. Also recorded: the interpreter of the `cmlpipe` environment must be started with the
environment activated (its `Library\bin` on PATH), otherwise numpy's BLAS calls crash; this concerns execution only.

## Deviation 10: non-nested rungs (2026-11-15, logged before step 3 is run)

**What changes (text of the review).** "Non-nested rungs. K1 and K2 are each compared with K0 on the adopted loss. If
neither beats K0 by the margin, K0. If one or both do, take the one with the larger gain. If both beat K0 and differ from
each other by less than the margin, the result is 'dependence detected, attribution W vs R not resolved', and K3 is tried
against the better one. K3 is selected only if it beats the selected rung by the margin."

**Reason (given by the review).** The sequential walk tries K1 before K2, so a true R-dependence could be absorbed by K1
(in (c), K2 gained 3 times the margin on a truth without R-dependence).

**Disclosure.** This deviation is made after seeing the partial log of truth (c) of the stopped step 3 run (seed 3300):
K1 gain 0.0135 dB, K2 gain 0.0059 dB, K3 0.0136 dB on L-dryhigh. It does not change the outcome of (c) on those numbers:
K1 − K2 = 0.0076 dB, above the margin, and K3 gains 0.0001 dB over K1. Truth (c) of step 3 keeps its seed: it never
produced a verdict, and the rule is not tuned to make it pass. **A choice made after seeing a result**, hence a deviation.

**How it is computed (fixed now, where the text leaves room; the reading is this log's, flagged for the review).**
- It applies to the DRYING ladder of step 3 and A7 (the ladder selected on the adopted loss). Wetting keeps the walk of
  Deviation 5.
- "Beats by the margin" is the test of Deviation 9: gain on L-dryhigh above 0.00195 dB AND the paired 90 %
  event-bootstrap interval of the gain excludes zero.
- "Differ from each other by less than the margin": |gain(K1) − gain(K2)| < 0.00195 dB (no interval).
- K3 is tried against the selected rung whenever K1 or K2 was selected (resolved or not); it is not tried if K0 stays.
- The four outcomes, reported in a new column `attribution` next to the rung:
  1. neither beats K0 → **K0**, "no dependence";
  2. one is selected and the attribution is resolved → **K1** "W" or **K2** "R";
  3. both beat K0 and are closer than the margin → the better one is returned as the rung, with **"dependence detected,
     attribution W vs R not resolved"**. For the PASS rules of (c) and (d) the returned rung must still be the true one,
     and an unresolved attribution is reported next to the verdict;
  4. K3 beats the selected rung → **K3**, "W and R".
- Unit test, written with the code: one toy case per outcome (`s3_selection_test.py`).

**Result of step 3 so far (run 2026-11-15 from a terminal; logged 2026-11-15).** Script `s3_recovery.py`, report
`outputs/reports/s3_recovery.md`. Fake data only, seeds 3300 (c) and 3301 (d), code as committed in `9e5b274`
(Deviations 9 and 10). One process per truth; peak memory 2.84 and 2.86 GB; 68 and 48 min.

| truth | regime | true rung | rung returned | recovery | verdict |
|---|---|---|---|---|---|
| (c) | wetting | K0 | K0 (K3 +0.0014 dB, under 0.005) | 1 / k_wet 3.5 (gauge) / 4.7 (radar) min, truth 5: governed by the gate | PASS |
| (c) | drying | K1 | **K1**, attribution "W" | 97 % / 97 % of the domain weight within 25 % | PASS |
| (d) | wetting | K2 | **K0** | 12 % of the domain weight within 25 % | **FAIL** |
| (d) | drying | K2 | **K0**, "no dependence" | 93 % / 93 % of the domain weight (whole domain 92 %) | **FAIL** (the rung) |

- **(c) PASSES.** On L-dryhigh (2 409 values of 109 link-events) K1 gains 0.01348 dB over K0 (interval 0.0089–0.0204;
  margin 0.00195), K2 gains 0.00597 dB, K3 adds 0.00011 dB to K1. K1 − K2 = 0.0075 dB, above the margin: resolved, "W".
  The fitted K1 is within 25 % of the true k_dry(W) on 97 % of the domain weight at both ends of the k_wet interval.
- **(d) FAILS on both rungs.** Drying: on L-dryhigh (1 728 values of 82 link-events) K1 and K2 are both WORSE than K0
  (−0.0033 dB each), so K0 is returned; the constant (9.5 / 10.1 min for a true 10 at R = 0) is within 25 % of the true
  k_dry on 93 % of the domain weight. Wetting: the true K2 gains 0.0016 dB on the whole-series loss of the gauge-input
  set (K3 0.0032 dB), under the 0.005 dB margin of Deviation 5, and the constant K0 is within 25 % on 12 % of the weight.

**Verdict.** FAIL on (d): **STOP** (the script stopped by the rule; not run: (d-high), (e), (f), (g), detectability).
Nothing was patched.

## Deviation 11: scope narrowed after truth (d) (2026-11-15, logged before any further run)

**Text of the review.** "Scope narrowed after truth (d). (d) cannot pass by construction under the adopted rules:
(1) the adopted drying loss L-dryhigh scores only after-rain time (R < 0.1 mm/h), so an R-dependence of k_dry cannot
appear on it; (2) k_wet is NOT IDENTIFIED (R3), so a wetting ladder that must detect R-dependence contradicts R3.
Response: the claims are narrowed, no criterion is loosened.
- Wetting: K0 only, reported over 1/k_wet = 2.5–10 min (R3). The wetting ladder is removed.
- Drying: the ladder is K0 vs K1 only (k_dry as a function of W, after rain). K2 and K3 are removed.
- New restriction R4: no dependence of k on R is claimed. k_dry is the drying law after rain (R = 0). A true k(R) of the
  size in (d) goes undetected, and the drying constant is still recovered within 25 % on 93 % of the domain weight.
- R2 is superseded by R4.
- Truth (d) becomes a robustness check: PASS if the reduced procedure returns K0 for drying (no spurious W-dependence)
  and k_dry within 25 % on at least 80 % of the domain weight. Re-judge the cached (d) result under this rule. Do not
  refit it.
- (d-high) is judged the same way: PASS if no spurious K1 appears."

**Disclosure.** This deviation is made after seeing the results of (c) and (d) of step 3 (the entry above): (c) passed
with K1; in (d) both ladders returned K0, the drying constant was within 25 % on 93 % of the domain weight and K1 was
0.0033 dB WORSE than K0 on L-dryhigh. So it is known in advance that the cached (d) passes the new robustness rule.
**A choice made after seeing a result**, hence a deviation. The stop rule's one diagnostic after the failed (d) is not
used: the review located the cause by construction.

**How it is computed (fixed now, where the text leaves room; this log's reading, flagged for the review).**
- **Stage 1** fits wetting K0 only (drying K1 as a nuisance, λ by the CV as before): it gives the gauge-input estimate of
  k_wet and the start of the extension. No wetting rung is compared. In the fake checks the drying fit is still made with
  k_wet at its gauge-input estimate and refitted at its radar-input estimate, and both must hold (as in every truth so
  far); the report over an assumed 1 / k_wet of 2.5–10 min is the form of the claim in A7 (R3).
- **Stage 2** fits drying K0 and K1 only. K1 replaces K0 by the test of Deviation 9 (gain on L-dryhigh above 0.00195 dB
  and the paired 90 % interval excludes zero). Deviation 10 has nothing left to decide (K2 and K3 are gone); its code and
  test stay.
- **The cached fits of (c) and (d) are kept**, not refitted: in both the wetting ladder had returned K0, and the K0 and K1
  drying fits do not depend on the richer rungs that were also tried, so they ARE the fits of the reduced procedure.
  (c) is re-judged: drying K1 and at least 80 % of the domain weight within 25 %. (d) is re-judged by the rule above. Their
  tables keep the K2 and K3 rows of the run, which no longer take part.
- **Wetting is not judged** in any truth (K0 by construction; k_wet not identified, R3).
- **(d), (d-high):** PASS if drying returns K0 and k_dry is recovered. For (d): within 25 % on at least 80 % of the domain
  weight, at both ends of the k_wet interval, with the share as it was computed in the cached run (the cells inside F's
  measured range: 93 %; the whole domain, 92 %, is printed next to it). For (d-high) the truth is the constant 0.1 per min
  inside the measured range, so k_dry is judged as a number (1 / k_dry within 25 % of 10 min at both ends).
- **(e)** report only, as written. **(f)** "spurious" if drying is not K0 or 1 / k_dry is outside 25 %; "restored" if K0
  and within 25 % with the flagged events excluded. **(g)** "corrupted" if drying is not K0 or 1 / k_dry is outside 25 %
  (the wetting half of the old rule falls away with R3).
- **Detectability:** only k_dry(W) (the k(R) form falls away with R4): the smallest ratio k(W = 2 dB) / k(W = 0)
  detected (K1 returned) in at least 4 of 5 replicates, sizes and seeds as written.
- **STOP rules:** FAIL on (c), (d) or (d-high), or a spurious k_dry in (f). (g) and (e) give restrictions or reports.
- Unit test, written with the code: the drying ladder compares K1 with K0 and nothing else.
- **Execution of the rest of step 3** (asked by the review): one detached process on this machine, output in
  `outputs/reports/s3_terminal.log`, one process per truth inside it, from the cache.

**Review of Deviation 11's readings (2026-11-15).** The four readings fixed above where the review's text left room were
read and ACCEPTED by the review before the rest of step 3 was launched: k_wet in the fake checks (the drying fit judged
with k_wet at its gauge-input and its radar-input estimate), (d-high) judged on 1 / k_dry as a number, (g) judged on
drying only, and the STOP rules (FAIL on (c), (d) or (d-high), or a spurious k_dry in (f)).

**Result of step 3 under Deviation 11 (2026-11-15).** Script `s3_recovery.py`, report `outputs/reports/s3_recovery.md`,
run log `outputs/reports/s3_terminal.log`. Fake data only; seeds 3300–3304; code as committed in `0c8cd3f`. (c) and (d)
are the cached fits, judged again and not refitted; (d-high), (e), (f) were run as one detached process (one child process
per truth). Only drying is judged; margin 0.00195 dB on L-dryhigh.

| truth | true drying rung | returned | K1 gain on L-dryhigh (dB) | recovery of k_dry (k_wet at gauge / radar estimate) | verdict |
|---|---|---|---|---|---|
| (c) | K1 | K1 | +0.01348 | 97 % / 97 % of the domain weight within 25 % | PASS |
| (d) | K2, outside the ladder (R4) | K0 | −0.00332 | 93 % / 93 % of the domain weight (whole domain 92 %) | PASS (robustness) |
| (d-high) | K0 inside the measured range | K0 | −0.00003 | 1 / k_dry 8.9 / 9.9 min, truth 10 | PASS |
| (e) two stores | none | **K1** | +0.01554 | 1 / k_dry 39.4 / 43.4 min at W = 0 | report |
| (f) unseen rain in 3 events | K0 | **K1** | **+0.00309** (interval 0.00280–0.00345) | 1 / k_dry 16.6 / 17.3 min at W = 0, truth 15 | **spurious k_dry** |
| (f), flagged events excluded | K0 | K0 | +0.00137 (0.00069–0.00364) | 1 / k_dry 12.4 / 13.5 min, truth 15 | restored by the exclusion |

- **(d-high) PASSES:** no spurious K1 (871 scored values of 43 link-events; K1 gains nothing), the constant is recovered.
- **(e), report:** on a two-store truth the one-state ladder returns K1 with a gain of 0.0155 dB, as large as the gain of
  the true K1 in (c) (0.0135 dB). The residual in the 30 min after rain, highest minus lowest third of preceding rain at
  matched W, is +0.014 dB (rule B3 asks for more than 0.10 dB). **So a returned K1 does not tell a k_dry that depends on W
  from a second, slow store, and the after-rain residual does not tell them apart either at this size.** Reported, as the
  rule says; proposed to the review as a restriction on what a K1 result may be called.
- **(f): SPURIOUS.** With unseen rain of 1 mm/h for 30 min after the last wet bin in 3 of the 14 learning events, K1 gains
  0.00309 dB on L-dryhigh, above the margin of 0.00195 dB, with an interval that excludes zero: K1 is returned on a
  constant truth. The scored set swells to 6 733 values of 297 link-events (the unseen rain lifts the first dry reading
  above 1 dB) and its error doubles (0.43 dB against about 0.2 dB). The fitted K1 is still within 25 % of the true constant
  on 90 % / 95 % of the domain weight; the failure is the rung.
- **The flag works and the exclusion restores K0:** the tail flag (defined before use, model-free) flags exactly the 3
  changed events and no other (3 of 3, 0 of 10 false). Without them K1 gains 0.00137 dB, under the margin, K0 is
  returned, and 1 / k_dry is 12.4 / 13.5 min for a true 15 (inside 25 %, the lower one narrowly: the limit is 12.0).
- As the review expected, the targeted loss is where unseen water acts: the margin, measured on clean constant truths,
  does not cover it.

**Verdict.** Spurious k_dry in (f): **STOP** by the rule. Not run: (g), the detectability study. Nothing is patched.
**The one diagnostic allowed after a failed check is not used:** (f) carries its own (the refit without the flagged
events), and it locates the cause: the 3 events with unseen rain, found by the flag. Decisions for the review: whether
the tail flag and the exclusion of flagged events become part of the procedure (then (f) is judged on the refit), and
what a returned K1 may be called given (e).

Execution: the detached process started 19:56:42 and exited 22:31:17 (exit code 1 = STOP by a rule), no restart. (f)
took 147 min of wall time but about 13 min of processor time: the machine was asleep in between. Peak memory per truth
2.93–3.16 GB. Free memory fell to 0.5 GB near the end (Chrome grew from 1.6 to 2.7 GB); the run was not affected.

## Deviation 12: the tail flag becomes part of the procedure (2026-11-16, logged before any run of it)

**Text of the review.** "The tail flag becomes part of the procedure. From now on the drying fit excludes flagged events.
Because the procedure changed, every truth is rerun with the flag, on FRESH seeds: (a), (c), (d), (d-high), (e), (f),
same pass rules as written. For each, report how many events the flag removes and whether any were removed in truths
without unseen water (false removals). (c) must still return K1: the flag must not remove a real drying law."

**Disclosure.** This deviation is made after seeing the refit of (f) without the flagged events (step 3 under Deviation
11, entry above): the flag found exactly the 3 changed events (0 of 10 false), and without them K1 gained 0.00137 dB
(under the margin), K0 was returned and 1 / k_dry was 12.4 / 13.5 min for a true 15. So it is known in advance that the
exclusion restored K0 on that draw. **A choice made after seeing a result**, hence a deviation. For that reason no number
of the earlier runs is used for a verdict: every truth is drawn again with a fresh seed (base 3600; seeds used so far:
1200+, 2200+, 3200–3214, 3300–3305).

**The flag, exactly as implemented** (`a6_recovery.tail_flags`, settings `a6.flag` in `config.yaml`; defined in step A6
before its first use, unchanged since):

```python
def tail_flags(S, Dk):
    """Per event: how many short-link link-events qualify, how many of them wait or rise, flagged or not (decisions.md, A6)."""
    D, le, F = S["D"], S["le"], A6["flag"]
    rows = []
    for e in np.nonzero(S["short"])[0]:
        o, n = D["le_boff1"][e], D["le_n"][e]
        end = (D["le_last"][e] + 1) * 5
        if end + 20 > n or end < 5:
            continue
        y = Dk["y1"][o:o + n]
        a0, a1 = y[end - 5:end + 5].mean(), y[end + 10:end + 20].mean()
        rows.append({"event_id": le.event_id.iloc[e], "qualifies": a0 >= F["a0_min_db"], "waits": (a0 >= F["a0_min_db"]) and (a1 >= a0 - F["fall_db"])})
    t = pd.DataFrame(rows).groupby("event_id").agg(link_events=("qualifies", "size"), qualifying=("qualifies", "sum"), waiting_or_rising=("waits", "sum")).reset_index()
    t["flagged"] = (t.qualifying >= F["min_link_events"]) & (t.waiting_or_rising >= F["share"] * t.qualifying)
    return t
```

with `a0_min_db: 0.6, fall_db: 0.15, min_link_events: 5, share: 0.5`. In words: for every short-link (L < 1 km)
link-event of a learning event, `end` = the end of the last wet 5 min bin of the rain reference; a0 = mean attenuation
(1 min values) from 5 min before to 5 min after `end`, a1 = mean from 10 to 20 min after it. A link-event qualifies if
a0 ≥ 0.6 dB; it "waits or rises" if it qualifies and a1 ≥ a0 − 0.15 dB. An EVENT is flagged if at least 5 of its
short-link link-events qualify and at least half of the qualifying ones wait or rise. It is event-level, uses the rain
reference (for `end`), the other links of the same event, and the measured attenuation only (no model). It is computed
on the training data only (in step 3 `S["short"]` = short links of the 14 learning events); the final equation never uses
it (it selects training data; it is not a term of the model).

**The procedure from now on.** The flag is computed on the data before any fit. The link-events of the flagged events get
use = 0 in both stages of `ladder.two_stage`, and their values are dropped from the scored set L-dryhigh. This is exactly
the refit of (f) that was seen (`s3_recovery.run_truth`, branch `"ghost" in spec`); there is no longer a fit without the
exclusion. When nothing is flagged, the fit is identical to the step 3 fit.

**Readings, fixed now where the text leaves room (this log's, flagged for the review).**
1. **Both stages.** The text says "the drying fit"; the exclusion seen in (f) also left the flagged events out of stage 1
   (wetting K0 on the gauge-input set; they are learning events). It is kept as seen, so the disclosure is exact. Stage 1
   gives only the nuisance k_wet and the start of the extension (nothing of it is judged, R3).
2. **Scope of the flag.** As implemented it looks at the 14 learning events only; the 37 added events (which add L-dry
   values to stage 2 and are scored on L-dryhigh) are never flagged. In (f) the unseen water is put in learning events
   only, so the fake check does not test this gap. **Open point for A7:** on real data, unseen water in an added event
   would not be removed. Not changed here (the text asks for the flag as implemented).
3. **False removal** = an event flagged in a truth without unseen water ((a), (c), (d), (d-high), (e), (g) and every
   replicate), or in (f) a flagged event that is not one of its 3 changed events. Reported per run.
4. **Pass rules, as written, judged on the fit of the procedure** (Deviation 11's rules; only drying is judged):
   (a) PASS if drying K0 and 1 / k_dry within 25 % of 15 min at both ends of the k_wet interval (A6 final); (c) PASS if
   drying K1 and k_dry within 25 % on at least 80 % of the domain weight at both ends; (d) PASS if drying K0 and k_dry within
   25 % on at least 80 % of the domain weight (cells inside F's measured range) at both ends; (d-high) PASS if drying K0 and
   1 / k_dry within 25 % of 10 min at both ends; (e) report; (f) "no spurious k_dry" if drying K0 and 1 / k_dry within 25 %
   of 15 min at both ends, else "spurious k_dry".
5. **STOP rules:** FAIL on (a), (c), (d) or (d-high), or a spurious k_dry in (f). (a) was not in the STOP list of step 3
   because it was not rerun there; A6 final makes it one. A STOP ends the run: nothing of Deviation 13, (g) or the
   detectability study is run after it.
6. **Seeds:** the runs [(a), (c), (d), (d-high), (e), (f), (g)] get 3600 + their position (3600–3606).
7. **Execution:** one detached process (`run_s3b_detached.bat` in the cache folder), one child process per run, cached in
   `research/.cache/waa_ksurface/s3b_recovery/`, log `outputs/reports/s3b_terminal.log`. The parent asks Windows to keep the
   machine awake (`SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED)`, cleared at exit); it does not start if
   less than 4 GB is free; before each child it stops cleanly if free memory is below max(2 GB, the largest peak so far);
   every 10 min it logs the free memory, and below 2 GB it logs the programs that grew most since the start. Per run the
   wall time and the processor time are logged (a large gap = the machine slept).

Script: `s3b_recovery.py` (new; reuses the functions of `s3_recovery.py`, `a6_recovery.py`, `s1_separability.py`).

**Review of the readings (2026-11-16, before launch).** The five readings of Deviations 12 and 13 (both stages excluded;
the flag's scope on the learning events only, as an open point; "P5" read as the second-store claim, R5 if not
separable; replicate 0 of B3' = the Deviation 12 run, ratio 3 = truth (c); (a) a STOP gate, STOP rules on the Deviation 12
truths only) were read and ACCEPTED by the review.

**Addition to Deviation 12 (asked by the review, logged before launch): the flag's blind spot is tested.** One more (f)
variant, `f_added`, run after the six truths (before the B3' replicates):
- **Do the flag's inputs exist for the 37 added events? Yes:** the end of rain comes from the rain reference (the radar,
  which every link-event has), and the attenuation and the other short links of the same event exist as for a learning
  event. Measured on the branch data: the added events have 792 checkable short-link link-events (learning: 859), but only
  **21 of the 37 added events have at least 5 of them** (learning: 13 of 14); since the flag needs 5 qualifying link-events,
  the other 16 added events can never be flagged, whatever their tails do.
- So the flag is **extended to all 51 events** (the same code, `S["short"]` = short links of every event) in this variant
  only; the six truths and everything else run exactly as committed. **Correction after the run (2026-11-18):** flag
  extended to all 51 events; 41 checkable; 10 have no short-link link-event with rain (none with the 20 bins after the
  end of its rain that the flag needs), so they cannot be flagged at all.
- Unseen water as in (f) (1 mm/h for 30 min after the last wet bin, unseen by the input) in **7 of the 37 added events**
  (20 %, rounded), drawn among all 37 (not only the 21 checkable ones: that is the gap being tested); seed 3607.
- **PASS** if the extended flag catches every changed event (catch rate 7 of 7) AND drying returns K0 with 1 / k_dry within
  25 % of 15 min at both ends of the k_wet interval. Reported: the catch rate over all changed events and over the changed
  events that were checkable (at least 5 checkable short link-events), the false removals, the drying verdict, and whether
  the contamination is **material** (drying not K0, or 1 / k_dry outside 25 %).
- Not a STOP. **If it FAILS and the contamination is material**, the restriction proposed for A7 is the review's: the
  extended variant may use added events only if the flag covers them; otherwise A7 falls back to the learning events, and
  the S1 margin for that variant (the current variant, L-dryhigh: 0.00291 dB) applies. If it FAILS only on the catch rate
  (not material), it is reported with no restriction proposed, flagged for the review.

## Deviation 13: naming of a K1 result, and the history test B3' (2026-11-16, logged before any run of it)

**Text of the review.** "Naming. A returned K1 is reported as 'non-exponential drying: the drying rate falls as the
antenna dries'. It does not by itself distinguish a W-dependent rate from a second, slow store (shown by (e)). Then
calibrate the history test (B3'): statistic = after-rain residual difference at matched W (±0.15 dB) between the lowest
and highest third of preceding rain amount, from the K1 fit. Null: 5 fresh replicates of (c) (one state). Signal: 5 fresh
replicates of (e) (two stores). Separable if min (e) > max (c) in 5 of 5. If separable: B3' replaces B3 in Block B, with
threshold = max (c). If not: record the finding 'W-dependent rate vs second store not identifiable with this data', and P5
becomes restriction R5. B3's old 0.10 dB threshold is retired either way (it was not measured)."

**Disclosure.** Made after seeing (e) of step 3 (one draw, seed 3304): K1 returned with a gain of 0.0155 dB, and the
after-rain residual at matched W, highest minus lowest third, was +0.014 dB, from the selected fit (K1). The (c) runs of
step 3 stored the same statistic, but it was not read or reported for this purpose. Hence a deviation; fresh seeds.

**Naming (in force from now on).** A returned drying K1 is reported as **"non-exponential drying: the drying rate falls as
the antenna dries"**, never as "k_dry depends on W" alone. By itself it does not tell a W-dependent rate from a second,
slow store.

**B3', how it is computed (fixed now; this log's readings, flagged for the review).**
- **Statistic** = `matched_high_minus_low_db` of `a6_recovery.after_rain`, computed with the **drying K1 fit** (its λ of
  lowest held-out error; k_wet at its gauge-input estimate), whatever rung is selected: short-link link-events of the
  learning events that are NOT flagged (Deviation 12: they are not training data); per link-event the mean residual
  (fake A − c minus the model) over the 30 min after the last wet bin (5 min values that count, at least 3); preceding rain
  = the input rain up to then (mm); thirds of preceding rain over these link-events; matched W = bins of 0.3 dB (±0.15) of
  the fitted W at the end of the rain; statistic = Σ_bins min(n_high, n_low)·(mean_high − mean_low) / Σ_bins min(n_high,
  n_low), high minus low (signed, dB). The same quantity from the selected fit (old B3) is printed next to it.
- **Null:** 5 replicates of (c); **signal:** 5 replicates of (e). Replicate 0 of each is the (c), resp. (e), run of
  Deviation 12 (same truth, same procedure, fresh seed); replicates 1–4 get seeds 3620–3623 ((c)) and 3630–3633 ((e)).
- **Separable** if every one of the 5 (e) values is above the largest of the 5 (c) values (a missing value, no matched
  bin, counts as not above). Then B3' replaces B3 in Block B: "a second state is added only if the B3' statistic of the
  real K1 fit is above max (c)". Else the finding "W-dependent rate vs second store not identifiable with this data" is
  recorded, and P5 becomes restriction R5.
- **"P5"** is not defined in this branch's documents (plan.md, decisions.md). Reading: P5 = the claim that a Block B
  second state would support, that a slow second store can be told apart from a W-dependent rate. **R5 (if adopted):** no
  second store is claimed or excluded; a K1 result is reported only by the name above. Flagged for the review.
- **B3's 0.10 dB threshold is retired** (it was not measured). These replicates are calibration runs: the STOP rules of
  Deviation 12 do not apply to them, but each is judged and reported as its truth.

**Then (g) and the detectability study under the updated procedure** (as written in A6 final and Deviation 11: k_dry =
(1/15)·(1 + a·W) / (1 + a), k_wet = 1/5, ratio k(W = 2 dB) / k(W = 0) = 1 + 2a; detected = drying K1 returned in at least
4 of 5 replicates; the replicates of a ratio stop when decided (4 hits or 2 misses); the sweep ends at the first ratio not
detected). Ratios tried: **3, 2, 1.5** (a = 1, 0.5, 0.25). Reading: ratio 3 (a = 1) IS truth (c) (k_dry0 = 1/30,
w_scale = 1 dB), so its 5 replicates are the 5 (c) runs of B3' (no extra runs). Ratios 2 and 1.5: seeds 3600 + 100 +
10·(position of a in [1, 0.5, 0.25]) + replicate. (g): seed 3606, "k corrupted" if drying is not K0 or 1 / k_dry is
outside 25 % at either end; if corrupted, the per-link question is reopened. Then STOP for review before A7.

## Step 3b: result and disclosures (2026-11-18)

Run detached 2026-11-18 00:26–01:54, exit 0, 24 runs, 1.4 h wall time (`outputs/reports/s3b_recovery.md`). (a), (c),
(d), (d-high) PASS; (e) K1 (report); (f) no spurious k_dry (flag 2 of 13, both with unseen water); `f_added` FAIL,
material (caught 1 of 7, drying K1); B3' not separable ((e) above max (c) in 4 of 5): finding "W-dependent rate vs second
store not identifiable with this data", P5 becomes R5, B3's 0.10 dB threshold retired; (g) at link sd 0.24 dB: k corrupted
(K1); detectability (extended variant): ratios 3, 2, 1.5 detected (5/5, 4/4, 4/4).

**Disclosures.**
- (a) The report was regenerated from the saved results (`s3b_recovery.py --report`, no refit) after the check-report
  line and the 41-of-51 note were added to the script. The regeneration has no machine state, so the line "Keep-awake
  request accepted by Windows: True; gaps of the memory watch above 3 min: 0 (none); lowest free memory seen 0.48 GB;
  low-memory events: 1." was restored by hand, word for word as the run wrote it.
- (b) The terminal log `outputs/reports/s3b_terminal.log` has one extra final line, "=== step 3b ended 2026-11-18
  01:55:23 ===", written by that regeneration, after the real end of the run (01:54:35, exit 0). The log is not edited.
- The first launch (2026-11-16 14:27) did not start: free memory 3.8 GB, below the 4.0 GB rule (logged in the same file).
  During the run free memory fell to 0.48 GB once (other programs; they were closed); no run was affected.

## Deviation 14: A7 uses the learning events only (2026-11-18, logged before any run of it)

**Text of the review.** "From step 3b, the drying fit in A7 uses the 14 learning events only (S1 'current' variant,
margin 0.00291 dB on L-dryhigh); the extended variant is dropped because the flag cannot see the added events (catch
rate 1 of 7). Restrictions: R5 (a returned K1 does not separate a W-dependent rate from a second store; B3 retired), R6
(unseen water in the added events is unchecked, so they are not used)."

**Disclosure.** Made after seeing step 3b (`f_added`: unseen water in 7 added events, caught 1 of 7, drying K1 where the
truth is K0; (g) at 0.24 dB: K1). Hence a deviation. The restriction itself was written before the run (addition to
Deviation 12: "otherwise A7 falls back to the learning events"); this entry makes it the procedure.

**What changes.**
- **Variant:** S1 "current": the 14 TRAIN events with a gauge ratio. The 37 added events take no part in either stage
  or in the scored set (`use` = learning and not flagged; stage-2 values = the counted values of those link-events;
  scored = L-dryhigh of those link-events). Margin = the largest (a) gain on L-dryhigh, current variant, in S1:
  **0.00291 dB** (it replaces 0.00195 dB, which belonged to the extended variant).
- Everything else as in step 3b: tail flag before any fit (learning events), drying K0 vs K1 on L-dryhigh with a paired
  90 % interval that excludes zero, wetting K0 not judged, extension free, k_wet as in step 3b.
- **R5** (adopted, from step 3b B3'): a returned drying K1 does not separate a W-dependent rate from a second, slow
  store; it is named "non-exponential drying: the drying rate falls as the antenna dries"; no second store is claimed or
  excluded. B3 (and its 0.10 dB threshold) is retired.
- **R6** (new): unseen water in the 37 added events cannot be checked by the flag (10 of 51 events are not checkable at
  all, and on the added events it caught 1 of 7), so the added events are not used.
- **The detectability of step 3b does not carry over:** it was measured on the extended variant (51 events in stage 2,
  scored set about twice as large, margin 0.00195 dB); the current variant has fewer scored values and a larger margin
  (0.00291 dB), so its smallest detectable ratio must be measured again (step 3c b).

## Step 3c: fake runs of the A7 procedure (2026-11-18, written before the code)

Script `s3c_a7_variant.py` (new; reuses `s3b_recovery.py` for the flag, the fits and the judging; only the variant
changes). Fresh seeds from **3800**. Fake data only; no real attenuation is read. VAL and TEST are not opened.

- **(a) Link spread, K0 truth** (k_wet = 1/5, k_dry = 1/15, truth (g) with its level shift per link): `g_088` at the
  MEASURED between-link sd **0.088 dB** (E4; it is also the default noise, so this is truth (a) on a fresh seed), seed 3800,
  run first; `g_150` at **0.15 dB** (the E4 threshold), seed 3801. **PASS** if drying returns K0 and 1 / k_dry is within
  25 % of 15 min at both ends of the k_wet interval (gauge and radar estimates), at each spread. **STOP** if `g_088` returns
  a false K1: the per-link question is then reopened by measurement, and nothing after it is run.
- **(b) Detectability for the A7 variant:** k_dry = (1/15)·(1 + a·W) / (1 + a), k_wet = 1/5; ratio k(W = 2 dB) /
  k(W = 0) = 1 + 2a = **1.5, 2, 3** (a = 0.25, 0.5, 1); **five replicates each, no early stop**; seed 3810 + 10·(position
  of a in [0.25, 0.5, 1]) + replicate (3810–3814, 3820–3824, 3830–3834). Detected = drying K1 in at least 4 of 5. Reported:
  the smallest ratio detected. Run only if (a) does not STOP.
- **(c) The flag on the 14 learning events:** checkable = an event with at least 5 short-link link-events that have the
  20 bins after the end of rain the flag needs (from the event timing only; no attenuation). **Removed on real data:**
  the flag decides from the attenuation at the end of the rain (a0, a1), and real attenuation is not read before A7, so the
  removal count on real data is NOT made in step 3c; it is the first number of A7, reported before any fit. Flagged for
  the review.
- **Execution** as step 3b: one detached process, one child per run, cached in `research/.cache/waa_ksurface/s3c_a7_variant/`,
  log `outputs/reports/s3c_terminal.log`, keep-awake, the same memory rules.

**Step 3c, execution setting (2026-11-18, before launch; not a scientific deviation).** By the user's decision the
free-memory rules of step 3c are lowered: the run starts with at least **1.5 GB** free (was 4 GB), and a child run is
started with at least 1.5 GB free (was max(2 GB, the largest peak so far)). Reason: the runs peak at about 3 GB and a run
that dies resumes from the cache, so a low-memory failure costs at most one run (about 4 min). If a child dies, the parent
logs which programs grew during it and stops cleanly; the run is then resumed from the cache. The memory log every 10 min
is kept. Nothing of the procedure, the truths or the seeds changes. Also added to the report before launch: every fake
truth so far already carried the measured link spread (0.088 dB, the default noise), so `g_088` is truth (a) on a fresh
seed; it is still run first, with its STOP rule.

## Step 3c: result (2026-11-18)

Run detached 2026-11-18 11:02–12:26, exit 0, 17 runs, 1.3 h wall time, no child died (lowest free memory 0.76 GB, 8
low-memory log lines; `outputs/reports/s3c_a7_variant.md`). A7 procedure: learning events only, margin 0.00291 dB.
- **(a) Link spread:** `g_088` (0.088 dB, seed 3800) drying K0, 1 / k_dry 16.7 / 16.6 min (truth 15): **PASS**, no STOP;
  `g_150` (0.15 dB, seed 3801) drying K0, 1 / k_dry 13.3 / 13.9 min: **PASS**. The per-link question is not reopened at the
  measured spread (nor at the E4 threshold); the false K1 of step 3b's (g) appeared only at 0.24 dB.
- **(b) Detectability (A7 variant):** ratio 1.5: 2 of 5 (not detected); ratio 2: 5 of 5; ratio 3: 5 of 5. **Smallest ratio
  detected: 2** (step 3b's 1.5 was on the extended variant and does not carry over, as Deviation 14 said). Step 3b's 4 of 4
  at ratios 2 and 1.5: there the replicates stopped once decided (4 hits), so the fifth was never run.
- **(c) Flag coverage:** 13 of 14 learning events checkable; E20150831_0455 is not (its 67 short-link link-events have no
  20 bins after the end of rain). Removal count on real data: not made (first number of A7, before any fit).

## A7: pre-registration of the real fit (2026-11-18, written before any real fit; NOT run)

**Question served.** Q2 (what is k_dry?), on the real TRAIN data of the 14 learning events. Everything below is fixed
before any real attenuation is read for A7.

**Order.**
1. **The flag first.** The tail flag of Deviation 12 (`a6_recovery.tail_flags`, rule a0 ≥ 0.6 dB, fall < 0.15 dB, at
   least 5 qualifying short-link link-events, share 0.5) on the real attenuation of the 14 learning events. Its removal
   count (events checked: 13; events removed, with their ids) is the **first number A7 reports, before any fit**. The
   link-events of removed events take no part in either stage or in the scored set.
2. **The fit** (the procedure of step 3c, Deviation 14):
   - Data: the unflagged learning events (S1 "current" variant); the 37 added events are not used (R6).
   - Loss: whole-event output error, Huber 0.3 dB on the 5 min residuals, weak prior on ln a_link (A5); the measured
     signal is never differentiated.
   - F and P: measured parts fixed (F up to 3.2 mm/h, P up to 1.4 mm/h); free monotone extensions above (Deviation 7).
   - k_wet: constant (wetting K0), not identified (R3): the fit is repeated with 1 / k_wet held at **2.5, 5 and 10 min**.
   - k_dry: ladder **K0 vs K1 only**; K1 selected only if its gain over K0 on L-dryhigh (held-out, 5-fold leave-events-out
     CV) is above **0.00291 dB** with a paired 90 % interval that excludes zero.
   - The rung is selected at each of the three k_wet values. **Reading (written now, flagged for the review):** if the
     three selections disagree, the result is "rung not determined over the k_wet range" and no rung reading below applies.
3. **Report:**
   - the flag's removal count (step 1);
   - the selected rung at each k_wet value, the gain and its interval;
   - **k_dry(W)** (K0: one constant; K1: k_dry as a function of W over the A4 domain) with an **event-bootstrap interval**
     (200 draws over the unflagged learning events, seed 3900) **and** its spread across 1 / k_wet = 2.5–10 min (R3); the
     reported interval is the union of the three bootstrap intervals;
   - the extension knots of F and P above the measured ranges, labeled **effective** (R1).

**Pre-registered readings (the only claims allowed).**
- **K0** → "no dependence of the drying rate on W larger than a ratio k(W = 2 dB) / k(W = 0) of **2** is present"
  (2 = the smallest ratio detected for this variant in step 3c; 1.5 was detected in 2 of 5 and is not excluded).
- **K1** → "non-exponential drying: the drying rate falls as the antenna dries; the mechanism (W-dependent rate or a
  second, slow store) is not claimed (R5); a spread of the baseline between links is excluded as its cause at the measured
  size (0.088 dB, step 3c (a) PASS, also at 0.15 dB)".
- No other claim is allowed: none on k_wet, on k(R), on F or P above the measured ranges, on the added events, or on a
  second store.

**Claims list in force for A7.**
- **R1.** F and P above their measured ranges (3.2 / 1.4 mm/h) are EFFECTIVE quantities for this rain input; no physical
  claim on them.
- **R3 (revised).** k_wet is NOT IDENTIFIED; k_dry is reported as a function of an ASSUMED 1 / k_wet over 2.5–10 min,
  plus the bootstrap. No claim on k_wet.
- **R4.** No dependence of k on R is claimed; k_dry is the drying law after rain (R = 0). (R2 is superseded by R4.)
- **R5.** A returned K1 does not separate a W-dependent rate from a second, slow store (B3' not separable, step 3b); no
  second store is claimed or excluded; B3 retired.
- **R6.** Unseen water in the 37 added events cannot be checked by the flag (caught 1 of 7 in step 3b; 10 of 51 events
  not checkable at all), so they are not used.
- **Flag coverage.** The flag can check 13 of the 14 learning events; **E20150831_0455 is not checkable** (no short-link
  link-event with 20 bins after the end of rain), so unseen water in it, if any, would go undetected. It stays in the fit;
  this is stated with every A7 result.

**Not read in A7:** VAL and TEST. **A7 is not run until the review accepts this pre-registration.**

**Two points for the review.** (i) The fake runs judged k_dry with k_wet at its gauge- and radar-input estimates (step 3b
machinery); A7 holds 1 / k_wet at 2.5, 5, 10 min as R3 (revised) says. The fake runs bracket the truth (5 min) between
3.3 and 6.5 min, inside 2.5–10, but the three fixed values were not run on fake data. (ii) The rule for disagreeing rungs
across k_wet (step 2, last item) is this log's reading.

## Review of the A7 pre-registration (2026-11-18, logged before any run)

- **Accepted:** the rule "rung not determined over the k_wet range" if the selected drying rung differs across 1 / k_wet =
  2.5, 5, 10 min (reviewed and accepted). Whatever the outcome, the rung and 1 / k_dry are reported at all three values.
- **Asked first: step 3d, closing the k_wet gap on fake data** (the fake runs judged k_wet at its estimates, A7 holds it
  fixed; review point (i)).

## Step 3d: the A7 procedure with 1 / k_wet FIXED, on fake data (2026-11-18, written before the code)

Script `s3d_kwet_fixed.py` (new; the procedure of step 3c, `s3c_a7_variant.py`: flag before any fit, learning events
only, drying K0 vs K1 on L-dryhigh, margin 0.00291 dB, extension free). **What changes:** stage 1 (gauge input, wetting K0)
runs as before and gives the start of the extension; then stage 2 is run three times, with 1 / k_wet HELD at **2.5, 5 and
10 min** (the wetting rate parameter set to ln(1 / τ) and held), as A7 will do. Judged as before (k_dry with that fit;
no radar-estimate refit, since k_wet is no longer estimated).
- **Truths:** (a) constant k (k_wet = 1/5, k_dry = 1/15); (c) k_dry = (1 + W) / 30 (ratio 3). **2 replicates each**,
  fresh seeds: (a) 3840, 3841; (c) 3842, 3843. Each replicate is one fake dataset fitted at the three values.
- **PASS** if (a) returns drying K0 with 1 / k_dry within 25 % of 15 min, and (c) returns drying K1, at all three values
  in both replicates. **STOP** if the rung flips at any value (any (a) fit not K0 or any (c) fit not K1): the "rung not
  determined" reading would then be expected on real data, and the review decides before A7. A (a) fit that is K0 with
  1 / k_dry outside 25 % is a FAIL (reported, not a flip).
- Execution: detached, one child per replicate, cache `research/.cache/waa_ksurface/s3d_kwet_fixed/`, log
  `outputs/reports/s3d_terminal.log`, keep-awake, free-memory floor 1.5 GB (the execution setting of step 3c), memory log
  every 10 min. Fake data only; VAL and TEST not opened.

## Step 3d: result — STOP (2026-11-18)

Run detached 12:37–12:51, exit 1 (STOP by the rule after the first replicate; `outputs/reports/s3d_kwet_fixed.md`).
Truth (a) (constant k, 1 / k_dry = 15 min), replicate `a_r0`, seed 3840, flag 0 of 13:

| 1 / k_wet held | drying rung | K1 gain (dB), 90 % interval | 1 / k_dry (min) |
|---|---|---|---|
| 2.5 min | **K1** | +0.00328 (+0.00256 to +0.00509) | 18.2 |
| 5 min | **K1** | +0.00296 (+0.00226 to +0.00478) | 19.3 |
| 10 min | **K1** | +0.00566 (+0.00443 to +0.00870) | 23.4 (outside 25 %) |

**Verdict: STOP.** Truth (a) gives a false K1 at every held value of 1 / k_wet, even at the true 5 min. This is not a flip
ACROSS the k_wet values (the three agree), so the report's line "the 'rung not determined' reading would be expected" is
the wrong wording for this case: the expected failure on real data is a **false K1 at every value**, read as
"non-exponential drying". Replicates a_r1, c_r0, c_r1 were not run. **A7 is not run; the flag was not run on real data.**

**For the review (a reading, not a test):** the margin 0.00291 dB was calibrated in S1 with k_wet ESTIMATED (stage 1),
and step 3c (`g_088`, the same truth (a), k_wet estimated at 3.3 / 6.5 min) gave a gain of +0.00016 dB. With k_wet HELD
the gain on the same kind of truth is 0.0030–0.0057 dB, at or above the margin. A likely reason (not tested): the stage-1
estimate (3.3 min against a true 5) absorbs the timing error of the rain input; a held k_wet leaves that misfit, and the
W-dependent drying rung takes part of it. So the margin is not calibrated for the fixed-k_wet procedure. Options for the
review: (1) A7 with k_wet at its two estimates, the procedure that was calibrated (steps 3b, 3c); (2) recalibrate the
margin with k_wet held (S1 on truths (a) and (c) at 2.5, 5, 10 min); (3) both.

`a7_real_fit.py` was written before this result (flag first, then the fit at the three held values, then the bootstrap);
it is committed unrun.

## Deviation 15: A7 returns to the validated procedure, k_wet estimated (2026-11-18, logged before any run of it)

**Disclosure:** this deviation is written AFTER the step 3d result was seen (truth (a) gave a false K1 at every held value).

"The fixed-k_wet grid (2.5/5/10 min) is withdrawn as a procedure: on truth (a) it returns a false K1 at every value,
including the true one, because a held k_wet leaves the input timing error to the K1 rung (step 3d). A7 uses the
validated procedure of steps 3b/3c: k_wet estimated (gauge-input and radar-input), k_dry selected at each. R3 revised:
k_wet is a nuisance estimate, not a physical wetting time; k_dry is reported at both estimates, plus the event bootstrap.
If the rung differs between the two estimates, the result is 'rung not determined'. Finding kept for the write-up: fixing
k_wet wrongly creates a spurious W-dependent drying law."

**How the validated code path does it (stated now, before the run, for the review).** A7 calls the step 3c path itself
(`s3c_a7_variant.procedure`, the code of `run_one` moved into a function without change; `ladder.two_stage` with the same
arguments: stage 2 sets and margin 0.00291 dB, selector K0 vs K1, wetting K0, extension starts of A6, extension free).
In that path the drying rung is **selected once**, with k_wet at its gauge-input estimate (stage 1 carried into stage 2);
at the radar-input estimate the selected rung is **refitted** (`x_alt`), not selected again. A second selection at the
radar estimate would be the held-k_wet procedure of step 3d at one value, which is not validated, so A7 does not run it.
Consequences: (i) one drying rung is reported, valid at both estimates; the "rung not determined" rule cannot trigger in
this path and is kept only as written; (ii) k_dry (1 / k_dry at W = 0, 0.5, 1, 2 dB) is reported at the gauge-input and
at the radar-input estimate, each with a 200-draw event bootstrap (seed 3900, the same draws, the selected rung refitted
with that k_wet held, extension free), and the reported interval is the union of the two. The k_wet estimates are
reported labeled **nuisance**, no claim on them. Everything else of the pre-registration (bbb5d2f) stands: the flag
count first; learning events only; the readings K0 / K1; claims R1, R3 (revised as above), R4, R5, R6, E20150831_0455.

**The step 3d wording.** The wrong STOP line of `s3d_kwet_fixed.md` ("rung not determined would be expected") is
corrected in this log (step 3d result, above); the report file itself is left as written by the run.

**Addendum to Deviation 15: the flag on real data (logged before the flag is run).** The flag rule (Deviation 12: a0 ≥
0.6 dB, fall < 0.15 dB) is defined on the model's quantity A − c (the target of the fit, `ksurf.prepare`: y − c). It was
only ever run on fake data, where c = 0 and every minute is valid. On real data c is the measured offset of each
link-event (`offset_c_db`) and invalid minutes are NaN. So the flag code reads **y1 − c** and averages the **valid
minutes** of each window (a0: the 10 min around the end of rain; a1: minutes 10–20 after it). A link-event with no valid
minute in either window is not counted (like a link-event without the 20 bins). On fake data (c = 0, no NaN) the result
is unchanged (unit test). Seen before writing this: nothing of the real attenuation; only the code of the data layer.

## A7: result — STOP for review (2026-11-18)

Run detached 19:52–21:52, exit 0 (`outputs/reports/a7_real_fit.md`, log `outputs/reports/a7_terminal.log`), procedure of
Deviation 15. VAL and TEST not read.
1. **Flag (before any fit):** 13 learning events checked, **0 removed**; E20150831_0455 not checkable.
2. **k_wet (nuisance, no claim):** 1 / k_wet = 1.74 min (gauge input), 10.92 min (radar input).
3. **Drying rung: K1**, gain over K0 +0.02013 dB (paired 90 % +0.01525 to +0.02419) against the margin 0.00291 dB; one
   selection, valid at both estimates. 1 / k_dry (min), gauge / radar estimate, 5–95 % event bootstrap (200 of 200
   converged at each), union in brackets: W = 0.5 dB 12.2 / 17.1 (8.7–25.0); W = 1 dB 5.4 / 8.4 (4.2–10.9); W = 2 dB
   6.0 / 8.0 (4.4–11.8); W = 0 81.5 / 95.1 (37.1–278.9).
4. **Reading (pre-registered, K1):** "non-exponential drying: the drying rate falls as the antenna dries; the mechanism
   (W-dependent rate or a second, slow store) is not claimed (R5); a spread of the baseline between links is excluded as
   its cause at the measured size (0.088 dB, step 3c (a) PASS, also at 0.15 dB)." With it: E20150831_0455 not checkable.

**Points for the review (observations, not claims):** (i) both k_wet estimates (1.74, 10.92 min) lie outside the range the
fake runs gave (3.3–6.5 min), so the real data sit outside the k_wet range where the procedure was validated; (ii) the
fitted K1 curve is not monotone between W = 1 and 2 dB (5.4 → 6.0 and 8.4 → 8.0 min), within the bootstrap intervals;
(iii) 1 / k_dry at W = 0 is poorly constrained (interval 37–279 min). Memory fell to 0.72 GB during the bootstraps
(Discord and Chrome grew); no part died.

## Review of A7: the five checks (2026-11-21, logged before any run of them)

**Text of the review.** "Do not change the result. (1) Confirm the order of the Deviation 15 addendum against the first
real read. (2) The selected rung at BOTH k_wet estimates separately, with the K1 gain vs margin at each; if they differ,
the result is 'rung not determined' (pre-registered). (3) From the event bootstrap: share of draws that select K1; 90 %
intervals of 1 / k_dry at W = 0.5, 1, 2 dB at each estimate. (4) Sensitivity to F: refit at F's lower and upper interval
ends (rule A3f); the rung and 1 / k_dry at each. (5) Independent check, no rain input: on the dry-path windows of the
learning events, the median measured A − c at 5, 10, 20, 30 min after the path went dry, against the fitted K1 and a K0
refit; both errors. A check, not a selection." Script `a7_review.py` (new). The A7 result (`a7_real_fit.md`, the cache
`research/.cache/waa_ksurface/a7_real_fit/`) is not changed or rerun; every number below is an addition. Real TRAIN data
of the 14 learning events only (the A7 setting, the A7 flag: 0 removed). VAL and TEST are not opened.

**(1) Order (no run; from the commit times and the session record).** f58a0f5 (addendum, 19:51:30 local) and a6e868a
(flag code, 19:52:02) were committed before the flag launcher started (19:52:08, `a7_terminal.log`; `flag.pkl` written
19:52:20). The session record has no command between the A7 pre-registration and 19:52:06 that loads the real data (the
unit tests use toy data). The real TRAIN attenuation itself was read by earlier steps of this branch (A1–E4, from
2026-11-11, by design: F and P are measured from it); that is not an A7 read. **No deviation.**

**(2) The rung at each k_wet estimate.** Stage 1 exactly as in A7 (gauge input, wetting K0, k_wet estimated; it must give
1 / k_wet = 1.74 min again). Stage 2, drying K0 against K1 (λ = 1e-4, 1e-3, 1e-2 for K1), L-dryhigh, margin 0.00291 dB,
paired 90 % interval that excludes zero, is run as a SELECTION twice: with k_wet held at its gauge-input estimate (A7's own
selection) and with k_wet held at its radar-input estimate (1 / k_wet from the radar-input K0 / K0 fit, as A7; must give
10.92 min again). Both start from the stage-1 extension. **Code check first:** the stage-2 function of the review
(`stage_w`, event weights, see (3)) run at the gauge estimate with every weight 1 must reproduce the committed A7 stage
table (`a7_real_fit_cv.csv`, drying rows: train and held-out loss to 1e-9 relative); if not, **STOP**, nothing after it
is run. **Reading (pre-registered in Deviation 15):** the same rung at both → that rung; different → "rung not
determined", and no rung reading applies. Disclosed now: Deviation 15 called a selection at the radar estimate "the
held-k_wet procedure of step 3d at one value, which is not validated" (step 3d: a false K1 at every held value on truth
(a)). The review asks for it; it is run and reported, and that caveat goes with its result.

**(3) Event bootstrap of the selection.** By the user's decision (2026-11-21; 200 draws with the full selection would take
about 40 h): **50 draws per estimate**, the full stage-2 selection of (2) in every draw (K0, K1 at the three λ, 5 folds,
margin 0.00291 dB, paired interval), at both k_wet estimates. The draws are the FIRST 50 of the A7 bootstrap (seed 3900,
the same sequence); k_wet held at the full-data estimate, extension started from the full-data stage 1 (as A7's
bootstrap). A drawn event counts as often as it is drawn: in the fits (weights, as A7), in the held-out score, and as
separate events in the paired interval (each copy one event). Folds are dealt over the distinct drawn events as in
`ladder.folds`. Reported: the share of the 50 draws that select K1 at each estimate. **The 90 % intervals of 1 / k_dry at
W = 0.5, 1, 2 dB are those of the 200-draw A7 bootstrap** (5–95 %, already in `a7_real_fit.md`; restated, not recomputed);
the 1 / k_dry of the selected rung in the 50 draws is reported besides.

**(4) Sensitivity to F (rule A3f, plan.md: "Sensitivity refits use F at the lower and upper interval ends").** The
interval = the 5–95 % event-bootstrap interval of each F-valid E4 cell (`I_lo`, `I_hi` of `e4_remeasure_cells.csv`); the
curve F_low (F_high) is built exactly as `fp.measured` but through I_lo (I_hi), with the same monotone step and weights; P
unchanged. At each end the whole of (2) is run (stage 1, k_wet re-estimated at both inputs, the selection at both
estimates). Reported: 1 / k_wet, the rung at each estimate (gain vs margin), and 1 / k_dry at W = 0, 0.5, 1, 2 dB of the
selected rung's fit. No bootstrap at the F ends.

**(5) Dry-path check (no rain input in the measured side; a check, not a selection).** Link-events of the unflagged
learning events, all lengths. "The path went dry" = the end of the last wet 5 min bin of the data layer (`le_last`), if
the next bin is radar-dry (the reference rule of S1: the radar input as the fit sees it, 5 min mean, below 0.1 mm/h).
"At least 10 min of rain before" = at least 10 minutes of the link-event before that time with the 1 min radar input at
or above 0.1 mm/h. The value "at ℓ min" (ℓ = 5, 10, 20, 30) = the 5 min bin that ends ℓ min after the path went dry; it is
used if every bin from the first dry one to it is radar-dry and it is counted (`w5`) with a finite A − c. Per ℓ: n, the
median measured A − c, the median model output of the K1 fit (A7's fit at that estimate) and of a K0 refit (the stage-2
drying K0 fit of (2) at the same k_wet estimate, all used data), on the same values. **Error = median(model) − median
(measured)** (dB), for K1 and for K0, at each estimate. Nothing is selected or changed by it.

**Execution.** One detached process, one child per part (`sel_mid`, `dry`, `sel_flo`, `sel_fhi`, then the bootstrap in
blocks of 10 draws per estimate, each draw cached), cache `research/.cache/waa_ksurface/a7_review/`, log
`outputs/reports/a7_review_terminal.log`, keep-awake, free-memory floor 1.5 GB, memory log every 10 min. Order: `sel_mid`
(with its STOP rule), `dry`, `sel_flo`, `sel_fhi`, bootstrap gauge, bootstrap radar. Then STOP for the review.

### Result of the A7 review (run 2026-11-21, exit 0; report `reports/a7_review.md`)

The A7 result is unchanged; nothing below selects or alters it.
- (1) No deviation (addendum committed 19:51:30 / 19:52:02, first real read 19:52:08).
- (2) Code check REPRODUCED (2.2e-16). Rung K1 at the gauge estimate (gain +0.02013, 90 % +0.01525 to +0.02419) and K1 at the radar estimate (+0.01837, +0.01378 to +0.02293), margin 0.00291. Same rung, so "rung not determined" does not apply. The radar selection carries the Deviation 15 caveat.
- (3) 50 draws per estimate (seed 3900): K1 in 50 of 50 at both (share 1.0). 1/k_dry 90 % intervals (A7, 200 draws) at W = 0.5 / 1 / 2 dB: gauge 8.7-17.7 / 4.2-7.3 / 4.4-9.3 min; radar 12.1-25.0 / 6.6-10.9 / 5.2-11.8 min.
- (4) F at I_lo: K1 at both; 1/k_dry 20.7 / 9.0 / 8.6 (gauge), 24.5 / 11.0 / 9.8 (radar). F at I_hi: K1 at both; 7.8 / 3.0 / 3.5 (gauge), 13.8 / 6.6 / 5.6 (radar). The rung does not move; 1/k_dry moves by about a factor 2 across F.
- (5) Dry-path check (not a selection): K1 is above the measured median by +0.06 to +0.12 dB at 5-30 min; the K0 refit is within 0.05 dB (−0.051 to +0.037). The check favours K0 although the CV selection picks K1. This is reported, not acted on.
- Execution: lowest free memory 0.51 GB, 21 low-memory events; all parts completed and cached.

## Diagnostic of the dry-path conflict (2026-11-22, logged before any run of it)

Asked after the A7 review: why the dry-path check favours K0 while the CV selection picks K1. A diagnostic only: no refitting,
no selection, the A7 result and every fit are read from the caches (A7 `fit.pkl` for K1, the K0 refit of `a7_review/sel_mid.pkl`).
Real TRAIN data of the 14 learning events (A7 flag, 0 removed). VAL and TEST are not opened. Script `a7_dryshape.py`.

- **Windows.** The dry-path windows of review check (5), at the 5 min resolution of the model output: the path went dry at
  the end of bin `le_last`, at least 10 wet minutes before, and the bins ending 5, 10, 15, 20, 25 and 30 min after are all
  radar-dry, counted and finite. A window is kept if the measured A − c > 0.15 dB in all six bins. "The first dry minute" is
  the bin ending 5 min after (the model has no 1 min output).
- **(1) Decay rates.** Per window: rate = −(OLS slope of ln(A − c) against time), early half on the bins ending 5, 10, 15 min,
  late half on 15, 20, 25, 30 min; ratio = rate(late) / rate(early). The same on the K1 and K0 predictions in the same windows.
  A window whose early rate is ≤ 0, or whose prediction is ≤ 0 in any bin, has no ratio for that series. Each comparison uses
  the windows where the measured ratio and both models' ratios exist (per k_wet estimate); the number dropped is reported.
  Reported: the median ratio, with a 90 % event-bootstrap interval (events drawn with replacement, all windows of a drawn event
  count once per copy; 1000 draws; seed 3901). Below 1 means drying slows within a window (the K1 shape); about 1 means exponential.
- **(2) Classes.** By the measured A − c of the first dry bin: ≥ 1 dB and < 1 dB; every quantity is given for all windows and
  per class, with n (windows and distinct events).
- **(3) Errors**, per class, model and estimate, each with its bootstrap interval: level error = median(model) − median(measured)
  at the first dry bin; decay-rate error = median ratio(model) − median ratio(measured), the ratio of (1).
- **(4)** 1 / k_dry of the K0 refit (min) at each estimate (K0 has one drying rate), with the A7 K1 values beside it.
- Then STOP.

### Result of the dry-path diagnostic (run 2026-11-22, exit 0; report `reports/a7_dryshape.md`)

No refitting; nothing selected. 1073 windows (13 events) kept; 757 (gauge) / 752 (radar) with all three ratios. 310 dropped
because the measured early rate is ≤ 0 (A − c not falling over 5-15 min).
- (1) Median ratio rate(late)/rate(early): measured 0.227 (90 % 0.108-0.339); K1 0.653 (gauge) / 0.695 (radar); K0 1.000.
  The measured drying slows within a window much more than K1 does; K0 is exponential by construction.
- (2) ≥ 1 dB: 199 / 197 windows, measured ratio 0.347; < 1 dB: 558 / 555 windows, measured ratio 0.156-0.159.
- (3) Level error at the first dry bin: K1 −0.28 / −0.29 dB, K0 −0.34 / −0.35 dB (≥ 1 dB class about −1.0 dB for both).
  Rate error: K1 +0.43 / +0.47, K0 +0.77 (both classes the same order, K1 nearer). On these windows K1 is nearer in shape
  and level; both start too low.
- (4) K0 1/k_dry: 8.88 min (gauge), 13.22 min (radar). K1 (A7 fit.pkl): 81.5 / 12.2 / 5.4 / 6.0 min (gauge) and
  95.1 / 17.1 / 8.4 / 8.0 min (radar) at W = 0 / 0.5 / 1 / 2 dB. The 95.1 vs 94.9 min of review table (2) at the radar
  estimate at W = 0: A7's own radar refit vs the review's refit of the same rung.

## Control for the within-window ratio (2026-11-22, logged before any run of it)

Asked after the dry-path diagnostic: can baseline offsets plus the window selection alone make a plain exponential drying
look like the measured slowing (ratio 0.23)? Fake data only; no fit of any kind (real or fake). Script `a7_dryshape_control.py`.

- **Fake world.** The step 3c / A7 fake world (`fake6.make` as in `s3c_a7_variant.run_one`: the TRAIN links and storms, the
  fake F and P, the radar scaling of the added events, radar and gauge inputs with their errors). Truth K0 (kind `const`),
  two truths, each the A7 K0 pair it comes from: (G) 1/k_dry 8.88 min with 1/k_wet 1.74 min (gauge estimate), (R) 1/k_dry
  13.22 min with 1/k_wet 10.92 min (radar estimate). One dataset per truth, seeds 3920 (G) and 3921 (R).
- **Noise.** As in step 3c: an offset error per link-event, normal, sd 0.136 dB (measured in E3; median 0, 10-90 % −0.17 to
  +0.17 dB), the link shift (sd 0.088 dB), white noise (0.072 dB per minute), the 0.3 dB grid. "Offsets off" = the same
  dataset with the offset sd set to 0 (same random numbers drawn, so the same storms and truth); everything else unchanged.
- **Windows and ratio: exactly the diagnostic's** (`a7_dryshape.windows`, `ratios`, the same config `a7d`): the learning
  events (no flag: the A7 flag removed none), the dry-path rule of review check (5) on the radar input the fake gives,
  A − c > 0.15 dB in all six bins 5-30 min, a ratio only where the early rate > 0. Median ratio with the 90 % event
  bootstrap (1000 draws, seed 3901), all windows and per class (first dry bin ≥ 1 dB / < 1 dB), with n.
- **Reading (pre-registered, from the request).** Per truth, with offsets on: "not explained by offset and selection" if the
  fake K0 ratio's interval (all windows) contains 1, or if the real median lies below the fake interval in both classes
  (real medians of the same class: 0.347 for ≥ 1 dB, 0.156 / 0.159 for < 1 dB, gauge / radar; the overall 0.227 shown beside).
  Otherwise "explained": then we stop to rethink. The real slowing counts as not explained only if both truths say so;
  if they differ, that is reported as it is.
- Then STOP.

### Result of the control (run 2026-11-22, exit 0; report `reports/a7_dryshape_control.md`)

Fake K0 truths, no fit. Median ratio (90 %), offsets on: G (8.88 min) 0.296 (0.229-0.375), 413 windows; ≥ 1 dB 0.615
(0.528-0.685, 42 windows); < 1 dB 0.254 (0.200-0.313, 371). R (13.22 min) 0.436 (0.309-0.578), 435; ≥ 1 dB 0.883
(0.674-0.996, 38); < 1 dB 0.382 (0.284-0.450, 397). Offsets off: G 20 windows kept, 0.098 (−0.134 to 0.407); R 76 kept,
0.721 (0.541-0.838).
- Pre-registered reading: neither fake interval contains 1; the real medians lie below the fake intervals in both classes
  for both truths, so **"not explained by offset and selection"** at both truths.
- Stated with it: exponential drying alone, through this selection with offsets and the 0.3 dB grid, already gives a ratio
  far below 1 (0.30 / 0.44), and the offsets are what puts most windows above 0.15 dB (480 / 562 kept with them, 20 / 76
  without). Overall, the real 0.227 is just below the G interval (lower end 0.229); the clear separation is in the ≥ 1 dB
  class (real 0.347 vs fake 0.53-0.68 and 0.67-1.00), which has far fewer fake windows (42 / 38) than real (199).

## Step 8: naming the drying law (2026-11-22, logged before any run of it)

**Question served.** Q2 (what is k?): give the A7 drying curve k_dry(W) a closed form, and accept it only if it does the
job of the free curve inside the model. Script `a8_name.py` (new), library `a8_forms.py` (new), tests `a8_test.py`.
Real TRAIN data of the 14 learning events (the A7 setting, the A7 flag: 0 removed). VAL and TEST are not opened.

**(1) Input: the curve and its points.**
- The curve: the A7 K1 fit (`a7_real_fit/fit.pkl`), k_dry(W) = `Model.k(x_e, "drying", 0, W)` at e = gauge and radar
  (the A7 parameter vectors x and x_alt). Nothing is refitted to make the points.
- The points: the W bins of the frozen A4 drying domain, pooled over the bands (`a4_coverage_domain.csv`: band pooled,
  regime drying, in_domain), one point per bin at its centre (0.15, 0.45, ..., 8.85 dB; n = 30). **Weight** = the A4
  count of the bin (`minutes_L2` summed over its in-domain R classes, the count A4 froze), scaled to mean 1.
- The quantity fitted: **y = ln k_dry** (1 / min). Reason: ln k is the model's own parameter, and the error of a rate is
  relative (the A7 interval at W = 0 is 37-279 min, symmetric in ln k, not in k).
- **The band:** the 200-draw event bootstrap of A7 (seed 3900, the same draws), rerun with the whole parameter vector
  saved (A7 saved 1 / k_dry at W = 0, 0.5, 1, 2 dB only, so the band above 2 dB cannot be rebuilt from it). **Code check:**
  every draw of the rerun must give the stored A7 values at W = 0, 0.5, 1, 2 dB to 1e-9 relative, else **STOP** (the band
  is not reported). The band (5-95 % per point) is reported and drawn; it does not enter the AICc.
- Point for the review (an observation, not a change): with these weights the 0-0.3 dB bin carries 58 % of the weight
  (17.3 of 30), where the A7 curve is least constrained (1 / k_dry at W = 0: 37-279 min). The rule is applied as asked.

**(2) Candidates, all on the same weighted points, at both estimates.**
- Physics forms (k in 1 / min, W in dB): linear k = a + b·W; saturating k = k_max·W / (W + W_h); power k = a·W^p;
  saturating with floor k = k_0 + k_max·W / (W + W_h). Positive parameters through their logarithm (a of the linear form,
  k_max, W_h, a of the power form, k_0); b and p real. Fit = weighted least squares of ln k(form) − y (scipy
  `least_squares`, a fixed grid of starts per form, the best kept). A form with k ≤ 0 at a point gets ln k = ln 1e-12
  there (so it loses).
- PySR (2.7.2): target k_dry at the points, weights as above, loss = weighted (ln k̂ − ln k)² (k̂ ≤ 0: penalty
  100 + |k̂|), i.e. the same objective as the physics forms. Operators + − × / ^ and exp; complexity limit 10 (`maxsize`);
  `^` with a simple exponent (constraint (−1, 1)); no exp inside exp; 64-bit; 100 iterations, 15 populations;
  deterministic, serial; **seeds 0-4 at each estimate** (10 searches), each in its own process. **Kept:** at each estimate,
  the Pareto front of complexity against loss pooled over its 5 seeds (per complexity the lowest loss; kept if its loss is
  below that of every lower complexity); the union of the two fronts, duplicates of the same expression removed.
- Every kept PySR expression is a form: its numbers are its parameters (p = the number of floating constants in its
  sympy expression), refitted at each estimate by the same least squares from PySR's values.
- **AICc** (Gaussian, weighted; σ counted): K = p + 1, AICc = n·ln(Σ w·r² / n) + 2K + 2K(K + 1) / (n − K − 1), n = 30.
  ΔAICc_e = AICc_e − the lowest AICc_e of all candidates. **One form for both estimates:** Δmax = max(ΔAICc_gauge,
  ΔAICc_radar). The best = the lowest Δmax (tie: the lower summed AICc). **The rule "within 2 AICc of the best but with
  fewer parameters wins"**: among the candidates with Δmax ≤ Δmax(best) + 2, the one with the fewest parameters (tie:
  the lower Δmax) is the chosen form.
- **The trial order of (3):** the chosen form, then the other candidates on the Pareto front of (p, Δmax) (no candidate
  with no more parameters and a lower Δmax), by ascending Δmax (tie: fewer parameters). Candidates with Δmax > 10 are not
  tried; at most 6 are tried.

**(3) Plug-back, the acceptance rule.**
- The model: the A7 model with the drying rate k_dry = form(W; θ) in place of the K1 spline (no dependence on R, as K1);
  wetting K0 held at the estimate (the A7 parameter vector's own gw: 1 / k_wet 1.74 / 10.92 min); F and P measured parts
  fixed, extensions free; the same 5 min values (`stage2_w5` of A7 = counted and used), the same Huber 0.3 dB loss, no
  smoothness penalty (a form has no knots). Fitted on the unflagged learning events from θ of (2) at that estimate and the
  extension of the A7 fit at that estimate (L-BFGS-B, maxiter 300 as A5).
- How the form enters the kernel: ln k(W; θ) is tabulated on a geometric W grid (0 and 60 points from 0.01 to 9 dB;
  the value at W = 0 is the form at 1e-6 dB), clipped to the kernel's bounds of ln k, and the unchanged `ksurf` kernel
  reads it as K1 knots (piecewise linear in W, held above 9 dB as K1 is). The gradient in θ is the kernel's exact
  gradient in the knot values times the derivative of the table in θ. Unit tests: the table is within 0.002 in ln k of
  each physics form between the grid points at A7-like parameters; the loss equals the plain `ksurf.Model` loss with
  the same knots; the gradient matches finite differences.
- **CV**: the 5 folds of A7 grouped by event (`ladder.folds`), each fold refitted from the full fit (maxiter 150), the
  held-out Huber loss on the L-dryhigh values only (`high & used`), per event; CV error = sqrt(2 × mean).
- **The references, the free K1 and K0 at each estimate**, are the stage-2 fits of the review (`a7_review/sel_mid.pkl`,
  F as measured: at the gauge estimate this is A7's own selection, reproduced in the review to 2.2e-16) with their
  held-out sums recomputed by the same fold code. **Code check:** their CV losses must equal `a7_review_cv.csv` (F mid)
  to 1e-9 relative, else **STOP**. At the radar estimate the free K1 is thus the review's radar selection (it carries the
  Deviation 15 caveat), not A7's x_alt refit; this is the only K1 at the radar estimate with a held-out loss.
- **Accept** the form only if, at BOTH estimates: CV(form) − CV(free K1) ≤ **0.00291 dB** AND CV(K0) − CV(form) >
  **0.00291 dB**. The paired 90 % event-bootstrap intervals of both differences (`ladder.paired_interval`, 1000 draws,
  seed 905) are reported beside; they are not part of the rule. If the form fails, the next form of the trial order is
  tried; **if none passes, the free K1 curve remains the stated law and no closed form is claimed.**

**(4) Report.**
- The accepted formula and its parameters at both estimates, each with a 90 % (5-95 %) event-bootstrap interval: 200
  draws (seed 3900, the A7 draws), in each draw the plugged-back form refitted with k_wet held at that estimate,
  extension free, from its full fit (the draw's events count as often as drawn, as A7). The same draws also give the
  band of (1).
- The drying equation written out: after rain dW/dt = −k_dry(W)·W; and the full W(t) model (wetting K0, drying, the target
  F, the path term). One line of physical meaning; R5 restated (no mechanism claimed). Claims R1, R3 (revised), R4, R5, R6
  and the E20150831_0455 caveat stand.
- Execution: one detached process, one child per part (`curve`, the PySR searches, `refs`, the plug-back trials, the
  bootstrap in blocks of 20 draws per estimate), cache `research/.cache/waa_ksurface/a8_name/`, log
  `outputs/reports/a8_name_terminal.log`, keep-awake, free-memory floor 1.5 GB, memory log every 10 min. The expected run
  time is reported before the launch. Then Part 2 (the Block B pre-registration, written, not run) and STOP.

**Step 8, execution note (2026-11-22, before launch; not a scientific deviation).** PySR could not start in the `cmlpipe`
env: (i) with the shell's `CONDA_PREFIX` at the base install, juliacall used the base `miniconda3\julia_env`; the
launcher now sets `CONDA_PREFIX` to the env (as `conda activate` does), and juliapkg installed Julia 1.13.4 into
`envs\cmlpipe\julia_env`; (ii) Julia's Windows TLS (schannel) fails on every HTTPS request on this machine ("the
certificate chain is incomplete"; Python reaches the same hosts), so three binary artifacts could not be downloaded by
Julia: OpenSpecFun, micromamba, pixi. Each was downloaded with Python from the URL in its package's `Artifacts.toml`,
its sha256 checked against that file, and unpacked into the Julia depot by Julia's own `create_artifact`, whose git
tree hash was checked against the file (all three matched). No TLS check was switched off. Smoke test on SYNTHETIC
points (k = 0.01 + 0.2·W / (W + 0.5), no real data) with the settings of (2): 164 s per search, front of 6 equations.
Unit tests (`a8_test.py`, 7) pass; timing probe: the tabulated form costs 1.27 times a K1 loss evaluation.

## Naming cross-check: two independent tools (2026-11-22, logged before any run of them; step 8 still running)

**Question served.** Q2: does an independent search on the same input name the drying curve differently from step 8?
Script `a8x_crosscheck.py` (new). It reads only the step 8 input (the A7 K1 fit, the A4 table) and, at the end, the
step 8 cache; it does not touch the step 8 run. VAL and TEST are not opened.

**Disclosure (corrected from the request).** The request asked to state that the step 8 result has NOT been seen. That is
not true in full: the step 8 AICc ranking (`a8_name/rank.pkl`, read 11:37) was seen and reported: chosen form
k = c2 / (c1 − exp(c0·W)) (PySR, p = 3, Delta_max 30.7), the physics forms at Delta_max 92-138, no other candidate with
Delta_max <= 10. **Not seen:** the step 8 plug-back (accepted or not) and its bootstrap. These rules are written after
seeing that ranking.

**Input (exactly that of step 8 (1)).** The 30 A4 drying points, the density weights (mean 1), y = ln k_dry of the A7
K1 fit at the gauge and the radar estimate (`a8_forms.points`, `a8_forms.k1_lnk`). Every formula of both tools is scored
as in step 8: weighted least squares of ln k(form) − y (`a8_forms.fit_curve`), AICc with K = p + 1, n = 30, Delta_max
over the two estimates, and the step 8 choice rule (`a8_forms.rank`: the fewest parameters within 2 of the best
Delta_max).

**Tool 1, sparse regression (best subset).** k = sum of c_j·theta_j(W) over a subset of the library {1, W, W², 1/W,
√W, exp(−W), W/(1 + W)}; every subset of 1, 2 or 3 terms (63 subsets), p = the number of terms. Each subset fitted by the
step 8 least squares, started from the weighted linear least squares of k on the terms with weights w / k² (the
first-order equivalent of the ln k loss). The chosen subset by the step 8 rule over the 63.

**Tool 2, the Bayesian Machine Scientist (BMS).** The given GitHub address does not exist; the code is taken from the
authors' repository https://bitbucket.org/rguimera/machine-scientist, pinned at commit f4cf1e8, cloned into
`research/.cache/waa_ksurface/a8x/` (git-ignored). Operators as PySR: + − × / and exp, power; expression size at most 10
(`max_size`); its own prior file for one variable (the one shipped closest to nv = 1, recorded in the report); parallel
tempering as shipped; seed 0; at each estimate one run of 3000 MCMC steps after 1000 burn-in on x = W, y = k_dry (BMS's
own likelihood: unweighted, on k; it cannot take weights). **Top 5** per estimate = the five expressions visited most
often after burn-in, with that share as their posterior probability. Each is then refitted and scored by the step 8
objective above (weighted, ln k). **Fallback:** if BMS is not running within 30 min of the start of its install, Operon
(pyoperon); if that fails too, gplearn; same operators, size limit 10; then the Pareto front (size vs loss) is reported.

**Agreement.** The two tools "agree" if their chosen forms are the same family (the same expression with the constants
renamed, `a8_name.structure`; for the sparse tool, its sum of terms written out) or within 2 AICc of each other at both
estimates. The same test against step 8's form is reported.

**Plug-back queue.** A form of either tool goes to plug-back if it has no more parameters than step 8's form and an AICc
lower by more than 2 at BOTH estimates. Step 8's form = its accepted form; **if step 8 accepts none, its chosen (tried)
form** (this case is not covered by the request; flagged for the review). The plug-back is step 8's own `plug_part` code
and rule (CV within 0.00291 dB of the free K1 and better than K0 by more than 0.00291 dB, at both estimates). All
plug-backs are queued until step 8 has finished and at least 4 GB is free.

**Effect on step 8.** None, except through that plug-back rule.

**Execution.** One tool at a time, each a single light process at below-normal priority; free memory is checked before
each and the process stops itself if it falls below 1.5 GB.

### Result of the naming cross-check (run 2026-11-22 11:53-12:19, exit 0; report `reports/a8x_crosscheck.md`)

- **Sparse (best subset, 63 subsets):** chosen k = c0 + c1·√W + c2·exp(−W) (p = 3; Delta_max 0 among the 63);
  gauge c = 0.418, −0.134, −0.400, AICc −133.83; radar c = 0.248, −0.062, −0.240, AICc −163.17. (It reaches k = 0 near
  W ≈ 9.7 dB at the gauge estimate, outside the domain.)
- **BMS** (Bitbucket f4cf1e8, prior nv1.np5, size <= 10; 3000 samples after burn-in per estimate, 12 min each; no
  fallback needed): gauge top 1 W²·(a1 + W)^a0 (probability 0.46); radar top 5 all the family a·W^(b^W) (0.16, 0.14,
  0.10, 0.08, 0.04; redundant parameter products of one family). Chosen by the step 8 rule over the 10: a·W^(b^W)
  (p = 2), AICc −126.20 / −175.65.
- **Step 8's form** (read from the step 8 cache at report time; this is when its plug-back verdict was first seen):
  pysr_gauge_c8, **accepted** in step 8; AICc −137.34 / −207.05, p = 3.
- **Agreement:** none. Sparse vs step 8: not the same family, dAICc +3.5 (gauge) / +43.9 (radar); BMS vs step 8: +11.1 /
  +31.4; sparse vs BMS: −7.6 / +12.5. Both tools' best forms are worse than step 8's at both estimates.
- **Plug-back queue: 0** (no form with p <= 3 and AICc lower by more than 2 at both estimates). Step 8's verdict is
  unchanged; nothing waits for step 8.

### Result of step 8 (run 2026-11-22 11:03-16:00, exit 0; report `reports/a8_name.md`, log `reports/a8_name_terminal.log`)

**(1) Input.** 30 A4 points, the 0-0.3 dB bin carries 17.3 of 30 weight. Band: 400 K1 refits (200 per estimate, seed
3900); code check against the stored A7 draws REPRODUCED (largest relative difference 0.0e+00).

**(2) Candidates.** 4 physics forms + 11 distinct PySR expressions (63 equations from 10 searches, 14 on the fronts).
Physics forms: Delta_max 92.5 (sat, k_max 0.229 /min, W_h 1.724 dB), 95.1 (sat_floor, k_0 → 0), 122.6 (power), 137.8
(linear). Best Delta_max: **pysr_gauge_c8, k = c2 / (c1 − exp(c0·W))**, p = 3, AICc −137.34 / −207.05 (Delta 30.68 at
the gauge estimate, 2.56 at the radar estimate; at each estimate a different PySR form is lowest: radar_c9 at the gauge
estimate, radar_c10 at the radar estimate). No candidate with fewer parameters within 2 of it, so it is chosen; no other
candidate has Delta_max <= 10, so the trial order is this form only.

**(3) Plug-back (CV on L-dryhigh, dB).**

| estimate | form | free K1 | K0 | form − K1 (≤ 0.00291) | K0 − form (> 0.00291) | full fit converged |
|---|---|---|---|---|---|---|
| gauge | 0.38803 | 0.38746 | 0.40759 | +0.00057 (90 %: −0.00342 to +0.00356) | 0.01956 (0.01631 to 0.02529) | **no** (L-BFGS-B stopped at 261 iterations without success) |
| radar | 0.38808 | 0.38653 | 0.40490 | +0.00155 (−0.00335 to +0.00512) | 0.01682 (0.01360 to 0.02324) | yes (146) |

**Accepted by the logged rule at both estimates.** The rule has no convergence clause; the non-converged gauge full fit
is recorded, not acted on (its fold refits start from it, as for every model).

**(4) The accepted law, refitted through the kernel.** The refit changed the shape, not only the numbers: c0 went from
−4.54 (curve fit, radar) to −18.13 / −20.49. Read as a logistic switch (for c1, c2 < 0, all full fits and 199 / 196 of
200 draws):

    k_dry(W) = k_inf / (1 + exp(−(W − W_half) / s)),   k_inf = c2 / c1,  W_half = ln(−c1) / c0,  s = −1 / c0

| estimate | c0 | c1 | c2 | 1 / k_inf (min) | W_half (dB) | s (dB) | 1 / k_dry at W → 0 (min) |
|---|---|---|---|---|---|---|---|
| gauge | −18.132 (−18.218 to −18.119) | −0.00400 (−0.01102 to −0.00141) | −0.00061 (−0.00191 to −0.00022) | **6.60 (5.11 to 8.97)** | **0.30 (0.25 to 0.36)** | 0.055 (0.055 to 0.055) | 1655 (527 to 4581) |
| radar | −20.485 (−20.495 to −20.470) | −0.00384 (−0.01241 to −0.00094) | −0.00040 (−0.00136 to −0.00009) | **9.69 (7.61 to 12.51)** | **0.27 (0.21 to 0.34)** | 0.049 (0.049 to 0.049) | 2537 (603 to 7983) |

Intervals: 90 % (5-95 %), 200 event-bootstrap draws per estimate, all draws (form converged in 181 / 195; the
converged-only intervals differ in the second digit at most). W_half over the draws with c1, c2 < 0 (199 / 196); in the
other 1 / 4 draws both signs flip, which is the same switch with a hard edge (k ≤ 0 below the pole → the kernel's slowest
rate).

**Caveats (recorded, not acted on).**
- **c0 (and s) is not identified by the bootstrap.** It moves by < 0.6 % across draws because every refit starts from
  the full fit and the loss is flat in it; its interval is not an uncertainty. The switch width s ≈ 0.05 dB is far below
  the 0.3 dB RSL quantization and comparable to the table spacing there (≈ 0.035 dB): the POSITION of the switch
  (W_half) and the plateau are constrained, its SHARPNESS is not.
- **The accepted curve leaves the free-K1 band** at W ≈ 0.25-0.4 dB (faster than K1, 1 / k 13.8 vs ≈ 25 min at 0.3 dB,
  gauge) and below ≈ 0.15 dB (slower: 275 vs ≈ 56 min at 0.1 dB); above 0.5 dB it is inside the band at both estimates.
  The held-out loss cannot tell the two shapes apart (difference within the margin, interval across zero). So the
  stated law is "a constant rate above ≈ 0.3 dB that stops below it"; how abruptly it stops is not determined.
- The point fit preferred the form at the radar estimate (Delta 2.6) and not at the gauge estimate (Delta 30.7).

**The equations.** After rain (F = 0): **dW/dt = −k_dry(W)·W**, k_dry as above: exponential decay with 1 / k_inf =
6.6 min (gauge estimate) / 9.7 min (radar estimate) while W is above ≈ 0.3 dB, then a residual of ≈ 0.3 dB that decays
over hours to days. The full model, per link-event, per minute, W = 0 at the start of the window:

    dW/dt = k(R, W)·(F(R) − W),   k = k_wet (K0; 1 / k_wet 1.74 / 10.92 min at the gauge / radar estimate) if F(R) > W,
                                  k = k_dry(W) (the switch above) otherwise
    A − c = W + L·P(R(t − d))

F, P = the E4 curves as measured, with the fitted effective extensions (R1). Integrated exactly per minute
(W ← F + (W − F)·e^(−k)).

**Physical meaning (one line).** Above ≈ 0.3 dB the antenna dries with one time constant (≈ 7-10 min); the last ≈ 0.3
dB of excess attenuation is not removed on that time scale.

**R5 restated.** This curve does not separate a W-dependent rate from a second, slow store: a residual that persists
below 0.3 dB is what a slow second store would also produce. No mechanism (film, droplets, a second store) is claimed
or excluded. R1, R3 (revised), R4, R6 and the E20150831_0455 caveat stand. The cross-check (above) found no form that
beats this one; its verdict is unchanged.

## Offset check: can a plain exponential drying plus offsets and the 0.3 dB grid make the step 8 switch? (2026-11-22, logged before any run of it)

**Question served.** Q2: is the step 8 switch (drying stops below W_half ≈ 0.3 dB) a property of the drying, or of the
instrument floor (baseline offsets + quantization)? Fake data only. Script `a8o_offset.py` (new). VAL and TEST are not
opened. The step 8 result and the Block B freeze (37470fa) are known when these rules are written.

**Answer first: did the earlier fake gates carry per-event baseline offset errors? Yes.** Every fake truth of A6, A6
final, S1, step 3, step 3b, step 3c and step 3d (and the dry-shape control) was made by `fake6.make` with an offset error
per link-event drawn from a NORMAL distribution of sd 0.136 dB (E3), plus the link shift (sd 0.088 dB), white noise
(0.072 dB per minute) and the 0.3 dB grid with a random phase. In particular step 3c `g_088` (K0 truth, 1 / k_dry 15 min,
A7 procedure, these offsets) returned K0. What was NOT tested: offsets drawn from the MEASURED distribution itself (it
has a positive mean and a heavier right tail than the normal), and a K0 truth at the fast real drying time (9.7 min).

**The measured offset distribution.** The E3 quantity, per link-event of the 14 learning events: the mean of A − c over
the counted dry 5 min bins of the 30 min before the first wet bin (at least 3 such bins), from the TRAIN data layer
(pre-rain windows only; no drying tail is read). Measured now: 4 547 link-events, sd 0.136 dB (= E3), mean +0.015 dB,
10-90 % −0.115 to +0.149 dB. (The request quoted about −0.2 to +0.2 dB; the measured spread is used, not the quoted one.)
Each fake link-event gets one value drawn with replacement from these 4 547, uncentred.

**The truth.** Plain exponential drying, K0 / K0: 1 / k_dry = **9.7 min** (step 8's plateau at the radar estimate),
1 / k_wet = **10.92 min** (the radar-input estimate, as the control's truth R). Everything else of the step 3c fake world
unchanged (true rain, F_true, P_true, link shift 0.088 dB, white noise, the 0.3 dB grid, missing values, the 37 added
events' radar factor). **How the offsets enter:** `fake6.make` with the normal offset sd set to 0 (the same random numbers
drawn, as the control did), then the drawn measured offset added to every minute of its link-event. Adding a constant
after the rounding equals rounding the shifted series with a shifted phase, and the phase is uniform and independent, so
this is the same as adding the offset before the grid (unit test).

**Seeds.** Fresh: **4200-4204** (5 replicates); the offset draw of replicate r uses its own stream seeded (seed, 1).

**Procedure.** The full A7 procedure exactly as step 3c (`s3c_a7_variant.procedure`): the tail flag on the fake data
before any fit, the 14 learning events only, stage 1 wetting, stage 2 drying K0 vs K1 on L-dryhigh with margin 0.00291 dB
and the paired 90 % interval excluding zero, k_wet at both estimates. Reported per seed: the drying rung, the K1 gain with
its interval, 1 / k_dry at both estimates.

**The switch fit.** In every seed (whatever the rung): the step 8 form k = c2 / (c1 − exp(c0·W)) plugged back exactly as
in step 8 (`a8_forms.FormModel`, the unchanged kernel, the same table, L-BFGS-B, maxiter 300) at the **radar-input
estimate** of that seed's k_wet (the estimate of the frozen equation), on that seed's stage-2 values, extension free from
the seed's `x_alt`, θ started at step 8's curve-fit values at the radar estimate (c0 = −4.541, c1 = −0.0849,
c2 = −0.0104). W_half = ln(−c1) / c0 when c1, c2 < 0 (if both > 0: the pole ln(c1) / c0; otherwise undefined). Reported:
θ, W_half, 1 / k_inf, convergence.

**Reading (from the request, written now).**
- "**Consistent with an instrument floor**" if drying K1 is selected in **at least 3 of 5** seeds AND the median W_half
  over the K1 seeds lies within **0.2-0.4 dB**. The claim then becomes: "drying is exponential with 1 / k_dry ≈ 7-10 min
  down to ~0.3 dB; below that the data cannot resolve it", recorded as new restriction **R7**.
- "**The non-exponential claim stands**" if K0 is selected in **at least 4 of 5**.
- Otherwise **undecided** (reported as such; no R7).
- One truth, 5 replicates; the reading rests on these draws.

**Execution.** One detached process, one child per seed (cached in `research/.cache/waa_ksurface/a8o_offset/`, log
`outputs/reports/a8o_offset_terminal.log`), keep-awake, free-memory floor 1.5 GB, memory log every 10 min. Expected time:
about 5 min per seed for the procedure (step 3c: 4.6 min per run) plus 2-5 min for the switch fit, about 40-50 min in all.

## Block B, execution note (2026-11-22, logged before any Block B code is run; the rules of 37470fa unchanged)

Code `b_val.py` (with `b_val_test.py`, 5 unit tests on synthetic data, pass). The points the frozen rules leave open,
fixed now, before any run:
1. **Pre-VAL code checks (STOP before VAL if any fails).** (a) Our frozen equation, run through the unchanged kernel on
   TRAIN stage 2, reproduces the step 8 plug-back training loss at the radar estimate to 1e-9 relative. (b) The Part 1
   wrappers (Part 1's own `literature_s8c.Set.predict` and `WAAEquation.run`, read only) reproduce Part 1's TRAIN rows of
   `literature_s8c_rmse.csv` (Schleiss b, Pastorek b, and Part 1's equation, called "ours" there; all links and L < 1 km)
   within 0.0005 dB and with the same number of bins; on TRAIN a link without an a_link gets 1, as Part 1 did.
2. **Definitions kept per model:** the Part 1 models keep their 1 min lag; ours and the recipes have d = 0. Missing rain
   minutes are 0 for ours, the recipes and the Part 1 equation (as the kernel); Part 1's `Set` is used unchanged. A value
   is scored only if every model's prediction is finite (the same values for every model).
3. **Drop rule:** a VAL link-event whose link has no stored a_link in Schleiss b, Pastorek b or the Part 1 equation is
   dropped for all models (count reported).
4. **g_e of VAL:** `g_path` of the Part 1 table if `path_used`, else 1. S-ratio = the VAL events with `path_used`.
5. **M1:** RMSE of the 5 min A − c; the 1000 event draws (seed 4100) are made once and used for every set, link group
   and model; RMSE of a draw = sqrt(Σ m_e S_e / Σ m_e N_e).
6. **M2:** the review check (5) windows on all kept VAL link-events (radar input / g_e, dry below 0.1 mm/h, at least
   10 wet minutes before), lags 5, 10, 20 min, both sets; interval from the same draws (each value repeated as often as
   its event is drawn).
7. **M3:** E4's measurement (`e4_remeasure.measure` steps: area-mean selection, the adopted rule and n_short of the E3
   table, the line per band and class, the bootstrap settings of the length test) on the kept VAL link-events of each set;
   cells = the E4 cells that are also eligible on the VAL measurements; a model is "inside" a cell if both its intercept and
   slope lie inside the measured 90 % interval.
8. **Second freeze record** `a8_block_b_freeze2.json`: the recipe fits (`b_val_recipes.json`, with the code-check
   numbers), `b_val.py`, and the first freeze record; committed before `--val`. `--val` re-checks every hash of both
   records (line endings normalized) and stops on any change; it refuses to run a second time.
9. **Order and time:** `--recipes` (TRAIN only; about 10-20 min) → commit → `--freeze` → commit → `--val` detached when at
   least 4 GB is free after the offset check (VAL build by the Part 1 builder 10-30 min, predictions and metrics about
   10 min: about 20-40 min in all).

### Result of the offset check (run 2026-11-22 21:06 - 2026-11-23 10:43, exit 0; report `reports/a8o_offset.md`)

The machine slept from about 21:45 to 10:38 inside r4 (r4 wall time 785 min; about 6-10 min of work per seed); the run
resumed and finished on its own. Lowest free memory 0.49 GB, 5 low-memory log lines, no child died.

| seed | drying | K1 gain (90 %) | 1 / k_dry gauge / radar (min; truth 9.7) | switch W_half (dB) | switch 1 / k_inf (min) | switch converged |
|---|---|---|---|---|---|---|
| 4200 | K0 | −0.00145 (−0.00425 to +0.00071) | 13.3 / 13.7 | 0.048 | 13.6 | yes |
| 4201 | K0 | +0.00134 (+0.00092 to +0.00223) | 8.7 / 10.4 | 0.060 | 10.2 | no |
| 4202 | K0 | −0.00048 (−0.00072 to −0.00019) | 10.7 / 11.7 | 0.047 | 11.5 | no |
| 4203 | K0 | +0.00096 (+0.00063 to +0.00174) | 10.2 / 11.6 | 0.053 | 11.5 | yes |
| 4204 | K0 | −0.00038 (−0.00112 to +0.00150) | 10.7 / 11.3 | 0.047 | 11.2 | yes |

**Reading (as logged): the non-exponential claim stands** (K0 in 5 of 5). R7 is NOT adopted. Stated with it: a plain
exponential drying seen through the measured offsets and the 0.3 dB grid gives no K1 (every gain below the 0.00291 dB
margin), and the step 8 form fitted to it puts its switch at W_half ≈ 0.05 dB, not ≈ 0.3 dB as on real data. So the real
switch at ≈ 0.3 dB is not reproduced by the offsets and the grid of this fake world. R5 still applies (the slow residual
below 0.3 dB may be a W-dependent rate or a second, slow store). The 1 / k_dry recovered (8.7-13.7 min for 9.7) is
reported, not judged (no recovery criterion was set for this check). Naming cross-check: restated in the report (sparse
1 + √W + exp(−W); BMS a·W^(b^W); neither agrees with step 8; queue 0).

## Deviation 16: Block B crashed after reading VAL; one-line fix and a second read (2026-11-23, logged before the fix)

**What happened.** The `--val` run (10:50, after both freeze records were checked unchanged) read VAL (3 250 link-events,
2 944 at 28 / 38 GHz, 18 events), predicted every model and computed M1 and M2 in memory, then stopped in M3 with a
pandas TypeError (`meas.eligible & [list]`: a boolean Series combined with a plain list, which this pandas version
refuses). Nothing was saved or printed except those counts and the timings: **no M1, M2 or M3 number was seen.**

**The fix (code only, no rule changes).** In `m3_cells` the mask is built as two numpy boolean arrays. To make sure no
other code path fails after VAL is read, a dry run of the whole `--val` path (predictions, M1, M2, M3, report) is added
(`--dryrun-train`): it runs on the TRAIN link-events at 28 / 38 GHz (TRAIN g_e), writes only to the scratch cache
(`research/.cache/waa_ksurface/b_val/dryrun/`), and is not a result. Then `b_val.py` is hashed again into a third freeze
record (`a8_block_b_freeze3.json`, which also re-hashes the first two records and the recipe fits), committed, and
`--val` is run again; it checks the first record and the third.

**Disclosure.** VAL is read a second time, by the same builder, with the same rules; nothing about the models, the
metrics or the readings changes, and no VAL number influenced the fix. The rule "VAL is read once" of
`block_b_prereg.md` §4 is broken in the letter (two reads), not in substance (one set of results, computed once).

**Deviation 16, addendum (2026-11-23 11:00).** The second `--val` run (10:58; first and third freeze records checked
unchanged) read VAL, computed M1-M3 and **saved them** (`b_val/val.pkl`), then the report writer failed because M3 had no
cell (empty table). The report-writing part of `b_val.py` was fixed (empty M3 handled; header states the two reads) and
the report written with `--report` from the saved results: VAL was NOT read a third time and no number was recomputed.
`b_val.py` now differs from its hash in the third record only in `report()` (text and the empty-table case).

### Result of Block B (VAL, second read 2026-11-23 10:58; report `reports/b_val.md`)

VAL: 3 250 link-events built, 2 944 at 28 / 38 GHz, 18 events (5 with a gauge ratio); 0 dropped by the a_link rule;
391 024 scored 5 min values (78 881 on links < 1 km). **M1, RMSE (dB), ours first; readings as pre-registered:**

| set / links | ours | Schleiss b | Pastorek b | Part 1 eq. | no WAA | no memory |
|---|---|---|---|---|---|---|
| S-all / all | 0.6385 | 0.6628 (ours better) | 0.6315 (tie) | 0.6273 (**Part 1 better**) | 0.7434 (ours better) | 0.6554 (ours better) |
| S-all / < 1 km | 0.4953 | 0.5460 (ours better) | 0.4950 (tie) | 0.4839 (**Part 1 better**) | 0.6354 (ours better) | 0.5191 (ours better) |
| S-ratio / all | 0.7055 | 0.7302 (ours better) | 0.6980 (tie) | 0.6902 (**Part 1 better**) | 0.8278 (ours better) | 0.7273 (ours better) |
| S-ratio / < 1 km | 0.5282 | 0.5890 (ours better) | 0.5303 (tie) | 0.5159 (tie) | 0.6927 (ours better) | 0.5588 (ours better) |

Paired 90 % intervals of RMSE(X) − RMSE(ours) are in `tables/b_val_m1_paired.csv` (e.g. Part 1 equation, S-all / all:
−0.0112, −0.0206 to −0.0009; Pastorek b, S-all / all: −0.0070, −0.0144 to +0.0029).
- **Stated with it:** S-ratio rests on 5 events. VAL was "used (optimistic)" in Part 1 (its own reports name it so), so
  the Part 1 equation and Part 1's literature fits had VAL in their development; this branch's equation did not.
- **M2 (check, no claim):** ours over-predicts the after-rain attenuation at 20 min (S-all +0.124 dB, 0.053 to 0.176;
  S-ratio +0.083, −0.027 to +0.174); the Part 1 equation +0.054 / +0.026; Schleiss b +0.026 / −0.014; Pastorek b, no WAA
  and no memory under-predict (−0.06 / −0.10). With the dry-shape caveat.
- **M3:** no cell is both an E4 cell and eligible on the VAL measurements (18 events; a cell needs values from at least
  5 events and enough short and long links): the length test has nothing to test on VAL, for any model.

**Deviation 16, accepted (user, 2026-11-23).** The first `--val` run crashed before any number was saved or shown; no
information from it reached any decision. The second read stands as the Block B result. A fourth freeze record
(`a8_block_b_freeze4.json`) hashes `b_val.py` as it now stands (its report writer fixed after the second read), the
recipe fits and the three earlier records, so every Block B file matches a recorded hash.

## The final TEST read: pre-registration (2026-11-23, written before TEST is opened by this branch)

The rules are in `docs/waa_ksurface/test_prereg.md` (hashed in `outputs/products/t_test_freeze.json`). In short:
disclosure (TEST read a second time overall; the first read was Part 1's, for its own model; this branch knew Part 1's
verdicts but never TEST data; our equation frozen as in the VAL run, unchanged after it); the Block B models, metrics,
paired 1000-draw bootstrap (seed 4100) and readings; three sets: known links (TEST events, TRAIN links), new links (the
never-fitted TEST links; Part 1 models with a_link = 1), gauge-ratio events (TRAIN links); each on all links and < 1 km.
Code `t_test.py` (Block B functions unchanged), unit tests (`t_test_test.py`) pass; a dry run of the whole path on TRAIN
(new links played by 20 % of the TRAIN links) passed after one fix found by it (a read-only array in the drop rule).
TEST is read ONCE; if the run crashes: STOP and report before any rerun.

### Result of the final TEST read (2026-11-23 11:29-11:30, exit 0, read once; report `reports/t_test.md`)

Hashes of `t_test_freeze.json` checked unchanged before the read. Known links: 3 050 link-events at 28 / 38 GHz (187
links, 18 events, 0 dropped). New links: 923 link-events (53 of the 59 never-fitted links are at 28 / 38 GHz; 17 events).
Gauge-ratio events: 4 (1 335 link-events). **M1 readings** (paired 90 %, RMSE(X) − RMSE(ours)):
- **No WAA, no memory:** ours better in all 6 set / link cells.
- **Part 1 equation:** better than ours on known links < 1 km (−0.022, −0.034 to −0.001) and on gauge-ratio events, all
  links (−0.027, −0.036 to −0.006); tie in the other 4 (including both new-link cells).
- **Schleiss b:** tie in 5; ours better on new links < 1 km (+0.028, +0.007 to +0.050).
- **Pastorek b:** tie in 5; ours better on new links, all links (+0.028, +0.017 to +0.034).
- Stated with it: the gauge-ratio set has 4 events; TEST was read before by Part 1 (for its own model).
- **M2 (check, no claim):** at 20 min ours −0.10 to +0.02 dB, the Part 1 equation −0.04 to −0.13, Schleiss b −0.07 to
  −0.20; Pastorek b, no WAA and no memory −0.17 to −0.28 (the measured median).
- **M3:** no eligible cell in any set (as on VAL).

## TEST comparison figures (2026-11-23, logged before any figure is made; a VISUALIZATION ONLY)

No fitting, no metric, no decision follows from these figures. Script `t_figures.py` (new).

**Data: only the saved outputs of the TEST run** (`research/.cache/waa_ksurface/t_test/predictions_test.pkl`, written
before any metric): per set (known links, new links) the link-event table, the measured y5 and offset c (A − c = y5 − c),
the counted flag w5, and the total 5 min prediction of every model. No model is rerun and TEST is not read again.
**Not saved, so not plotted (and not recomputed on TEST):** the radar rain series (no rain bars, no shading of wet
minutes, no peak rain rate), the WAA part of every model (no dotted WAA line), the dry-path windows. In place of the
rain shading, each panel shades the span from the link-event's first to its last wet 5 min bin (`first_bin`,
`last_bin` of the data layer, saved in the table), labelled as such; dry bins inside that span are not visible.

**Selection rules (written before looking at any curve):**
- Dry path after the rain = the bins of the window after `last_bin` (the last wet bin of the link): at least 6 bins
  (30 min). Per-link-event RMSE of a model = over its counted, finite values (the M1 values of that link-event).
- (1) typical short link: known links, L < 1 km, ≥ 30 min after the last wet bin; the link-event whose RMSE for OUR model
  is closest to the median of those RMSEs (tie: the first in table order). (2) typical long link: the same for L > 3 km.
  (3) strong storm: **cannot be applied** (the peak rain rate was not saved); not plotted, reported. (4) new link: rule
  (1) on the new links (53 of the 59 never-fitted links are at 28 / 38 GHz; the 32 GHz ones were never built).
- The log prints, per rule: the number of candidates, the median RMSE, the selected link-event, its RMSE and rank.

**Layout** as requested: 7 panels, shared time axis (minutes from the window start), the same y limits in all panels;
panel 1 measured A − c (black); panels 2-7 ours, Part 1 equation, Schleiss (b), Pastorek (b), no memory, no WAA (measured
in grey dashed behind; prediction solid in the model's colour, Okabe-Ito palette, titles with the model and its RMSE on
that link-event); PNG 300 dpi and PDF, `outputs/figures/waa_compare_<rule>_<event>_<sublink>`.
**Summary figure:** all TEST link-events on links < 1 km (known and new) with at least 60 min after the last wet bin
(so the whole +60 min is covered), aligned at the end of the last wet bin (−60 to +60 min, 5 min bins): median of the
measured A − c with its 25-75 % band, and the median of each model.

## TEST comparison figures replaced (2026-11-23, logged before the change; a VISUALIZATION ONLY)

No fitting, no metric, no decision follows. Every earlier `waa_compare_*` figure (rules 1, 2, 4 and the median summary)
is deleted. Only two are made again, the SAME link-events as before (rule 1: E20150828_0630, sub-link 10031_1; rule 2:
E20150628_2200, sub-link 10210_2), same layout, colours and y limits rule. **Added: the radar rain R = radar path mean /
g_e (the model input)** for these two link-events only, reloaded from the TEST rain input: the data-layer store
`radar_along_links_5min` (R_mean) of the link over the window's 5 min bins (window_start, n_bins, as the builder reads
it; missing values 0, as the model input) divided by the event's g_e (`test_s8_g_e.csv`). No attenuation and no
prediction is read from it or recomputed; measured A − c and the predictions still come from the saved TEST outputs.
Panel 1: R as light blue bars on a secondary axis (mm/h); every panel: light grey shading where R > 0.1 mm/h. The old
"grey span" note goes; the footnote keeps only what is still not shown (the WAA part of each model, not saved).

## WAA-only comparison: the same path law for every model, leave-one-event-out on TRAIN (2026-11-23, logged before any code is run)

**Question served.** Q3 on the WAA law alone: with the path term fixed and identical for every model, which WAA law
predicts held-out storms best? Script `w_cv.py` (new). **VAL and TEST stay closed** (used up); TRAIN only.

**Disclosure.** Our equation's FORM (the switch drying law, K0 wetting) was chosen on these same 14 events (A7, step 8);
Part 1's form on TRAIN + VAL; the literature forms are published. Form choice is NOT cross-validated for any model; only
the parameters are refitted per fold. The results of Block B and TEST are known when these rules are written.

**Data.** The 14 gauge-ratio (learning) TRAIN events, 28 and 38 GHz, every learning link-event (the A7 flag removed none);
rain input R = radar / g_e (the data layer, 1 min, held over 5 min). Scored and fitted values: the counted 5 min bins with
a finite A − c, the same for every model. **Leave-one-event-out:** 14 folds; each model is fitted on 13 events and
predicts the 14th; every reported number uses held-out predictions only.

**Path law (fixed, never refitted, identical for every model; lag d = 0 for path and WAA in every model):**
- **Path A (main):** L·P_full(R): the measured P of E4 (`fp.measured`) with the effective extension of the frozen
  equation (its P increments in `a8_equation_frozen.json`).
- **Path B (sensitivity):** L·c_band·R with Part 1's c_band (`waa_equation_final.json`: 28 GHz 0.10486, 38 GHz 0.19440
  dB/km per mm/h).
- Every model fits its WAA part W to (A − c) − path, with the same loss: mean Huber 0.3 dB of the 5 min values (this is
  the WAA + path fit with the path held). A model's total = W + path.

**Models and their refitted WAA parameters (own structure; no per-link factor in the main run):**
- **ours:** dW/dt = k·(F_full(R) − W); wetting k_wet held at 1 / 10.92 min (the frozen radar-input value; R3: not
  identified); drying the step 8 switch k = c2 / (c1 − exp(c0·W)) through the unchanged kernel and table
  (`a8_forms.FormModel`); refitted: c0, c1, c2 and the F extension increments (3 per band); start: the frozen values;
  L-BFGS-B, exact gradient, maxiter 300.
- **Part 1:** two stores, u = A_band·(R/5)^b, W_f → φu with τ_f_wet / τ_f_dry, W_s → (1 − φ)u with τ_s (per-minute exact
  steps as `WAAEquation`); refitted: A_band (2), b, τ_f_wet, τ_f_dry; φ = 0.72 and τ_s = 240 min held (not identified in
  Part 1); start: Part 1's values.
- **Schleiss:** wet flag R > 0.1 mm/h; W rises toward W_max with 3·dt / τ_wet while wet, decays with 3·dt / τ_dry while
  dry (Part 1's implementation); refitted: W_max per band (2), τ_wet, τ_dry (3-600 min); start: Schleiss (b).
- **Pastorek:** W = C_band·(1 − exp(−0.1·R^ζ)); refitted: C_band (2), ζ (0.1-2); start: Pastorek (b).
- **no memory:** W = F_full(R); refitted: the F extension increments (3 per band); start: the frozen values.
- **no WAA:** W = 0; nothing fitted.
- Parameters that must be positive are fitted through their logarithm; Part 1, Schleiss and Pastorek by L-BFGS-B with
  finite-difference gradients (maxiter 300); no memory by L-BFGS-B with its exact (linear) gradient.

**Sensitivity with a_link (path A):** Part 1, Schleiss and Pastorek get a per-link factor on W, fitted per fold on the 13
training events with Part 1's ridge (penalty 0.5·(0.3 / 0.5)²·(ln a)² per link, summed Huber, ln a in [−3, 3]), one
link at a time, on top of that fold's main fit (shape and amplitudes held; one round, not a joint refit). A held-out
link not present in the 13 training events gets a = 1. Ours, no memory and no WAA without it.

**Metrics (held-out only; paired event bootstrap over the 14 events, 1000 draws, seed 4400, the same draws for every
model, metric and path; 90 % = 5-95 %):**
- **RMSE** of the 5 min A − c, all links and links < 1 km; paired RMSE(model) − RMSE(ours); "X better than ours" if the
  interval lies below zero, "ours better than X" if above, else "tie". For path A, path B and the a_link sensitivity.
- **After-rain error** (path A): the review check (5) dry-path windows on the learning link-events (at least 10 wet
  minutes before; every bin up to the one used radar-dry), at 5, 10, 20 min: median(model) − median(measured) with its
  interval; paired |e(model)| − |e(ours)|: "closer than ours" / "ours closer" only if that interval excludes zero.
- **Peak error** (path A): per link-event whose measured A − c peak (largest scored value) is ≥ 2 dB, model − measured
  at that bin; the median over link-events of links < 1 km and of links > 3 km, with its interval; paired as above.
- **Ranking:** the order of the 6 models by held-out RMSE (all links); "same under A and B" only if the order is
  identical; every changed reading is listed.

**Saved:** per path, model and held-out link-event, the TOTAL and the WAA part per 5 min bin (`research/.cache/
waa_ksurface/w_cv/preds_<path>.npz`; too large to commit) and the fitted parameters per fold (`tables/w_cv_params.csv`).

**Figures (path A, held-out predictions only):** the TEST figure layout (panel 1 measured A − c with the radar rain R as
bars on a secondary axis; panels 2-7 ours, Part 1, Schleiss, Pastorek, no memory, no WAA; measured grey dashed; grey
shading where R > 0.1 mm/h; the same y limits; the same colours) plus each model's WAA part as a thin dotted line.
Selection, written before any curve is seen: dry path after the rain = at least 6 bins (30 min) after the last wet bin;
**short:** links < 1 km, our held-out RMSE closest to the median of those (tie: first in table order); **long:** the same
for links > 3 km. Title "TRAIN cross-validation, same path law". PNG 300 dpi and PDF, `figures/w_cv_<rule>_<event>_<sublink>`.

**Execution.** One detached process, every fit cached per (path, model, fold), log `outputs/reports/w_cv_terminal.log`,
free-memory floor 1.5 GB. Expected time: ours about 1-2 min per fold (28 fits), the others about 0.5 min per fold (112
fits), the a_link fits and metrics about 15 min: **about 1-1.5 h**.

**WAA-only comparison, execution note (2026-11-23, before launch; not a rule change).** Unit tests (`w_cv_test.py`: the
numba two-store kernel equals `WAAEquation` exactly) pass; a smoke run (fold 0 of every model and path, 3 iterations,
scratch cache) fits and predicts every model. Its timing corrects the logged estimate: about 1 s per loss evaluation of
Part 1 / Schleiss / Pastorek (finite-difference gradients), so about 3-5 min per converged fold fit; **expected run time
about 4-6 h** (was 1-1.5 h). Nothing else changes.

**WAA-only comparison, result (2026-11-23).** The run went as the rules set out: one detached run, 168 of 168 fold fits converged, 73.8 min (12:51 to 14:05), exit 0; VAL and TEST were not opened. The one difference from the rules: the saved predictions (total and WAA part) are in a single cache file, `research/.cache/waa_ksurface/w_cv/preds.npz`, with all paths together, not one `preds_<path>.npz` per path. Nothing else changed. Held-out RMSE on all links: path A, ours 0.928 dB, Part 1 0.923, Pastorek 0.977, no memory 0.979, Schleiss 1.001, no WAA 1.233. The order is the same under path B. Ours is better than Schleiss, Pastorek, no memory and no WAA in every cell (A, B and A+a; all links and links < 1 km). Part 1 against ours: tie under path A (both link sets) and under path B for links < 1 km; Part 1 is better under path B on all links (−0.010 dB, 90 % −0.018 to −0.003) and under A+a on both link sets. After rain, ours is closer than no memory and no WAA at 5 min; Part 1 and Schleiss are closer than ours at 20 min (ours +0.08 dB too high). Peak error: ours is closer than Part 1, Schleiss and no WAA on links < 1 km; Pastorek and no memory are closer than ours on links > 3 km. Figures: short E20150826_1620 10026_1 (rank 430 of 859), long E20150826_0520 10146_2 (rank 488 of 975). Report: `research/waa_ksurface/outputs/reports/w_cv.md`.

## Light-rain overestimate: diagnostic (2026-11-25, logged before any code is run)

**What it is.** A diagnostic of why the models predict too much A − c in light rain. It reads only the saved held-out predictions of the WAA-only comparison (`research/.cache/waa_ksurface/w_cv/preds.npz`, path A: the total and the WAA part of each of the 6 models), the measured 5 min A − c, the radar rain input R = radar / g_e and the City gauge 1 min series that the TRAIN setting of `w_cv.setting()` already carries. TRAIN only: the 14 learning events, 4563 link-events, 28 / 38 GHz. No fitting of any model and no refitting; VAL and TEST stay closed. Script `research/waa_ksurface/w_light.py`; seed 4500; 1000 event-bootstrap draws (the 14 events resampled with replacement; 90 % = 5–95 %).

**Definitions.** Bins are 5 min. R of a bin = the mean of its 5 one-minute radar inputs. Residual = model total − measured A − c, on scored bins only (the w_cv mask). "During rain" means R > 0.1 mm/h. Rain classes (mm/h, half-open [lo, hi)): 0.1–0.2, 0.2–0.5, 0.5–1, 1–2, 2–5; bins with R ≥ 5 mm/h are not used. "Light rain" = 0.1 ≤ R < 1 mm/h. "Minutes" = bins × 5.

**1. Residual length test (6 models × 5 classes).** For each link-event with at least 3 scored bins in the class, take the median residual. Then fit a robust line, median residual = a + b·L (L in km), over all lengths. The line is a Huber M-estimate (IRLS; tuning 1.345 × the MAD scale of the residuals; 50 iterations). Interval: event bootstrap (refit on the link-events of the drawn events). Reported: a (the antenna share, dB) and b (the path share, dB/km). Reading per class, from the intervals: "antenna" if a > 0 and the interval of b contains 0 or lies below it; "path" if b > 0 and the interval of a contains 0 or lies below it; "both" if both lie above 0; otherwise "neither".

**2. Tail split (ours and Part 1, light rain).** Each light-rain bin goes into one group:
- (i) at least one bin with R ≥ 2 mm/h among the 12 previous bins (60 min) of the same link-event window;
- (ii) no such bin, and all 12 previous bins inside the window. A bin with fewer than 12 previous bins and no R ≥ 2 is in neither group.

Per group, reported with event-bootstrap 90 % intervals:
- the median residual of ours and of Part 1;
- the median of our WAA part;
- the minutes and the share of bins in which our WAA part W < 0.3 dB.

The difference of medians, (i) − (ii), has its own event-bootstrap interval. Reading: "tail" if our (i) − (ii) lies above 0, which means the overestimate is carried over from heavy rain and points to the antenna drying. If the group (ii) residual of ours is also above 0, the overestimate is present without heavy rain before it.

**3. Shared or ours only.** Median residual per model and class over the pooled scored bins during rain, with an event-bootstrap interval. "Overestimate" = the interval lies above 0. Reading per light class:
- "shared by all" if every model overestimates, including no WAA. A model without a WAA part then also overestimates, which points to the path law or the input.
- "shared by the WAA models" if ours and at least 3 of the other 4 WAA models overestimate, but no WAA does not.
- "ours only" if ours and at most 1 other model overestimate.
- "mixed" otherwise.

**4. Gauge check.** Link-events of links < 1 km with a City gauge (the data layer pairing: within 1 km of the path; `gauge_id` set). Light-rain bins in which the gauge 5 min rate is valid (all 5 one-minute values present; their mean, mm/h). Reported:
- the share of these bins where the gauge is < 0.1 mm/h while the radar is > 0.1 mm/h ("radar-only rain");
- per model, the median residual in the radar-only bins and in the others, and the difference with an event-bootstrap interval.

Reading: "input" if our difference (radar-only − others) lies above 0, i.e. the overestimate sits where the radar sees rain the gauge does not.

**5. Figure.** `figures/w_light_classes.png/.pdf`, two panels sharing the class axis:
- (left) the median residual per class, one line per model, with the w_cv colours, distinct markers and line styles, and a legend;
- (right) the antenna share a with its 90 % interval per class and model (offset points with error bars), and a zero line.

**Final reading.** One sentence per check: antenna, path or input, and which, taken only from the reading rules above.

**Outputs.** `tables/w_light_length.csv`, `w_light_tail.csv`, `w_light_classes.csv`, `w_light_gauge.csv`; `reports/w_light.md`; the figure; the terminal log `reports/w_light_terminal.log`. Expected run time: about 5–15 min (the TRAIN setting 1 min, the bootstrap of 30 robust lines 1000 times).

**Light-rain overestimate, result (2026-11-25).** The diagnostic ran as logged: 5.5 min, exit 0, no fit; VAL and TEST were not opened. Pooled over every scored bin, ours shows no light-rain overestimate. Its median residual per class is +0.02, −0.02 and −0.08 dB, and the 0.5–1 mm/h class is below 0. Part 1 overestimates at 0.1–0.2 mm/h (+0.08 dB) and Schleiss at 0.1–0.5 mm/h (+0.12 dB). Readings from the logged rules:
- (1) "path" at 0.1–0.2 mm/h for all six models: b ≈ +0.02 to +0.03 dB/km, a contains 0. "Neither" in the other light classes.
- (2) "Not a tail": our (i) − (ii) is −0.06 [−0.19, +0.06] dB.
- (3) "Mixed" in every class.
- (4) "Input": 80 % [77, 82] of the light-rain bins on short gauge links are radar-only, and our residual there is +0.59 [+0.46, +0.81] dB above the other bins.

Interpretation note, not a rule change: a 5 min gauge rate from 0.1 mm (weighing) or 0.2 mm (tipping) steps is either 0 or ≥ 1.2 mm/h. A light-rain bin with gauge "< 0.1 mm/h" therefore often means "no step yet", not "no rain". Part of the (4) contrast can come from the gauge resolution rather than from the radar.

## Path-law shape check: radar binning or antenna size? (2026-11-25, logged before any code is run)

**Question.** E4 measured P(R) (dB/km) above a straight line through zero below 0.5 mm/h, and flat near 1.4 mm/h (28 GHz
0.045 / 0.062 / 0.093 / 0.098 dB/km at R_cell 0.14 / 0.37 / 0.64 / 1.44; 38 GHz 0.075 / 0.096 / 0.122 / 0.179 at
0.13 / 0.29 / 0.65 / 1.41). Is that shape made by the method under the radar error (binning), by antenna size that grows
with link length, or by neither? Fake data and metadata only; **no real model is refitted**; the only real-data number
computed is the E4 length test itself rerun on a subset of links (part 2). TRAIN only, 14 events with a gauge ratio,
28 / 38 GHz; VAL and TEST stay closed. Script `research/waa_ksurface/ps_shape.py`.

**Reference line.** c·R with c = 0.107 dB/km per mm/h (28 GHz) and 0.197 (38 GHz). The real excess of an E4 cell =
P_E4 − c·R_cell (read from the committed `tables/e4_remeasure_cells.csv`).

**1. Fake storms.**
- Fake world of T3 for candidate (ii) (`fakeworld.make`): the 4 563 real link-events, true rain = their real rain input;
  W = the one store (F_true = 3·R / (R + 2) dB, 5 / 15 min), the same for every L; noise from E3 (white, offset per
  link-event, offset per link). **One change: P_true = c·R** with the c above (straight line through zero).
- Rain error: the T1 slow model (`fakeworld.rain_error_slow`: event part sd 0.45, shared part, the link's own part
  σ_c / √n_cells, 0.9 correlated over 30 min), at σ_c = 0.18 and 0.26 (the two T1 ends). **Below 1 mm/h** (true rain
  R_true < 1 mm/h in that bin) the whole error of the bin (event, shared and own parts) is multiplied by m, with
  m = 1 (the T1 value), 1.5 and 2; the mean of exp(error) stays one in every bin (the −½·variance term uses m²).
  Scaling all parts is the reading most favourable to the binning explanation.
- Length test: exactly the E4 test (`candidates.instrument`: bins chosen by the area-mean radar Z with rule R2, per
  link-event and class the median A − c and the mean own rain, Huber line over L, n_short = 5, the same eligibility).
- 20 replicates per setting (3 values of m × 2 ends = 6 settings); truth and noise seed 9100 + replicate (the same in every
  setting, so settings are paired), rain-error seed 9600 + replicate.
- Reported per band, class (the five classes 0.1–5 mm/h) and setting: the median R_cell, the truth c·R_cell, the median
  recovered P and its 5–95 % range over the replicates, the error, and the real E4 value and excess next to them.
- **Reading (on the four classes 0.1–2 mm/h).** At one setting the fake test *reproduces the shape* if both hold in both
  bands:
  - (a) too high at the low end: in the classes 0.1–0.2 and 0.2–0.5 the median recovered error is > 0 and at least half
    the real excess of that cell;
  - (b) flattening: in the class 1–2 the median recovered error is < 0 and at least half the real shortfall in size
    (error ≤ ½·real excess, the real excess being negative there).
  "Partly" if only (a) or only (b) holds. A setting (value of m) counts as reproducing if it does so at either σ_c end
  (the larger end is the one most favourable to binning); both ends are reported.
  **Binning sentence:** "explained by radar binning" if m = 1 reproduces; "explained only if the radar error below
  1 mm/h is at least m times the T1 value" if the smallest reproducing m is 1.5 or 2; "not explained by radar binning"
  if m = 2 does not reproduce (a "partly" is named in the sentence).

**2. Antenna size.**
- Diameter: the release `sublinks` table (`site_0_antenna_diameter_m`, `site_1_antenna_diameter_m`, from
  cml_metadata). The link diameter = the mean of its two ends (the share of links whose ends differ is reported). Links:
  the distinct links of the 4 563 link-events, per band; the same numbers over all links of the band in the release are
  reported next to them.
- Correlation per band between L and the link diameter: Spearman (and Pearson), 90 % interval from 2 000 bootstrap draws
  over links, seed 9300.
- **Same-diameter subset:** per band, the links whose both ends have the band's most common diameter among these links.
  The E4 measurement (`e4_remeasure.measure`: real data, 200 event-bootstrap draws, the E4 seed) is rerun on their
  link-events only. Eligibility is the E4 rule (≥ 5 events, ≥ 5 links below 1 km and ≥ 5 of 1 km or more); the floor is
  not lowered.
- **Covariate line (always run, and the fallback):** on all E4 link-event values of a cell, the Huber line
  (A − c) = I + s·L + g·(D − D_med) (same tuning 1.345, the same IRLS and scale as the E4 line; D_med = the median link
  diameter of the band), same event bootstrap. Reported: s and g with intervals.
- **Reading.** (a) a band has a length–size link if |Spearman| ≥ 0.3 and its 90 % interval excludes 0.
  (b) in that band the low-end excess shrinks: in the classes 0.1–0.2 and 0.2–0.5, P − c·R_cell of the same-diameter
  subset is less than half of the E4 excess in every such cell that is eligible; if no such cell of the subset is
  eligible, (b) is judged on s of the covariate line instead.
  **Antenna sentence:** "explained by antenna size" if (a) and (b) hold in both bands; "partly (band)" if in one;
  "not explained by antenna size" if (a) fails in both bands, or (b) fails wherever (a) holds.

**Final reading.** One sentence each: the binning sentence, the antenna sentence, and "neither" if both are "not
explained".

**Outputs.** `tables/ps_shape_fake.csv` (every replicate cell), `ps_shape_fake_summary.csv`, `ps_shape_antenna_corr.csv`,
`ps_shape_same_d.csv`, `ps_shape_covariate.csv`; `figures/ps_shape_P.png/.pdf` (P against R per band: the line c·R, E4,
and the median fake P per m, with distinct markers and line styles); `reports/ps_shape.md`; terminal log
`reports/ps_shape_terminal.log`. Expected run time: about 20–40 min (120 fake length tests, then the subset with its
bootstrap).

### Result of the path-law shape check (run 2026-11-25 17:16-17:20, exit 0; report `reports/ps_shape.md`, log `reports/ps_shape_terminal.log`)

- **1. Fake storms (straight-line P, 20 replicates).** Every cell 0.1–5 mm/h was judged at every setting. At the low end
  the recovered P sits only +0.000 to +0.020 dB/km above the truth (m = 1, 1.5, 2; both σ_c ends), against a real excess
  of +0.022 / +0.030 (28 GHz) and +0.039 / +0.049 dB/km (38 GHz): rule (a) fails in both bands at every m. At 1–2 mm/h the
  method itself flattens P: −0.035 (m = 1) to −0.049 dB/km (m = 2) at 28 GHz, which is at least half the real −0.055, so
  (b) holds at 28 GHz; at 38 GHz −0.027 to −0.043 against the real −0.097, so (b) fails there. Reading at every setting:
  "no". Note (report only): every real E4 value 0.1–2 mm/h lies inside the 5–95 % range of the fake replicates (that range
  is about ±0.04 dB/km at the low end), so the low-end excess is not outside the method's own scatter either.
- **2. Antenna size.** Diameter grows with length: Spearman 0.59 [0.49, 0.67] (28 GHz, 113 links) and 0.38 [0.21, 0.51]
  (38 GHz, 74 links); all release links of the bands 0.63 / 0.53. But 0.3 m dominates (95 of 113 and 65 of 74 links; the
  median diameter is 0.3 m both below and above 1 km); the correlation comes from a few 0.45 / 0.6 m dishes on long links.
  Same-diameter subset (0.3 m, all low cells eligible): excess 28 GHz +0.024 (0.1–0.2) and −0.002 (0.2–0.5) against
  +0.030 / +0.022; 38 GHz +0.060 / +0.054 against +0.049 / +0.039. The 0.1–0.2 cell keeps over half its excess in both
  bands, so (b) fails. The covariate line gives the same picture (diameter term g with an interval across 0 in the low
  classes except 28 GHz 0.2–0.5).
- **Final reading.** Radar binning: not explained (even at 2× the T1 error below 1 mm/h the straight line is not bent
  into the measured low-end excess; the method does make part of the flattening at 1–2 mm/h, enough for it at 28 GHz,
  not at 38 GHz). Antenna size: not explained (size grows with length, but with the diameter held at 0.3 m the low-end
  excess stays). **Neither**, by the written rules.

## P heavy: can P(R) in heavy rain be measured from long links? (2026-11-26, side check; each step logged before it is run)

**Question.** On a long link in heavy rain the path term L·P(R) is much larger than the antenna term W (about 2-3 dB),
so P can be estimated per bin as (A − c − W_model) / L, and an error of W is divided by L. Is there enough long-link
heavy rain to do it, does the method recover a known P, and would the measured P change the k-surface result?
**Nothing in Part 1 or in the frozen k-surface equation (`a8_equation_frozen.json`) is edited.** Code in
`research/waa_ksurface/p_heavy/`, outputs in `research/waa_ksurface/outputs/p_heavy/{tables,figures,reports}`. TRAIN
only; VAL and TEST stay closed. If a step fails its rule, the check stops there and is reported.

**Data of every step.** The 14 learning (gauge-ratio) TRAIN events, 28 and 38 GHz, every learning link-event (4563), the
setting of `w_cv.setting()`: rain input R = radar path mean / g_e (1 min, held over 5 min), scored 5 min bins = counted
bins with a finite A − c. R of a bin = the mean of its 5 one-minute values. 32 GHz is excluded from this branch by rule
A1e; its counts are reported in Step 1 for information only (Part 1 TRAIN dataset `data.train()`, the same 14 events,
radar / g_e), never used to fit.

### Step 1: inventory (2026-11-26, logged before any code is run; no fitting)

- **Table.** Per band (28, 38; 32 for information), rain class (mm/h, half-open: 1-2, 2-5, 5-10, 10-20, ≥ 20) × length
  class (km: < 1, 1-2, 2-4, ≥ 4): rainy minutes (= scored 5 min bins in the class × 5), the number of distinct links and
  of distinct events with at least one such bin. Next to it, per band and rain class, the same three numbers for links
  of **≥ 3 km** (the pass-rule set).
- **Frequency mix.** Per length class, over the distinct links of the TRAIN link split in the release (`links` table,
  every band, status as in the release): links per frequency band of the data layer, and inside 28 / 38 GHz of the
  learning link-events the min / median / max sub-link frequency and the polarization shares. This is the confound
  (long links are mostly lower frequency, outside 28 / 38 GHz).
- **Pass rule (dated 2026-11-26).** A (band, rain class) is **usable** if at least 5 distinct links of ≥ 3 km have a
  scored bin in it AND those bins come from at least 5 distinct events. **If no class above 3 mm/h (i.e. 5-10, 10-20,
  ≥ 20; the class 2-5 is centred near 3 mm/h and does not count) is usable in any band (28 or 38 GHz), STOP: the idea is
  not viable on this data (verdict a).**
- Script `p_heavy/inventory.py`; tables `p_heavy/tables/inventory_cells.csv`, `inventory_long.csv`,
  `inventory_frequency.csv`; report `p_heavy/reports/inventory.md`.

#### Result of Step 1 (run 2026-11-26 15:48, exit 0, 3 s; report `p_heavy/reports/inventory.md`)

- Links of ≥ 3 km (minutes / links / events): **28 GHz** 1-2: 70420 / 51 / 14; 2-5: 72420 / 51 / 14; 5-10: 29120 / 51 / 13;
  10-20: 5945 / 49 / 12; ≥ 20: 865 / 29 / 8 — **all five usable**. **38 GHz**: only 4 links of ≥ 3 km (one of ≥ 4 km) —
  **no class usable**. 32 GHz (information only): 7 links of ≥ 3 km, 1-2 / 2-5 / 5-10 would be usable, 10-20 and ≥ 20 not.
- Frequency mix (release TRAIN links): ≥ 4 km 64 links, of them 26 below 25 GHz, 29 at 28 GHz, 6 at 32 GHz, 3 at 38 GHz;
  below 4 km no link under 25 GHz. Inside 28 GHz the sub-links are 28.18-29.27 GHz in every length class (no frequency
  confound inside the band), vertical 96-100 %. The confound acts between bands: 38 GHz has almost no long links.
- **Verdict: PASS** (usable classes above 3 mm/h: 28 GHz 5-10, 10-20, ≥ 20). The check continues **for 28 GHz only**;
  38 GHz P heavy cannot be measured from long links on this data.

### Step 2: does the method recover a known P? (2026-11-26, logged before any code is run; fake data only)

**What it does.** Fake storms on the real TRAIN learning link-events of 28 GHz (the band that Step 1 left; the 38 GHz
link-events are simulated too, because W and the radar error are made for all, but not judged), with a known P that is
not ITU and not the current extension, then the estimator of Step 3 applied blind, with a deliberately wrong W.
**Why:** the estimator divides the W error by L but keeps the radar error (selection of bins by an erroneous radar R
lowers the true rain behind a heavy class); only a known truth shows whether the two together leave P within 20 %.

**Fake world (one replicate).**
- True rain per minute: `fake6.rain_per_minute` on the real rain input (radar / g_e) of every link-event (as A6).
- **P_true = 0.8 × ITU-R P.838-3** at the sub-link's own frequency and polarization (`tails.itu_p838`), at the true
  1 min rain. (28 GHz: 0.8·a·R^b with a ≈ 0.20-0.22, b ≈ 0.92; this is about 2× the E4 P at 1.4 mm/h.)
- **W_true = the frozen k-surface equation** (`a8_equation_frozen.json` through `b_val.ours_model`: K0 wetting 1 / k_wet
  10.92 min, the step 8 switch drying, F_full with its frozen extension) driven by the TRUE 1 min rain, with the A6 link
  shift (sd 0.088 dB per link, added to F while it rains).
- A − c = W_true + L·P_true + the A6 noise (offset per link-event sd 0.136 dB, white 0.072 dB per minute), rounded to the
  **0.3 dB grid** with a random phase per link-event (as `fake6.make`), then 5 min means; c = 0.
- **Radar input** seen by the estimator: the true 5 min rain × the T1 slow error at σ_c = 0.26 (`fake6.radar_seen`:
  event part sd 0.45, shared part, the link's own part σ_c / √n_cells, so **larger on short links**; 0.9 correlated over
  30 min).
- 20 replicates, seed 9700 + replicate (truth, noise and radar error); the three estimator variants below read the
  same replicate (paired).

**The estimator (the same code is used on real data in Step 3).**
- W_model = the frozen equation driven by the radar input, with **F shifted by s** wherever the radar input of the
  minute is ≥ 1 mm/h (s = −0.5, 0, +0.5 dB; s = 0 is reported for information); 5 min mean W5.
- Per scored bin of a link of L ≥ L_min, rain class by its radar R5 (mean of the 5 one-minute inputs): p = (A − c − W5) / L.
- Per link-event with at least one bin in the class: the median p and the mean R5 of those bins.
- Class value **P̂ = Huber location** (k = 1.345, MAD scale, IRLS 50 iterations, the E4 tuning) of the link-event
  medians; **R_cell** = the median of the link-event mean R5.
- A class is estimated only if it passes the Step 1 floor on the same selection (≥ 5 links, ≥ 5 events).
- Truth of a cell: P_true(R_cell) = 0.8·ITU at the median sub-link frequency of its link-events (vertical).
  Error = (P̂ − P_true(R_cell)) / P_true(R_cell); per class the **median error over the 20 replicates**, with the 5-95 %
  range beside.

**Pass rule (dated 2026-11-26), as asked:** in **every usable 28 GHz class** (1-2, 2-5, 5-10, 10-20, ≥ 20 mm/h), |median
error| ≤ 20 % at **both** s = −0.5 and s = +0.5 dB, with links of ≥ 3 km. **Minimum length:** the same is computed for
L_min = 3, 4, 5, 6 km (each class re-checked against the floor at that L_min); per class the chosen L_min = the smallest
of these at which it passes at both shifts; the class passes if one exists. The error is also reported per length bin
(1-2, 2-3, 3-4, 4-6, ≥ 6 km, each bin alone) and for L_min = 1, 2 km, for information.
**If any usable class passes at no L_min, Step 2 fails: STOP and report (verdict a).**

**Expected before the run (arithmetic, written down so that it cannot be read into the result afterwards).** A W error
of 0.5 dB in steady rain gives a P error of 0.5 / L dB/km. With the fake P (0.8 × ITU) of about 0.22 / 0.47 / 0.97 / 1.85 /
3.7 dB/km at 1.4 / 3.2 / 7 / 14 / 30 mm/h, at L = 3 km that is about 76 / 35 / 17 / 9 / 4.5 % (at 6 km half of it). So the
classes 1-2 and 2-5 mm/h are expected to FAIL at every L_min (they are not "heavy" rain; there L·P is not ≫ W), and the
step to fail by the rule as written. **A non-gating reading** is also written now and reported beside: the same rule on
the heavy classes only (5-10, 10-20, ≥ 20 mm/h). It is not a pass; it is for the user's decision on whether to continue
with a rule restricted to heavy rain (that would be a rule change, made only if asked).

Script `p_heavy/fake_recovery.py`; tables `fake_recovery_runs.csv` (every replicate, variant, L_min / length bin and
class), `fake_recovery_summary.csv`; figure `fake_recovery_error_vs_length` (.png / .pdf); report `fake_recovery.md`.

#### Result of Step 2 (run 2026-11-26 16:02-16:06, 20 replicates; report `p_heavy/reports/fake_recovery.md`, log `p_heavy/reports/fake_recovery_terminal.log`)

**Disclosures.** (i) One smoke replicate (`--reps 1`, nothing saved) was seen before the full run; it showed a large
negative error in the heavy classes. (ii) A **code check** was then added (reported, not part of the rule): replicate 0
with the estimator reading the TRUE rain instead of the radar. Error at s = 0, L ≥ 3 km: −8.7 / −7.9 / −5.9 / −1.7 /
+1.0 % (1-2 … ≥ 20 mm/h); with the ±0.5 dB F shift the heavy classes stay within 20 % (5-10: +5 / −17 %; 10-20: +4 /
−7 %; ≥ 20: +4 / −2 %). The estimator code is right, and the W error is divided by L as the idea says. (iii) The first full
run crashed inside matplotlib after the runs were saved: a Windows DLL-load failure of numpy LAPACK
(`np.linalg.lstsq` / `solve`) when the cmlpipe python is called without the activated env PATH. It was fixed by
prepending the env's `Library\bin` etc. to PATH (what `conda activate` does). The tables, figure and report were
rebuilt from the saved runs (`--report`). No number of Steps 1-2 uses LAPACK. No rule was changed.

**Result (28 GHz, median error over 20 replicates; L ≥ 3 km, F −0.5 / 0 / +0.5 dB).**

| class (mm/h) | F −0.5 | F 0 (info) | F +0.5 | at L ≥ 4 km (−0.5 / +0.5) | passes |
|---|---|---|---|---|---|
| 1-2 | +51.0 % | +20.8 % | −8.0 % | +43.7 / −6.1 % | no |
| 2-5 | +32.9 % | +13.8 % | −5.0 % | +28.1 / −3.7 % | no |
| 5-10 | +5.7 % | −5.2 % | −15.7 % | +1.5 / −16.6 % | **yes (L_min 3 km)** |
| 10-20 | −11.1 % | −17.1 % | −23.0 % | −14.2 / −24.3 % | no |
| ≥ 20 | −18.6 % | −21.7 % | −25.0 % | −20.4 / −25.8 % | no |

L_min = 5 and 6 km: no class passes the Step 1 floor (fewer than 5 links of 28 GHz are that long). The 5-95 % range over
the replicates is about ±25-30 % at s = 0.

**Reading.** The expected failure at 1-2 and 2-5 mm/h happened. The heavy classes 10-20 and ≥ 20 also fail, and not
because of W: even with no F shift they come out 17-22 % low, and the code check with the true rain is unbiased. The cause
is the **radar error** (T1 model, event part sd 0.45). Bins are chosen by an erroneous radar R. A bin in a heavy class
has, on average, less true rain than its R_cell (regression to the mean), so P(R_cell) is underestimated. In the light
classes the effect goes the other way (+14 to +21 %). Dividing by L does not remove an error in R. The non-gating
heavy-only reading (5-10, 10-20, ≥ 20) also fails.

**Verdict: Step 2 FAILS its rule → STOP. Verdict (a), not viable as specified.** Steps 3-5 are not run. P heavy is
not estimated on real data, and the k-surface result is not touched. What could make it viable needs a new rule (the
user's decision, not made here): a correction for the radar errors-in-variables bias (e.g. deconvolution against the
fake world, as candidate (iii) of E2), or classes chosen by something independent of the link's own radar error.

## P heavy (ii): rerun of Step 2 with the candidate (ii) label (2026-11-26, written before any code is run)

**Why.** The first run (commit 2a81331) failed Step 2: bins chosen by the link's own radar value pick up its radar error,
and heavy-rain P came out 17-22 % low. Candidate (ii) of E2 (adopted in T3, used in E4) chooses bins by a label whose error
does not depend on the link.

**The one change.** The rain class of each 5 min bin is chosen by the (ii) label exactly as E4 used it
(`candidates.instrument` / `e4_remeasure.measure`): Z = `fakeworld.area_mean` of the radar rain over all learning
link-events of the event at that time (all 4 563 link-events, 28 and 38 GHz, as in E4), the same for every link; the bin
needs Z inside a class AND steady by Z under the adopted rule R2 (each of the 30 min before within [Z / 1.5, Z · 1.5];
`ltest._steady`). Disclosure: the steadiness is part of the (ii) label as E4 defined it ("class and steadiness by Z"), so it
is included; the first run had no steadiness. To separate the two, (ii) without steadiness is reported for information
(not gating).

**Kept as in the first run.** 28 GHz only, links ≥ 3 km (L_min 3-6 km rule), TRAIN learning set, the same fake world
(same seeds 9700 + rep, so the same replicates), P_true = 0.8 × ITU, frozen-equation W from the radar with F shifted
−0.5 / +0.5 dB above 1 mm/h, the same classes, the same estimator (median of (A − c − W) / L per link-event, Huber over
link-events), the cell placed at the links' own radar rain (as E4: "the cell sits at the mean of the links' own rain"),
the floor of 5 links / 5 events, the 20 % rule per class.

**Reference.** The same with the true rain as label: each link's own true 5 min rain, class and R2 steadiness (the same
rule, perfect input); W and the cell placement still from the radar. Also for information: true label without
steadiness.

**Reproduction check.** The own-radar label is recomputed in the same replicates. Its medians must equal the committed
first-run table (`fake_recovery_summary.csv`) to 1e-9; if not, STOP and report.

**Rule (dated 2026-11-26).** A class passes as in the first run (smallest L_min in 3-6 km at which it is estimated in at
least 10 of 20 replicates and the median error is within 20 % at both shifts). **If 5-10 AND 10-20 mm/h pass with the
(ii) label: run Steps 3-5 of the original P heavy prompt as written. If not: STOP**, and report per class and shift the
errors with the own-radar, (ii) and true-rain labels and the share of the bias that (ii) removed,
(e_own − e_ii) / (e_own − e_true) at L ≥ 3 km.

**Known limit, stated before the run.** Z still carries the event-scale part of the T1 radar error (sd 0.45, shared by
all links of an event), and so does the link's own radar rain at which the cell is placed. (ii) removes the link's own
part of the error, not the event part.

Script `p_heavy/fake_recovery_ii.py`; tables `fake_recovery_ii_*.csv`; report `fake_recovery_ii.md`.

#### Result of P heavy (ii) (run 2026-11-26 17:35-17:47, 20 replicates; report `p_heavy/reports/fake_recovery_ii.md`, log `fake_recovery_ii_terminal.log`)

No smoke run was made before the full run. **Reproduction check: OK** (the own-radar label gives the committed first-run
medians exactly, largest difference 0).

**Median error, 28 GHz, L ≥ 3 km, F −0.5 / +0.5 dB (F 0 in brackets); "n/e" = not estimated (below the 5 links / 5
events floor), with the number of the 20 replicates in which the class was estimated.**

| class (mm/h) | own radar (first run) | (ii) label | true-rain label (R2) | true-rain label, no steadiness (info) |
|---|---|---|---|---|
| 1-2 | +51 / −8 (+21) % | +57 / −7 (+24) % | +66 / −23 (+21) % | +54 / +0 (+27) % |
| 2-5 | +33 / −5 (+14) % | +31 / −21 (+5) % | +44 / −14 (+15) % | +43 / +2 (+22) % |
| 5-10 | +6 / −16 (−5) % | −13 / −43 (−28) %, estimated in 2 / 20 | +48 / +13 (+31) % | +34 / +9 (+21) % |
| 10-20 | −11 / −23 (−17) % | n/e (0 / 20; median 0.5 events) | n/e (0 / 20) | +21 / +8 (+14) % |
| ≥ 20 | −19 / −25 (−22) % | n/e (0 / 20; no bins) | n/e (0 / 20) | +17 / +11 (+14) % |

(ii) without steadiness (info): 5-10 estimated in 13 / 20 (−27 / −52 %), 10-20 and ≥ 20 never.

**Reading.**
- The (ii) label cannot see heavy rain. Z is the mean over all link-events of the event, i.e. over the whole network;
  local convective cores are averaged away, so Z reaches 10 mm/h in at most 2 events (median R_cell of the few bins
  10.0 mm/h) and never 20 mm/h. The R2 steadiness (±50 % for 30 min) removes most of what is left: even the TRUE rain is
  that steady above 10 mm/h in only 2 events. E4 had the same limit (no 5-10 cell judged in T3).
- So the share of the bias removed by (ii) cannot be computed for 10-20 and ≥ 20 mm/h: there is no (ii) estimate. At
  5-10 mm/h the (ii) estimate exists in 2 of 20 replicates and is further from the truth than the first run.
- Information, not gating: with a perfect label and no steadiness the heavy classes come out +8 to +21 % (high, not
  low): the cell placed at the link's own radar rain and W driven by the radar push P up. The first run's −17 / −22 %
  at 10-20 / ≥ 20 is therefore a selection bias of about −31 / −36 points partly cancelled by this +14 %.

**Verdict: the gate (5-10 and 10-20 pass with the (ii) label) FAILS → STOP.** Steps 3-5 are not run; P heavy is not
estimated on real data; the k-surface result is not touched. Verdict (a) stands.

## Rain comparison on OpenMRG: every frozen model inverted to rain, against the City gauges (2026-11-26, written and committed before any VAL or TEST data is loaded)

**Disclosure (also pasted at the top of the report).** VAL has been read by this branch (Block B, twice: Deviation 16) and
TEST twice (Part 1's S8, then this branch's final TEST read). This comparison reads both again, after the attenuation
verdicts are known. **It is therefore not a blind test.** It is protected only by: frozen models, no refitting, and the
rules below, written and committed before any VAL or TEST data is loaded (commit "rain_cmp: rules frozen").

**Question.** When every frozen model is run backwards (attenuation → rain), which retrieves rain closer to the City
gauges, and above all which makes less false rain after the rain has stopped?

**Models (nothing refitted; the files t_test.py used).** Ours: `a8_equation_frozen.json` through the `ksurf` step (K0
wetting, K1 drying, lag 0) with the measured F, P curves of `fp.measured()` (E4 cells). The Part 1 equation: its file
(`waa_equation_final.json`, `WAAEquation`, default grid, lag 1 min, its a_link per link). Schleiss b and Pastorek b:
Part 1's stored TRAIN fits (the `literature_s8c` fits file; amplitude per band, shape, c_band, a_link per link, lag 1 min,
Schleiss wet flag R > 0.1 mm/h). No WAA and no memory: `b_val_recipes.json` (lag 0). Before Step 2 the run checks the
SHA-256 of every model file against `t_test_freeze.json`; a change is a STOP.

### Step 1: the inversion (code + fake check; TRAIN only, no VAL / TEST)

- **Per minute, per model**, W carried from minute to minute exactly as in the forward model, W = 0 (every store) at the
  start of the link-event window. Given y = the measured A − c of the minute, the retrieved R is the smallest R in
  [0, R_hi] with g(R) = W_new(R) + L·P(R) ≥ y (bisection, 60 halvings: the root where g crosses y, and the generalized
  inverse where g is flat or jumps: Schleiss at its 0.1 mm/h wet flag, flat pieces of the PAVA curves). If y ≤ g(0):
  R = 0 and W follows the model with R = 0. W_new is then computed with the retrieved R. Each model uses its own F, P,
  path law, band and a_link.
- **R_hi** = 200 mm/h for every model except the Part 1 equation: 40 mm/h, because its file holds F and P constant above
  40 mm/h (its stated valid range), so g is flat there and nothing above 40 can be retrieved. If y > g(R_hi), R = R_hi
  and the minute is counted as "clipped" (reported per model).
- **Lag.** For the lag-1 models (Part 1, Schleiss, Pastorek) the A − c of minute t answers the rain of minute t − 1: the
  equation of minute t gives R(t − 1). The rain of the window's last minute is therefore not retrieved (missing).
- **Input.** The 1-min A − c of the data layer (`y1`, the TSL − RSL mean of the minute − baseline) minus c: **1-min is
  used** (the dataset has it). A missing minute takes the 5-min value of its bin if that bin is valid; if the bin is not
  valid, the minute steps the model with R = 0 and its retrieved R is missing.
- **Retrieved 5-min rate** = mean of the retrieved minutes of the bin; missing if fewer than 3 of the 5 are retrieved.
- **Forward code check (TRAIN, before the fake check).** Each model's per-minute step, run forward with the radar / g_e
  input, reproduces the official forward code (ours `ksurf.Model.simulate`, `b_val.part1_predict`, `b_val.lit_predict`,
  `b_val.recipe_predict`) on the TRAIN gauge link-events to 1e-9 dB (5-min means). Else STOP.
- **Fake check.** The 5 TRAIN events: drawn with seed 4700 (`numpy.random.default_rng(4700).choice`, without replacement,
  from the sorted event ids) among the TRAIN events that have at least one link-event of Step 2's kind (28 / 38 GHz, TRAIN
  link with a stored a_link, City gauge within 1 km) with a gauge total ≥ 1 mm. All such link-events of these events are
  used. For each model: A − c = the model's own forward run from the real 1-min gauge rain (missing gauge minutes = 0; the
  lag-1 models read the gauge of the minute before the window), no noise, then inverted. **PASS** if, for every model,
  every link-event with a gauge total ≥ 1 mm has |retrieved total / true total − 1| ≤ 2 %, and the largest
  |retrieved − true| 5-min rate over all bins is < 0.1 mm/h (totals and bins over the minutes the model retrieves).
  Else STOP. Stated before the run: a gauge minute above 40 mm/h makes the Part 1 equation fail this check by its own
  valid range (above); that is a STOP as written, reported, and the user decides.

### Step 2: the real comparison (VAL and TEST, reported separately)

- **Data.** Each set is built once by the Part 1 builder as Block B / t_test did: VAL = `build_dataset(event_split="val")`
  with the default baselines; TEST = `build_dataset(event_split="test", link_split="train", baselines=test_s8_baselines.csv)`;
  links of all lengths; 28 and 38 GHz; TRAIN links only, with a stored a_link for every Part 1 model (the Block B drop
  rule; the never-fitted TEST links are not used). Kept: link-events whose link has a City gauge within 1 km of the path
  (the data-layer pairing `link_gauge_matches`, network "city", `distance_to_path_m` ≤ 1000, nearest gauge). Reference:
  that gauge's 1-min rate, as a 5-min mean (missing if any minute is missing). The same link-events and bins for every
  model. Reported: links, link-events, events per set.
- **Scored bins**: gauge valid and every model's retrieved 5-min rate valid (the same bins for all models).
- **M1 false rain after rain (the main metric).** A post-rain window = the 12 bins (60 min) after a scored bin with
  gauge > 0, when all 12 are scored and have gauge = 0. Per window: the retrieved total (mm, Σ R·5/60) and the bins with
  R > 0.1 mm/h. Pooled: the mean total per window (mm) and the share of bins > 0.1 mm/h over all windows.
- **M2 event totals.** Per link-event with a gauge total ≥ 1 mm over its scored bins: relative bias = model total / gauge
  total − 1. Pooled: Σ model / Σ gauge − 1 over these link-events; and the median |relative bias|.
- **M3 rain rate.** RMSE (mm/h) of the 5-min rate over the scored bins with gauge rate in 0.1-1, 1-5, > 5 mm/h (classes
  by the GAUGE only).
- **M4 (information only).** Bins whose gauge is 0 in every minute from 2 h before to 2 h after (all valid and inside the
  stored gauge record): retrieved total (mm) and number of bins. No reading.
- **Bootstrap.** Paired event bootstrap, 1000 draws, seed 4700, events drawn with replacement within each set, the same
  draws for every model and metric; 90 % interval = 5-95 %. **Reading**: "ours better than X" only if the 90 % interval
  of (X − ours) excludes zero in ours' favour (M1 mean total, M1 share, M2 median |bias|, M3 RMSE: lower is better);
  "X better than ours" if it excludes zero the other way; otherwise "tie". No other claim. M2's pooled relative bias is
  reported with its interval, without a reading.
- **Radar (context only).** The raw radar path mean (5-min `r5`, NOT divided by g_e) against the same gauges in the same
  bins: M1-M4 with intervals, no reading.

### Step 3: figures

One figure: M1 (mean false rain per window, 90 % interval) per model, VAL and TEST side by side, the radar marked as
context. One example: the TEST link-event with L < 1 km with the largest gauge total: gauge, raw radar and each model's
retrieved rain over time.

Code `research/waa_ksurface/rain_cmp/`, outputs `research/waa_ksurface/outputs/rain_cmp/`. VAL and TEST are loaded only
by `python -m research.waa_ksurface.rain_cmp.compare --real`, once; the run saves every retrieval before any metric.

#### Result of Step 1 (run 2026-11-26 19:53-19:56, TRAIN only; report `rain_cmp/reports/fake_check.md`, log `fake_check_terminal.log`)

Run note: the default MKL threading layer of the `cmlpipe` environment crashes on a large matrix product (Windows
0xc06d007f, a DLL that fails to load); the run sets `MKL_THREADING_LAYER=SEQUENTIAL` (threading only, no number changed).
The first attempt died at that point, before any check had a result.

**Forward code check: PASS** (largest |own step − official forward code|, 5 min, 1 983 TRAIN gauge link-events): ours
4.4e-16, Schleiss b 7.1e-15, Pastorek b 3.6e-15, Part 1 0, no WAA 3.6e-15, no memory 3.6e-15 dB.

**Fake check** (events E20150727_2140, E20150815_1305, E20150825_0145, E20150826_0520, E20150826_1620; 355 link-events,
326 with a gauge total ≥ 1 mm; 1-min gauge up to 108 mm/h):

| model | largest total error | largest 5-min error | verdict |
|---|---|---|---|
| ours, Schleiss b, Pastorek b, no WAA, no memory | 0.0000 % | ≤ 2e-14 mm/h | PASS |
| Part 1 equation | 19.36 % | 42.8 mm/h | FAIL |

Information (not a rule, run after the verdict, same events): the Part 1 retrieval equals min(true, 40 mm/h) to 4e-14 mm/h
on every minute; link-events without a gauge minute above 40 mm/h come back exact (7.8e-14 %), and every failing value is in
the 102 link-events with such minutes (390 minutes). The failure is the equation's own valid range (F and P held above
40 mm/h), as stated before the run, not the inversion. The "clipped minutes" count (14) undercounts these minutes, because
y = g(40) exactly there; it only counts the minutes where rounding put y above g(40).

**Verdict: FAIL for the Part 1 equation → STOP.** Step 2 is not run; VAL and TEST were not loaded. The user decides,
for example: (a) keep Part 1 with its ceiling and report it as retrieving at most 40 mm/h, (b) drop Part 1 from the
comparison, or (c) score the fake check on min(true, 40) for Part 1 only. Any of these is a rule change, to be logged
before Step 2.

### Rule change after Step 1: Part 1's fake check against min(true, 40 mm/h) (2026-11-26, the user's decision (a) + (c), logged before Step 2; VAL and TEST still not loaded)

**Reason.** The fake check must test the inversion, not the model's valid range. Part 1's 40 mm/h ceiling is a property of
the model (its file holds F and P constant above 40 mm/h), and Part 1 stays in the comparison with it.

1. **Part 1's fake check is scored against min(true, 40 mm/h)** (totals and 5-min rates), with the same events, link-events
   and thresholds (2 %, 0.1 mm/h). It is rerun for Part 1 only; the other five models keep their Step 1 results (PASS).
   PASS → Step 2 as pre-registered; FAIL → STOP.
2. **In the report, every Part 1 number carries "retrieves at most 40 mm/h"** (the model is labelled "Part 1 equation
   (retrieves at most 40 mm/h)" in every table and figure of the comparison).
3. **One INFORMATION line, no reading and no claim:** M2 and M3 recomputed, for every model, without the link-events that
   have any gauge minute above 40 mm/h (in their window). The readings come only from the main metrics.
4. **The clipped-minutes counter is fixed.** It counted the minutes with y above g(R_hi). That misses the minutes above the
   ceiling, because there y = g(R_hi) exactly (14 counted, 390 true). It now counts the minutes whose TRUE rain is above
   R_hi: in the fake check the true rain; on VAL / TEST the gauge's 1-min rate (the only truth there), on the minutes the
   model retrieves. Reported per model and set; it is information only.
5. Before Step 2, `compare.py --dryrun-train` runs the whole Step 2-3 path on TRAIN, written to the scratch cache only
   (not a result); its number of scored link-events is reported. Then Step 2 and Step 3 run on VAL and TEST as
   pre-registered.

#### Result of the Part 1 rerun under the rule change (run 2026-11-26 20:05, TRAIN only; `rain_cmp/tables/fake_check_part1_capped.csv`)

Part 1 equation scored against min(true, 40 mm/h), same 5 events / 355 link-events: largest total error 7.8e-14 %, largest
5-min error 2.0e-14 mm/h, minutes with true rain above 40 mm/h (fixed counter) 390. **PASS.** With the other five models'
Step 1 PASS, Step 1 passes as amended. The clipped counter in `compare.py` now counts the minutes whose gauge 1-min rate is
above R_hi (on the minutes the model retrieves); the old count (y above g(R_hi)) is no longer reported.

#### Dry run of Step 2-3 on TRAIN (2026-11-26 20:06-20:19, scratch cache only, not a result; logged before VAL / TEST are loaded)

`compare.py --dryrun-train` ran end to end (exit 0, 12.9 min): 1 983 TRAIN gauge link-events scored (41 links, 43 events),
376 875 scored 5-min bins, 3 836 M1 windows, 902 M2 link-events; tables, both figures, the report and the information line
were written. Two presentation fixes made after it, before the real run (no rule changed):
- **M3 class 0.1-1 mm/h is empty by the gauge resolution**: one gauge step (0.1 mm, weighing gauges; 0.2 mm tipping) in
  5 min is already 1.2 mm/h, so no 5-min gauge mean can lie in 0.1-1 mm/h. Its reading now says "n/a (no bins)" instead
  of "tie". The pre-registered class is kept and reported as empty.
- The M1 figure has one shared x-axis label (two overlapped).

#### Result of the rain comparison (run 2026-11-26 20:20-20:29, exit 0; VAL and TEST each read once; report `rain_cmp/reports/compare.md`, log `compare_terminal.log`)

NOT a blind test (disclosure above). Every hash of `t_test_freeze.json` checked unchanged before the read; nothing refitted.
VAL: 624 link-events, 41 links, 14 events (311 with a gauge total ≥ 1 mm, 1 117 M1 windows from 12 events). TEST: 643
link-events, 41 links, 15 events (309; 1 136 windows from 12 events). 1-min A − c used (40 / 243 minutes from the 5-min
bin). Part 1 (retrieves at most 40 mm/h): 40 (VAL) and 94 (TEST) gauge minutes above its ceiling.

**Readings (the only claims; X − ours, 90 % interval).**

| metric | VAL | TEST |
|---|---|---|
| M1 false rain (mm/window) — ours 0.137 / 0.214 | ours better than Schleiss b and no WAA, and no memory (VAL); tie with Pastorek b; **Part 1 (≤ 40 mm/h) better than ours** | ours better than Schleiss b and no WAA; tie with Pastorek b and no memory; **Part 1 (≤ 40 mm/h) better than ours** |
| M1 share of bins > 0.1 mm/h | ours better than Pastorek b, no memory, no WAA; tie with Schleiss b; Part 1 better than ours | ours better than Pastorek b, no memory, no WAA; Schleiss b and Part 1 better than ours |
| M2 median |relative bias| — ours 1.39 / 1.13 | ours better than Schleiss b and no WAA; Pastorek b, Part 1 and no memory better than ours | the same |
| M3 RMSE 1-5 mm/h | ours better than Schleiss b, no WAA; Pastorek b, Part 1, no memory better than ours | ours better than Schleiss b, no WAA; Pastorek b, Part 1 better; tie no memory |
| M3 RMSE > 5 mm/h | ours better than no WAA only; Schleiss b, Pastorek b, Part 1 better; tie no memory | ours better than no WAA; Pastorek b, Part 1 better; tie Schleiss b, no memory |
| M3 0.1-1 mm/h | empty (gauge step 1.2 mm/h in 5 min) | empty |

Reading in words: inverted to rain, our equation overestimates the event totals of short-range gauge links (pooled
+141 % VAL, +115 % TEST) and has more false rain after rain than the Part 1 equation; it beats Schleiss b and the
no-WAA recipe everywhere, and is tied with or worse than Pastorek b and the no-memory recipe. The raw radar (context,
no reading) has the least false rain (0.13 / 0.06 mm per window). The information line (without the 34 / 28 link-events
with a gauge minute above 40 mm/h) changes no ordering. M4 (information): ours 0.0056 / 0.0070 mm per dry bin.

## Split check: is the path ITU-size over whole storms, and is the heavy-rain WAA determined? (2026-12-14, side check; written and committed before any code of it is run)

**Questions served.** Q1 (can F and P be trusted?). **(Q-a)** Our path loss P is 0.5-0.65 × ITU-R P.838 at 5 min. Is
the real path loss ITU-size once the 5 min rain error is averaged out over whole storms? **(Q-b)** Is the WAA level above
3.2 mm/h (the F extension) determined by the data, or set by the wetting time and the 3 dB increment bound?

**Why.** The 5 min length test (E4) and the fitted P extension sit under a radar error that is not averaged out at 5 min
(T1; P heavy showed it biases P per class). Over a whole storm the per-bin part of that error averages out, and the path
term L·S_ITU of a storm total can be separated from the WAA (which does not grow with L) by a regression across link
lengths. Q-b: in the frozen equation the F extension above 3.2 mm/h is fitted jointly with k_wet; if F(20 mm/h) moves by
more than 1 dB with k_wet or with the increment bound at no cost in loss, it is not a measurement.

**Rules.** TRAIN only (the 14 learning events); VAL and TEST stay closed. No frozen file is edited (frozen equation,
Part 1 files, split / event tables, freeze records: read only). A failed code check = STOP and report. Code in
`research/waa_ksurface/split_check/`, outputs in `research/waa_ksurface/outputs/split_check/{tables,figures,reports}`,
cache `research/.cache/waa_ksurface/split_check/`. One report: `outputs/split_check/reports/split_check.md`. Inherited
data layer (W1): the w_cv setting, baseline and offset c, R = radar / g_e.

**Data.** The link-events of `w_cv.setting()` (4 563; 28 and 38 GHz; the 14 learning TRAIN events), their scored 5 min
bins (`scored` = counted 5 min value and finite A − c), R = radar / g_e. ITU = `tails.itu_p838` (a, b) at each
sub-link's own frequency and polarization (as `p_heavy.common.itu_ab`). ITU is never fitted.

### Step 1 (Q-a): storm totals, no model fit

Per link-event i, over its scored bins (5 min rate R_j of bin j = the mean of its 5 one-minute inputs):
S_A = Σ (A − c)_j · 5/60 (dB·h); S_ITU = Σ a·R_j^b · 5/60; S_sqrt = Σ sqrt(R_j) · 5/60; T = (number of scored bins) · 5/60 h.
Link-events with no scored bin are dropped. Per band:

    S_A,i = I_e(i) + u·T_i + w1·S_sqrt,i + w2·S_ITU,i + gamma·L_i·S_ITU,i

**The Huber regression** (fixed now; there is no statsmodels in the env): IRLS from the least-squares start, tuning
k = 1.345, scale = weighted median of |residual| / 0.6745 recomputed every iteration (the tuning of the E4 / P heavy Huber
location), at most 200 iterations, stop when no coefficient moves by more than 1e-10 relative. One indicator column per
event present (no common intercept). Weights = how often the link-event's event is drawn (1 on the data).
**Interval:** 1 000 event-bootstrap draws (seed 4800; the 14 events drawn with replacement, the same draws for both bands,
every quantity and every step of this check); 90 % = 5-95 %. A draw in which a column is all zero drops it.
**Code check (unit test, before any data):** on synthetic link-events with S_A built exactly from the equation (known
gamma 0.73, intercepts, u, w1, w2), the regression returns gamma to 1e-6; with 5 % of S_A replaced by gross outliers it
returns gamma within 1e-2. Else STOP.

**1a. Fake gate (before 1b).** The p_heavy fake world (`p_heavy/fake_recovery.replicate`, unchanged pieces): true rain
per minute (`fake6.rain_per_minute`), W_true = the frozen equation driven by the true rain plus the A6 link shift,
**P_true = 1.0 × ITU** at the sub-link's frequency and polarization applied to the true 1 min rain, the A6 offset error,
white noise and 0.3 dB grid; c = 0. The regression sees the fake A − c and the erroneous rain: the T1 slow error
(`fakeworld.rain_error_slow`, event part sd 0.45, shared share 0.46, window correlation 0.9; held per 5 min bin as
`fake6.radar_seen`) at **sigma_c = 0.18 and 0.26** (the two T1 ends). S_ITU, S_sqrt from that erroneous rain with the
same ITU (a, b) as the truth. 10 replicates, seeds 9800 + rep: the truth from `default_rng(seed)`, the rain error from
`default_rng([seed, 1])`, so the truth and the error's random numbers are the same at both ends (only sigma_c differs).
All lengths, both bands. **PASS if the median gamma over the 10 replicates is within 0.85-1.15 in both bands at both
ends; else STOP and report** (1b-3 are not run). Information only (not gating): the same at both ends with an extra
per-bin error in ln R, sd 0.7, independent per link-event and 5 min bin (`default_rng([seed, 2])`, mean-corrected:
−0.5·0.7² so that the mean of exp is 1, as the T1 model); and the fake gamma of links ≥ 3 km.

**1b. Real data.** gamma per band for all links, and for links ≥ 3 km only (same regression on that subset), with
intervals.

**1c. Model.** The same regression with S_A replaced by the frozen equation's own TRAIN prediction (A − c per 5 min:
`b_val.ours_model` through the unchanged kernel, radar / g_e input, lag 0) on the same bins: gamma_model, and
gamma_data − gamma_model with its paired interval (same draws). Also the Part 1 equation (`b_val.part1_predict`, its file,
lag 1 min, a_link per link) if its file is present; if some link-events have no stored a_link, the Part 1 comparison is
made on the link-events it can predict, with gamma_data recomputed on that subset (disclosed).

**1d. Gauge link-events (information).** Link-events whose link has a City gauge within 1 km (`gauge_id` set and
`gauge_distance_m` ≤ 1000). Scored bins also need all 5 gauge minutes valid. S_ITU = Σ a·g^b / 60 and
S_sqrt = Σ sqrt(g) / 60 over the 1 min gauge rate g of those minutes; S_A, T as above. gamma per band with interval; the
number of links per length class (< 1, 1-3, ≥ 3 km).

**Readings (per band).** "path is ITU-size" if the 90 % interval of gamma_data (all links) lies above 0.8; "path is
small" if it lies below 0.8; otherwise "undecided". "Model path too small" if the interval of gamma_data − gamma_model
lies above 0 (said for the frozen equation; for Part 1 reported the same way).

### Step 2 (Q-a): rain totals by link length (inversion, TRAIN)

The rain_cmp inversion (`rain_cmp.models.invert`, bisection, 60 halvings, R_hi = 200 mm/h, 1 min A − c from
`models.measured_minutes`, lag 0 for all four variants) on the 4 563 learning link-events. Variants (each an exact
one-minute step, W = 0 at the start of the window):
- (i) the frozen equation (`rain_cmp.models.Ours`, unchanged);
- (ii) frozen WAA (frozen k_wet, k_dry form, F with its frozen extension), path replaced by L·a·R^b (ITU);
- (iii) F held at its last measured value above 3.2 mm/h (extension increments 0), frozen k_wet, k_dry; ITU path;
- (iv) no WAA, ITU path: A − c = L·a·R^b (context).

**Forward code check first (STOP if it fails):** each variant's step, run forward with the radar / g_e input, gives the
5 min A − c of the official forward code to 1e-9 dB on all 4 563 link-events: (i) `ksurf.Model.simulate` with the frozen
vector; (ii), (iii) the same kernel with its path term set to L·a·R^b per minute (P extension off) and the F increments
frozen / zero; (iv) L·a·R^b averaged directly.

Retrieved 5 min rate = mean of the retrieved minutes of the bin, missing if fewer than 3 of 5. **Bins:** scored bins
where every variant's retrieved 5 min rate is valid (the same bins for all variants). **Metric:** Σ retrieved /
Σ reference − 1, per band and length class (< 1, 1-3, ≥ 3 km; and all lengths), with n (link-events, links) and the
90 % event-bootstrap interval (the draws of Step 1). **References:** (a) the link-event's own radar / g_e 5 min rate,
all learning link-events; (b) the City gauge 5 min rate (all 5 minutes valid) on the gauge link-events of 1d whose
gauge total over these bins is ≥ 1 mm (the bins further restricted to valid gauge). No reading rule; the table is
reported.

### Step 3 (Q-b): the frozen equation refitted on a grid

The step 8 plug-back full fit exactly (`a8_name.setting()`: the A7 setting, stage-2 5 min values, the learning events
used; `a8_forms.FormModel` with the accepted form `pysr_gauge_c8`; F, P measured parts fixed, extensions free; L-BFGS-B,
maxiter 300; Huber 0.3 dB, no penalty), on the grid **1 / k_wet = 1.74, 5, 10.92 min × f_inc_max_db = 3, 6**. 1.74 and
10.92 are the stored exact gauge / radar estimates (the `wet` vectors of `a8_name/refs.pkl`); 5 min is ln k_wet =
ln(1/5). Starts: at 1.74 the step 8 gauge start (the rank curve-fit theta at the gauge estimate and the A7 fit's gauge
extension), at 10.92 and at 5 the radar start; the same start at both bounds. The F increment bound is the only config
change (`f_inc_max_db`); P stays 0-6 dB/km.
**Code check (STOP if it fails):** the grid points (1.74, 3) and (10.92, 3) reproduce step 8's stored plug-back fits
(`a8_name/plug_0.pkl`: z and the training loss) to 1e-9 relative.
**Reported per fit:** the mean Huber loss (dB²) and its RMS form sqrt(2 × mean) (dB), convergence and iterations; F at 5,
10, 20 mm/h and P at its knots (2, 5, 10, 20 mm/h) per band; θ, 1 / k_inf, W_half; every increment that ends on its
bound (within 1e-6 of 0 or of its upper bound).
**Reading (per band):** "heavy-rain F not determined" if F(20 mm/h) differs by more than 1 dB across the six fits while
their loss, in the RMS form sqrt(2 × mean Huber) (the scale of the 0.00291 dB margin of step 8), differs by less than
0.0029 dB. Otherwise "heavy-rain F determined on this grid".

**Report.** `outputs/split_check/reports/split_check.md`: the summary table first (gamma values with intervals and
readings, the Step 2 table, the Step 3 grid), then details, run times, and anything that did not go as written. Then
commit and STOP: no interpretation beyond the readings, no fix started.

### Split check, 1a: the one diagnostic after the failed fake gate (2026-12-14, logged before it is run)

**What happened.** The 1a fake gate fails: with P_true = 1.0 × ITU the regression returns gamma ≈ 7.7-14 in both bands at
both sigma_c ends (replicates 1-7 seen in the log; the gate needs the median within 0.85-1.15). By the rule this is a
STOP: 1b-1d, Step 2 and Step 3 are not run.

**The one diagnostic (plan.md: at most one, to locate the cause; then stop).** `split_check/gate_diagnostic.py`,
replicate 0 of the same fake world, both bands, all links, the same regression, four cases that take the fake A − c apart
and swap the rain the regression sees: (A) S_A = the path only (L × 1.0 ITU on the true 1 min rain), no noise, true 5 min
rain; (B) the full fake A − c, true rain; (C) W only (the frozen-equation W_true), true rain; (D) the full fake A − c,
radar with the T1 error (sigma_c 0.26). Beside each Huber gamma the plain least-squares gamma and the medians of S_A,
L·S_ITU, T. Reading: (A) far from 1 = a code defect in the totals or the regression; (A) ≈ 1 and (B) far = the W / noise
part leaks into gamma (the regression's WAA terms do not absorb it); (D) vs (B) = the rain error's own part. Information
for the STOP report only; nothing is changed, no rule is changed, nothing real is run.

#### Result of the split check (run 2026-12-14 13:36-13:41; report `outputs/split_check/reports/split_check.md`, logs `storm_totals_terminal.log`, `gate_diagnostic_terminal.log`)

**Code check of the regression: PASS** (synthetic, known gamma 0.73: exact 1.1e-15; with noise and 5 % gross outliers
1.2e-5).

**1a fake gate: FAIL → STOP.** Median gamma over 10 replicates (all links, T1): 11.35 / 11.38 (28 / 38 GHz,
sigma_c 0.18), 10.98 / 11.37 (sigma_c 0.26); the gate needs 0.85-1.15. 1b-1d, Step 2 and Step 3 were NOT run.

**The one diagnostic (logged 4ba5de4 before it was run) locates the cause in this check's own code.** Case A (S_A = the
path alone on the true rain, no noise; gamma must be 1) gives 11.98 / 11.96 = 12 × 0.998 / 0.996. `split_check/common.py`,
`totals()`, sums S_A = Σ (A − c) without the factor 5/60 h that the rule and the other three sums carry, so every gamma
is 12 times too large. The synthetic code check built S_A directly and did not pass through `totals()`, so it could not
see it. **Not fixed** (a failed gate is not patched to continue; the fix and a rerun from 1a are the user's decision).
Information only, arithmetic on the saved table (the Huber regression with a MAD scale is scale-equivariant, so the
fix divides every gamma by exactly 12): gating medians 0.946 / 0.948 (sigma_c 0.18) and 0.915 / 0.948 (0.26). No reading
is made: none of the rule's readings has a step that was run.

### Split check: code correction and three additions before the rerun (2026-12-14, the user's decision; logged before any rerun)

1. **Code correction (not a rule change).** `split_check/common.py`, `totals()`: S_A is multiplied by 5/60 h, so the code
   matches the written rule S_A = Σ (A − c) · 5/60. **Disclosure:** the gate values divided by 12 (gating medians
   0.915-0.948) were seen before the rerun (STOP report, 1e287da).
2. **Code checks that cannot miss a units error.** (a) The synthetic regression check is routed through `totals()`: it
   builds 5 min series (A − c, R, scored mask, L, ITU a, b per link-event) whose sums obey the equation exactly with
   gamma = 0.73, and the regression on `totals()` of them must return gamma to 1e-6 (and within 1e-2 with 5 % gross
   outlier link-events, noise 0.01). (b) A unit test of `totals()` on one hand-computed link-event (3 bins, one not
   scored; A − c = 1.2, 0.6, 3.0 dB; R = 4, 0, 9 mm/h; a = 0.2, b = 0.5): S_A = 0.15 dB h, S_ITU = 0.2·2/12 =
   0.033333, S_sqrt = 2/12, T = 2/12 h, to 1e-12. Either check failing = STOP. (c) The Step 2 forward code check
   (1e-9 dB) and the Step 3 step 8 reproduction (1e-9 relative) run before those steps, as pre-registered; a failure
   = STOP.
3. **Subsets.** 1a also reports the fake gamma of links ≥ 3 km per band, with the number of links. A subset whose fake
   median (T1 variant) is outside 0.85-1.15 at either sigma_c end is marked **"not usable"** in 1b and reported for
   information only. The gate and the readings stay on all links, as written.

Then the rerun from 1a as pre-registered, through Step 3; report, commit, STOP.

### Split check: a second code defect found in the rerun's 1c output (2026-12-14, logged before the fix and its rerun)

In `storm_totals.real()` the regressions are stored by quantity name only, so the ">= 3 km" gamma_data overwrites the
"all links" gamma_data before the 1c differences are taken. The two "gamma_data − gamma_model (frozen equation)" rows
were therefore computed against the >= 3 km gamma (28 GHz: 0.719 = 1.297 − 0.578 instead of 0.833 − 0.578). The Part 1
rows use their own subset key and are right; every gamma itself is right. Found by reading the output (no check caught
it). **Fix (code correction, no rule change):** results keyed by (quantity, link set). Step 1 is rerun in full
(deterministic: same seeds, same draws) after Steps 2 and 3, and only Step 1's tables change. Disclosed in the report.

#### Result of the split check rerun (2026-12-14 14:04-14:34; report `outputs/split_check/reports/split_check.md`)

Code checks: unit test of `totals()` (hand-computed) and the regression through `totals()` PASS; Step 2 forward check
PASS (largest 1.4e-14 dB); Step 3 reproduction of step 8 PASS (difference 0). **1a gate PASS:** median gamma 0.946 /
0.948 (sigma_c 0.18), 0.915 / 0.948 (0.26) (28 / 38 GHz); >= 3 km: 28 GHz usable (0.965 / 0.958, 51 links), 38 GHz not
usable (0.695 / 0.645, 4 links).
**Readings.** gamma_data (all links): 28 GHz 0.833 (0.662 to 1.020), 38 GHz 0.901 (0.766 to 1.056): **undecided** in
both bands. gamma_model (frozen equation) 0.578 / 0.564; gamma_data − gamma_model 0.255 (0.085 to 0.441) / 0.337
(0.202 to 0.492): **model path too small** in both bands (Part 1 equation: 0.210 / 0.190, same reading). Information:
>= 3 km 28 GHz 1.297 (0.928 to 1.544); 38 GHz 1.918 (not usable); City gauge rain 0.753 (0.594 to 0.852) / 1.425
(1.213 to 1.681). Step 2: table in the report (no reading rule). Step 3: F(20) range 1.80 / 2.76 dB, loss range
0.00575 dB (RMS form) ≥ 0.0029 → **"heavy-rain F determined on this grid"** in both bands, by the rule as written; the F
increment 10-20 mm/h ends on the 3 dB bound in the fits (5, 3) and (10.92, 3). A second code defect (the 1c
difference used the >= 3 km gamma_data) was found, logged (9f2b6d9), fixed and Step 1 rerun; only those two rows changed.

## Pinned path: v2 of the equation, with the path held at gamma x ITU (2026-12-14, the user's step; written and committed before any code of it is run)

**Question served.** Q1 (can F and P be trusted?) and, for Part 2, which equation to carry. **Why.** The split check
found the frozen path too small: storm-total gamma_data 0.833 (28 GHz) and 0.901 (38 GHz) against gamma_model 0.578 /
0.564 of the frozen equation ("model path too small" in both bands). If the path is held at its storm-total size, the
WAA (drying form, F extension) is refitted around it. Whether that equation is preferred is decided by the reading below.

**Rules.** TRAIN only (the 14 learning events); VAL and TEST stay closed. No frozen file is edited or replaced (frozen
equation `a8_equation_frozen.json`, Part 1 files, split / event tables, freeze records, the step 8 and split check
caches and tables: read only). A failed code check or a failed fake gate = STOP and report. Any defect found later that
changes a reported number = STOP and ask. Code `research/waa_ksurface/pinned_path/`, outputs
`research/waa_ksurface/outputs/pinned_path/{tables,figures,reports,products}`, cache `research/.cache/waa_ksurface/pinned_path/`.
New product: `outputs/pinned_path/products/a8_equation_v2_pinned_path.json` (the frozen file stays as it is). One report:
`outputs/pinned_path/reports/pinned_path.md`. Inherited data layer (W1): baseline, offset c, R = radar / g_e, the splits.

**The pinned path.** P(R) = gamma_band × a·R^b for all R, with (a, b) = ITU-R P.838 at each sub-link's own frequency
and polarization (`p_heavy.common.itu_ab`). gamma = **0.833 (28 GHz), 0.901 (38 GHz)** (the split check 1b values as
given, three decimals). In the kernel: `Pfix` = gamma_band·a·R(t)^b per minute (R = the fit's rain input, lag 0),
`jP` = −1 (the P extension does not act) and the P increments held at 0 (bounds 0..0). Nothing else in the kernel changes.

**THE FIT.** Exactly the step 8 plug-back full fit (`a8_name.setting()`: the A7 setting, stage-2 5 min values, the
learning events through `use`; `a8_forms.FormModel` with the accepted form `pysr_gauge_c8`, k = c2 / (c1 − exp(c0·W));
L-BFGS-B, maxiter 300; Huber 0.3 dB, no penalty), with one change: the path is pinned as above. Free: theta = (c0, c1, c2)
and the F extension increments above the measured range (knots 5, 10, 20 mm/h), **f_inc_max_db = 6**. F up to its
measured top (3.2 mm/h) stays at its measured values. k_wet held at **1 / k_wet = 1.74, 5 and 10.92 min** (the stored
gauge / radar estimates of `a8_name/refs.pkl`, and ln k = ln(1/5)). Starts as in the split check Step 3: at 1.74 the step 8
gauge start (rank theta at the gauge estimate, the A7 fit's gauge F extension), at 5 and 10.92 the radar start.
**Sensitivity (information only), at 10.92 min:** gamma = 1.0 in both bands; gamma at the low ends of the intervals
(0.662, 0.766) together; at the high ends (1.020, 1.056) together.
**v2 = the fit at 1 / k_wet = 10.92 min** (the frozen equation's own k_wet, radar input: the comparison then isolates the
path and the bound). The product JSON and items 2-4 are for v2; item 1 is for every k_wet.

**Code checks (before any fit; STOP if one fails).**
(a) Pinning in the kernel: with W forced to 0 (`Ffix` = 0, `jF` = −1), the kernel's 5 min output with the pinned path
equals L·gamma_band·mean over the 5 minutes of a·R^b computed directly (numpy) to 1e-9 dB on all link-events.
(b) The pinned kernel reproduces step 8: the frozen P (measured P plus step 8's own fitted P extension at the radar
estimate) moved into `Pfix` with `jP` = −1 gives, at step 8's stored z, the stored training loss (`plug_0.pkl`) to 1e-9
relative.

**FAKE GATE (before the real fits).** The A6 fake world (`fake6`, unchanged pieces; on the A7 setting of the fit): true
rain per minute (`fake6.rain_per_minute`); truth (a) of A6: k_wet = 0.2, k_dry = 1/15 per min; F_true = 3R / (R + 2) dB
with the known extension (`fake6.fake_curves`: the measured-range cells and the knots at the true values; the fit sees
these curves); the A6 link shift, offset, white noise and the 0.3 dB grid; **P_true = 1.0 × ITU** (a·r^b on the true 1 min
rain, each sub-link's own a, b); the radar input with **the T1 slow error** (`fake6.radar_seen`, sigma_c = 0.26). The random
numbers in the order of `fake6.make` (the gauge input is not drawn). 5 replicates, seeds 9900 + rep (fresh).
Fit: the pinned fit above with the path pinned at **0.9 × and 1.0 × the truth** (gamma = 0.9 and 1.0 on the ITU path, applied
to the erroneous radar input, as the real fit applies it), k_wet held at the truth (1 / k_wet = 5 min), start theta = step 8's
radar theta, F increments at 0.01 dB (the A6 start), f_inc_max_db = 6, the A7 `use` and stage-2 values.
**PASS** (config `a6.judge`: within 0.25, min_share 0.8) if, for each band, each knot 5 and 10 mm/h and each pin factor,
the fitted F_full at the knot is within 25 % of the true F (|fitted / true − 1| ≤ 0.25) in at least 80 % of the replicates
(4 of 5). Else STOP and report (the real fits are not run). Reported also: F at 20 mm/h, theta, loss, convergence.

**REPORT, v2 against the frozen equation.**
1. Per k_wet (and the sensitivity fits; the frozen equation as a reference row): F at 5 / 10 / 20 mm/h per band, theta,
   1 / k_inf = c1 / c2, W_half = ln(−c1) / c0, the mean Huber loss and sqrt(2·loss), convergence and iterations, every F
   increment that ends on its bound (within 1e-6 of 0 or of 6 dB).
2. Leave-one-storm-out RMSE exactly as `w_cv` (its setting: the 4 563 learning link-events; the path is a fixed term in the
   target; theta and the F extension refitted on 13 events, k_wet held; the held-out 5 min values scored; RMSE over the
   scored values, all links and links < 1 km): v2 (pinned path, f_inc_max 6, k_wet 10.92, started from v2's full fit) and
   the frozen equation (w_cv path A "ours", recomputed by the same code). RMSE(v2) − RMSE(frozen) with the paired 90 %
   interval from 1 000 event-bootstrap draws (w_cv's seed 4400). Disclosed: gamma was measured on all 14 events, so the
   held-out event also informed v2's path (the frozen P extension too was fitted on all 14 events).
   **Code check:** the frozen side reproduces w_cv's cached held-out values (`w_cv/A_ours_kk.pkl`, read only) to 1e-9 dB
   and its table (`w_cv_rmse.csv`, path A, "ours") to its 5 decimals; else STOP.
3. The split check Step 2 rain totals for v2 (the rain_cmp inversion, same code and settings), with the frozen equation
   (i) on the same bins: Σ retrieved / Σ reference − 1 per band and length class, references radar / g_e and the City gauge
   (≥ 1 mm), 90 % intervals from the split check's draws (seed 4800). Bins = scored bins where both are valid. The frozen
   retrievals are read from the split check cache (same code); **forward code check first:** v2's one-minute step, run
   forward with radar / g_e, gives the pinned kernel's 5 min output to 1e-9 dB on all 4 563 link-events; else STOP.
4. The split check Step 1c gamma_model for v2 (same regression, draws, bins), and gamma_data − gamma_model(v2) with the
   paired interval. **Code check (interpretation of "it must return gamma_band times the fake-gate factor", logged here):**
   the regression run on v2's path alone (the pinned kernel with W forced to 0) must return gamma_band × f0, where f0 is
   what the same regression returns for S_A = L·1.0·ITU computed directly by numpy on the same rain (the "path only"
   factor, as diagnostic case A of the split check), to 1e-6 relative; else STOP. f0 is reported, with the 1a fake-gate
   medians for reference.

**Reading.** "v2 preferred for Part 2" if RMSE(v2) − RMSE(frozen), all links, point value, is ≤ 0.005 dB, AND the
rain-total bias against the radar total (all lengths) is smaller for v2 than for the frozen equation in both bands
(|Σret/Σref − 1|, point values, on the common bins). Otherwise "v2 not preferred".

Report `outputs/pinned_path/reports/pinned_path.md`: the summary table first, then details, run times and anything that
did not go as written. Then commit, print the summary, STOP.

### Result of the pinned path fake gate (run 2026-12-14 15:49-15:51, exit 1; report `outputs/pinned_path/reports/pinned_path.md`)

**FAKE GATE FAIL → STOP.** At 10 mm/h with the path pinned at the truth (1.0 ×), fitted / true F was 0.739-0.743
(28 GHz, 0 of 5 replicates within 25 %) and 0.745-0.777 (38 GHz, 1 of 5). At 5 mm/h (both pins) and at 10 mm/h with the
0.9 × pin, the gate passes (5 of 5 and 4 of 5). In 5 of the 10 fits, every F increment ends at 0 (F held at its measured
top). For comparison only (an existing table, no new run): `s3_recovery_extension.csv` (truth c, the A7 procedure) shows
the same values, 0.862 / 0.739 and 0.869 / 0.745. Not run: code checks (a), (b), the real fits, items 2-4, the product.
`fit.py` and `compare.py` are written but have never been run. No diagnostic run; none logged.

### Pinned path (v2) dropped; split check Step 2 variant (v) (logged 2026-12-14, before anything is run)

**v2 dropped (the user's decision, option 3).** The pinned-path fake gate failed at 10 mm/h (fitted / true F
0.739-0.745 against the 0.75 limit, path pinned at the truth). The same flattening is in `s3_recovery_extension.csv`
without a pinned path (0.739 / 0.745 at 10 mm/h), so it is a property of the extension fit, not of pinning. The gate is
not amended. `pinned_path/fit.py` and `pinned_path/compare.py` stay unrun; no v2 product
(`a8_equation_v2_pinned_path.json`) is written.

**Addition to the split check Step 2 (inversion only, TRAIN).** Variant **(v)** = the frozen WAA (k_wet, k_dry form, F
with its frozen extension, as variant (ii)) with the path gamma_band · L · a · R^b (ITU-R P.838 at the sub-link's own
frequency and polarization), gamma = 0.833 (28 GHz) and 0.901 (38 GHz) (the Step 1b gamma_data point values, three
decimals). Same code as Step 2 (`rain_totals.py`: the rain_cmp bisection, R_hi 200 mm/h, lag 0, W = 0 at the start of
every window), same bins, same draws (seed 4800), same table: both references (radar / g_e; City gauge, total ≥ 1 mm),
per band and length class, with n and the 90 % event-bootstrap interval, next to variants (i) and (ii).
**Forward code check first:** (v)'s one-minute step run forward with radar / g_e gives the official kernel's 5 min output
(ksurf with the path term fixed at gamma · a · R^b) to 1e-9 dB; else STOP. Variants (i)-(iv) are read from the Step 2
cache (not re-inverted); **code check:** their rows recomputed by the extended table code equal the committed
`rain_totals.csv` exactly; else STOP. The (v) rows are written to a new table (`rain_totals_v.csv`), the committed
`rain_totals.csv` is not changed.

**Reading (written now).** "The storm-total path closes the long-link rain bias" if the 28 GHz ≥ 3 km 90 % interval of
(v) against the radar total includes 0; otherwise "the storm-total path does not close the long-link rain bias". The
38 GHz ≥ 3 km row (4 links) and the gauge rows are information only.
The table is appended to `split_check.md` as a new section; commit, print the summary, STOP.

### Result of the Step 2 variant (v) run (2026-12-14 18:50-18:55, exit 3; log `outputs/split_check/reports/rain_totals_terminal.log`)

Forward code check: pass for all five variants ((v) 2.13e-14 dB). Inversion of (v): 26 minutes clipped at 200 mm/h;
1 354 791 of 1 354 791 scored bins retrieved by every variant. **Code check ((i)-(iv) rows equal the committed
`rain_totals.csv`): FAIL → STOP.** Located afterwards by a read-only comparison of the two csv files: every label and
every number of the 64 (i)-(iv) rows is identical (largest difference 0); the failure is in the check's own code
(`rain_totals.add_v`): pandas 3.1 holds the label columns as StringDtype and `DataFrame.equals` against a copy cast to
object returns False on the dtype alone. Not fixed (awaiting the user). `rain_totals_v.csv` was written by the table code
before the check ran; `split_check.md` is not changed (report.py's new section is written but not run); no reading is
recorded.

### Fix of the variant (v) code check (approved by the user; logged 2026-12-14, before the rerun)

In `rain_totals.add_v`, the label columns (reference, variant, band, length class) are compared as plain text
(`astype(str)`, element by element); the numbers keep the test |difference| <= 1e-9 (NaN equal to NaN). Nothing else
changes. Rerun: the table step only, from the saved retrievals (`rain_totals_retrievals.npz` for (i)-(iv),
`rain_totals_retrievals_v.npz` for (v); no forward check or inversion is rerun, the 18:50 forward check stands), via
`rain_totals --add-v --table`. Then report.py appends the section to `split_check.md` with the reading exactly as written
in the (v) entry; commit; STOP.

### Result of the Step 2 variant (v) table rerun (2026-12-14 18:57, exit 0; report `outputs/split_check/reports/split_check.md`)

Table step only, from the saved retrievals, with the fixed check: code check pass ((i)-(iv) rows equal the committed
`rain_totals.csv`), `rain_totals_v.csv` identical to the first run's. **Reading: "the storm-total path does not close the
long-link rain bias"**: 28 GHz >= 3 km against the radar total, (v) +0.324, 90 % interval +0.209 to +0.487 (51 links,
1 285 link-events). Information only: 38 GHz >= 3 km (4 links) +0.169 (+0.047 to +0.329); City gauge 28 GHz >= 3 km
+0.498 (+0.354 to +0.680). Also found while writing the report: the new report section committed in 86cba03 had broken
string literals (never run); repaired before the report was built (no number involved).
