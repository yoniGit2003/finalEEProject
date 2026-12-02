# Wet-antenna attenuation on microwave links: the k-surface method

Standalone branch `ksurface` of the final-year EE project (CellEnMon lab) by Yonatan Haber and Yehonatan Tsitseluk.
It has everything needed to rerun the k-surface research from the raw OpenMRG data to the report figures, and nothing
else: the first wet-antenna (WAA) research of the project is not on this branch. The branch has no history: it is a
copy of the `waa-ksurface` tree as of 2026-12-02.

**The report: [`docs/waa_ksurface/report/ksurface_report.pdf`](docs/waa_ksurface/report/ksurface_report.pdf).**

## The method in short

For each storm and sub-link the measured attenuation above the dry baseline, minus the offset `c` before the rain, is

    A(t) - c = W(t) + L P(R(t))

with `W` the wet-antenna attenuation, `L` the link length (km) and `P(R)` the path loss per km. No rain law is
assumed. In steady rain a robust line `A - c = I + s L` over links of all lengths gives the steady WAA `I = F(R)`
(intercept) and the path loss `s = P(R)` (slope). The water on the antenna is one state driven by the rain. Because
`F(R)` is its steady state, any such dynamics can be written as

    dW/dt = k(R, W) (F(R) - W),   k > 0

so the rate `k` (separately for wetting and drying) is the only unknown. It is learned from whole storms by output
error (Huber loss at 0.3 dB). Every rule was tested on synthetic storms first, and richer forms of `k` were accepted
only when they beat a constant by a pre-set margin. The frozen equation was then compared with Schleiss, Pastorek and
two recipes on VAL and TEST, and inverted to rain against the city gauges. All decisions, in the order they were
made: [`docs/waa_ksurface/decisions.md`](docs/waa_ksurface/decisions.md). Plan and theory: `docs/waa_ksurface/plan.md`
and `theory.md`. Pre-registrations: `block_b_prereg.md` and `test_prereg.md`.

## Setup

Run everything from the repository root.

```
conda env create -f environment.yml        # Python 3.12 + cmlpipe (pipeline/) + scipy, numba, pysindy, pysr
conda activate cmlpipe
```

`environment.lock.yml` holds the exact versions behind the committed results. Without conda:
`pip install -e "pipeline[dev,explorer,research]"`. On Windows with MKL, set `MKL_THREADING_LAYER=SEQUENTIAL` if a
large matrix product crashes the process without a message.

If conda fails with an SSL certificate error (often caused by antivirus HTTPS scanning), run the env creation with
`CONDA_SSL_VERIFY=truststore`:

```
CONDA_SSL_VERIFY=truststore conda env create -f environment.yml                  # bash / Git Bash
$env:CONDA_SSL_VERIFY = "truststore"; conda env create -f environment.yml        # PowerShell
```

### Getting OpenMRG

```
python pipeline/get_data.py                # download OpenMRG v1.1 from Zenodo (318 MB, md5-checked) into data/raw/openmrg,
                                           # then build data/work/openmrg and the release data/release/openmrg_v1
```

The data is from Andersson et al. (2022), https://doi.org/10.5281/zenodo.7107689 (CC BY-SA 4.0). If Zenodo refuses
the download, get `OpenMRG.zip` in a browser, put it in `data/raw/` and run the script again. The build is long and
can be interrupted: finished stages are skipped on the next run. `data/` is never committed. What the release holds:
`pipeline/docs/DATA_GUIDE.md`.

## Run order (raw data to report figures)

1. **Data layer** (cleaning, sync, events, splits, link states, radar along the paths, gauges):
   `python -m cmlpipe run all --workers 4` (this is what `get_data.py` runs). Check it with
   `python -m cmlpipe stages`.
2. **Baseline** (A(t) = TSL - RSL - baseline): `python -m research run all`. This runs the five baseline steps of
   `research/steps.yaml` (about 5 minutes). The frozen baseline v2 (`research/baseline/outputs/products/baselines.csv`)
   is committed, so this step is only needed to check it.
3. **k-surface steps**, each with `python -m research.waa_ksurface.<script>`, in this order (the steps marked
   *one-time* read VAL or TEST, or write a freeze record; the committed records and results are kept, and these
   scripts refuse to read the data a second time):

   | stage | scripts (in order) |
   |---|---|
   | 0. inputs | `check_part1` (reports which inherited files load), `a1_audit` |
   | E. length test and rain error | `e1_rain_error`, `e3_bin_rule`, `e3_diagnostic`, `e2_candidates`, `t1_conditional_error`, `t3_rerun`, `e4_remeasure` (measured F(R), P(R)), `ps_shape` |
   | A. model and fake-data gates | `a4_coverage`, `a5_build`, `a6_recovery` |
   | S. selection on fake data | `s1_separability`, `s3_recovery`, `s3b_recovery`, `s3c_a7_variant`, `s3d_kwet_fixed` |
   | A7. the real fit | `a7_real_fit --flag`, then `a7_real_fit`, then `a7_review`, `a7_dryshape`, `a7_dryshape_control` |
   | 8. naming the drying law | `a8_name` (`--freeze` is *one-time*), `a8x_crosscheck`, `a8o_offset` |
   | B. VAL | `b_val --recipes`, `b_val --val` (*one-time*), `b_val --report` |
   | T. TEST | `t_test --test` (*one-time*), `t_test --report`, `t_figures` |
   | W. WAA-only comparison | `w_cv`, `w_cv --report`, `w_light` |
   | P heavy (side check) | `p_heavy.inventory`, `p_heavy.fake_recovery`, `p_heavy.fake_recovery_ii` |
   | rain comparison | `rain_cmp.fake_check`, `rain_cmp.compare --real` (*one-time*), `rain_cmp.compare --report` |

   The scripts that fit many replicates (`a6_recovery`, `s*`, `a7_*`, `a8_name`, `w_cv`) start one subprocess per
   fit (`--one ...`) and save every finished fit in `research/.cache/waa_ksurface/` (not in git). A rerun reuses the
   saved fits, and `--report` only rewrites the report from them. The first run refits everything and takes hours.
   `a8x_crosscheck` also needs the Bayesian Machine Scientist (bitbucket.org/rguimera/machine-scientist, commit
   f4cf1e8), which is not in git: clone it into `research/.cache/waa_ksurface/a8x/bms` before running it.
   PySR (the other tool of that check) installs Julia on first use.
   Each script writes to `research/waa_ksurface/outputs/{tables,figures,reports,products}` (and `outputs/p_heavy`,
   `outputs/rain_cmp`), with file names that start with the script name. Superseded scripts (`a3_*`, `lt.py`) are kept
   for the record: `research/waa_ksurface/outputs/SUPERSEDED.md`.
4. **Report figures**: `python docs/waa_ksurface/report/make_report_figures.py` (reads the TRAIN cache of step 3 and
   the `w_cv` tables), then `pdflatex ksurface_report.tex` in `docs/waa_ksurface/report/`.

Check your numbers against the committed tables with `python -m research compare`.

**The Part 1 equation is not here.** On `waa-ksurface`, the first WAA model's equation was one of the comparison
models in `b_val`, `t_test`, `w_cv`, `w_light` and `rain_cmp`. Its code and fitted file are not on this branch, so
these scripts skip that model (a guarded change, logged at the end of `decisions.md`). The committed tables still hold
its rows, because they record what was run. A rerun writes the same tables without them.

## Tests

```
cd pipeline && python -m pytest                       # data layer + research step list (no data needed, about 1 min)
python -m pytest research/waa_ksurface                        # k-surface unit tests on synthetic data (from the root)
python pipeline/tools/check_boundaries.py             # research reads data only through cmlpipe.api / cmlpipe.viz
```

CI (`.github/workflows/check.yml`) runs the pipeline tests on every push. Real-data tests: `python -m pytest -m data`
in `pipeline/`.

## Layout

```
pipeline/                 the data layer (cmlpipe: io, qc, geometry, aggregate, events, inventory, release, api, viz),
                          configs/openmrg.yaml, tests/, get_data.py, get_caches.py, apps/explorer, docs/
research/baseline/        baseline v2 and its validation; frozen products in outputs/
research/common/          save, report tables, plot style, config loader
research/waa_ksurface/    the k-surface method: one script per step, config.yaml, paths.py, outputs/
research/wet_antenna/     ONLY the inherited files listed below
research/config.yaml      settings read by the baseline and the inherited Part 1 code
docs/waa_ksurface/        decisions log, plan, theory, pre-registrations, report/
docs/REPRODUCE.md         environment, data and baseline steps in detail
data/                     NOT in git: raw/openmrg, work/openmrg, release/openmrg_v1
```

## Inherited files

These files come from the first WAA research (`research/wet_antenna/`, "Part 1"). They are here only because
`research/waa_ksurface` imports or reads them at run time. On this branch the Part 1 code was cut to what k-surface
runs (decisions.md, 2026-12-02, "Part 1 code and results removed"); nothing that k-surface computes changed.

Code:

- `research/wet_antenna/__init__.py`: makes the folder a package.
- `research/wet_antenna/paths.py`: the locations of the Part 1 files (`research/waa_ksurface/paths.py` takes the inherited inputs from it).
- `research/wet_antenna/_shared.py`: the only pieces of the removed Part 1 modules that are still used, moved unchanged: `itu_p838` and its table `_P838` (from `tails.py`; used by `p_heavy` and `system_id.truth_curves`), and `CFG`, `WA` (from `final_model.py`; the settings `literature_s8c` reads).
- `research/wet_antenna/system_id.py`: the dataset builder (`build_dataset`, the offset `c` per link-event), `load_data` / `save_data` / `subset`, `PADM`, `merged_bands`. `data.py` uses it to rebuild TRAIN, and `t_test` / `rain_cmp` use it to build TEST.
- `research/wet_antenna/event_factors.py`: `rescaled`, which divides the radar rain by the event's radar / gauge ratio g_e.
- `research/wet_antenna/length_test.py`: the Part 1 length-test helpers (`steady_table`, `length_fits`, `huber_fit`, `link_ids`), used by `a1_audit`, `lt` and `literature_s8c`.
- `research/wet_antenna/literature_s8c.py`: a library here. The Schleiss and Pastorek forward code (`Set`, `schleiss_unit`, `pastorek_unit`, `S`, `LAG`), used for the comparison models in `b_val`, `t_test`, `w_cv` and `rain_cmp`, and the TRAIN fit code (`inner`, `fit_model`) that made the stored fits below.

Data (inputs, read at run time):

- `research/wet_antenna/outputs/tables/conditions_s4c_g_e.csv`: g_e per TRAIN / VAL event, the radar / gauge factor of the rain input (`data.py`, `b_val`).
- `research/wet_antenna/outputs/tables/test_s8_g_e.csv`: g_e per TEST event (`t_test`, `t_figures`).
- `research/wet_antenna/outputs/products/test_s8_baselines.csv`: the baseline of every TEST (event, sub-link); A(t) on TEST is built from it (`t_test`, `rain_cmp.compare`).
- `research/wet_antenna/outputs/products/literature_s8c_fits.json`: the stored Schleiss (a/b) and Pastorek (a/b) TRAIN fit parameters, with a_link per link: the literature comparison models (`b_val`, `t_test`, `w_cv`, `rain_cmp`).

The g_e tables, the TEST baselines and the fits are also hashed in the freeze records (`a8_block_b_freeze.json`,
`t_test_freeze.json`), so they must stay byte-identical.

Also kept from the project: `research/__main__.py`, `research/steps.yaml` (baseline steps only) and
`research/config.yaml`. These run the baseline, and the inherited code reads its settings from them.

`research/waa_ksurface/outputs/products/ksurface_branch_hashes.json`: the hashes of `b_val.py` and `t_test.py` after
the logged edits of this branch, so that the freeze checks before VAL / TEST accept exactly these edits and nothing else.

Not on this branch, on purpose:

- the Part 1 equation (`waa_equation.py`, `waa_equation_final.json`, `waa_equation_reference.json`,
  `tests/test_waa_equation.py`): the scripts that compared against it skip it;
- the Part 1 modules `tails.py`, `simulator.py`, `sindy.py`, `final_model.py`, `test_s8b.py`, `validation.py`
  (what was still used is in `_shared.py`);
- Part 1 results read only by checks: `final_s5a_length_test.csv` (`a1_audit` A1b reproduction: skipped),
  `literature_s8c_rmse.csv` (`b_val` recipe code check (3): skipped), `test_s8_freeze.json` (`a1_audit` (d),
  `a8_name.freeze`, `check_freeze`: skipped);
- every other Part 1 script, fit, table, figure, report and document. `check_part1` lists the Part 1 files it looks for as SKIP when they are absent.
## License

Code: MIT (`LICENSE`). OpenMRG data: CC BY-SA 4.0 (`pipeline/LICENSE-DATA.md`).
