"""Where the split check reads and writes its files: the ONLY place with file locations of this check.

    research/waa_ksurface/outputs/split_check/tables/    small tables, the file name starts with the script that writes it
    research/waa_ksurface/outputs/split_check/figures/
    research/waa_ksurface/outputs/split_check/reports/   split_check.md (the one report) and the terminal logs
    research/.cache/waa_ksurface/split_check/            large arrays (not in git)
"""
from research.waa_ksurface import paths as WP

MODULE = WP.MODULE / "split_check"
OUT = WP.OUTPUTS / "split_check"
TABLES, FIGURES, REPORTS = OUT / "tables", OUT / "figures", OUT / "reports"
CACHE = WP.CACHE / "split_check"
REPORT = REPORTS / "split_check.md"                   # the one report of the check (report.py)
RUNTIMES = TABLES / "run_times.csv"                   # every script appends its run time here

# ---- Step 1: storm totals (storm_totals.py) ----
ST_CODECHECK = TABLES / "storm_totals_code_check.csv"   # the regression on synthetic data (known gamma)
ST_FAKE_RUNS = TABLES / "storm_totals_fake_runs.csv"    # 1a: every replicate, sigma_c, variant, band, length set: gamma
ST_FAKE_GATE = TABLES / "storm_totals_fake_gate.csv"    # 1a: median gamma per band, sigma_c, variant; pass
ST_GAMMA = TABLES / "storm_totals_gamma.csv"            # 1b-1d: every gamma (and difference) with its 90 % interval, reading
ST_COEF = TABLES / "storm_totals_coefficients.csv"      # 1b-1d: every coefficient of every regression on the data
ST_GAUGE_LINKS = TABLES / "storm_totals_gauge_links.csv"  # 1d: links and link-events per band and length class
ST_FIGURE = FIGURES / "storm_totals_gamma"              # .png / .pdf

# ---- Step 2: rain totals (rain_totals.py) ----
RT_FORWARD = TABLES / "rain_totals_forward_check.csv"   # per variant: largest |own step - official forward code| (5 min, dB)
RT_TABLE = TABLES / "rain_totals.csv"                   # per reference, variant, band, length class: ratio - 1 with interval
RT_CACHE = CACHE / "rain_totals_retrievals.npz"         # the retrieved 5 min rates (cache)
RT_FORWARD_V = TABLES / "rain_totals_v_forward_check.csv"  # variant (v) addition: forward check of all five variants
RT_TABLE_V = TABLES / "rain_totals_v.csv"               # variant (v) addition: the Step 2 table with (v)
RT_CACHE_V = CACHE / "rain_totals_retrievals_v.npz"     # variant (v) retrieved 5 min rates (cache)

# ---- Step 3: the k_wet x bound grid (kwet_grid.py) ----
KG_FITS = TABLES / "kwet_grid_fits.csv"                 # per grid point: loss, convergence, theta, F and P at the knots per band
KG_BOUNDS = TABLES / "kwet_grid_on_bound.csv"           # every increment that ends on its bound
KG_CHECK = TABLES / "kwet_grid_code_check.csv"          # the two grid points that must reproduce step 8
KG_CACHE = CACHE / "kwet_grid"                          # one pickle per grid point
