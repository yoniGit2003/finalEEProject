"""Where the pinned-path step reads and writes its files: the ONLY place with file locations of this step.

    research/waa_ksurface/outputs/pinned_path/tables/     small tables, the file name starts with the script that writes it
    research/waa_ksurface/outputs/pinned_path/figures/
    research/waa_ksurface/outputs/pinned_path/reports/    pinned_path.md (the one report) and the terminal logs
    research/waa_ksurface/outputs/pinned_path/products/   a8_equation_v2_pinned_path.json (the frozen file is not touched)
    research/.cache/waa_ksurface/pinned_path/             fits and large arrays (not in git)
"""
from research.waa_ksurface import paths as WP

MODULE = WP.MODULE / "pinned_path"
OUT = WP.OUTPUTS / "pinned_path"
TABLES, FIGURES, REPORTS, PRODUCTS = OUT / "tables", OUT / "figures", OUT / "reports", OUT / "products"
CACHE = WP.CACHE / "pinned_path"
REPORT = REPORTS / "pinned_path.md"
RUNTIMES = TABLES / "run_times.csv"
PRODUCT = PRODUCTS / "a8_equation_v2_pinned_path.json"

# ---- fake gate (fake_gate.py) ----
FG_RUNS = TABLES / "fake_gate_runs.csv"                 # every replicate x pin: F at the knots (true, fitted), theta, loss
FG_GATE = TABLES / "fake_gate.csv"                      # per band, knot, pin: replicates within 25 %, pass
FG_CACHE = CACHE / "fake_gate"

# ---- the fits (fit.py) ----
FT_CHECK = TABLES / "fit_code_check.csv"                # code checks (a) pinning, (b) step 8 reproduction
FT_FITS = TABLES / "fit_fits.csv"                       # item 1: per fit (k_wet, gamma): loss, theta, F at 5 / 10 / 20 per band
FT_BOUNDS = TABLES / "fit_on_bound.csv"                 # every F increment that ends on its bound
FT_CACHE = CACHE / "fits"

# ---- the comparison (compare.py) ----
CP_LOSO_CHECK = TABLES / "compare_loso_code_check.csv"  # item 2: the frozen side against w_cv
CP_LOSO = TABLES / "compare_loso_rmse.csv"              # item 2: RMSE per model and link set; v2 - frozen with interval
CP_FORWARD = TABLES / "compare_forward_check.csv"       # item 3: v2 one-minute step against the pinned kernel
CP_RAIN = TABLES / "compare_rain_totals.csv"            # item 3: rain totals, v2 and frozen on common bins
CP_GAMMA_CHECK = TABLES / "compare_gamma_code_check.csv"  # item 4: path-only regression
CP_GAMMA = TABLES / "compare_gamma_model.csv"           # item 4: gamma_model (v2), gamma_data - gamma_model
CP_CACHE = CACHE / "compare"
