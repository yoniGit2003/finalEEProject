"""Where the P heavy check reads and writes its files: the ONLY place with file locations of this check.

    research/waa_ksurface/outputs/p_heavy/tables/    small tables, the file name starts with the script that writes it
    research/waa_ksurface/outputs/p_heavy/figures/
    research/waa_ksurface/outputs/p_heavy/reports/   one report per script (<script>.md)
    research/.cache/waa_ksurface/p_heavy/            large arrays and fits (not in git)
"""
from research.waa_ksurface import paths as WP

MODULE = WP.MODULE / "p_heavy"
CONFIG_FILE = MODULE / "config.yaml"
OUT = WP.OUTPUTS / "p_heavy"
TABLES, FIGURES, REPORTS = OUT / "tables", OUT / "figures", OUT / "reports"
CACHE = WP.CACHE / "p_heavy"

# ---- Step 1: inventory (inventory.py) ----
INV_CELLS = TABLES / "inventory_cells.csv"            # band x rain class x length class: minutes, links, events
INV_LONG = TABLES / "inventory_long.csv"              # band x rain class, links >= 3 km: minutes, links, events, usable
INV_FREQ = TABLES / "inventory_frequency.csv"         # the frequency mix per length class
INV_REPORT = REPORTS / "inventory.md"

# ---- Step 2: fake recovery (fake_recovery.py) ----
FR_RUNS = TABLES / "fake_recovery_runs.csv"           # every replicate, F shift, length selection and class: P_hat, truth, error
FR_SUMMARY = TABLES / "fake_recovery_summary.csv"     # per F shift, length selection and class: median error, 5-95 % range, pass
FR_CHOICE = TABLES / "fake_recovery_choice.csv"       # per class: the chosen L_min, pass (the rule), heavy-only reading
FR_CHECK = TABLES / "fake_recovery_code_check.csv"   # replicate 0 with the TRUE rain as radar (code check, disclosed)
FR_FIGURE = FIGURES / "fake_recovery_error_vs_length" # .png / .pdf
FR_REPORT = REPORTS / "fake_recovery.md"
