"""Where the rain comparison reads and writes its files: the ONLY place with file locations of this check.

    research/waa_ksurface/outputs/rain_cmp/tables/    small tables, the file name starts with the script that writes it
    research/waa_ksurface/outputs/rain_cmp/figures/
    research/waa_ksurface/outputs/rain_cmp/reports/   one report per script (<script>.md)
    research/.cache/waa_ksurface/rain_cmp/            the saved retrievals (not in git)
"""
from research.waa_ksurface import paths as WP

MODULE = WP.MODULE / "rain_cmp"
OUT = WP.OUTPUTS / "rain_cmp"
TABLES, FIGURES, REPORTS = OUT / "tables", OUT / "figures", OUT / "reports"
CACHE = WP.CACHE / "rain_cmp"
RULES = WP.REPO / "docs" / "waa_ksurface" / "decisions.md"
T_FREEZE = WP.PRODUCTS / "t_test_freeze.json"         # the TEST freeze record: the model files must still have these hashes

# ---- Step 1: forward code check and fake check (fake_check.py) ----
FC_FORWARD = TABLES / "fake_check_forward.csv"        # per model: largest |own step - official forward code| (5 min, dB), TRAIN
FC_EVENTS = TABLES / "fake_check_events.csv"          # the 5 TRAIN events drawn
FC_SUMMARY = TABLES / "fake_check_summary.csv"        # per model: largest total error %, largest 5 min error, clipped minutes, pass
FC_PART1 = TABLES / "fake_check_part1_capped.csv"  # the rule change after Step 1: Part 1 vs min(true, 40 mm/h)
FC_REPORT = REPORTS / "fake_check.md"

# ---- Step 2 and 3: the real comparison (compare.py) ----
CMP_DATA = TABLES / "compare_data.csv"                # per set: links, link-events, events, bins, windows
CMP_M1 = TABLES / "compare_m1_false_rain.csv"
CMP_M2 = TABLES / "compare_m2_totals.csv"
CMP_M3 = TABLES / "compare_m3_rmse.csv"
CMP_M4 = TABLES / "compare_m4_dry.csv"
CMP_CLIP = TABLES / "compare_clipped.csv"             # per set and model: minutes whose gauge (true) rain is above R_hi
CMP_INFO_M2 = TABLES / "compare_info_m2_without_above40.csv"   # information: M2 without the link-events with a gauge minute > 40 mm/h
CMP_INFO_M3 = TABLES / "compare_info_m3_without_above40.csv"   # information: M3 the same
CMP_FIG_M1 = FIGURES / "compare_m1_false_rain"        # .png / .pdf
CMP_FIG_EX = FIGURES / "compare_example_event"        # .png / .pdf
CMP_REPORT = REPORTS / "compare.md"
CMP_RETRIEVALS = CACHE / "retrievals_{split}.pkl"     # every retrieval, saved before any metric
