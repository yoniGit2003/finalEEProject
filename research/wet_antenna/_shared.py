"""Minimal helpers inherited from the first WAA study; only what the data layer and the literature models need.

Branch `ksurface` (docs/waa_ksurface/decisions.md, 2026-12-02). Moved unchanged:
  CFG, WA         from final_model.py (the loaded research/config.yaml and its `wet_antenna` section; literature_s8c
                  reads its settings `WA["literature_s8c"]` from them)
  _P838, itu_p838 from tails.py (ITU-R P.838-3 coefficients; used by system_id.truth_curves and waa_ksurface/p_heavy)
"""
import numpy as np

from research.common.config import load_config

CFG = load_config()
WA = CFG["wet_antenna"]


_P838 = {"aH": ([(-5.33980, -0.10008, 1.13098), (-0.35351, 1.26970, 0.45400), (-0.23789, 0.86036, 0.15354),
                 (-0.94158, 0.64552, 0.16817)], (-0.18961, 0.71147)),
         "aV": ([(-3.80595, 0.56934, 0.81061), (-3.44965, -0.22911, 0.51059), (-0.39902, 0.73042, 0.11899),
                 (0.50167, 1.07319, 0.27195)], (-0.16398, 0.63297)),
         "bH": ([(-0.14318, 1.82442, -0.55187), (0.29591, 0.77564, 0.19822), (0.32177, 0.63773, 0.13164),
                 (-5.37610, -0.96230, 1.47828), (16.1721, -3.29980, 3.43990)], (0.67849, -1.95537)),
         "bV": ([(-0.07771, 2.33840, -0.76284), (0.56727, 0.95545, 0.54039), (-0.20238, 1.14520, 0.26809),
                 (-48.2991, 0.791669, 0.116226), (48.5833, 0.791459, 0.116479)], (-0.053739, 0.83433))}


def itu_p838(f_ghz, polarization):
    """(a, b) of the power law k = a R^b (dB/km) of ITU-R P.838-3 for one frequency (GHz) and a polarization that
    starts with "v" or "h" (any case). Used only as a reference curve (the expected path-rain attenuation per km)."""
    x, p = np.log10(float(f_ghz)), "V" if str(polarization).strip().lower().startswith("v") else "H"
    val = {}
    for name in ("a", "b"):
        terms, (m, c) = _P838[name + p]
        val[name] = sum(aj * np.exp(-((x - bj) / cj) ** 2) for aj, bj, cj in terms) + m * x + c
    return float(10 ** val["a"]), float(val["b"])
