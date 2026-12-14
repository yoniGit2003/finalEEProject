"""Split check, Step 1a: the ONE diagnostic after the failed fake gate (plan.md: at most one diagnostic to locate the cause).

    python -m research.waa_ksurface.split_check.gate_diagnostic

Replicate 0 of the 1a fake world, 28 and 38 GHz, all links, the same regression. The fake A - c is taken apart and the rain
the regression sees is swapped, one piece at a time, to locate where gamma leaves 1:
    A  S_A = path only (L x 1.0 ITU on the true 1 min rain), no noise;  rain seen = true 5 min rain
    B  S_A = the full fake A - c (W + path + noise + grid);              rain seen = true 5 min rain
    C  S_A = W only (the frozen-equation W_true, no path, no noise);     rain seen = true 5 min rain
    D  S_A = the full fake A - c;                                         rain seen = radar with the T1 error, sigma_c 0.26
Plus, per case, the plain least-squares gamma beside the Huber gamma. Information for the STOP report; nothing is changed.
"""
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import data, fake6
from research.waa_ksurface.p_heavy import common as PH
from research.waa_ksurface.split_check import common as C, paths as P, storm_totals as S

N6 = fake6.A6["noise"]


def main():
    t0 = time.time()
    st = C.setting()
    D, le = st["D"], st["le"]
    d = data.open_release()
    n_cells = np.maximum(le.cml_id.map(d.links().set_index("cml_id").n_cells).to_numpy(float), 1.0)
    rep = 0
    rng = np.random.default_rng(S.FAKE_SEED + rep)                      # the same draws, in the same order, as storm_totals.fake_truth
    r1_pad = fake6.rain_per_minute(D, rng)
    idx = PH.window_idx(D)
    r1 = r1_pad[idx]
    rep1 = st["rep"]
    shift = rng.normal(0, N6["link_sd_db"], D["nl"])[D["le_link"]][rep1]
    W1, _ = PH.frozen_W(st, r1_pad, f_add=shift)
    path = st["L"][rep1] * st["a"][rep1] * np.power(np.maximum(r1, 0.0), st["b"][rep1])
    y5_full = S.fake_truth(st, rep)
    true5 = np.nan_to_num(np.asarray(D["rain"], float)[idx]).reshape(-1, 5).mean(axis=1)
    radar = S.radar_with(D, le, n_cells, 0.26, np.random.default_rng([S.FAKE_SEED + rep, 1]))
    radar5 = np.nan_to_num(radar[idx]).reshape(-1, 5).mean(axis=1)
    cases = [("A path only, true rain", path.reshape(-1, 5).mean(axis=1), true5),
             ("B full fake A - c, true rain", y5_full, true5),
             ("C W only, true rain", W1.reshape(-1, 5).mean(axis=1), true5),
             ("D full fake A - c, radar sigma_c 0.26", y5_full, radar5)]
    rows = []
    for name, y5, R5 in cases:
        t = C.totals(st, y5, R5)
        for band in C.BANDS:
            tb = t[(t.band == band).to_numpy() & (t.nbins > 0).to_numpy()]
            g = C.gamma_fit(tb)
            X, _ = C.design(tb)
            ols = np.linalg.lstsq(X, tb.S_A.to_numpy(), rcond=None)[0]
            rows.append({"case": name, "band": band, "gamma Huber": g["gamma (L S_ITU)"], "gamma least squares": float(ols[-1]),
                         "w2 Huber": g["w2 (S_ITU)"], "u Huber": g["u (T)"], "w1 Huber": g["w1 (S_sqrt)"], "link_events": g["link_events"],
                         "median S_A": float(tb.S_A.median()), "median L S_ITU": float((tb.L * tb.S_ITU).median()),
                         "median T (h)": float(tb["T"].median())})
            C.log(f"   {name} {band}: gamma Huber {g['gamma (L S_ITU)']:.3f}, least squares {ols[-1]:.3f}")
    out = pd.DataFrame(rows)
    save(out, P.TABLES / "gate_diagnostic.csv", index=False)
    print(out.round(4).to_string())
    C.record_time("gate_diagnostic", "replicate 0, four cases", (time.time() - t0) / 60)


if __name__ == "__main__":
    main()
