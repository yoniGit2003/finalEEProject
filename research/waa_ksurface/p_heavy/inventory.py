"""P heavy, Step 1: is there enough long-link heavy rain? An inventory, no fitting (decisions.md, "P heavy", Step 1).

    python -m research.waa_ksurface.p_heavy.inventory

Counts, per band, rain class and length class, the rainy minutes (scored 5 min bins x 5) and the distinct links and events
of the 14 learning TRAIN events (rain = radar / g_e). The pass rule: a (band, rain class) is usable if >= 5 links of >= 3 km
from >= 5 events have a scored bin in it; if no class above 3 mm/h is usable in 28 or 38 GHz, the check stops (verdict a).
32 GHz (excluded from the branch by rule A1e) is counted for information only. VAL and TEST are not opened.
"""
import time

import numpy as np
import pandas as pd

from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface import data
from research.waa_ksurface.p_heavy import common as C, paths as P
from research.wet_antenna import system_id as sid

CFG = C.config()
RC = C.classes(CFG["rain_classes_mmh"])
LC = C.classes(CFG["length_classes_km"])


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


def bins_table(D, le):
    """One row per scored 5 min bin: band, link, event, L, R (mean of the 5 one-minute rain inputs)."""
    n = D["le_n"]
    idx = np.concatenate([o + sid.PADM + np.arange(k) for o, k in zip(D["le_roff"], n)])
    R5 = np.nan_to_num(np.asarray(D["rain"], float)[idx]).reshape(-1, 5).mean(axis=1)
    b = np.repeat(np.arange(len(le)), n // 5)
    target = D["y5"] - D["le_c"][b]
    ok = (D["w5"] > 0) & np.isfinite(target)
    return pd.DataFrame({"band": le.band_name.to_numpy()[b], "cml_id": le.cml_id.to_numpy()[b], "event": le.event_id.to_numpy()[b],
                         "L_km": le.L_km.to_numpy(float)[b], "R": R5})[ok].reset_index(drop=True)


def count(t, keys):
    g = t.groupby(keys, observed=True)
    return g.agg(minutes=("R", lambda x: 5 * len(x)), links=("cml_id", "nunique"), events=("event", "nunique")).reset_index()


def inventory(t):
    t = t.assign(rain_class=C.class_of(t.R.to_numpy(), RC), length_class=C.class_of(t.L_km.to_numpy(), LC))
    t = t[t.rain_class >= 0]
    cells = count(t, ["band", "rain_class", "length_class"])
    full = pd.MultiIndex.from_product([sorted(t.band.unique()), range(len(RC)), range(len(LC))], names=["band", "rain_class", "length_class"])
    cells = cells.set_index(["band", "rain_class", "length_class"]).reindex(full, fill_value=0).reset_index()
    cells["rain"] = cells.rain_class.map(lambda i: C.cname(RC[i]))
    cells["length"] = cells.length_class.map(lambda i: C.cname(LC[i]))
    lg = count(t[t.L_km >= CFG["long_km"]], ["band", "rain_class"])
    full = pd.MultiIndex.from_product([sorted(t.band.unique()), range(len(RC))], names=["band", "rain_class"])
    lg = lg.set_index(["band", "rain_class"]).reindex(full, fill_value=0).reset_index()
    lg["rain"] = lg.rain_class.map(lambda i: C.cname(RC[i]))
    U = CFG["usable"]
    lg["usable"] = (lg.links >= U["min_links"]) & (lg.events >= U["min_events"])
    lg["heavy"] = [RC[i][0] >= CFG["heavy_above_mmh"] for i in lg.rain_class]
    return cells, lg


def frequency_mix(d, le):
    """Per length class: TRAIN-split links of the release per frequency group, and inside 28 / 38 GHz of the learning
    link-events the sub-link frequency range and the polarization share."""
    L = d.links()
    L = L[L.split_link == "train"]
    f = L.frequency_ghz_sublink_1.to_numpy(float)
    grp = np.select([f < 15, f < 25, f < 30.5, f < 35], ["<15 GHz", "15-25 GHz", "25-30.5 GHz (28)", "30.5-35 GHz (32)"], "35-40 GHz (38)")
    lc = C.class_of(L.length_m.to_numpy(float) / 1000, LC)
    rows = []
    for i, c in enumerate(LC):
        m = lc == i
        row = {"length": C.cname(c, " km"), "kind": "release TRAIN links", "links": int(m.sum())}
        for gname in ["<15 GHz", "15-25 GHz", "25-30.5 GHz (28)", "30.5-35 GHz (32)", "35-40 GHz (38)"]:
            row[gname] = int((grp[m] == gname).sum())
        rows.append(row)
    for band in ["28 GHz", "38 GHz"]:
        e = le[le.band_name == band].drop_duplicates("sublink_id")
        lcl = C.class_of(e.L_km.to_numpy(float), LC)
        for i, c in enumerate(LC):
            s = e[lcl == i]
            rows.append({"length": C.cname(c, " km"), "kind": f"learning sub-links {band}", "links": int(s.cml_id.nunique()), "sublinks": len(s),
                         "f_min": s.frequency_ghz.min() if len(s) else np.nan, "f_median": s.frequency_ghz.median() if len(s) else np.nan,
                         "f_max": s.frequency_ghz.max() if len(s) else np.nan,
                         "share_vertical": float(s.polarization.str.lower().str.startswith("v").mean()) if len(s) else np.nan})
    return pd.DataFrame(rows)


def report(cells, lg, fq, verdict):
    piv = cells.assign(cell=cells.minutes.astype(str) + " / " + cells.links.astype(str) + " / " + cells.events.astype(str))
    parts = ["# P heavy, Step 1: inventory\n",
             "Rules: `docs/waa_ksurface/decisions.md`, \"P heavy\", Step 1 (logged 2026-11-26 before the code). Data: the 14 learning TRAIN "
             "events, rain = radar / g_e, scored 5 min bins. No fitting; VAL and TEST not opened. 32 GHz is information only (rule A1e).\n"]
    for band in sorted(cells.band.unique()):
        p = piv[piv.band == band].pivot(index="rain", columns="length", values="cell")
        p = p.reindex(index=[C.cname(c) for c in RC], columns=[C.cname(c) for c in LC])
        parts += [f"## {band}: rainy minutes / links / events per rain class (mm/h) and length class (km)\n", md_table(p.reset_index().rename(columns={"rain": "R (mm/h)"})), ""]
    parts += [f"## Links of >= {CFG['long_km']:g} km (the pass-rule set)\n", md_table(lg[["band", "rain", "minutes", "links", "events", "usable", "heavy"]]), ""]
    parts += ["## Frequency mix per length class\n", md_table(fq.astype(object).where(fq.notna(), "")), ""]
    parts += ["## Verdict\n", verdict, "", f"Tables: `{rel(P.INV_CELLS)}`, `{rel(P.INV_LONG)}`, `{rel(P.INV_FREQ)}`."]
    return "\n".join(parts)


def main():
    t0 = time.time()
    d = data.open_release()
    _, D1, le_all, _, _ = data.train(d)
    gset = set(data.g_table().query("path_used").event_id)
    keep = (le_all.event_id.isin(gset) & le_all.band_name.isin(["28 GHz", "32 GHz", "38 GHz"])).to_numpy()
    le = le_all[keep].reset_index(drop=True)
    D = sid.subset(D1, keep)
    log(f"learning link-events: {len(le)} ({le.band_name.value_counts().to_dict()}), events {le.event_id.nunique()}")
    t = bins_table(D, le)
    cells, lg = inventory(t)
    fq = frequency_mix(d, le)
    use = lg[lg.band.isin(["28 GHz", "38 GHz"])]
    heavy_ok = use[use.usable & use.heavy]
    if len(heavy_ok):
        verdict = ("PASS: usable classes above 3 mm/h: " + ", ".join(f"{r.band} {r.rain}" for r in heavy_ok.itertuples()) +
                   ". Usable classes in all: " + ", ".join(f"{r.band} {r.rain}" for r in use[use.usable].itertuples()) + ".")
    else:
        verdict = "STOP: no class above 3 mm/h is usable in 28 or 38 GHz (verdict a, not viable)."
    log(verdict)
    save(cells, P.INV_CELLS, index=False)
    save(lg, P.INV_LONG, index=False)
    save(fq, P.INV_FREQ, index=False)
    save(report(cells, lg, fq, verdict), P.INV_REPORT)
    log(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
