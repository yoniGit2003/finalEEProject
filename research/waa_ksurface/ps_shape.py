"""Path-law shape check: is the measured shape of P(R) made by radar binning, by antenna size, or by neither?
(decisions.md, "Path-law shape check: radar binning or antenna size?", logged before any code was run)

    python -m research.waa_ksurface.ps_shape

E4 measured the path loss per km P(R) above a straight line through zero below 0.5 mm/h and flat near 1.4 mm/h.

1. Fake storms. The T3 fake world (the real links, storms and rain; a known W that does not depend on L; the measured noise)
   with a STRAIGHT-LINE path law P_true = c R, and the T1 radar error. Below 1 mm/h the radar error is multiplied by
   m = 1, 1.5, 2 (T1 did not measure it there). The exact E4 length test is run on it, 20 replicates per setting. If the
   recovered P has the measured shape although the truth is a straight line, the shape is made by the method.
2. Antenna size. From the link metadata: does the antenna diameter grow with the link length? If it does, a WAA that grows
   with the dish would look like path loss. The E4 test is rerun on the links of one diameter only, and with the diameter
   as a second term of the line.
No real model is refitted; TRAIN only (14 events with a gauge ratio, 28 / 38 GHz); VAL and TEST are not opened.
"""
import copy
import time

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from research.common.plotting import INK, INK2, style_axes
from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface import candidates as cand, data, fakeworld as fw, ltest
from research.waa_ksurface import paths as P
from research.waa_ksurface.e2_candidates import sizes_and_rule
from research.waa_ksurface.e4_remeasure import measure

LT, FK = ltest.config(), fw.config()
BC = data.branch_config()
T3, C = BC["t3"], BC["ps_shape"]
CLASS = ltest.class_names(LT)
BANDS = ["28 GHz", "38 GHz"]
ENDS = {"lo": T3["sigma_c_lo"], "hi": T3["sigma_c_hi"]}
T0 = time.time()


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


# =================================================================================================== 1. fake storms
def fake_config():
    """The fake-world settings with one change: P_true = c R (the straight line of this check)."""
    cfg = copy.deepcopy(FK)
    cfg["truth"]["p_per_mmh"] = dict(C["c_per_mmh"])
    return cfg


def rain_error_scaled(le, n_cells, sigma_c, r_true, m, rng):
    """The T1 slow error (fakeworld.rain_error_slow), with the whole error of a bin multiplied by m where the true rain is
    below C.light_mmh. The mean of exp(error) stays one in every bin (the -1/2 variance term uses m^2)."""
    S = T3["slow_error"]
    err = fw.rain_error_slow(le, n_cells, sigma_c, S, rng)
    sd_sh = np.sqrt(S["shared_share"] / (1 - S["shared_share"])) * sigma_c
    var_tot = S["event_sd"] ** 2 + sd_sh ** 2 + (sigma_c / np.sqrt(n_cells)) ** 2      # per link-event
    var_bin = np.repeat(var_tot, le.n_bins.to_numpy())
    z = err + 0.5 * var_bin                                     # the zero-mean part
    mult = np.where(np.nan_to_num(r_true, nan=np.inf) < C["light_mmh"], m, 1.0)
    return mult * z - 0.5 * mult ** 2 * var_bin


def fake_runs(D, le, n_cells, sizes, rule, n_short):
    """Every replicate cell of the exact E4 test (candidate (ii)) at every setting (m, sigma_c end)."""
    cfg = fake_config()
    rows = []
    for rep in range(C["reps"]):
        Dk0 = fw.make(D, le, n_cells, sizes, 0.0, cfg, C["seed_truth"] + rep)     # truth, memory, noise: the same in every setting
        for m in C["m_light"]:
            for end, sig in ENDS.items():
                Dk = dict(Dk0)
                err = rain_error_scaled(le, n_cells, sig, Dk0["r_true"], m, np.random.default_rng(C["seed_error"] + rep))
                Dk["r5"] = Dk0["r_true"] * np.exp(err)
                cells = cand.instrument(Dk, le, rule, n_short)
                for r in cells[cells.eligible].itertuples():
                    truth = C["c_per_mmh"][r.band] * r.R_cell
                    rows.append({"m": m, "end": end, "rep": rep, "band": r.band, "cls": r.cls, "class": CLASS[r.cls], "R_cell": r.R_cell,
                                 "I": r.I, "F_true": float(fw.f_true(r.R_cell, cfg)), "s": r.s, "P_true": truth, "s_err": r.s - truth})
        log(f"   replicate {rep + 1} / {C['reps']} done ({(time.time() - T0) / 60:.1f} min)")
    return pd.DataFrame(rows)


def e4_real():
    """The committed E4 cells with the real excess over the straight line, P_E4 - c R_cell."""
    e = pd.read_csv(P.E4_CELLS)
    e["P_line"] = e.band.map(C["c_per_mmh"]) * e.R_cell
    e["excess"] = e.s - e.P_line
    return e[["band", "cls", "class", "R_cell", "s", "s_lo", "s_hi", "P_line", "excess", "P_valid"]]


def summarize(f, e4):
    """Per setting, band and class over the replicates: median R_cell, truth, recovered P (5-95 %) and error; E4 next to it.
    A cell is judged if it is eligible in at least half of the replicates."""
    g = f.groupby(["m", "end", "band", "cls", "class"])
    s = g.agg(reps=("rep", "size"), R_cell=("R_cell", "median"), P_true=("P_true", "median"), P_fake=("s", "median"),
              P_fake_lo=("s", lambda v: np.percentile(v, 5)), P_fake_hi=("s", lambda v: np.percentile(v, 95)), P_err=("s_err", "median"),
              I_err=("I", "median")).reset_index()
    s["I_err"] = s.I_err - g.F_true.median().to_numpy()
    s["judged"] = s.reps >= int(np.ceil(C["reps"] / 2))
    s = s.merge(e4.rename(columns={"R_cell": "R_cell_E4", "s": "P_E4", "s_lo": "P_E4_lo", "s_hi": "P_E4_hi", "excess": "excess_E4"})
                [["band", "cls", "R_cell_E4", "P_E4", "P_E4_lo", "P_E4_hi", "excess_E4"]], on=["band", "cls"], how="left")
    s["E4_inside_fake_range"] = (s.P_E4 >= s.P_fake_lo) & (s.P_E4 <= s.P_fake_hi)
    return s


def shape_reading(s):
    """Per setting (m, end): (a) too high at the low end and (b) flattening, in both bands (decisions.md rule)."""
    out = []
    for (m, end), g in s.groupby(["m", "end"]):
        row = {"m": m, "end": end}
        a_all, b_all = True, True
        for band in BANDS:
            gb = g[(g.band == band) & g.judged].set_index("cls")
            a = all(k in gb.index and gb.P_err[k] > 0 and gb.P_err[k] >= C["share"] * gb.excess_E4[k] for k in C["low_classes"])
            k = C["flat_class"]
            b = k in gb.index and gb.P_err[k] < 0 and gb.P_err[k] <= C["share"] * gb.excess_E4[k]
            row[f"a_{band}"], row[f"b_{band}"] = a, b
            a_all &= a
            b_all &= b
        row["a_both_bands"], row["b_both_bands"] = a_all, b_all
        row["reading"] = "reproduces" if (a_all and b_all) else ("partly: low end too high" if a_all else ("partly: flattening" if b_all else "no"))
        out.append(row)
    return pd.DataFrame(out)


def binning_sentence(rd):
    per_m = {}
    for m, g in rd.groupby("m"):
        per_m[m] = "reproduces" if (g.reading == "reproduces").any() else next((r for r in g.reading if r.startswith("partly")), "no")
    ok = [m for m in C["m_light"] if per_m[m] == "reproduces"]
    if ok and ok[0] == 1.0:
        txt = "explained by radar binning: the fake test with a straight-line P and the T1 radar error already returns the measured shape"
    elif ok:
        txt = (f"explained by radar binning only if the radar error below 1 mm/h is at least {ok[0]:g} times the T1 value "
               "(T1 did not measure it there)")
    else:
        part = [f"{m:g}x: {per_m[m]}" for m in C["m_light"] if per_m[m] != "no"]
        txt = "not explained by radar binning: even at 2 times the T1 error below 1 mm/h the straight line is not bent into the measured shape" + \
              (f" (partly at {'; '.join(part)})" if part else "")
    return txt, per_m


# =================================================================================================== 2. antenna size
def link_diameters(d, le):
    """Per distinct link of the length-test data: band, L, the two end diameters and their mean. And the same for every link
    of the release whose frequency lies in a band's range (report only)."""
    sub = d.table("sublinks").groupby("cml_id")[["site_0_antenna_diameter_m", "site_1_antenna_diameter_m", "frequency_ghz", "length_m"]].first()
    lk = le.groupby("cml_id").agg(band=("band_name", "first"), L_km=("L_km", "first")).reset_index()
    lk = lk.join(sub[["site_0_antenna_diameter_m", "site_1_antenna_diameter_m"]], on="cml_id")
    lk["D_m"] = lk[["site_0_antenna_diameter_m", "site_1_antenna_diameter_m"]].mean(axis=1)
    lk["ends_differ"] = lk.site_0_antenna_diameter_m != lk.site_1_antenna_diameter_m
    fr = le.groupby("band_name").frequency_ghz.agg(["min", "max"])
    allk = sub.reset_index()
    allk["band"] = None
    for band, r in fr.iterrows():
        allk.loc[allk.frequency_ghz.between(r["min"] - 0.5, r["max"] + 0.5), "band"] = band
    allk = allk[allk.band.notna()].assign(L_km=lambda x: x.length_m / 1000.0,
                                          D_m=lambda x: x[["site_0_antenna_diameter_m", "site_1_antenna_diameter_m"]].mean(axis=1))
    return lk, allk


def correlations(lk, allk):
    rng = np.random.default_rng(C["corr_seed"])
    rows = []
    for band in BANDS:
        for which, t in (("length-test links", lk), ("all release links of the band", allk)):
            g = t[t.band == band].dropna(subset=["D_m", "L_km"])
            L, Dm = g.L_km.to_numpy(), g.D_m.to_numpy()
            sp = pd.Series(L).corr(pd.Series(Dm), method="spearman")
            pe = float(np.corrcoef(L, Dm)[0, 1])
            row = {"band": band, "links": which, "n": len(g), "spearman": sp, "pearson": pe}
            if which == "length-test links":
                B = []
                for _ in range(C["corr_boot"]):
                    i = rng.integers(0, len(g), len(g))
                    B.append(pd.Series(L[i]).corr(pd.Series(Dm[i]), method="spearman"))
                row["spearman_lo"], row["spearman_hi"] = np.nanpercentile(B, LT["interval"])
                row["share_ends_differ"] = float(g.ends_differ.mean())
                row["D_short_median"] = float(g[g.L_km < LT["short_km"]].D_m.median())
                row["D_long_median"] = float(g[g.L_km >= LT["short_km"]].D_m.median())
                vc = g.D_m.value_counts()
                row["diameters"] = "; ".join(f"{k:g} m: {v}" for k, v in vc.sort_index().items())
            rows.append(row)
    return pd.DataFrame(rows)


def huber_multi(X, y, w, k):
    """Robust linear fit y = X beta, the same IRLS and weighted-MAD scale as ltest.huber_line (case weights w)."""
    keep = w > 0
    X, y, w = X[keep], y[keep], w[keep]
    if len(y) <= X.shape[1] + 1 or np.linalg.matrix_rank(X) < X.shape[1]:
        return np.full(X.shape[1], np.nan)
    ww, beta = w.copy(), np.zeros(X.shape[1])
    for i in range(51):
        sw = np.sqrt(ww)
        new = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
        if i and np.allclose(new, beta, rtol=1e-7, atol=1e-9):
            return new
        beta = new
        res = np.abs(y - X @ beta)
        o = np.argsort(res)
        cw = np.cumsum(w[o])
        scale = res[o][np.searchsorted(cw, 0.5 * cw[-1])] / 0.6745
        if scale <= 1e-9:
            return beta
        u = res / scale
        ww = w * np.where(u <= k, 1.0, k / np.maximum(u, 1e-12))
    return beta


def antenna_tests(t, lk, mult, e4, n_short):
    """The same-diameter subset (E4 selection unchanged, only the links of the band's most common diameter enter the line)
    and the covariate line (A - c) = I + s L + g (D - D_med) on all E4 values."""
    t = t.merge(lk[["cml_id", "D_m", "site_0_antenna_diameter_m", "site_1_antenna_diameter_m"]], on="cml_id", how="left")
    same, cov = [], []
    for band in BANDS:
        lb = lk[lk.band == band]
        both = lb[lb.site_0_antenna_diameter_m == lb.site_1_antenna_diameter_m]
        d_mode = float(both.site_0_antenna_diameter_m.value_counts().idxmax())
        keep = set(both[both.site_0_antenna_diameter_m == d_mode].cml_id)
        ts = t[(t.band_name == band) & t.cml_id.isin(keep)]
        cs = ltest.cell_fits(ts, LT, n_short, mult, LT["interval"], r_stat="mean")[0]
        cs = cs.assign(D_mode_m=d_mode, links_of_mode=len(keep))
        same.append(cs)
        d_med = float(lb.D_m.median())
        tb = t[t.band_name == band]
        for c, g in tb.groupby("cls"):
            if c >= C["shape_classes"] + 1:
                continue
            X = np.c_[np.ones(len(g)), g.L_km.to_numpy(float), g.D_m.to_numpy(float) - d_med]
            y, ev = g.A_med.to_numpy(float), g.ev.to_numpy()
            b = huber_multi(X, y, np.ones(len(g)), LT["huber_k"])
            B = np.array([huber_multi(X, y, m_[ev], LT["huber_k"]) for m_ in mult])
            row = {"band": band, "cls": int(c), "class": CLASS[c], "D_med_m": d_med, "link_events": len(g), "I": b[0], "s": b[1], "g_db_per_m": b[2]}
            for j, name in enumerate(("I", "s", "g_db_per_m")):
                row[f"{name}_lo"], row[f"{name}_hi"] = np.nanpercentile(B[:, j], LT["interval"])
            cov.append(row)
    same = pd.concat(same, ignore_index=True)
    cov = pd.DataFrame(cov)
    ref = e4.set_index(["band", "cls"])
    for df, rcol in ((same, "R_cell"), (cov, None)):
        r_cell = df[rcol] if rcol else df.apply(lambda r: ref.R_cell[(r.band, r.cls)] if (r.band, r.cls) in ref.index else np.nan, axis=1)
        df["P_line"] = df.band.map(C["c_per_mmh"]) * r_cell
        df["excess"] = df.s - df.P_line
        df["excess_E4"] = df.apply(lambda r: ref.excess[(r.band, r.cls)] if (r.band, r.cls) in ref.index else np.nan, axis=1)
        df["P_E4"] = df.apply(lambda r: ref.s[(r.band, r.cls)] if (r.band, r.cls) in ref.index else np.nan, axis=1)
    return same, cov


def antenna_reading(corr, same, cov):
    rows = []
    for band in BANDS:
        cr = corr[(corr.band == band) & (corr.links == "length-test links")].iloc[0]
        a = abs(cr.spearman) >= C["corr_min"] and (cr.spearman_lo > 0 or cr.spearman_hi < 0)
        sb = same[(same.band == band) & same.eligible & same.cls.isin(C["low_classes"])]
        if len(sb):
            src, b = "same-diameter subset", bool((sb.excess < C["share"] * sb.excess_E4).all())
        else:
            cb = cov[(cov.band == band) & cov.cls.isin(C["low_classes"])]
            src, b = "covariate line", bool(len(cb) and (cb.excess < C["share"] * cb.excess_E4).all())
        rows.append({"band": band, "spearman": cr.spearman, "a_length_size_link": a, "b_source": src, "b_excess_shrinks": b, "holds": a and b})
    r = pd.DataFrame(rows)
    n = int(r.holds.sum())
    if n == 2:
        txt = "explained by antenna size: longer links carry larger dishes, and with the diameter held fixed the low-end excess of P shrinks below half"
    elif n == 1:
        txt = f"partly explained by antenna size ({r[r.holds].band.iloc[0]} only)"
    elif not r.a_length_size_link.any():
        txt = "not explained by antenna size: the antenna diameter does not grow with the link length in either band"
    else:
        txt = "not explained by antenna size: the diameter grows with the length, but with the diameter held fixed the low-end excess of P stays"
    return r, txt


# =================================================================================================== figure and report
def figure(s, e4, same):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    mk = {1.0: ("o", "-"), 1.5: ("^", "--"), 2.0: ("v", ":")}
    for ax, band in zip(axes, BANDS):
        r = np.linspace(0, 3.5, 50)
        ax.plot(r, C["c_per_mmh"][band] * r, color=INK2, lw=1, ls="-", label=f"straight line c R (truth of the fake test), c = {C['c_per_mmh'][band]}")
        g4 = e4[(e4.band == band) & (e4.cls <= C["shape_classes"])]
        ax.errorbar(g4.R_cell, g4.s, yerr=[g4.s - g4.s_lo, g4.s_hi - g4.s], fmt="s", color=INK, mfc=INK, ms=6, capsize=3, lw=1, label="E4, real data (90 % bootstrap)")
        for m, (marker, ls) in mk.items():
            g = s[(s.band == band) & (s.m == m) & (s.end == "hi") & s.judged & (s.cls <= C["shape_classes"])]
            ax.plot(g.R_cell, g.P_fake, marker=marker, ls=ls, color=INK, mfc="white", lw=1, label=f"fake test, error x{m:g} below 1 mm/h (median of {C['reps']})")
        gs = same[(same.band == band) & same.eligible & (same.cls <= C["shape_classes"])]
        if len(gs):
            ax.plot(gs.R_cell, gs.s, marker="X", ls="none", color=INK2, ms=8, label=f"real, one antenna diameter only ({gs.D_mode_m.iloc[0]:g} m)")
        ax.set_xlabel("R of the cell (mm/h)")
        ax.set_ylabel("P, path loss per km (dB/km)")
        ax.set_title(band, fontsize=10)
        style_axes(ax)
    axes[0].legend(fontsize=6.5, loc="upper left")
    fig.suptitle("Path-law shape check: does a straight-line P come back bent? (fake test at the high T1 end, sigma_c = 0.26)", fontsize=10)
    fig.tight_layout()
    return fig


def fmt_sum(s):
    t = s[s.cls <= C["shape_classes"]].copy()
    t["P_fake (5-95 %)"] = t.apply(lambda r: f"{r.P_fake:.3f} ({r.P_fake_lo:.3f}, {r.P_fake_hi:.3f})", axis=1)
    return t[["m", "end", "band", "class", "reps", "R_cell", "P_true", "P_fake (5-95 %)", "P_err", "I_err", "R_cell_E4", "P_E4", "excess_E4", "E4_inside_fake_range"]].round(4)


def main():
    log("=== path-law shape check started ===")
    d = data.open_release()
    D, le, n_cells = data.gauge_ratio_train(d)
    sizes, rule, rule_name, n_short, l_med = sizes_and_rule()
    log(f"setting: {len(le)} link-events, {le.cml_id.nunique()} links, {le.event_id.nunique()} events; rule {rule_name}; n_short {n_short}")
    e4 = e4_real()

    log("=== 1. fake storms (straight-line P, T1 error x m below 1 mm/h) ===")
    f = fake_runs(D, le, n_cells, sizes, rule, n_short)
    save(f.round(6), P.PS_FAKE, index=False)
    s = summarize(f, e4)
    save(s.round(5), P.PS_FAKE_SUMMARY, index=False)
    rd = shape_reading(s)
    bin_txt, per_m = binning_sentence(rd)
    log(rd.to_string())

    log("=== 2. antenna size ===")
    lk, allk = link_diameters(d, le)
    corr = correlations(lk, allk)
    save(corr.round(4), P.PS_CORR, index=False)
    log(corr.to_string())
    t, cells, _ = measure(D, le, rule, n_short)                 # the E4 measurement itself (real data), unchanged
    chk = cells.merge(e4[["band", "cls", "s"]], on=["band", "cls"], suffixes=("", "_E4"))
    repro = float(np.nanmax(np.abs(chk.s - chk.s_E4)))
    log(f"E4 reproduced: largest |s - s_E4| = {repro:.2e} dB/km over {len(chk)} cells")
    mult = ltest.multiplicities(int(D["le_event"].max()) + 1, LT["boot_reps"], LT["seed"])
    same, cov = antenna_tests(t, lk, mult, e4, n_short)
    save(same.round(5), P.PS_SAME_D, index=False)
    save(cov.round(5), P.PS_COVARIATE, index=False)
    ar, ant_txt = antenna_reading(corr, same, cov)
    log(ar.to_string())

    fig = figure(s, e4, same)
    for ext in (".png", ".pdf"):
        save(fig, P.PS_FIGURE.with_suffix(ext), dpi=130)
    plt.close(fig)
    neither = bin_txt.startswith("not") and ant_txt.startswith("not")

    a = ["# Path-law shape check: radar binning or antenna size?\n",
         f"Written by `research/waa_ksurface/ps_shape.py` (decisions.md, \"Path-law shape check\", logged before any code was run). TRAIN only, "
         f"{len(le)} link-events of {le.cml_id.nunique()} links in {le.event_id.nunique()} events with a gauge ratio, 28 / 38 GHz. No real model refitted; "
         "VAL and TEST not opened.\n",
         "## Final reading\n",
         f"- **Radar binning:** {bin_txt}.",
         f"- **Antenna size:** {ant_txt}.",
         ("- **Neither** explains the shape of P(R).\n" if neither else ""),
         "## 1. Fake storms with a straight-line path law\n",
         f"Truth: P_true = c R, c = {C['c_per_mmh']['28 GHz']} / {C['c_per_mmh']['38 GHz']} dB/km per mm/h (28 / 38 GHz); W = one store "
         f"(F_true = 3 R / (R + 2) dB, 5 / 15 min), independent of L; noise from E3. Rain error: T1 slow model, sigma_c = {ENDS['lo']} (lo) / {ENDS['hi']} (hi), the "
         f"whole error multiplied by m where the true rain is below {C['light_mmh']} mm/h. Exact E4 test (candidate (ii), rule {rule_name}, n_short {n_short}). "
         f"{C['reps']} replicates per setting; a cell is judged if eligible in at least {int(np.ceil(C['reps'] / 2))}. P_err = median recovered P minus truth; "
         "excess_E4 = real P_E4 minus c R_cell.\n",
         "### Reading per setting\n",
         "(a) too high at 0.1-0.2 and 0.2-0.5 mm/h: P_err > 0 and at least half of excess_E4; (b) flattening at 1-2 mm/h: P_err < 0 and at least half of the "
         "real shortfall. Both bands.\n",
         md_table(rd),
         "\nPer m (either end): " + "; ".join(f"x{m:g}: {v}" for m, v in per_m.items()) + "\n",
         "### Recovered P per class (classes 0.1-5 mm/h)\n",
         md_table(fmt_sum(s)),
         f"\n(`{rel(P.PS_FAKE_SUMMARY)}`, every replicate: `{rel(P.PS_FAKE)}`)\n",
         "## 2. Antenna size\n",
         "Diameter from the release `sublinks` table (cml_metadata); the link diameter is the mean of its two ends. Spearman interval: "
         f"{C['corr_boot']} bootstrap draws over links.\n",
         md_table(corr.round(3)),
         f"\n### The E4 test on the links of one diameter (E4 selection unchanged; E4 reproduced to {repro:.1e} dB/km)\n",
         md_table(same[["band", "class", "D_mode_m", "links_of_mode", "link_events", "links_short", "links_long", "events", "eligible", "R_cell", "s", "s_lo", "s_hi",
                        "P_line", "excess", "excess_E4"]].round(4)),
         "\n### The E4 line with the diameter as a second term: (A - c) = I + s L + g (D - D_med)\n",
         md_table(cov[["band", "class", "D_med_m", "link_events", "s", "s_lo", "s_hi", "g_db_per_m", "g_db_per_m_lo", "g_db_per_m_hi", "P_E4", "excess", "excess_E4"]].round(4)),
         "\n### Reading per band\n",
         "(a) |Spearman| >= 0.3 with its interval excluding 0; (b) the low-end excess (0.1-0.2, 0.2-0.5 mm/h) of the same-diameter subset (or, if it has no "
         "eligible low cell, of the covariate line) is below half the E4 excess.\n",
         md_table(ar.round(3)),
         f"\nFigure: `{rel(P.PS_FIGURE.with_suffix('.png'))}` (.pdf next to it). Tables: `{rel(P.PS_CORR)}`, `{rel(P.PS_SAME_D)}`, `{rel(P.PS_COVARIATE)}`.\n"]
    save("\n".join(a) + "\n", P.PS_REPORT)
    log(f"report: {rel(P.PS_REPORT)}")
    log(f"binning: {bin_txt}")
    log(f"antenna: {ant_txt}")
    log(f"=== path-law shape check ended ({(time.time() - T0) / 60:.1f} min) ===")


if __name__ == "__main__":
    main()
