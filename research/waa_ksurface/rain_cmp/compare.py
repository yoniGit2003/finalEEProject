"""Rain comparison, Steps 2-3: every frozen model inverted to rain on VAL and TEST, against the City gauges.

    python -m research.waa_ksurface.rain_cmp.compare --real     check the frozen hashes, read VAL and TEST ONCE, retrieve, save,
                                                                then every metric, the tables, the figures and the report
    python -m research.waa_ksurface.rain_cmp.compare --report   the metrics, figures and report from the saved retrievals (no data read)

Rules: docs/waa_ksurface/decisions.md, "Rain comparison on OpenMRG" (committed ce9eff8 before any VAL / TEST data was loaded).
NOT a blind test (see the disclosure in the report). Nothing is refitted: models.py reads the frozen files only.
"""
import pickle
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from research.common.plotting import INK, INK2, style_axes
from research.common.report import md_table, rel
from research.common.save import save
from research.waa_ksurface import b_val as B, data
from research.waa_ksurface.rain_cmp import models as M, paths as P
from research.wet_antenna import paths as WAP, system_id as sid
from research.wet_antenna.system_id import PADM

SEED, DRAWS, Q = 4700, 1000, (5, 95)
WIN_BINS = 12                    # M1: 60 min after the gauge rain ends
WET_MMH = 0.1                    # M1: a bin with retrieved R above this counts as false rain
MIN_TOTAL_MM = 1.0               # M2: link-events with at least this gauge total
CLASSES = [("0.1-1", 0.1, 1.0), ("1-5", 1.0, 5.0), ("> 5", 5.0, np.inf)]    # M3, by the GAUGE
DRY_MIN = 120                    # M4: gauge 0 for this long before and after
SPLITS = ("val", "test")
SERIES = M.MODELS + ["radar (raw, context)"]
P1 = "Part 1 equation"
P1_LABEL = "Part 1 equation (retrieves at most 40 mm/h)"     # rule change after Step 1: next to every Part 1 number


def lab(s):
    return P1_LABEL if s == P1 else s


def labelled(t):
    """A table with every Part 1 name carrying its ceiling."""
    return t.apply(lambda c: c.map(lambda v: v.replace(P1, P1_LABEL) if isinstance(v, str) and P1_LABEL not in v else v))
RADAR = SERIES[-1]

DISCLOSURE = ("**Disclosure.** VAL has been read by this branch (Block B, twice: Deviation 16) and TEST twice (Part 1's S8, then this "
              "branch's final TEST read). This comparison reads both again, after the attenuation verdicts are known. **It is therefore "
              "not a blind test.** It is protected only by: frozen models, no refitting, and the rules written and committed before any "
              "VAL or TEST data was loaded (commit ce9eff8, \"rain_cmp: rules frozen\").")


def log(s):
    print(f"{time.strftime('%H:%M:%S')} {s}", flush=True)


# =================================================================================================== data and retrieval
def load(split):
    """The link-events of one set: Part 1 builder as Block B (VAL) / t_test known links (TEST); 28 / 38 GHz; TRAIN links with a
    stored a_link; a City gauge within 1 km. The radar is NOT divided by g_e (the inversion does not use it; raw = context)."""
    if split == "train":                                       # the dry run only (not a result): the TRAIN gauge link-events
        from research.waa_ksurface.rain_cmp.fake_check import train_gauge_set
        D, le = train_gauge_set()
        return D, le, len(le)
    d = data.open_release()
    cfg = {**data.DATA, "bands_ghz": sid.merged_bands(d, data.DATA)[0], "max_length_km": data.S3["data"]["max_length_km_all"]}
    if split == "val":
        D, le, _ = sid.build_dataset(d, cfg, event_split="val")
    else:
        D, le, _ = sid.build_dataset(d, cfg, event_split="test", link_split="train", baselines=pd.read_csv(WAP.S8_BASELINES))
    le = le.reset_index(drop=True)
    built = len(le)
    keep = le.band_name.isin(data.BRANCH_BANDS).to_numpy() & B.predictable(le) & (le.gauge_id != "").to_numpy()
    return sid.subset(D, keep), le[keep].reset_index(drop=True), built


def gauge_minutes(D):
    """The gauge rate per minute of every window (NaN kept)."""
    n = D["le_n"]
    G = np.full((len(n), int(n.max())), np.nan)
    for e, (o, k) in enumerate(zip(D["le_roff"], n)):
        G[e, :k] = D["rain_gauge"][o + PADM:o + PADM + k]
    return G


def m4_bins(D):
    """M4: bins whose gauge is 0 in every minute from 2 h before to 2 h after (valid, inside the stored record +- PADM)."""
    out = []
    for o, k in zip(D["le_roff"], D["le_n"]):
        g = D["rain_gauge"][o:o + k + 2 * PADM]
        z = np.isfinite(g) & (g == 0)
        cz = np.r_[0, np.cumsum(z)]
        for j in range(k // 5):
            a, b = PADM + 5 * j - DRY_MIN, PADM + 5 * j + 5 + DRY_MIN
            out.append(a >= 0 and b <= len(g) and cz[b] - cz[a] == b - a)
    return np.array(out, bool)


def retrieve_set(split):
    t0 = time.time()
    D, le, built = load(split)
    log(f"{split.upper()} read: {built} link-events built, {len(le)} kept ({le.cml_id.nunique()} links, {le.event_id.nunique()} events) "
        f"({(time.time() - t0) / 60:.1f} min)")
    y, n1, nfill = M.measured_minutes(D)
    mods = M.build(le)
    n = D["le_n"]
    G = gauge_minutes(D)
    R5, clip = {}, {}
    for name, m in mods.items():
        R_in, _ = M.invert(m, y, M.R_HI[name])
        Rm = M.unlag(R_in, m.lag, n)
        R5[name] = M.to5(Rm, n, 3)
        clip[name] = int(((G > M.R_HI[name]) & np.isfinite(Rm)).sum())     # the fixed counter: TRUE (gauge) rain above R_hi
        log(f"   {split.upper()} {name}: retrieved; clipped minutes {clip[name]} ({(time.time() - t0) / 60:.1f} min)")
    r = {"split": split, "le": le, "n5": n // 5, "R5": R5, "clipped": clip, "g5": M.to5(gauge_minutes(D), n, 5),
         "radar5": np.asarray(D["r5"], float), "m4": m4_bins(D), "over40": np.nanmax(np.where(np.isfinite(G), G, -1.0), axis=1) > 40.0, "minutes_1min": n1, "minutes_from_5min": nfill,
         "minutes_total": int(n.sum()), "built": built}
    save_pickle(r, split)
    return r


def save_pickle(r, split):
    f = P.CMP_RETRIEVALS.with_name(P.CMP_RETRIEVALS.name.format(split=split))
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(r))


def load_pickle(split):
    return pickle.loads(P.CMP_RETRIEVALS.with_name(P.CMP_RETRIEVALS.name.format(split=split)).read_bytes())


# =================================================================================================== metrics
def draws(E):
    rng = np.random.default_rng(SEED)
    return np.array([np.bincount(rng.integers(0, E, E), minlength=E) for _ in range(DRAWS)], float)


def ratio_draws(mult, ev, num, den=None):
    """Per draw: sum(num) / sum(den) over the items (den = 1 per item by default), items weighted by their event's count."""
    E = mult.shape[1]
    sn = mult @ np.bincount(ev, weights=num, minlength=E)
    sd = mult @ np.bincount(ev, weights=np.ones(len(num)) if den is None else den, minlength=E)
    return sn / np.where(sd > 0, sd, np.nan)


def median_draws(mult, ev, v):
    return np.array([np.median(np.repeat(v, w[ev].astype(int))) if w[ev].sum() else np.nan for w in mult])


def reading(diff, name):
    """diff = per draw (X - ours) of a lower-is-better metric."""
    lo, hi = np.nanpercentile(diff, Q)
    return lo, hi, ("ours better than " + name if lo > 0 else (name + " better than ours" if hi < 0 else "tie"))


def fmt_ci(v, d, nd=3):
    lo, hi = np.nanpercentile(d, Q)
    return f"{v:.{nd}f} [{lo:.{nd}f}, {hi:.{nd}f}]"


def metrics(r, exclude=None):
    """Every metric of one set. exclude = link-events left out (the information line: any gauge minute above 40 mm/h)."""
    le, n5 = r["le"], r["n5"]
    bin_le = np.repeat(np.arange(len(le)), n5)
    boff = np.r_[0, np.cumsum(n5)[:-1]]
    ev_code, ev_names = pd.factorize(le.event_id)
    ev_bin = ev_code[bin_le]
    mult = draws(len(ev_names))
    g = r["g5"]
    vals = {**r["R5"], RADAR: r["radar5"]}
    scored = np.isfinite(g) & np.logical_and.reduce([np.isfinite(r["R5"][m]) for m in M.MODELS])
    if exclude is not None:
        scored &= ~np.asarray(exclude, bool)[bin_le]
    rad_ok = np.isfinite(r["radar5"])
    out = {"E": len(ev_names), "scored": int(scored.sum())}

    # ---- M1: post-rain windows
    wins = []
    for e, (o, k) in enumerate(zip(boff, n5)):
        for j in range(k - WIN_BINS):
            b = o + j
            w = slice(b + 1, b + 1 + WIN_BINS)
            if scored[b] and g[b] > 0 and scored[w].all() and (g[w] == 0).all():
                wins.append(b + 1)
    wins = np.array(wins, int)
    idx = wins[:, None] + np.arange(WIN_BINS)[None, :] if len(wins) else np.zeros((0, WIN_BINS), int)
    ev_w = ev_bin[wins] if len(wins) else np.zeros(0, int)
    m1, d1 = [], {}
    for s in SERIES:
        v = vals[s][idx]
        ok = np.isfinite(v).all(axis=1) if s == RADAR else np.ones(len(wins), bool)
        tot = np.nansum(v, axis=1) * 5 / 60
        wet = (v > WET_MMH).sum(axis=1).astype(float)
        dt, ds = ratio_draws(mult, ev_w[ok], tot[ok]), ratio_draws(mult, ev_w[ok], wet[ok], np.full(ok.sum(), float(WIN_BINS)))
        d1[s] = (dt, ds)
        m1.append({"model": s, "windows": int(ok.sum()), "events": int(len(np.unique(ev_w[ok]))),
                   "false rain per window (mm) [90 %]": fmt_ci(tot[ok].mean() if ok.any() else np.nan, dt),
                   "share of bins > 0.1 mm/h [90 %]": fmt_ci(wet[ok].sum() / (WIN_BINS * ok.sum()) if ok.any() else np.nan, ds),
                   "_tot": tot[ok].mean() if ok.any() else np.nan, "_lo": np.nanpercentile(dt, Q[0]), "_hi": np.nanpercentile(dt, Q[1])})
    for row in m1:
        s = row["model"]
        if s in ("ours", RADAR):
            row["reading (mm)"] = row["reading (share)"] = "-" if s == "ours" else "context, no reading"
            continue
        row["reading (mm)"] = reading(d1[s][0] - d1["ours"][0], s)[2]
        row["reading (share)"] = reading(d1[s][1] - d1["ours"][1], s)[2]
    out["m1"] = pd.DataFrame(m1)
    out["windows"] = len(wins)

    # ---- M2: event totals per link-event
    gt = np.bincount(bin_le, weights=np.where(scored, g, 0.0), minlength=len(le)) * 5 / 60
    big = gt >= MIN_TOTAL_MM
    m2, d2 = [], {}
    for s in SERIES:
        ok_bin = scored & (rad_ok if s == RADAR else True)
        st = np.bincount(bin_le, weights=np.where(ok_bin, np.nan_to_num(vals[s]), 0.0), minlength=len(le)) * 5 / 60
        gs = np.bincount(bin_le, weights=np.where(ok_bin, g, 0.0), minlength=len(le)) * 5 / 60
        sel = big & (gs > 0)
        rb = st[sel] / gs[sel] - 1
        ev = ev_code[sel]
        dp = ratio_draws(mult, ev, st[sel], gs[sel]) - 1
        dm = median_draws(mult, ev, np.abs(rb))
        d2[s] = dm
        m2.append({"model": s, "link-events": int(sel.sum()), "pooled relative bias [90 %]": fmt_ci(st[sel].sum() / gs[sel].sum() - 1, dp),
                   "median |relative bias| [90 %]": fmt_ci(float(np.median(np.abs(rb))) if len(rb) else np.nan, dm)})
    for row in m2:
        s = row["model"]
        row["reading (median |bias|)"] = "-" if s == "ours" else ("context, no reading" if s == RADAR else reading(d2[s] - d2["ours"], s)[2])
    out["m2"] = pd.DataFrame(m2)

    # ---- M3: RMSE by gauge class
    m3 = []
    for cn, lo, hi in CLASSES:
        inc = scored & (g >= lo) & (g < hi)
        d3 = {}
        rows = []
        for s in SERIES:
            sel = inc & (rad_ok if s == RADAR else True)
            e2 = (vals[s][sel] - g[sel]) ** 2
            d3[s] = np.sqrt(ratio_draws(mult, ev_bin[sel], e2))
            rows.append({"gauge class (mm/h)": cn, "model": s, "bins": int(sel.sum()), "events": int(len(np.unique(ev_bin[sel]))),
                         "RMSE (mm/h) [90 %]": fmt_ci(float(np.sqrt(e2.mean())) if len(e2) else np.nan, d3[s], 2)})
        for row in rows:
            s = row["model"]
            if row["bins"] == 0:                                # e.g. 0.1-1 mm/h: one gauge step (0.1 mm) in 5 min is already 1.2 mm/h
                row["reading"] = "n/a (no bins)"
            else:
                row["reading"] = "-" if s == "ours" else ("context, no reading" if s == RADAR else reading(d3[s] - d3["ours"], s)[2])
        m3 += rows
    out["m3"] = pd.DataFrame(m3)

    # ---- M4 (information)
    sel4 = scored & r["m4"]
    m4 = []
    for s in SERIES:
        sel = sel4 & (rad_ok if s == RADAR else True)
        v = vals[s][sel] * 5 / 60
        m4.append({"model": s, "dry bins": int(sel.sum()), "link-events": int(len(np.unique(bin_le[sel]))),
                   "retrieved total (mm)": float(v.sum()), "mean per bin (mm) [90 %]": fmt_ci(float(v.mean()) if len(v) else np.nan,
                                                                                           ratio_draws(mult, ev_bin[sel], v), 4)})
    out["m4"] = pd.DataFrame(m4)
    out["m2_n"] = int(big.sum())
    return out


# =================================================================================================== figures
def fig_m1(res):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True, sharey=True)
    ylab = SERIES[::-1]
    for ax, split in zip(axes, SPLITS):
        t = res[split]["m1"].set_index("model")
        for i, s in enumerate(ylab):
            row = t.loc[s]
            mk, fc = ("o", INK) if s == "ours" else (("D", "white") if s == RADAR else ("s", INK2))
            ax.errorbar(row._tot, i, xerr=[[row._tot - row._lo], [row._hi - row._tot]], fmt=mk, mfc=fc, mec=INK, ecolor=INK2, ms=8, capsize=3, lw=1.5)
            ax.annotate(f"{row._tot:.3f}", (row._hi, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8, color=INK)
        ax.set_yticks(range(len(ylab)), [lab(s) for s in ylab])
        ax.set_title(f"{split.upper()} ({res[split]['windows']} windows, {res[split]['E']} events)", fontsize=10)
        style_axes(ax)
    fig.supxlabel("false rain in the 60 min after the gauge rain ends (mm per window)", fontsize=10)
    fig.suptitle("M1: retrieved rain after the rain has stopped (mean, 90 % event-bootstrap interval; open diamond = raw radar, context)", fontsize=10)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        save(fig, P.CMP_FIG_M1.with_suffix("." + ext), dpi=130)
    plt.close(fig)


def fig_example(r):
    """The TEST link-event with L < 1 km with the largest gauge total (scored bins)."""
    le, n5 = r["le"], r["n5"]
    boff = np.r_[0, np.cumsum(n5)[:-1]]
    g = r["g5"]
    scored = np.isfinite(g) & np.logical_and.reduce([np.isfinite(r["R5"][m]) for m in M.MODELS])
    tot = np.array([np.where(scored[o:o + k], g[o:o + k], 0).sum() * 5 / 60 for o, k in zip(boff, n5)])
    tot[le.L_km.to_numpy() >= 1.0] = -1
    e = int(np.argmax(tot))
    o, k = boff[e], n5[e]
    t = pd.date_range(le.window_start[e], periods=k, freq="5min")
    fig, axes = plt.subplots(len(M.MODELS) + 1, 1, figsize=(10, 12), sharex=True, sharey=True)
    axes[0].step(t, g[o:o + k], where="post", color=INK, lw=2, label="gauge")
    axes[0].step(t, r["radar5"][o:o + k], where="post", color=INK2, lw=1.5, ls="--", label="raw radar")
    axes[0].legend(loc="upper right", fontsize=8, frameon=False)
    axes[0].text(0.01, 0.85, "gauge and raw radar", transform=axes[0].transAxes, fontsize=9)
    for ax, s in zip(axes[1:], M.MODELS):
        ax.step(t, g[o:o + k], where="post", color="#b0b0b0", lw=2, label="gauge")
        ax.step(t, r["R5"][s][o:o + k], where="post", color=INK, lw=1.5, label=f"{s}, retrieved")
        ax.text(0.01, 0.85, f"{lab(s)} (retrieved, black; gauge, grey)", transform=ax.transAxes, fontsize=9)
    for ax in axes:
        ax.set_ylabel("mm/h", fontsize=8)
        style_axes(ax)
    axes[0].set_title(f"TEST example: link {le.cml_id[e]}, {le.band_name[e]}, L = {le.L_km[e]:.2f} km, event {le.event_id[e]}, "
                      f"gauge {le.gauge_id[e]} ({le.gauge_distance_m[e]:.0f} m), gauge total {tot[e]:.1f} mm", fontsize=9)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        save(fig, P.CMP_FIG_EX.with_suffix("." + ext), dpi=110)
    plt.close(fig)
    return {"cml_id": int(le.cml_id[e]), "event_id": le.event_id[e], "L_km": float(le.L_km[e]), "gauge_mm": float(tot[e])}


# =================================================================================================== report
def report(rs, secs=None):
    res = {s: metrics(rs[s]) for s in SPLITS}
    dat, clip = [], []
    for s in SPLITS:
        r, q = rs[s], res[s]
        le = r["le"]
        dat.append({"set": s.upper(), "link-events built (all bands, all links)": r["built"], "links": le.cml_id.nunique(),
                    "link-events": len(le), "events": le.event_id.nunique(), "28 / 38 GHz": f"{(le.band_name == '28 GHz').sum()} / {(le.band_name == '38 GHz').sum()}",
                    "scored 5 min bins": q["scored"], "M1 windows": q["windows"], "M2 link-events (gauge >= 1 mm)": q["m2_n"],
                    "minutes: 1 min A - c / from the 5 min bin / total": f"{r['minutes_1min']} / {r['minutes_from_5min']} / {r['minutes_total']}"})
        clip += [{"set": s.upper(), "model": m, "minutes with gauge rain above R_hi": v, "R_hi (mm/h)": M.R_HI[m]} for m, v in r["clipped"].items()]
    dat, clip = pd.DataFrame(dat), labelled(pd.DataFrame(clip))
    save(dat, P.CMP_DATA, index=False)
    save(clip, P.CMP_CLIP, index=False)
    hide = lambda t: labelled(t[[c for c in t.columns if not c.startswith("_")]])       # noqa: E731
    for key, f in (("m1", P.CMP_M1), ("m2", P.CMP_M2), ("m3", P.CMP_M3), ("m4", P.CMP_M4)):
        save(hide(pd.concat([res[s][key].assign(set=s.upper()) for s in SPLITS], ignore_index=True)), f, index=False)
    # the INFORMATION line of the rule change after Step 1: M2 and M3 without the link-events with any gauge minute above 40 mm/h
    info, n_out = {}, {}
    for s in SPLITS:
        q = metrics(rs[s], exclude=rs[s]["over40"])
        info[s] = (q["m2"], q["m3"])
        n_out[s] = int(rs[s]["over40"].sum())
    t2 = pd.concat([info[s][0].assign(set=s.upper()) for s in SPLITS], ignore_index=True)
    t3 = pd.concat([info[s][1].assign(set=s.upper()) for s in SPLITS], ignore_index=True)
    t2 = t2[[c for c in t2.columns if not c.startswith("reading")]]
    t3 = t3[[c for c in t3.columns if not c.startswith("reading")]]
    save(hide(t2), P.CMP_INFO_M2, index=False)
    save(hide(t3), P.CMP_INFO_M3, index=False)
    fig_m1(res)
    ex = fig_example(rs["test"])
    L = ["# Rain comparison: every frozen model inverted to rain, against the City gauges\n", DISCLOSURE + "\n",
         "Written by `research/waa_ksurface/rain_cmp/compare.py` under the rules of `docs/waa_ksurface/decisions.md` (\"Rain comparison on "
         "OpenMRG\"). Nothing refitted; the frozen hashes of `t_test_freeze.json` were checked before the data was read. Inversion: per minute, "
         "the smallest R in [0, R_hi] whose forward step reaches the measured 1 min A - c (the 5 min value where a minute is missing), W carried "
         "as in the forward model. Reference: the nearest City gauge within 1 km of the path, 1 min summed to 5 min. Paired event bootstrap, "
         f"{DRAWS} draws, seed {SEED}, 90 % = 5-95 %. Readings: lower is better; \"tie\" unless the interval of (X - ours) excludes zero."
         + (f" Run time {secs / 60:.1f} min." if secs else "") + "\n",
         "## Data\n", md_table(dat), "", md_table(clip), ""]
    for s in SPLITS:
        L += [f"## {s.upper()}\n", "### M1 false rain after rain (the main metric)\n", md_table(hide(res[s]["m1"])), "",
              "### M2 event totals\n", md_table(hide(res[s]["m2"])), "", "### M3 rain rate by gauge class\n", md_table(hide(res[s]["m3"])), "",
              "### M4 dry periods (information only)\n", md_table(hide(res[s]["m4"])), ""]
    L += ["## INFORMATION (no reading, no claim): M2 and M3 without the link-events with any gauge minute above 40 mm/h\n",
          "Rule change after Step 1, item 3. Left out: " + ", ".join(f"{s.upper()} {n_out[s]} link-events" for s in SPLITS)
          + ". Same bootstrap draws. The readings come only from the main metrics above.\n",
          md_table(hide(t2)), "", md_table(hide(t3)), ""]
    L += [f"## Figures\n", f"- `{rel(P.CMP_FIG_M1.with_suffix('.png'))}`: M1 per model, VAL and TEST.",
          f"- `{rel(P.CMP_FIG_EX.with_suffix('.png'))}`: TEST example, link {ex['cml_id']}, event {ex['event_id']}, L = {ex['L_km']:.2f} km, "
          f"gauge total {ex['gauge_mm']:.1f} mm (the L < 1 km TEST link-event with the largest gauge total).", ""]
    save("\n".join(L), P.CMP_REPORT)
    log(f"report: {rel(P.CMP_REPORT)}")
    return res, ex


def main():
    if "--report" in sys.argv:
        report({s: load_pickle(s) for s in SPLITS})
        return 0
    if "--dryrun-train" in sys.argv:                           # the whole path on TRAIN, written to the scratch cache; not a result
        out = P.CACHE / "dryrun"
        for k in [k for k in vars(P) if k.startswith("CMP_")]:
            setattr(P, k, out / getattr(P, k).name)
        r = retrieve_set("train")
        report({"val": r, "test": r})
        log(f"=== dry run on TRAIN written to {out} (both panels = TRAIN; not a result) ===")
        return 0
    if "--real" not in sys.argv:
        print(__doc__)
        return 2
    t0 = time.time()
    if any(P.CMP_RETRIEVALS.with_name(P.CMP_RETRIEVALS.name.format(split=s)).exists() for s in SPLITS):
        log("=== the retrievals exist: VAL / TEST not read again (use --report) ===")
        return 2
    bad = B.check_freeze(P.T_FREEZE)
    if bad:
        log("=== STOP: a frozen file changed: " + "; ".join(bad) + " ===")
        return 1
    log("=== every hash of t_test_freeze.json checked: unchanged ===")
    rs = {s: retrieve_set(s) for s in SPLITS}                  # ===== VAL and TEST are read here, once each; saved at once =====
    log(f"=== every retrieval saved ({(time.time() - t0) / 60:.1f} min) ===")
    report(rs, time.time() - t0)
    log(f"=== rain comparison ended {time.strftime('%Y-%m-%d %H:%M:%S')} ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
