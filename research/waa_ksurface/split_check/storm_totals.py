"""Split check, Step 1 (Q-a): storm totals, no model fit (decisions.md, "Split check", committed before this code was run).

    python -m research.waa_ksurface.split_check.storm_totals             code check, fake gate (1a); if it passes 1b, 1c, 1d
    python -m research.waa_ksurface.split_check.storm_totals --check     the code check only (synthetic data, no real data)

Per link-event over its scored 5 min bins: S_A = sum (A - c) 5/60, S_ITU = sum a R^b 5/60, S_sqrt = sum sqrt(R) 5/60,
T = hours. Per band, a Huber regression with one intercept per event:
    S_A = I_e + u T + w1 S_sqrt + w2 S_ITU + gamma L S_ITU
gamma = the path loss relative to ITU-R P.838 at storm-total scale (only the part that grows with L). TRAIN only.
"""
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import b_val as B, data, fake6, fakeworld as fw, ksurf
from research.waa_ksurface import paths as WP
from research.waa_ksurface.p_heavy import common as PH
from research.waa_ksurface.split_check import common as C, paths as P
from research.wet_antenna.system_id import PADM, subset

FAKE_SEED = 9800
FAKE_REPS = 10
SIGMA_C = (0.18, 0.26)
EXTRA_SD = 0.7
GATE = (0.85, 1.15)
READ_AT = 0.8
N6 = fake6.A6["noise"]
T3 = data.branch_config()["t3"]
log = C.log


# =================================================================================================== code check
def synthetic_setting(nbins, scored, L, a, b, event):
    """A minimal setting of the keys totals() reads, for link-events with the given bins per link-event."""
    nle = len(nbins)
    return {"scored": np.asarray(scored, bool), "bin_le": np.repeat(np.arange(nle), nbins), "le": pd.DataFrame({"cml_id": np.arange(nle)}),
            "a": np.asarray(a, float), "b": np.asarray(b, float), "L": np.asarray(L, float), "ev_le": np.asarray(event),
            "band_name": np.full(nle, "28 GHz", object)}


def unit_totals():
    """totals() on one hand-computed link-event: 3 bins (the last not scored), A - c = 1.2, 0.6, 3.0 dB, R = 4, 0, 9 mm/h,
    a = 0.2, b = 0.5. By hand: S_A = (1.2 + 0.6) / 12 = 0.15; S_ITU = 0.2 (2 + 0) / 12; S_sqrt = 2 / 12; T = 2 / 12."""
    st = synthetic_setting([3], [True, True, False], [1.0], [0.2], [0.5], [0])
    t = C.totals(st, np.array([1.2, 0.6, 3.0]), np.array([4.0, 0.0, 9.0]))
    want = {"S_A": 0.15, "S_ITU": 0.4 / 12, "S_sqrt": 2 / 12, "T": 2 / 12}
    return {k: abs(float(t[k].iloc[0]) - v) for k, v in want.items()}


def code_check():
    """(1) totals() on one hand-computed link-event; (2) the regression on synthetic 5 min series routed through totals():
    the sums obey the equation exactly with gamma = 0.73 (then noise 0.01 and 5 % gross outlier link-events)."""
    rows = []
    for k, dev in unit_totals().items():
        rows.append({"case": f"unit test of totals(): {k}", "gamma_true": np.nan, "gamma": np.nan, "tolerance": 1e-12, "error": dev})
    rng = np.random.default_rng(1)
    n, E = 1400, 14
    nb = rng.integers(20, 80, n)
    nbin = int(nb.sum())
    bl = np.repeat(np.arange(n), nb)
    scored = rng.random(nbin) < 0.9
    L, a, b, ev = rng.uniform(0.2, 10, n), rng.uniform(0.1, 0.3, n), rng.uniform(0.7, 1.0, n), rng.integers(0, E, n)
    R = np.where(rng.random(nbin) < 0.3, 0.0, rng.gamma(1.0, 3.0, nbin))
    st = synthetic_setting(nb, scored, L, a, b, ev)
    ns = np.bincount(bl[scored], minlength=n).astype(float)
    I = rng.normal(0, 1, E)
    H = C.H

    def series(extra_le):
        """y5 per bin with sum over the scored bins x 5/60 = I_e + u T + w1 S_sqrt + w2 S_ITU + 0.73 L S_ITU + extra_le."""
        per = (I[ev] + extra_le)[bl] / (ns[bl] * H)
        y = per + 0.05 + 0.3 * np.sqrt(R) + 0.4 * a[bl] * R ** b[bl] + 0.73 * L[bl] * a[bl] * R ** b[bl]
        return np.where(scored, y, 99.0)                        # a not-scored bin carries a value that must not count
    bad = rng.random(n) < 0.05
    for case, extra, tol in (("regression through totals(): exact", np.zeros(n), 1e-6),
                             ("regression through totals(): noise 0.01 + 5 % gross outliers", rng.normal(0, 0.01, n) + bad * rng.uniform(20, 60, n), 1e-2)):
        g = C.gamma_fit(C.totals(st, series(extra), R))
        rows.append({"case": case, "gamma_true": 0.73, "gamma": g["gamma (L S_ITU)"], "tolerance": tol, "error": abs(g["gamma (L S_ITU)"] - 0.73)})
    r = pd.DataFrame(rows)
    r["pass"] = r.error <= r.tolerance
    save(r, P.ST_CODECHECK, index=False)
    for x in r.itertuples():
        log(f"   code check ({x.case}): error {x.error:.2e}, tolerance {x.tolerance:g}: {'pass' if x[-1] else 'FAIL'}")
    return bool(r["pass"].all())


# =================================================================================================== 1a: the fake gate
def radar_with(D, le, n_cells, sigma_c, rng):
    """fake6.radar_seen with sigma_c as an argument: the true 5 min rain x the slow T1 error (held over 5 min, padded)."""
    err = fw.rain_error_slow(le, n_cells, sigma_c, T3["slow_error"], rng)
    base = np.asarray(D["rain"], float)
    out = np.empty(len(base))
    for o, n, b in zip(D["le_roff"], D["le_n"], D["le_boff5"]):
        e = err[b:b + n // 5]
        e = np.r_[np.full(PADM // 5, e[0]), e, np.full(PADM // 5, e[-1])]
        out[o:o + n + 2 * PADM] = base[o:o + n + 2 * PADM] * np.repeat(np.exp(e), 5)
    return out


def fake_truth(st, rep):
    """The p_heavy fake world with P_true = 1.0 x ITU: the fake A - c per 5 min (c = 0)."""
    D, le = st["D"], st["le"]
    rng = np.random.default_rng(FAKE_SEED + rep)
    r1_pad = fake6.rain_per_minute(D, rng)
    r1 = r1_pad[PH.window_idx(D)]
    rep1 = st["rep"]
    shift = rng.normal(0, N6["link_sd_db"], D["nl"])[D["le_link"]][rep1]
    W1, _ = PH.frozen_W(st, r1_pad, f_add=shift)
    p_true = st["a"][rep1] * np.power(np.maximum(r1, 0.0), st["b"][rep1])
    y = W1 + st["L"][rep1] * p_true + rng.normal(0, N6["offset_sd_db"], len(le))[rep1] + N6["white_1min_sd_db"] * rng.standard_normal(len(W1))
    q = N6["quant_step_db"]
    phase = rng.uniform(0, q, len(le))[rep1]
    y = q * np.round((y + phase) / q) - phase
    return y.reshape(-1, 5).mean(axis=1)


def fake_gate(st, n_cells):
    rows = []
    idx = PH.window_idx(st["D"])
    for rep in range(FAKE_REPS):
        y5 = fake_truth(st, rep)
        for sc in SIGMA_C:
            radar = radar_with(st["D"], st["le"], n_cells, sc, np.random.default_rng([FAKE_SEED + rep, 1]))
            R5 = np.nan_to_num(radar[idx]).reshape(-1, 5).mean(axis=1)
            extra = np.random.default_rng([FAKE_SEED + rep, 2]).normal(0, EXTRA_SD, len(R5)) - 0.5 * EXTRA_SD ** 2
            for variant, R in (("T1", R5), (f"T1 + per-bin sd {EXTRA_SD}", R5 * np.exp(extra))):
                t = C.totals(st, y5, R)
                for band in C.BANDS:
                    for lset, m in (("all links", np.ones(len(t), bool)), (">= 3 km", t.L.to_numpy() >= 3.0)):
                        sub = t[(t.band == band).to_numpy() & m]
                        g = C.gamma_fit(sub)
                        rows.append({"rep": rep, "sigma_c": sc, "variant": variant, "band": band, "links": lset, "gamma": g["gamma (L S_ITU)"],
                                     "converged": g["converged"], "link_events": g["link_events"], "n_links": int(sub[sub.nbins > 0].cml_id.nunique())})
        log(f"   1a replicate {rep + 1} / {FAKE_REPS}: " + ", ".join(f"{r['band']} s{r['sigma_c']} {r['gamma']:.3f}" for r in rows[-16:]
                                                                    if r["variant"] == "T1" and r["links"] == "all links"))
    runs = pd.DataFrame(rows)
    save(runs, P.ST_FAKE_RUNS, index=False)
    s = runs.groupby(["variant", "links", "band", "sigma_c"], sort=False).gamma.agg(
        median="median", p5=lambda x: np.percentile(x, 5), p95=lambda x: np.percentile(x, 95), reps="size").reset_index()
    s = s.merge(runs.groupby(["variant", "links", "band", "sigma_c"], sort=False).agg(n_links=("n_links", "max"), link_events=("link_events", "max")).reset_index())
    s["gating"] = (s.variant == "T1") & (s.links == "all links")
    s["within_0.85_1.15"] = s["median"].between(*GATE)
    save(s, P.ST_FAKE_GATE, index=False)
    ok = bool(s[s.gating]["within_0.85_1.15"].all())
    # addition 3: a subset is usable in 1b only if its T1 fake median is inside 0.85-1.15 at both sigma_c ends
    t1 = s[s.variant == "T1"]
    s["usable_in_1b"] = s.apply(lambda r: bool(t1[(t1.links == r.links) & (t1.band == r.band)]["within_0.85_1.15"].all()), axis=1)
    save(s, P.ST_FAKE_GATE, index=False)
    return ok, s


# =================================================================================================== 1b-1d: the data
def boot(t, mult, y=None):
    """Point fit and the 1000 bootstrap fits of one regression: (point dict, draws array (DRAWS x 4))."""
    pt = C.gamma_fit(t, y)
    fits = [C.gamma_fit(t, y, w) for w in mult]
    pt["draws_not_converged"] = int(sum(not f["converged"] for f in fits))
    return pt, np.array([[f[c] for c in C.COEFS] for f in fits])


def reading_path(lo, hi):
    return "path is ITU-size" if lo > READ_AT else ("path is small" if hi < READ_AT else "undecided")


def real(st, mult, gate):
    D, le = st["D"], st["le"]
    t_data = C.totals(st, st["target"], st["R5"])
    prob = ksurf.prepare(D, st["band"], st["curves"], D["rain"], 0)
    m, x = B.ours_model(prob)
    pred_ours = m.simulate(x)[1]
    S_ours = C.totals(st, pred_ours, st["R5"]).S_A.to_numpy()
    p1_ok = WP.P1_EQUATION.exists()
    if p1_ok:
        keep = B.predictable(le)
        pred_p1 = np.full(len(pred_ours), np.nan)
        pred_p1[keep[st["bin_le"]]] = B.part1_predict(subset(D, keep), le[keep].reset_index(drop=True))
        S_p1 = C.totals(st, np.where(np.isfinite(pred_p1), pred_p1, 0.0), st["R5"]).S_A.to_numpy()
        log(f"   Part 1 equation: file present; {int(keep.sum())} of {len(le)} link-events have a stored a_link")
    else:
        keep = np.zeros(len(le), bool)
        log("   Part 1 equation: file NOT present; 1c for Part 1 not run")
    # 1d: the gauge totals (1 min gauge rate in S_ITU, S_sqrt)
    g1 = np.maximum(np.nan_to_num(st["g1"]), 0.0)
    a1, b1 = st["a"][st["rep"]], st["b"][st["rep"]]
    itu_g = (a1 * g1 ** b1).reshape(-1, 5).sum(axis=1) / 60.0
    sq_g = np.sqrt(g1).reshape(-1, 5).sum(axis=1) / 60.0
    t_g = C.totals(st, st["target"], st["R5"], bins=st["g5_ok"], itu_1min=itu_g, sqrt_1min=sq_g)
    rows, coefs = [], []
    Lle = t_data.L.to_numpy()
    for band in C.BANDS:
        bm = (t_data.band == band).to_numpy()
        jobs = [("1b", "gamma_data", "all links", t_data[bm], None),
                ("1b", "gamma_data", ">= 3 km", t_data[bm & (Lle >= 3.0)], None),
                ("1c", "gamma_model (frozen equation)", "all links", t_data[bm], S_ours),
                ("1d", "gamma_data, City gauge rain", "gauge link-events", t_g[bm & st["gauge_le"]], None)]
        if p1_ok:
            jobs += [("1c", "gamma_data (Part 1 subset)", "all links, a_link stored", t_data[bm & keep], None),
                     ("1c", "gamma_model (Part 1 equation)", "all links, a_link stored", t_data[bm & keep], S_p1)]
        res = {}
        for step, what, lset, t, y in jobs:
            t0 = time.time()
            pt, bd = boot(t, mult, y)
            res[(what, lset)] = (pt, bd)                       # keyed by quantity AND link set (the second defect)
            lo, hi = C.interval(bd[:, 3])
            r = {"step": step, "band": band, "quantity": what, "links": lset, "value": pt["gamma (L S_ITU)"], "90 % lo": lo, "90 % hi": hi,
                 "link_events": pt["link_events"], "links_n": int(t[t.nbins > 0].cml_id.nunique()), "events": pt["events"],
                 "converged": pt["converged"], "draws_not_converged": pt["draws_not_converged"], "reading": ""}
            if what == "gamma_data" and lset == "all links":
                r["reading"] = reading_path(lo, hi)
            if what == "gamma_data" and lset == ">= 3 km":
                u = gate[(gate.variant == "T1") & (gate.links == ">= 3 km") & (gate.band == band)]
                med = ", ".join(f"{v:.3f}" for v in u["median"])
                r["reading"] = (f"usable (fake median {med})" if bool(u.usable_in_1b.all())
                                else f"not usable (fake median {med} outside 0.85-1.15): information only")
            rows.append(r)
            for j, c in enumerate(C.COEFS):
                clo, chi = C.interval(bd[:, j])
                coefs.append({"step": step, "band": band, "quantity": what, "links": lset, "coefficient": c, "value": pt[c], "90 % lo": clo, "90 % hi": chi})
            log(f"   {step} {band} {what} ({lset}): gamma {pt['gamma (L S_ITU)']:.3f} (90 % {lo:.3f} to {hi:.3f}); "
                f"{pt['link_events']} link-events; {time.time() - t0:.0f} s")
        for model, data_key in ((("gamma_model (frozen equation)", "all links"), ("gamma_data", "all links")),
                                (("gamma_model (Part 1 equation)", "all links, a_link stored"), ("gamma_data (Part 1 subset)", "all links, a_link stored"))):
            if model not in res:
                continue
            (pd_, bd_), (pm, bm_) = res[data_key], res[model]
            model, data_key = model[0], data_key[0]
            diff = bd_[:, 3] - bm_[:, 3]
            lo, hi = C.interval(diff)
            name = model.split("(")[1].rstrip(")")
            rows.append({"step": "1c", "band": band, "quantity": f"gamma_data - gamma_model ({name})", "links": "all links" if data_key == "gamma_data" else "all links, a_link stored",
                         "value": pd_["gamma (L S_ITU)"] - pm["gamma (L S_ITU)"], "90 % lo": lo, "90 % hi": hi, "link_events": pm["link_events"],
                         "links_n": None, "events": pm["events"], "converged": None, "draws_not_converged": None,
                         "reading": "model path too small" if lo > 0 else "not shown"})
    gam = pd.DataFrame(rows)
    save(gam, P.ST_GAMMA, index=False)
    save(pd.DataFrame(coefs), P.ST_COEF, index=False)
    # 1d: links and link-events per band and length class
    tg = t_g[st["gauge_le"] & (t_g.nbins > 0).to_numpy()]
    lc = C.length_class(tg.L.to_numpy())
    gl = pd.DataFrame({"band": tg.band, "length class": lc, "cml_id": tg.cml_id}).groupby(["band", "length class"]).agg(
        links=("cml_id", "nunique"), link_events=("cml_id", "size")).reset_index()
    save(gl, P.ST_GAUGE_LINKS, index=False)
    figure(gam)
    return gam


def figure(gam):
    """gamma with its 90 % interval per band and quantity; 0.8 (the reading line) and 1.0 (ITU) marked."""
    q = gam[~gam.quantity.str.startswith("gamma_data - ")].copy()
    q["label"] = q.quantity + " [" + q.links + "]"
    labels = list(dict.fromkeys(q.label))
    marks = ["o", "s", "^", "D", "v", "P"]
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    for j, band in enumerate(C.BANDS):
        for i, lab in enumerate(labels):
            r = q[(q.band == band) & (q.label == lab)]
            if not len(r):
                continue
            r = r.iloc[0]
            yv = i + (0.18 if j else -0.18)
            ax.errorbar(r.value, yv, xerr=[[r.value - r["90 % lo"]], [r["90 % hi"] - r.value]], fmt=marks[i % len(marks)],
                        color="#0072B2" if j == 0 else "#D55E00", mfc="white" if j else None, capsize=3, lw=1.2,
                        label=band if i == 0 else None)
    ax.axvline(READ_AT, color="0.4", ls="--", lw=1)
    ax.text(READ_AT, len(labels) - 0.4, " 0.8 (reading)", fontsize=8, color="0.3")
    ax.axvline(1.0, color="0.4", ls=":", lw=1)
    ax.text(1.0, len(labels) - 0.4, " 1.0 = ITU", fontsize=8, color="0.3")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("gamma = storm-total path loss / ITU-R P.838 (part growing with L); 90 % event-bootstrap interval")
    ax.legend(title="band (filled = 28, open = 38 GHz)", fontsize=8, title_fontsize=8, frameon=False, loc="lower right")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="x", alpha=0.3)
    fig.suptitle("Split check, Step 1: storm-total path loss relative to ITU (TRAIN, 14 learning events)", fontsize=10)
    fig.tight_layout()
    save(fig, P.ST_FIGURE.with_suffix(".png"), dpi=200)
    save(fig, P.ST_FIGURE.with_suffix(".pdf"))
    plt.close(fig)


# =================================================================================================== main
def main():
    t0 = time.time()
    log("=== split check, Step 1: storm totals ===")
    ok = code_check()
    C.record_time("storm_totals", "code check", (time.time() - t0) / 60)
    if not ok:
        log("=== CODE CHECK FAILED: STOP ===")
        sys.exit(2)
    if "--check" in sys.argv:
        return
    st = C.setting()
    d = data.open_release()
    n_cells = np.maximum(st["le"].cml_id.map(d.links().set_index("cml_id").n_cells).to_numpy(float), 1.0)
    log(f"setting: {len(st['le'])} link-events, {len(st['events'])} events, {int(st['scored'].sum())} scored bins ({(time.time() - t0) / 60:.1f} min)")
    t1 = time.time()
    passed, s = fake_gate(st, n_cells)
    C.record_time("storm_totals", "1a fake gate", (time.time() - t1) / 60)
    print(s.to_string())
    log(f"=== 1a fake gate: {'PASS' if passed else 'FAIL'} ===")
    if not passed:
        log("=== STOP: 1b-1d, Step 2 and Step 3 are not run ===")
        sys.exit(3)
    t1 = time.time()
    mult = C.draws(len(st["events"]))
    real(st, mult, s)
    C.record_time("storm_totals", "1b-1d data", (time.time() - t1) / 60)
    log(f"=== Step 1 ended ({(time.time() - t0) / 60:.1f} min) ===")


if __name__ == "__main__":
    main()
