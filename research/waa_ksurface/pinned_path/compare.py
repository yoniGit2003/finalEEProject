"""Pinned path, v2 against the frozen equation: items 2-4 and the reading (decisions.md, "Pinned path", committed before
this code was run).

    python -m research.waa_ksurface.pinned_path.compare

2. Leave-one-storm-out RMSE exactly as w_cv (the frozen side by w_cv's own fit_fold; code check against w_cv's cache and
   table), v2 - frozen with the paired 90 % interval (1000 event draws, w_cv's seed 4400).
3. The split check Step 2 rain totals for v2 (rain_cmp inversion; forward code check first) with the frozen equation (i)
   (read from the split check cache) on the common bins.
4. The split check Step 1c gamma_model for v2 (code check: the path alone returns gamma_band x f0).
Any failed code check is a STOP (exit 2). TRAIN only.
"""
import pickle
import sys
import time

import numpy as np
import pandas as pd

from research.common.save import save
from research.waa_ksurface import a8_forms as F8, a8_name as a8, ksurf, w_cv as WC
from research.waa_ksurface.pinned_path import common as C, fit as FT, paths as P
from research.waa_ksurface.rain_cmp import models as M
from research.waa_ksurface.split_check import common as SC, paths as SP, rain_totals as RT, storm_totals as ST

CW = WC.CW
TOL_FOLD = 1e-9
TOL_GAMMA = 1e-6
R_HI = 200.0
RMSE_MARGIN_DB = 0.005
MODELS = ("frozen equation", "v2")
log = C.log


def v2_fit():
    label, wk, sk, gam, role = FT.FITS[2]
    assert role == "v2"
    f = P.FT_CACHE / f"{FT.key_of(label, gam)}.pkl"
    return pickle.loads(f.read_bytes())


# =================================================================================================== item 2: leave one storm out
def loso(v2, form, wet_v2):
    st = WC.setting()
    ctx = WC.context(st)
    E = len(st["events"])
    rep = st["rep"]
    path_v2 = (st["L"][rep] * C.itu_path(st["D"], st["le"], C.GAMMA)).reshape(-1, 5).mean(axis=1)
    res_v2 = st["target"] - path_v2
    nF = ctx["incF0"].size
    th_v2, iF_v2 = v2["z"][:form.p], v2["z"][form.p:form.p + nF]
    W_fr, W_v2 = np.full(len(st["target"]), np.nan), np.full(len(st["target"]), np.nan)
    checks, info = [], []
    P.CP_CACHE.mkdir(parents=True, exist_ok=True)
    for k in range(E):
        held = st["ev_bin"] == k
        # the frozen side: w_cv's own code (path A, "ours")
        f = P.CP_CACHE / f"loso_frozen_{k:02d}.pkl"
        if f.exists():
            r = pickle.loads(f.read_bytes())
        else:
            r = WC.fit_fold(st, ctx, "ours", "A", k, None)
            r = {"W5_held": r["W5"][held], "converged": r["converged"], "loss": r["loss"], "minutes": r["minutes"]}
            f.write_bytes(pickle.dumps(r))
        W_fr[held] = r["W5_held"]
        ref = pickle.loads((WC.CACHE / f"A_ours_{k:02d}.pkl").read_bytes())
        dev = float(np.max(np.abs(r["W5_held"] - ref["W5_held"])))
        checks.append({"fold": k, "event": st["events"][k], "largest |W5 held - w_cv cache| (dB)": dev, "pass": dev <= TOL_FOLD})
        info.append({"model": "frozen equation", "fold": k, "loss": r["loss"], "converged": r["converged"], "minutes": r["minutes"]})
        # v2: the pinned path in the target, theta and the F extension refitted (bound 6 dB), k_wet held at v2's
        f = P.CP_CACHE / f"loso_v2_{k:02d}.pkl"
        if f.exists():
            r = pickle.loads(f.read_bytes())
        else:
            t0 = time.time()
            prob = ctx["prob"]
            prob["target"] = res_v2.astype(float)
            fm = F8.FormModel(prob, form, wet_v2, C.cfg6())
            z = fm.fit(np.r_[th_v2, iF_v2, np.zeros(fm.nP)], (st["ev_le"] != k).astype(float))
            r = {"W5_held": fm.simulate(z)[1][held], "converged": fm.last["converged"], "loss": fm.last["loss"], "minutes": (time.time() - t0) / 60}
            f.write_bytes(pickle.dumps(r))
        W_v2[held] = r["W5_held"]
        info.append({"model": "v2", "fold": k, "loss": r["loss"], "converged": r["converged"], "minutes": r["minutes"]})
        log(f"   fold {k:2d} ({st['events'][k]}): frozen vs w_cv cache {dev:.1e} dB; v2 loss {r['loss']:.5f}, converged {r['converged']}")
    chk = pd.DataFrame(checks)
    pred = {"frozen equation": W_fr + ctx["path"]["A"], "v2": W_v2 + path_v2}
    # the metric, exactly as w_cv.metrics (per-event sums, w_cv's draws)
    rng = np.random.default_rng(CW["seed"])
    mult = np.array([np.bincount(rng.integers(0, E, E), minlength=E) for _ in range(CW["boot_reps"])], float)
    lo_q, hi_q = CW["interval"]
    sc = st["scored"] & np.isfinite(pred["frozen equation"]) & np.isfinite(pred["v2"])
    Lb = st["L"][st["bin_le"]]
    rows, bt = [], {}
    for gn, gm in (("all links", np.ones(len(sc), bool)), ("links < 1 km", Lb < 1.0)):
        msk = sc & gm
        for mn in MODELS:
            r2 = (pred[mn] - st["target"]) ** 2
            S_ = np.bincount(st["ev_bin"][msk], weights=r2[msk], minlength=E)
            N_ = np.bincount(st["ev_bin"][msk], minlength=E).astype(float)
            bt[(gn, mn)] = np.sqrt(mult @ S_ / np.maximum(mult @ N_, 1))
            rows.append({"links": gn, "quantity": f"RMSE {mn} (dB)", "value": float(np.sqrt(S_.sum() / N_.sum())), "values": int(N_.sum()),
                         "90 % lo": float(np.percentile(bt[(gn, mn)], lo_q)), "90 % hi": float(np.percentile(bt[(gn, mn)], hi_q))})
        d = bt[(gn, "v2")] - bt[(gn, "frozen equation")]
        rows.append({"links": gn, "quantity": "RMSE(v2) - RMSE(frozen) (dB)", "value": rows[-1]["value"] - rows[-2]["value"], "values": rows[-1]["values"],
                     "90 % lo": float(np.percentile(d, lo_q)), "90 % hi": float(np.percentile(d, hi_q))})
    t = pd.DataFrame(rows)
    # w_cv's table (5 decimals) for the frozen side
    w = pd.read_csv(WC.P.WCV_RMSE)
    for gn in ("all links", "links < 1 km"):
        ref = float(w[(w.path == "A") & (w.links == gn) & (w.model == "ours")]["RMSE (dB)"].item())
        mine = float(t[(t.links == gn) & (t.quantity == "RMSE frozen equation (dB)")].value.item())
        chk = pd.concat([chk, pd.DataFrame([{"fold": -1, "event": f"w_cv_rmse.csv, path A, ours, {gn}", "largest |W5 held - w_cv cache| (dB)": abs(round(mine, 5) - ref),
                                            "pass": abs(round(mine, 5) - ref) < 1e-12}])], ignore_index=True)
    save(chk, P.CP_LOSO_CHECK, index=False)
    t = pd.concat([t, pd.DataFrame(info).groupby("model").agg(converged_folds=("converged", "sum"), minutes=("minutes", "sum")).reset_index()
                   .rename(columns={"model": "quantity"}).assign(links="fold fits")], ignore_index=True)
    save(t, P.CP_LOSO, index=False)
    return bool(chk["pass"].all()), t


# =================================================================================================== items 3 and 4: the split check setting
class V2Step(RT.OursITU):
    """v2 one minute at a time (the arithmetic of rain_cmp.models.Ours): K0 wetting, the tabulated drying form, F with v2's
    extension, path L gamma_band a R^b."""

    def __init__(self, le, a, b, gam, x):
        super().__init__(le, gam * a, b)
        cfg = {**ksurf.config(), "w_knots_dry_db": [float(v) for v in F8.GRID]}
        self.m = ksurf.Model({"nb": len(self.curves), "curves": self.curves}, "K0", "K1", 0.0, cfg=cfg)
        self.x = np.asarray(x, float)
        assert len(self.x) == self.m.n
        _, _, _, _, self.iF, self.iP = self.m.parts(self.x)


def rain_table(st, ret, mult):
    """The split check Step 2 table (rain_totals.table) for the variants in `ret`, on their common bins."""
    bl, ev_le, H = st["bin_le"], st["ev_le"], SC.H
    names = list(ret)
    common = st["scored"] & np.logical_and.reduce([np.isfinite(ret[v]) for v in names])
    g5 = st["g1"].reshape(-1, 5).mean(axis=1)
    n, E = len(st["le"]), len(st["events"])
    lc = SC.length_class(st["L"])
    gm = common & st["g5_ok"] & st["gauge_le"][bl]
    gtot = np.bincount(bl[gm], weights=g5[gm] * H, minlength=n)
    refs = [("radar / g_e", common, st["R5"], np.ones(n, bool)), ("City gauge (total >= 1 mm)", gm, g5, gtot >= RT.MIN_GAUGE_MM)]
    rows = []
    for ref_name, bins, ref5, le_ok in refs:
        b = bins & le_ok[bl]
        ref_le = np.bincount(bl[b], weights=ref5[b] * H, minlength=n)
        has = np.bincount(bl[b], minlength=n) > 0
        for v in names:
            ret_le = np.bincount(bl[b], weights=ret[v][b] * H, minlength=n)
            for band in SC.BANDS:
                for cname in [c[0] for c in SC.LENGTH_CLASSES] + ["all lengths"]:
                    g = has & (st["band_name"] == band) & ((lc == cname) if cname != "all lengths" else True)
                    re_ = np.bincount(ev_le[g], weights=ret_le[g], minlength=E)
                    rf_ = np.bincount(ev_le[g], weights=ref_le[g], minlength=E)
                    row = {"reference": ref_name, "variant": v, "band": band, "length class": cname, "link_events": int(g.sum()),
                           "links": int(st["le"].cml_id[g].nunique()), "events": int(len(np.unique(ev_le[g])))}
                    if rf_.sum() <= 0:
                        rows.append({**row, "retrieved (mm)": np.nan, "reference (mm)": np.nan, "ratio - 1": np.nan, "90 % lo": np.nan, "90 % hi": np.nan})
                        continue
                    bt = (mult @ re_) / np.where(mult @ rf_ > 0, mult @ rf_, np.nan) - 1
                    lo, hi = SC.interval(bt)
                    rows.append({**row, "retrieved (mm)": float(re_.sum()), "reference (mm)": float(rf_.sum()), "ratio - 1": float(re_.sum() / rf_.sum() - 1),
                                 "90 % lo": lo, "90 % hi": hi})
    log(f"   bins valid for both: {int(common.sum())} of {int(st['scored'].sum())} scored")
    return pd.DataFrame(rows), int(common.sum())


def split_items(v2, form, wet_v2):
    st = SC.setting()
    mult = SC.draws(len(st["events"]))                          # the split check draws (seed 4800)
    D, le = st["D"], st["le"]
    prob = C.pin(ksurf.prepare(D, st["band"], st["curves"], D["rain"], 0), D, le, C.GAMMA)
    fm = C.PinnedFormModel(prob, form, wet_v2, C.cfg6())
    pred_v2 = fm.simulate(v2["z"])[1]
    out = {}
    # ---- item 3: forward check, then the inversion
    model = V2Step(le, st["a"], st["b"], C.gamma_of(le, C.GAMMA), fm.xfull(v2["z"]))
    own = M.to5(M.forward(model, M.rain_minutes(D, D["rain"], 0)), D["le_n"], 5)
    dev = float(np.nanmax(np.abs(own - pred_v2)))
    fw = pd.DataFrame([{"variant": "v2", "largest |own step - pinned kernel| (dB, 5 min)": dev, "tolerance": FT.TOL, "pass": dev <= FT.TOL}])
    save(fw, P.CP_FORWARD, index=False)
    log(f"   forward check v2: {dev:.2e} dB -> {'pass' if dev <= FT.TOL else 'FAIL'}")
    if dev > FT.TOL:
        return False, "forward", out
    f = P.CP_CACHE / "rain_v2.npz"
    if f.exists():
        z = np.load(f)
        ret_v2, nclip = z["ret"], int(z["clipped"][0])
    else:
        t0 = time.time()
        y, n1, nfill = M.measured_minutes(D)
        R_in, clip = M.invert(model, y, R_HI)
        ret_v2, nclip = M.to5(M.unlag(R_in, model.lag, D["le_n"]), D["le_n"], 3), int(clip.sum())
        np.savez_compressed(f, ret=ret_v2, clipped=np.array([nclip]), minutes_1min=np.array([n1]), minutes_from_5min=np.array([nfill]))
        log(f"   v2 retrieved: {nclip} minutes clipped at {R_HI:g} mm/h ({(time.time() - t0) / 60:.1f} min)")
    fr = np.load(SP.RT_CACHE)["v0"]                             # the frozen equation (i), split check cache (read only)
    rt, ncommon = rain_table(st, {"frozen equation": fr, "v2": ret_v2}, mult)
    save(rt, P.CP_RAIN, index=False)
    out["rain"], out["clipped"], out["common_bins"] = rt, nclip, ncommon
    # ---- item 4: code check (the path alone), then gamma_model of v2
    path_only = C.PinnedFormModel(C.no_waa(prob), form, wet_v2, C.cfg6()).simulate(v2["z"])[1]
    direct = (st["L"][st["rep"]] * C.itu_path(D, le, {b: 1.0 for b in C.BANDS})).reshape(-1, 5).mean(axis=1)
    t_data = SC.totals(st, st["target"], st["R5"])
    S_path = SC.totals(st, path_only, st["R5"]).S_A.to_numpy()
    S_dir = SC.totals(st, direct, st["R5"]).S_A.to_numpy()
    S_v2 = SC.totals(st, pred_v2, st["R5"]).S_A.to_numpy()
    checks, rows = [], []
    for band in SC.BANDS:
        bm = (t_data.band == band).to_numpy()
        gp = SC.gamma_fit(t_data[bm], S_path)["gamma (L S_ITU)"]
        f0 = SC.gamma_fit(t_data[bm], S_dir)["gamma (L S_ITU)"]
        dev = abs(gp / (C.GAMMA[band] * f0) - 1)
        checks.append({"band": band, "gamma_band": C.GAMMA[band], "f0 (path-only factor)": f0, "gamma of v2's path alone": gp,
                       "relative |gamma_path / (gamma_band f0) - 1|": dev, "tolerance": TOL_GAMMA, "pass": dev <= TOL_GAMMA})
        log(f"   gamma code check {band}: f0 {f0:.6f}; path alone {gp:.6f} vs {C.GAMMA[band] * f0:.6f} -> {'pass' if dev <= TOL_GAMMA else 'FAIL'}")
    chk = pd.DataFrame(checks)
    save(chk, P.CP_GAMMA_CHECK, index=False)
    if not chk["pass"].all():
        return False, "gamma", out
    for band in SC.BANDS:
        bm = (t_data.band == band).to_numpy()
        pd_, bd_ = ST.boot(t_data[bm], mult)
        pm, bm_ = ST.boot(t_data[bm], mult, S_v2)
        for q, pt, bd in (("gamma_data", pd_, bd_), ("gamma_model (v2)", pm, bm_)):
            lo, hi = SC.interval(bd[:, 3])
            rows.append({"band": band, "quantity": q, "value": pt["gamma (L S_ITU)"], "90 % lo": lo, "90 % hi": hi, "link_events": pt["link_events"],
                         "converged": pt["converged"], "draws_not_converged": pt["draws_not_converged"], "reading": ""})
        lo, hi = SC.interval(bd_[:, 3] - bm_[:, 3])
        rows.append({"band": band, "quantity": "gamma_data - gamma_model (v2)", "value": pd_["gamma (L S_ITU)"] - pm["gamma (L S_ITU)"], "90 % lo": lo, "90 % hi": hi,
                     "link_events": pm["link_events"], "converged": None, "draws_not_converged": None,
                     "reading": "model path too small" if lo > 0 else "not shown"})
        log(f"   {band}: gamma_model (v2) {pm['gamma (L S_ITU)']:.3f}; gamma_data - gamma_model {rows[-1]['value']:.3f} ({lo:.3f} to {hi:.3f})")
    g = pd.DataFrame(rows)
    save(g, P.CP_GAMMA, index=False)
    out["gamma"] = g
    return True, "", out


def main():
    t0 = time.time()
    log("=== pinned path: v2 against the frozen equation ===")
    v2 = v2_fit()
    rf, plug = a8.load("refs"), a8.load("plug_0")
    form = a8.make_form(plug["spec"])
    wet_v2 = rf["wet"]["radar"]
    assert abs(float(np.asarray(wet_v2[0])[0]) - v2["wet_gw"]) < 1e-15
    ok, lt = loso(v2, form, wet_v2)
    C.record_time("compare", "item 2 (leave one storm out)", (time.time() - t0) / 60)
    if not ok:
        log("=== LOSO CODE CHECK FAILED (the frozen side does not reproduce w_cv): STOP ===")
        sys.exit(2)
    print(lt.round(5).to_string())
    t1 = time.time()
    ok, which, out = split_items(v2, form, wet_v2)
    C.record_time("compare", "items 3 and 4", (time.time() - t1) / 60)
    if not ok:
        log(f"=== {which.upper()} CODE CHECK FAILED: STOP ===")
        sys.exit(2)
    # the reading
    d_rmse = float(lt[(lt.links == "all links") & (lt.quantity == "RMSE(v2) - RMSE(frozen) (dB)")].value.item())
    rt = out["rain"]
    a = rt[(rt.reference == "radar / g_e") & (rt["length class"] == "all lengths")]
    bias = {(v, b): float(a[(a.variant == v) & (a.band == b)]["ratio - 1"].item()) for v in MODELS for b in SC.BANDS}
    smaller = all(abs(bias[("v2", b)]) < abs(bias[("frozen equation", b)]) for b in SC.BANDS)
    pref = d_rmse <= RMSE_MARGIN_DB and smaller
    reading = "v2 preferred for Part 2" if pref else "v2 not preferred"
    rd = pd.DataFrame([{"RMSE(v2) - RMSE(frozen), all links (dB)": d_rmse, "not worse by more than 0.005 dB": d_rmse <= RMSE_MARGIN_DB,
                        **{f"radar bias {v}, {b}": bias[(v, b)] for v in MODELS for b in SC.BANDS}, "v2 bias smaller in both bands": smaller, "reading": reading}])
    save(rd, P.TABLES / "compare_reading.csv", index=False)
    log(f"   reading: RMSE difference {d_rmse:+.5f} dB; radar bias frozen {bias[('frozen equation', '28 GHz')]:+.3f} / {bias[('frozen equation', '38 GHz')]:+.3f}, "
        f"v2 {bias[('v2', '28 GHz')]:+.3f} / {bias[('v2', '38 GHz')]:+.3f} -> {reading}")
    log(f"=== compare ended ({(time.time() - t0) / 60:.1f} min) ===")


if __name__ == "__main__":
    main()
