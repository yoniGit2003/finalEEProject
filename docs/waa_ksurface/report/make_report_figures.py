"""Figures 1 and 2 of docs/waa_ksurface/report/ksurface_report.pdf.

Visualization only: reads the saved held-out predictions of the WAA-only comparison (w_cv.py,
path A = the same path law for every model) and its paired table. Nothing is refitted.
Run from the repository root:  python docs/waa_ksurface/report/make_report_figures.py
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.dates as mdates

ROOT = Path(__file__).resolve().parents[3]
CACHE = ROOT / "research/.cache/waa_ksurface"
TABLES = ROOT / "research/waa_ksurface/outputs/tables"
OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "serif", "font.serif": ["Latin Modern Roman", "CMU Serif", "DejaVu Serif"],
                     "mathtext.fontset": "cm", "font.size": 9})
MODELS = [("ours", "#1f5fbf"), ("Schleiss", "#d9622b"), ("Pastorek", "#17936a"), ("no WAA", "#7a5cc7")]


def load():
    le, _ = pd.read_pickle(CACHE / "le_train_all.pkl")
    Dz = np.load(CACHE / "data_train_all.npz"); D = {k: Dz[k] for k in ("le_n", "le_boff5", "r5", "w5")}
    P = np.load(CACHE / "w_cv/preds.npz")
    events = pd.read_csv(TABLES / "w_cv_params.csv")["held-out event"].unique()
    idx = np.nonzero((le.event_id.isin(events) & le.band_name.isin(["28 GHz", "38 GHz"])).to_numpy())[0]
    n5 = D["le_n"][idx] // 5
    assert n5.sum() == len(P["target"]), "link-event subset does not match preds.npz"
    sl = np.concatenate([D["le_boff5"][e] + np.arange(k) for e, k in zip(idx, n5)])
    return dict(le=le.iloc[idx].reset_index(drop=True), n5=n5, off=np.concatenate([[0], np.cumsum(n5)]),
                target=P["target"], r5=np.nan_to_num(D["r5"][sl]), w5=D["w5"][sl],
                tot={m: P[f"total|A|{m}"] for m, _ in MODELS}, waa={m: P[f"waa|A|{m}"] for m, _ in MODELS})


def select(d):
    """Short link, measured peak >= 2 dB, >= 30 min without rain after the storm, ours lowest RMSE of the four;
    the one whose RMSE is closest to the median of that group."""
    rows = []
    for e in range(len(d["n5"])):
        s = slice(d["off"][e], d["off"][e + 1]); t = d["target"][s]; m = (d["w5"][s] > 0) & np.isfinite(t)
        if m.sum() < 24:
            continue
        wet = np.nonzero(d["r5"][s] > 0.1)[0]
        r = {k: np.sqrt(np.mean((v[s][m] - t[m]) ** 2)) for k, v in d["tot"].items()}
        rows.append(dict(e=e, L=d["le"].L_km[e], peak=t[m].max(), nwet=len(wet),
                         dry_after=(d["n5"][e] - 1 - wet[-1]) if len(wet) else 0, **r))
    df = pd.DataFrame(rows)
    df["win"] = df[[m for m, _ in MODELS]].idxmin(axis=1) == "ours"
    c = df[(df.L < 1) & (df.peak >= 2) & (df.dry_after >= 6) & (df.nwet >= 6) & df.win]
    print(f"short-link link-events where ours is lowest of 4: {df[df.L < 1].win.mean():.3f}; candidates {len(c)}")
    return int(c.loc[(c["ours"] - c["ours"].median()).abs().idxmin(), "e"])


NAMES = {"ours": "Ours", "Schleiss": "Schleiss", "Pastorek": "Pastorek", "no WAA": "No WAA"}


def rmse(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2)))


def figure1(d, E):
    s = slice(d["off"][E], d["off"][E + 1]); t = d["target"][s]
    full = np.where((d["w5"][s] > 0) & np.isfinite(t), t, np.nan)
    score = {m: rmse(d["tot"][m][s], full) for m, _ in MODELS}
    meas = np.where((d["w5"][s] > 0) & np.isfinite(t), t, np.nan); R = d["r5"][s]
    time = pd.Timestamp(d["le"].window_start[E]) + pd.to_timedelta(np.arange(d["n5"][E]) * 5 + 2.5, unit="min")
    wet = np.nonzero(R > 0.1)[0]; c = slice(max(0, wet[0] - 12), min(d["n5"][E], wet[0] + 96))
    time, R, meas = time[c], R[c], meas[c]
    tot = {m: d["tot"][m][s][c] for m, _ in MODELS}; waa = {m: d["waa"][m][s][c] for m, _ in MODELS}
    lo = min(np.nanmin(meas), *(np.nanmin(v) for v in tot.values())) - 0.2
    hi = max(np.nanmax(meas), *(np.nanmax(v) for v in tot.values())) * 1.08
    fig, ax = plt.subplots(6, 1, figsize=(6.3, 7.6), sharex=True, gridspec_kw={"height_ratios": [0.7, 1, 1, 1, 1, 1], "hspace": 0.18})
    ax[0].bar(time, R, width=pd.Timedelta(minutes=4.4), color="#7fa7d6", lw=0); ax[0].set_ylabel(r"$R$ (mm h$^{-1}$)")
    ax[1].plot(time, meas, color="k", lw=1.2)
    for i, (m, col) in enumerate(MODELS):
        a = ax[2 + i]
        a.plot(time, meas, color="0.65", lw=1.0)
        a.fill_between(time, 0, waa[m], color=col, alpha=0.18, lw=0)
        a.plot(time, tot[m], color=col, lw=1.5)
        a.text(0.985, 0.93, f"{NAMES[m]}   RMSE {score[m]:.2f} dB", transform=a.transAxes, ha="right", va="top", fontsize=8.5, color=col)
    for i, a in enumerate(ax):
        if i:
            a.set_ylim(lo, hi); a.set_ylabel(r"$A-c$ (dB)")
        a.spines[["top", "right"]].set_visible(False); a.tick_params(labelsize=8)
        a.text(0.008, 0.97, f"({'abcdef'[i]})", transform=a.transAxes, fontsize=9, va="top")
        a.grid(axis="y", color="0.92", lw=0.6); a.set_axisbelow(True)
    ax[-1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M")); ax[-1].set_xlabel("time (UTC)")
    fig.align_ylabels(ax)
    fig.savefig(OUT / "fig1_event.pdf", bbox_inches="tight")
    print("figure 1:", d["le"].event_id[E], d["le"].sublink_id[E], f"{d['le'].L_km[E]:.2f} km", d["le"].band_name[E])


def figure2():
    p = pd.read_csv(TABLES / "w_cv_paired.csv"); p = p[p.path == "A"]
    fig, ax = plt.subplots(figsize=(6.3, 2.0))
    for i, (m, col) in enumerate(MODELS[1:]):
        for j, (lk, mk, fc) in enumerate([("all links", "o", col), ("links < 1 km", "s", "white")]):
            r = p[(p.model == m) & (p.links == lk)].iloc[0]; y = i + (-0.13 if j == 0 else 0.13)
            ax.plot([r["90 % lo"], r["90 % hi"]], [y, y], color=col, lw=1.6)
            ax.plot(r["RMSE(model) - RMSE(ours) (dB)"], y, marker=mk, ms=6, mfc=fc, mec=col, mew=1.4, ls="none")
    ax.axvline(0, color="0.3", lw=0.8)
    ax.set_yticks(range(3)); ax.set_yticklabels([m for m, _ in MODELS[1:]]); ax.invert_yaxis()
    ax.set_xlabel(r"RMSE(model) $-$ RMSE(ours) (dB)"); ax.set_xlim(-0.02, 0.47)
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="x", color="0.92", lw=0.6); ax.set_axisbelow(True)
    fig.savefig(OUT / "fig2_paired.pdf", bbox_inches="tight")


def after_rain(d):
    """Every rain end selected on the rain only (never on the attenuation): at least 6 wet 5 min bins
    (R > 0.1 mm/h) in the hour before, a mean rain of at least 0.5 mm/h over those bins, and at least
    60 min without rain after. Windows run from 30 min before to 90 min after the rain stopped."""
    B, A = 6, 18
    win = {k: [] for k in ["R", "meas"] + [m for m, _ in MODELS]}
    for e in range(len(d["n5"])):
        s = slice(d["off"][e], d["off"][e + 1]); R = d["r5"][s]; t = d["target"][s]
        meas = np.where((d["w5"][s] > 0) & np.isfinite(t), t, np.nan)
        wet = R > 0.1
        for j in np.nonzero(wet[:-1] & ~wet[1:])[0]:
            if j - 11 < 0 or j + A + 1 > d["n5"][e] or wet[j + 1:j + 13].any():
                continue
            before = R[j - 11:j + 1]
            if (before > 0.1).sum() < 6 or before[before > 0.1].mean() < 0.5:
                continue
            c = slice(j + 1 - B, j + 1 + A)
            win["R"].append(R[c]); win["meas"].append(meas[c])
            for m, _ in MODELS:
                win[m].append(d["tot"][m][s][c])
    return {k: np.array(v) for k, v in win.items()}


def figure3(w):
    x = (np.arange(-6, 18) + 0.5) * 5.0
    after = x > 0
    med = {k: np.nanmedian(v, axis=0) for k, v in w.items()}
    q1, q3 = np.nanpercentile(w["meas"], [25, 75], axis=0)
    sel = after & (x < 60)
    score = {m: float(np.sqrt(np.mean((med[m][sel] - med["meas"][sel]) ** 2))) for m, _ in MODELS}
    pooled = {m: float(np.sqrt(np.nanmean(((w[m] - w["meas"])[:, sel]) ** 2))) for m, _ in MODELS}
    print("pooled per-window RMSE 0-60 min:", {m: round(v, 3) for m, v in pooled.items()})
    hi = max(np.nanmax(q3), *(np.nanmax(med[m]) for m, _ in MODELS)) * 1.12
    fig, ax = plt.subplots(6, 1, figsize=(6.3, 7.0), sharex=True, gridspec_kw={"height_ratios": [0.6, 1, 1, 1, 1, 1], "hspace": 0.18})
    ax[0].bar(x, med["R"], width=4.4, color="#7fa7d6", lw=0); ax[0].set_ylabel(r"$R$ (mm h$^{-1}$)"); ax[0].set_ylim(0, 1.45 * np.nanmax(med["R"]))
    ax[1].fill_between(x, q1, q3, color="0.85", lw=0); ax[1].plot(x, med["meas"], color="k", lw=1.3)
    for i, (m, col) in enumerate(MODELS):
        a = ax[2 + i]
        a.plot(x, med["meas"], color="0.6", lw=1.1)
        a.plot(x, med[m], color=col, lw=1.6)
        a.text(0.985, 0.93, f"{NAMES[m]}   RMSE {score[m]:.2f} dB", transform=a.transAxes, ha="right", va="top", fontsize=8.5, color=col)
    for i, a in enumerate(ax):
        a.axvline(0, color="0.55", lw=0.7, ls=(0, (3, 3)))
        if i:
            a.set_ylim(-0.05, hi); a.set_ylabel(r"$A-c$ (dB)")
        a.spines[["top", "right"]].set_visible(False); a.tick_params(labelsize=8)
        a.text(0.008, 0.97, f"({'abcdef'[i]})", transform=a.transAxes, fontsize=9, va="top")
        a.grid(axis="y", color="0.92", lw=0.6); a.set_axisbelow(True)
    ax[-1].set_xlabel("minutes after the rain stopped"); ax[-1].set_xlim(-30, 90)
    fig.align_ylabels(ax)
    fig.savefig(OUT / "fig3_after_rain.pdf", bbox_inches="tight")
    print("figure 3:", len(w["meas"]), "rain ends;", {m: round(v, 3) for m, v in score.items()})
    print("median measured at 5/10/20/30 min:", np.round(med["meas"][[6, 7, 9, 11]], 3), {m: np.round(med[m][[6, 7, 9, 11]], 3) for m, _ in MODELS})


if __name__ == "__main__":
    d = load(); figure1(d, select(d)); figure2(); figure3(after_rain(d))
