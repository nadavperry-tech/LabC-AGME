"""Extra credit (D19, ruling X1-X4): is E1's tE confirmed by KMTNet?

Blending-independent observables from each dataset's own parabola fit:
  t0                          (peak time)
  Q = -c2 / (F_peak - F_b)    fractional curvature of the excess flux [d^-2]
Q does not depend on the source flux, f_bl or the DIA reference-flux
calibration, so it can be compared across telescopes without any
photometric alignment.

Forward modelling: the noiseless OGLE model is put through the identical
pipeline (same timestamps, errors, window, baseline rule) to get Q_model and
t0_model. Then
  tE_eff = tE_OGLE * sqrt(Q_model / Q_data)
is the timescale the data prefer at fixed u0 (OGLE's), with the parabola
model bias cancelled by construction.

Errors: pairs bootstrap and night-block bootstrap (whole nights resampled).
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from microlens import core, pipeline as P, kmtnet

CFG = P.load_config("configs/E1_OGLE-2019-BLG-0397.json")
og = CFG["ogle"]
T0, TE, U0 = og["Tmax"][0], og["tau"][0], og["umin"][0]
K = 0.30            # same window rule for every dataset
WING = 5.0          # baseline: same-season points with |t - t0| > WING * tE  (A - 1 < 0.33 %)
NB = 5000
MIN_SIDE = 0.25     # each side of the peak must hold >= 25 % of the window points
CHI2_MAX = 20.0     # same rejection threshold as the event screening (plan section 4)


def load_all():
    sets = {}
    ph = P.load_phot(f"{CFG['_dir']}/{CFG['phot_file']}")
    F, sF = core.mag_to_flux(ph["m"], ph["sm"], og["Ibl"][0])
    s19 = ph["t"] > 2458480                                   # 2019 season only, like KMTNet
    sets["OGLE"] = dict(t=ph["t"][s19], y=F[s19], s=sF[s19], removed=0)
    for name, ds in kmtnet.read_combined("data/KMT2019_BLG2433_pysis_I_all.txt").items():
        c, nr = kmtnet.clean(ds)
        sets[name] = dict(t=c["t"], y=c["dF"], s=c["s"], removed=nr)
    return sets


def masks(t, k=K):
    win = np.abs(t - T0) < k * U0 * TE
    base = np.abs(t - T0) > WING * TE
    return win, base


def observables(t, y, s, win, base):
    """Return (t0, Q) from one data set; NaN if non-physical."""
    w = 1 / s[base] ** 2
    Fb = np.sum(w * y[base]) / np.sum(w)
    r = core.linfit(t[win] - T0, y[win], s[win], core.poly_basis(2))
    c0, c1, c2 = r["p"]
    if c2 >= 0:
        return np.nan, np.nan, r
    peak = c0 - c1 ** 2 / (4 * c2)
    return T0 - c1 / (2 * c2), -c2 / (peak - Fb), r


def model_curve(t, d):
    """Noiseless OGLE model in the data set's own flux units (scale irrelevant for Q)."""
    return core.flux_model(t, T0, U0, TE, 1.0, 1.0)


def boot(t, y, s, win, base, rng, block):
    iw, ib = np.nonzero(win)[0], np.nonzero(base)[0]
    nights = np.floor(t[iw] - 0.5).astype(int)
    groups = [iw[nights == n] for n in np.unique(nights)]
    out = np.empty((NB, 2))
    for b in range(NB):
        if block:
            pick = np.concatenate([groups[g] for g in rng.integers(0, len(groups), len(groups))])
        else:
            pick = iw[rng.integers(0, len(iw), len(iw))]
        pb = ib[rng.integers(0, len(ib), len(ib))]
        # use explicit index arrays to keep duplicates
        tt = np.r_[t[pick], t[pb]]; yy = np.r_[y[pick], y[pb]]; ss = np.r_[s[pick], s[pb]]
        ww = np.r_[np.ones(len(pick), bool), np.zeros(len(pb), bool)]
        if len(np.unique(t[pick])) < 4:
            out[b] = np.nan; continue
        t0b, qb, _ = observables(tt, yy, ss, ww, ~ww)
        out[b] = t0b, qb
    return out


def tE_from_Q(Q, Qm):
    return TE * np.sqrt(Qm / Q)


sets = load_all()
res = {}
rng = np.random.default_rng(2433)
for name, d in sets.items():
    t, y, s = d["t"], d["y"], d["s"]
    win, base = masks(t)
    nl, n = int((win & (t < T0)).sum()), int(win.sum())
    entry = dict(n_win=n, n_left=nl, n_base=int(base.sum()), removed=d["removed"],
                 n_nights=int(len(np.unique(np.floor(t[win] - 0.5)))))
    if n < 10 or min(nl, n - nl) < MIN_SIDE * n:
        entry["excluded"] = "peak covered on one side only"
        res[name] = entry; continue
    t0d, Qd, r = observables(t, y, s, win, base)
    t0m, Qm, _ = observables(t, model_curve(t, d), s, win, base)
    entry.update(t0=t0d, Q=Qd, t0_model=t0m, Q_model=Qm, chi2_red=r["chi2"] / r["dof"],
                 tE_eff=tE_from_Q(Qd, Qm), dt0=t0d - t0m)
    if entry["chi2_red"] > CHI2_MAX:
        entry["excluded"] = f"window chi2/dof = {entry['chi2_red']:.1f} > {CHI2_MAX:g} (photometric systematics)"
        res[name] = entry; continue
    for block in (False, True):
        bo = boot(t, y, s, win, base, rng, block)
        ok = np.all(np.isfinite(bo), 1) & (bo[:, 1] > 0)
        tEb = tE_from_Q(bo[ok, 1], Qm)
        lab = "block" if block else "pairs"
        p16, p50, p84 = np.percentile(tEb, [15.865, 50, 84.135])
        entry[f"sig_tE_{lab}"] = float((p84 - p16) / 2)
        q16, q84 = np.percentile(bo[ok, 0], [15.865, 84.135])
        entry[f"sig_t0_{lab}"] = float((q84 - q16) / 2)   # robust 68 % half-width
        entry[f"reject_{lab}"] = float(1 - ok.mean())
        if block:
            entry["tE_boot_median_block"] = float(p50)
    res[name] = entry

# ---- window robustness: tE_eff vs k
robust = {}
for name, d in sets.items():
    if "excluded" in res[name]:
        continue
    row = {}
    for k in (0.2, 0.25, 0.3, 0.4, 0.5):
        win, base = masks(d["t"], k)
        _, Qd, _ = observables(d["t"], d["y"], d["s"], win, base)
        _, Qm, _ = observables(d["t"], model_curve(d["t"], d), d["s"], win, base)
        row[str(k)] = float(tE_from_Q(Qd, Qm)) if np.isfinite(Qd) else None
    robust[name] = row

# ---- combination and consistency tests (block errors = conservative)
use = [n for n in res if "excluded" not in res[n]]
kmt = [n for n in use if n.startswith("KMT")]


def combine(names, key="sig_tE_block"):
    x = np.array([res[n]["tE_eff"] for n in names]); s = np.array([res[n][key] for n in names])
    w = 1 / s ** 2
    mu = np.sum(w * x) / np.sum(w); sig = 1 / np.sqrt(np.sum(w))
    chi2 = float(np.sum(w * (x - mu) ** 2)); dof = len(x) - 1
    return dict(names=names, mean=float(mu), sigma=float(sig), chi2=chi2, dof=dof,
                p=float(stats.chi2.sf(chi2, dof)) if dof > 0 else None,
                birge=float(np.sqrt(chi2 / dof)) if dof > 0 else None)


# site level: the two fields of one telescope share nights/weather -> treat as fully
# correlated (conservative): site value = mean of the fields, error = mean of the errors
sites = {}
for site in ("KMTA", "KMTC", "KMTS"):
    f = [n for n in kmt if n.startswith(site)]
    if f:
        sites[site] = dict(tE_eff=float(np.mean([res[n]["tE_eff"] for n in f])),
                           sig_tE_block=float(np.mean([res[n]["sig_tE_block"] for n in f])),
                           sig_tE_pairs=float(np.mean([res[n]["sig_tE_pairs"] for n in f])),
                           fields=f, dt0=float(np.mean([res[n]["dt0"] for n in f])),
                           sig_t0_block=float(np.mean([res[n]["sig_t0_block"] for n in f])))
res_sites = {**sites, "OGLE": {k: res["OGLE"][k] for k in ("tE_eff", "sig_tE_block", "sig_tE_pairs", "dt0", "sig_t0_block")}}
for k, v in res_sites.items():
    res[f"site:{k}"] = v
comb = {}
comb["KMT fields (independent, optimistic)"] = combine(kmt)
comb["KMT sites (fields fully correlated)"] = combine([f"site:{s}" for s in sites])
comb["KMT sites + OGLE"] = combine([f"site:{s}" for s in sites] + ["OGLE"])
for c in comb.values():
    c["nsigma_vs_OGLE_model"] = float(abs(c["mean"] - TE) / np.hypot(c["sigma"], og["tau"][1]))
    c["nsigma_vs_parabolaA"] = float(abs(c["mean"] - 23.46) / np.hypot(c["sigma"], 1.14))

# KMT-only vs OGLE-only (independent photometry): are the two surveys consistent?
ck = comb["KMT sites (fields fully correlated)"]
diff = res["OGLE"]["tE_eff"] - ck["mean"]
sd = np.hypot(res["OGLE"]["sig_tE_block"], ck["sigma"])
comb["OGLE minus KMT"] = dict(diff=float(diff), sigma=float(sd), nsigma=float(abs(diff) / sd))

json.dump(dict(settings=dict(k=K, wing_tE=WING, n_boot=NB, u0_fixed=U0, tE_ogle=TE),
               datasets=res, window_robustness=robust, combinations=comb),
          open("results/partA/E1_cross_survey.json", "w"), indent=1, default=float)

# ---- figure
plt.rcParams.update({"font.size": 9, "savefig.bbox": "tight"})
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(width_ratios=[1.4, 1]))
order = [n for n in ["OGLE", "KMTC03", "KMTC43", "KMTS03", "KMTS43"] if n in use]
yy = np.arange(len(order))[::-1]
for yi, n in zip(yy, order):
    e = res[n]
    ax[0].errorbar(e["tE_eff"], yi, xerr=e["sig_tE_block"], fmt="o", color="C3" if n == "OGLE" else "C0", capsize=3)
    ax[0].errorbar(e["tE_eff"], yi, xerr=e["sig_tE_pairs"], fmt="none", color="k", elinewidth=2)
c = comb["KMT sites (fields fully correlated)"]
ax[0].axvspan(c["mean"] - c["sigma"], c["mean"] + c["sigma"], color="C0", alpha=0.15, label="KMT combined (sites)")
ax[0].axvline(TE, color="k", ls="--", lw=0.8, label="OGLE model")
ax[0].set_yticks(yy); ax[0].set_yticklabels(order)
ax[0].set_xlabel(r"$t_E^{\rm eff}$ [d]  (fixed $u_0$, model bias removed)")
ax[0].legend(fontsize=7, loc="lower right")
ax[0].set_title("OGLE-2019-BLG-0397 / KMT-2019-BLG-2433")
for yi, n in zip(yy, order):
    e = res[n]
    ax[1].errorbar(e["dt0"] * 24, yi, xerr=e["sig_t0_block"] * 24, fmt="o", color="C3" if n == "OGLE" else "C0", capsize=3)
ax[1].axvline(0, color="k", ls="--", lw=0.8)
ax[1].set_yticks(yy); ax[1].set_yticklabels([])
ax[1].set_xlabel(r"$t_0 - t_0^{\rm model}$ [h]")
fig.savefig("figures/partA/E1_cross_survey.pdf"); fig.savefig("figures/partA/E1_cross_survey.png", dpi=150)

print(json.dumps({n: {k: (round(v, 4) if isinstance(v, float) else v) for k, v in res[n].items()} for n in res}, indent=0))
print(json.dumps(robust, indent=0))
print(json.dumps(comb, indent=1))
