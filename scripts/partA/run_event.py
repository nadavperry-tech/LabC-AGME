"""Part A, one event end to end.

    python run_event.py configs/E1_OGLE-2019-BLG-0397.json
    python run_event.py configs/E2_OGLE-2019-BLG-0888.json --fbl 1   # D10 comparison run

Writes results/<tag>.json and figures/<tag>_*.pdf|png.
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import argparse, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from microlens import pipeline as P, core

ap = argparse.ArgumentParser()
ap.add_argument("config")
ap.add_argument("--fbl", type=float, default=None, help="override f_bl (fixed, no uncertainty)")
ap.add_argument("--nboot", type=int, default=None)
a = ap.parse_args()

cfg = P.load_config(a.config)
og = cfg["ogle"]
ev = P.prepare(cfg)
if a.fbl is None:
    f_bl, sig_f = og["fbl"][0], (og["fbl"][1] if cfg["fbl_mode"] == "gauss" else 0.0)
    tag = cfg["name"]
else:
    f_bl, sig_f = a.fbl, 0.0
    tag = f"{cfg['name']}_fbl{a.fbl:g}"
n_boot = a.nboot or cfg["n_boot"]

# ---- single fit + analytic errors
fit = P.fit_event(ev, f_bl, sig_f)

# ---- outlier / seeing diagnostics (D12): no clipping, just report
tau = ev.t[ev.win] - ev.t_ref
model = np.polyval(fit["c"][::-1], tau)
pull = (ev.F[ev.win] - model) / ev.sF[ev.win]
rho, p_rho = stats.spearmanr(ev.seeing[ev.win], pull)
diag = dict(n_pull_gt3=int((np.abs(pull) > 3).sum()), n_pull_gt5=int((np.abs(pull) > 5).sum()),
            max_abs_pull=float(np.abs(pull).max()), spearman_seeing_resid=float(rho), p=float(p_rho),
            baseline_seasons=ev.extra["seasons"], sig_Fb_sys=ev.extra["sig_Fb_sys"],
            n_dropped_rows=ev.extra["n_dropped"])

# ---- bootstrap
b = P.bootstrap(ev.t, ev.F, ev.sF, ev.win, ev.base, ev.t_ref, f_bl, sig_f, n_boot=n_boot,
                seed=cfg["seed"], sig_Fb_sys=ev.extra["sig_Fb_sys"])
summ = {q: P.summarize(b[q]) for q in ("t0", "u0", "tE")}

# ---- model bias at the chosen k from S2 (D15) and OGLE comparison (D4)
s2 = json.load(open("results/partA/S2_window_scan.json"))[cfg["name"]]["1.0"]
row = min(s2["rows"], key=lambda r: abs(r["k"] - ev.extra["k"]))
bias = dict(zip(["t0", "u0", "tE"], row["bias0"])) if a.fbl is None else None
key = dict(t0="Tmax", u0="umin", tE="tau")
comp = {}
for q in ("t0", "u0", "tE"):
    mu, s = summ[q]["mu"], summ[q]["sigma"]
    po, so = og[key[q]]
    d = dict(ours=mu, sigma_boot=s, sigma_an=fit["sig"][q], sigma_an_scaled=fit["sig_scaled"][q],
             ogle=po, sigma_ogle=so, nsigma_stat=float(P.nsigma(mu, s, po, so)))
    if bias is not None:
        d["model_bias"] = bias[q]
        d["nsigma_stat+sys"] = float(abs(mu - po) / np.sqrt(s ** 2 + so ** 2 + bias[q] ** 2))
    comp[q] = d

out = dict(event=cfg["name"], role=cfg["role"], f_bl=f_bl, sig_f=sig_f, k=ev.extra["k"],
           half_width_days=ev.half_width, n_boot=n_boot, reject_frac=b["reject_frac"],
           fit={kk: (v.tolist() if isinstance(v, np.ndarray) else v) for kk, v in fit.items()},
           diagnostics=diag, comparison=comp,
           summary={q: {kk: v for kk, v in s.items() if kk not in ("edges", "counts")} for q, s in summ.items()})
json.dump(out, open(f"results/partA/{tag}.json", "w"), indent=1)
np.savez_compressed(f"results/partA/{tag}_bootstrap.npz", **{q: b[q] for q in ("t0", "u0", "tE", "f_bl")})

# ---- figures
plt.rcParams.update({"font.size": 9, "savefig.bbox": "tight"})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partA/{tag}_{name}.{ext}", dpi=150)
    plt.close(fig)


# light curve: wide view + zoom with fit and residuals
t0g, u0g, tEg = og["Tmax"][0], og["umin"][0], og["tau"][0]
fig = plt.figure(figsize=(9, 5.2))
gs = fig.add_gridspec(3, 2, height_ratios=[3, 1.1, 0.0001], hspace=0.05, wspace=0.25)
ax0 = fig.add_subplot(gs[0, 0])
m = np.abs(ev.t - t0g) < 4 * tEg
ax0.errorbar(ev.t[m] - 2450000, ev.F[m], ev.sF[m], fmt=".", ms=2, color="0.5", elinewidth=0.5)
tt = np.linspace(t0g - 4 * tEg, t0g + 4 * tEg, 800)
ax0.plot(tt - 2450000, core.flux_model(tt, t0g, u0g, tEg, og["fbl"][0], 1.0), "k-", lw=0.8, label="OGLE model")
ax0.axvspan(ev.t_ref - ev.half_width - 2450000, ev.t_ref + ev.half_width - 2450000, color="C0", alpha=0.15, label="fit window")
ax0.set_xlabel("HJD − 2450000"); ax0.set_ylabel(r"$F/F(I_{\rm bl})$"); ax0.legend(fontsize=7)
ax0.set_title(cfg["name"])
ax1 = fig.add_subplot(gs[0, 1]); ax2 = fig.add_subplot(gs[1, 1], sharex=ax1)
mz = np.abs(ev.t - ev.t_ref) < 2.5 * ev.half_width
ax1.errorbar(ev.t[mz] - ev.t_ref, ev.F[mz], ev.sF[mz], fmt=".", ms=3, color="0.6", elinewidth=0.5)
ax1.errorbar(tau, ev.F[ev.win], ev.sF[ev.win], fmt=".", ms=3, color="C0", elinewidth=0.6)
xx = np.linspace(-ev.half_width, ev.half_width, 200)
ax1.plot(xx, np.polyval(fit["c"][::-1], xx), "C3-", lw=1.2, label=r"parabola, $\chi^2/\nu$=%.2f" % fit["chi2_red"])
xz = np.linspace(-2.5 * ev.half_width, 2.5 * ev.half_width, 400)
ax1.plot(xz, core.flux_model(xz + ev.t_ref, t0g, u0g, tEg, og["fbl"][0], 1.0), "k-", lw=0.8)
ax1.legend(fontsize=7); ax1.set_ylabel("flux"); plt.setp(ax1.get_xticklabels(), visible=False)
ax2.errorbar(tau, ev.F[ev.win] - model, ev.sF[ev.win], fmt=".", ms=3, color="C0", elinewidth=0.6)
ax2.axhline(0, color="k", lw=0.6); ax2.set_xlabel(r"$t - T_{\max}^{\rm OGLE}$ [d]"); ax2.set_ylabel("resid.")
save(fig, "lightcurve")

# bootstrap histograms (meeting-2 deliverable)
lab = dict(t0=r"$t_0$ − 2458000 [HJD]", u0=r"$u_0$", tE=r"$t_E$ [d]")
off = dict(t0=2458000.0, u0=0.0, tE=0.0)
fig, axs = plt.subplots(1, 3, figsize=(11, 3))
for ax, q in zip(axs, ("t0", "u0", "tE")):
    s = summ[q]; e = s["edges"] - off[q]; c = s["counts"]
    ax.stairs(c, e, fill=True, color="0.8")
    xg = np.linspace(e[0], e[-1], 400)
    A, mu, sg = s["gauss_popt"]
    ax.plot(xg, A * np.exp(-0.5 * ((xg - (mu - off[q])) / sg) ** 2), "C3-", lw=1)
    ax.axvline(comp[q]["ogle"] - off[q], color="k", ls="--", lw=0.8, label="OGLE")
    fmt = "%.3f" if q != "u0" else "%.4f"
    ax.set_title(("%s = " + fmt + r" $\pm$ " + fmt) % (q, s["mu"] - off[q], s["sigma"]), fontsize=9)
    ax.set_xlabel(lab[q]); ax.legend(fontsize=7)
axs[0].set_ylabel(f"counts  (N_B = {n_boot})")
fig.suptitle(f"{cfg['name']}  ($f_{{bl}}$ = {f_bl:g}" + (f" ± {sig_f:g})" if sig_f else ")"), fontsize=10, y=1.04)
save(fig, "bootstrap_hist")

print(json.dumps(dict(event=tag, chi2r=round(fit["chi2_red"], 2), n_win=fit["n_win"], n_left=fit["n_left"],
                      reject=b["reject_frac"], diag={k: diag[k] for k in ("n_pull_gt3", "n_pull_gt5", "max_abs_pull", "spearman_seeing_resid", "p")},
                      comp={q: {k: round(v, 5) for k, v in d.items()} for q, d in comp.items()},
                      skew={q: round(summ[q]["skew"], 2) for q in summ},
                      median_1684={q: [round(summ[q][k], 4) for k in ("median", "p16", "p84")] for q in summ}), indent=1))
