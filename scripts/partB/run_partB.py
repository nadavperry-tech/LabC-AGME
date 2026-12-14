"""Part B (plan 3.2): 2D grid fit of (t0, u0) for E1 with f_bl = 1 and tE fixed.

  python run_partB.py            # main run, tE ladder, figures, least-squares check, B5, B6
  python run_partB.py --sims     # also the B4 validation simulations (~3-4 min)

Outputs: results/partB/partB_E1.json, results/partB/partB_E1_grid.npz, results/partB/partB_E1_chi2_table.csv,
results/partB/partB_sims.json, figures/partB/partB_*.pdf/png
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import argparse
import json
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

from microlens import core, grid as G, fullcurve as FC

LEVELS_2D = {1.0: "1", 2.30: "2.30", 6.18: "6.18", 11.8: "11.8"}   # joint 68/95/99.7 % for 2 params; 1 = per-parameter 1 sigma
NAMES = ["t0", "u0"]


def search(fc, tE, y=None, log=None):
    y = fc.F if y is None else y
    p = fc.partA
    return G.nested_search(fc.t, y, fc.sF,
                           dict(t0=(p["t0"] - 5, p["t0"] + 5), u0=(0.5, 1.1)),
                           dict(tE=tE, f_bl=1.0, F_base=fc.F_base),
                           n=(41, 41), bounds=dict(u0=(1e-4, 5.0)), log=log)


def intervals(axes, chi2, level):
    return {k: G.interval(axes[k], G.profile_1d(chi2, a), level) for a, k in enumerate(NAMES)}


def display_grid(fc, tE, best, sig, nsig=6.0, n=201):
    axes = {k: np.linspace(best[k] - nsig * sig[k], best[k] + nsig * sig[k], n) for k in NAMES}
    t1 = time.perf_counter()
    chi2 = G.chi2_grid(fc.t, fc.F, fc.sF, axes, dict(tE=tE, f_bl=1.0, F_base=fc.F_base))
    return axes, chi2, time.perf_counter() - t1


def grid_moments(axes, chi2, scale):
    """Mean, sigma and correlation of the grid likelihood exp(-dchi2/(2 scale))."""
    X, Y = np.meshgrid(axes["t0"], axes["u0"], indexing="ij")
    L = np.exp(-(chi2 - chi2.min()) / (2 * scale))
    L /= L.sum()
    mx, my = (L * X).sum(), (L * Y).sum()
    sx, sy = np.sqrt((L * (X - mx) ** 2).sum()), np.sqrt((L * (Y - my) ** 2).sum())
    rho = (L * (X - mx) * (Y - my)).sum() / (sx * sy)
    return dict(mean_t0=mx, mean_u0=my, sd_t0=sx, sd_u0=sy, rho=rho)


def main_run(fc, out):
    tE = fc.partA["tE"]
    print(f"Main run: tE fixed = {tE:.3f} d (Part A), N = {len(fc.t)} points, F_base = {fc.F_base:.5f}")
    r = search(fc, tE, log=print)
    red = r["chi2_red"]
    axes, chi2, dt = display_grid(fc, tE, r["best"], r["sigma"])
    raw, scl = intervals(axes, chi2, 1.0), intervals(axes, chi2, red)
    mom_raw, mom_scl = grid_moments(axes, chi2, 1.0), grid_moments(axes, chi2, red)
    marg = {k: G.marginal_stats(axes[k], G.marginal_1d(chi2, a, red)) for a, k in enumerate(NAMES)}
    # slices through the best cell (fix one parameter, scan the other)
    i, j = np.unravel_index(np.argmin(chi2), chi2.shape)
    slices = dict(t0=G.interval(axes["t0"], chi2[:, j], red), u0=G.interval(axes["u0"], chi2[i, :], red))
    np.savez_compressed("results/partB/partB_E1_grid.npz", t0=axes["t0"] + fc.T_ref, u0=axes["u0"], chi2=chi2,
                        tE=tE, chi2_red=red)
    # CSV chi^2 table of the converged (finest) nested level: t0 columns, u0 rows (notebook)
    ax_f, c_f = r["axes"], r["chi2"]
    with open("results/partB/partB_E1_chi2_table.csv", "w") as f:
        f.write("u0\\t0," + ",".join(f"{x + fc.T_ref:.5f}" for x in ax_f["t0"]) + "\n")
        for jj, u in enumerate(ax_f["u0"]):
            f.write(f"{u:.6f}," + ",".join(f"{c:.3f}" for c in c_f[:, jj]) + "\n")
    out["main"] = dict(tE_fixed=tE, n_points=len(fc.t), window_ntE=fc.ntE, F_base=fc.F_base,
                       nested=dict(levels=r["levels"], converged=r["converged"],
                                   total_cells=r["total_cells"], total_runtime_s=r["total_runtime_s"]),
                       display_grid=dict(n=201, nsig=6, runtime_s=dt),
                       chi2_min=float(chi2.min()), chi2_red=red, dof=len(fc.t) - 2,
                       best={k: scl[k][0] for k in NAMES},
                       interval_raw={k: scl_to_list(raw[k]) for k in NAMES},
                       interval_rescaled={k: scl_to_list(scl[k]) for k in NAMES},
                       slice_rescaled={k: scl_to_list(slices[k]) for k in NAMES},
                       marginal_rescaled=marg, moments_raw=mom_raw, moments_rescaled=mom_scl)
    return r, axes, chi2


def scl_to_list(iv):
    b, lo, hi, a, c = iv
    return dict(best=b, lo=lo, hi=hi, minus=b - lo, plus=hi - b, open=bool(a or c))


def ladder(fc, out):
    """B1: tE ladder + continuous scan of chi2_min(tE)."""
    rungs = [("Part A (ours)", fc.partA["tE"]),
             ("Part A bias-corrected (D15)", fc.partA["tE"] - 0.6924),
             ("KMT/OGLE combined (cross-survey)", 22.54),
             ("OGLE EWS", fc.ogle["tE"])]
    rows = []
    for lab, tE in rungs:
        r = search(fc, tE)
        rows.append(dict(label=lab, tE=tE, chi2_min=r["chi2_min"], chi2_red=r["chi2_red"],
                         t0=r["best"]["t0"], u0=r["best"]["u0"], sig_t0=r["sigma"]["t0"], sig_u0=r["sigma"]["u0"],
                         runtime_s=r["total_runtime_s"]))
        print(f"  ladder {lab:34s} tE={tE:7.3f} chi2={r['chi2_min']:9.1f} red={r['chi2_red']:6.2f} "
              f"t0={r['best']['t0'] + fc.T_ref:.4f}±{r['sigma']['t0']:.4f} u0={r['best']['u0']:.5f}±{r['sigma']['u0']:.5f}")
    scan_tE = np.round(np.arange(18.0, 26.01, 0.1), 2)
    scan = [search(fc, tE) for tE in scan_tE]
    out["ladder"] = rows
    out["tE_scan"] = dict(tE=scan_tE.tolist(), chi2_min=[s["chi2_min"] for s in scan],
                          t0=[s["best"]["t0"] for s in scan], u0=[s["best"]["u0"] for s in scan])
    return rows, scan_tE, scan


def lsq_checks(fc, out):
    """B4 (second half): scipy least_squares vs grid; and tE free with f_bl = 1."""
    p = fc.partA
    f2 = lambda q: (core.flux_model(fc.t, q[0], q[1], p["tE"], 1.0, fc.F_base) - fc.F) / fc.sF
    t1 = time.perf_counter()
    r2 = least_squares(f2, [p["t0"], p["u0"]], x_scale=[0.1, 0.01])
    dt2 = time.perf_counter() - t1
    f3 = lambda q: (core.flux_model(fc.t, q[0], q[1], q[2], 1.0, fc.F_base) - fc.F) / fc.sF
    r3 = least_squares(f3, [p["t0"], p["u0"], p["tE"]], x_scale=[0.1, 0.01, 1.0])
    C3 = np.linalg.inv(r3.jac.T @ r3.jac)
    red3 = 2 * r3.cost / (len(fc.t) - 3)
    out["lsq_tE_fixed"] = dict(t0=r2.x[0], u0=r2.x[1], chi2=2 * r2.cost, runtime_s=dt2, nfev=r2.nfev)
    out["lsq_tE_free"] = dict(x=dict(zip(["t0", "u0", "tE"], r3.x.tolist())),
                              sig_rescaled=dict(zip(["t0", "u0", "tE"], np.sqrt(np.diag(C3) * red3).tolist())),
                              corr=(C3 / np.sqrt(np.outer(np.diag(C3), np.diag(C3)))).tolist(),
                              chi2=2 * r3.cost, chi2_red=red3)
    return r3


def lr_test(fc, q, label):
    """B5: weighted mean residual before vs after the peak (|t - t0| < 2 tE)."""
    t0, u0, tE = q
    res = (fc.F - core.flux_model(fc.t, t0, u0, tE, 1.0, fc.F_base)) / fc.sF
    red = np.sum(res ** 2) / (len(res) - 2)
    out = {}
    for side, m in (("before", (fc.t < t0) & (fc.t > t0 - 2 * tE)), ("after", (fc.t > t0) & (fc.t < t0 + 2 * tE))):
        w = 1 / fc.sF[m] ** 2
        r = fc.F[m] - core.flux_model(fc.t[m], t0, u0, tE, 1.0, fc.F_base)
        mu, s = np.sum(w * r) / np.sum(w), np.sqrt(red / np.sum(w))
        out[side] = dict(n=int(m.sum()), mean_resid=float(mu), sig=float(s), chi2_red_side=float(np.mean(res[m] ** 2)))
    d = out["before"]["mean_resid"] - out["after"]["mean_resid"]
    out["diff"] = float(d)
    out["diff_nsig"] = float(d / np.hypot(out["before"]["sig"], out["after"]["sig"]))
    out["label"] = label
    return out


# ------------------------------------------------------------------ figures
def fig_heatmap(fc, axes, chi2, red, partA, ogle, tE, fname):
    d_raw = chi2 - chi2.min()
    d_scl = d_raw / red
    X, Y = axes["t0"] + fc.T_ref - 2458600, axes["u0"]
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    im = ax.pcolormesh(X, Y, np.log10(1 + d_scl.T), cmap="viridis_r", shading="auto")
    cb = fig.colorbar(im, ax=ax)
    cb.set_label(r"$\log_{10}(1 + \Delta\chi^2/\chi^2_{\nu,\min})$")
    cs = ax.contour(X, Y, d_scl.T, levels=list(LEVELS_2D), colors=["w", "w", "0.85", "0.7"],
                    linewidths=[1.6, 1.0, 0.8, 0.8], linestyles=["-", "--", ":", ":"])
    ax.clabel(cs, fmt={k: v for k, v in LEVELS_2D.items()}, fontsize=7)
    ax.contourf(X, Y, d_raw.T, levels=[0, 1], colors=["red"], alpha=0.6)
    ax.contour(X, Y, d_raw.T, levels=[1], colors=["red"], linewidths=0.8)
    i = np.unravel_index(np.argmin(chi2), chi2.shape)
    ax.plot(X[i[0]], Y[i[1]], "r+", ms=10, mew=1.5, label="grid minimum")
    ax.set_xlabel(r"$t_0$ [HJD $-$ 2458600]")
    ax.set_ylabel(r"$u_0$")
    ax.set_title(rf"E1, $f_{{bl}}=1$, $t_E={tE:.2f}$ d fixed; $\chi^2_{{\min}}={chi2.min():.0f}$, $\chi^2_\nu={red:.2f}$",
                 fontsize=9)
    ax.plot([], [], color="red", lw=4, alpha=0.6, label=r"$\Delta\chi^2\leq1$ (raw)")
    ax.plot([], [], color="w", lw=1.6, label=r"rescaled $\Delta\chi^2/\chi^2_\nu$ = 1, 2.30, 6.18, 11.8")
    leg = ax.legend(fontsize=7, loc="upper left", facecolor="0.3", labelcolor="w", framealpha=0.7)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partB/{fname}.{ext}", dpi=200)
    plt.close(fig)


def fig_corner(fc, axes, chi2, red, ogle, fname):
    import corner
    X, Y = np.meshgrid(axes["t0"] + fc.T_ref - 2458600, axes["u0"], indexing="ij")
    w = np.exp(-(chi2 - chi2.min()) / (2 * red)).ravel()
    fig = corner.corner(np.column_stack([X.ravel(), Y.ravel()]), weights=w, bins=60, smooth=1.0,
                        labels=[r"$t_0$ [HJD$-$2458600]", r"$u_0$"], levels=(0.393, 0.865),
                        quantiles=[0.15865, 0.5, 0.84135], show_titles=True, title_fmt=".4f",
                        title_kwargs=dict(fontsize=8), plot_datapoints=False)
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partB/{fname}.{ext}", dpi=200)
    plt.close(fig)


def fig_slices(fc, axes, chi2, red, fname):
    i, j = np.unravel_index(np.argmin(chi2), chi2.shape)
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for a, (k, xs, sl, pr) in enumerate([("t0", axes["t0"] + fc.T_ref - 2458600, chi2[:, j], G.profile_1d(chi2, 0)),
                                         ("u0", axes["u0"], chi2[i, :], G.profile_1d(chi2, 1))]):
        axs[a].plot(xs, (sl - chi2.min()) / red, "C0-", label="slice (other fixed at best)")
        axs[a].plot(xs, (pr - chi2.min()) / red, "C1--", label="profile (other minimised)")
        axs[a].axhline(1, color="k", lw=0.6)
        axs[a].set_ylim(0, 6)
        axs[a].set_xlabel([r"$t_0$ [HJD$-$2458600]", r"$u_0$"][a])
        axs[a].set_ylabel(r"$\Delta\chi^2/\chi^2_\nu$")
    axs[0].legend(fontsize=7)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partB/{fname}.{ext}", dpi=200)
    plt.close(fig)


def fig_ladder(fc, scan_tE, scan, rows, r3, fname):
    fig, axs = plt.subplots(1, 3, figsize=(9.5, 2.9))
    c = np.array([s["chi2_min"] for s in scan])
    axs[0].plot(scan_tE, c, "k-")
    axs[0].set_yscale("log")
    axs[0].set_ylabel(r"$\chi^2_{\min}(t_E)$")
    axs[1].plot(scan_tE, [s["best"]["t0"] + fc.T_ref - 2458600 for s in scan], "k-")
    axs[1].set_ylabel(r"best $t_0$ [HJD$-$2458600]")
    axs[2].plot(scan_tE, [s["best"]["u0"] for s in scan], "k-")
    axs[2].set_ylabel(r"best $u_0$")
    mk = ["o", "s", "^", "D"]
    for a in axs:
        a.set_xlabel(r"fixed $t_E$ [d]")
        a.axvline(r3.x[2], color="0.6", ls=":", lw=1)
    for m, row in zip(mk, rows):
        axs[0].plot(row["tE"], row["chi2_min"], m, label=row["label"])
        axs[1].plot(row["tE"], row["t0"] + fc.T_ref - 2458600, m)
        axs[2].plot(row["tE"], row["u0"], m)
    axs[0].legend(fontsize=6)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partB/{fname}.{ext}", dpi=200)
    plt.close(fig)


def fig_lightcurve(fc, best_main, r3, fname):
    tt = np.linspace(fc.t.min(), fc.t.max(), 2000)
    tE = fc.partA["tE"]
    m1 = core.flux_model(tt, best_main["t0"], best_main["u0"], tE, 1.0, fc.F_base)
    m2 = core.flux_model(tt, *r3.x, 1.0, fc.F_base)
    fig, axs = plt.subplots(2, 1, figsize=(6.4, 4.6), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.3]))
    x = fc.t + fc.T_ref - 2458600
    axs[0].errorbar(x, fc.F, fc.sF, fmt=".", ms=2, color="0.4", elinewidth=0.5, label="OGLE-IV I")
    axs[0].plot(tt + fc.T_ref - 2458600, m1, "C3-", lw=1.2, label=rf"grid best, $t_E={tE:.2f}$ d fixed")
    axs[0].plot(tt + fc.T_ref - 2458600, m2, "C0--", lw=1.0, label=rf"$t_E$ free ($f_{{bl}}=1$): {r3.x[2]:.2f} d")
    axs[0].set_ylabel(r"$F/F_{I_{bl}}$")
    axs[0].legend(fontsize=7)
    for q, col in ((dict(t0=best_main["t0"], u0=best_main["u0"], tE=tE), "C3"),
                   (dict(t0=r3.x[0], u0=r3.x[1], tE=r3.x[2]), "C0")):
        r = fc.F - core.flux_model(fc.t, q["t0"], q["u0"], q["tE"], 1.0, fc.F_base)
        # nightly weighted means of the residuals, for readability
        night = np.floor(fc.t - 0.5)
        un = np.unique(night)
        rm = np.array([np.average(r[night == n], weights=1 / fc.sF[night == n] ** 2) for n in un])
        tm = np.array([fc.t[night == n].mean() for n in un])
        axs[1].plot(tm + fc.T_ref - 2458600, rm, ".", color=col, ms=4)
    axs[1].axhline(0, color="k", lw=0.6)
    axs[1].set_ylabel("resid.\n(nightly)")
    axs[1].set_xlabel(r"HJD $-$ 2458600")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partB/{fname}.{ext}", dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ B4 simulations
def sims(fc, truth, n_cov=1000, n_bias=300, seed=2019):
    rng = np.random.default_rng(seed)
    scale_real = None
    model_true = core.flux_model(fc.t, truth["t0"], truth["u0"], truth["tE"], 1.0, fc.F_base)
    cases = [("reported sigma, tE correct", 1.0, 1.00, n_cov),
             ("realistic noise, tE correct", None, 1.00, n_cov)]
    for f in (0.90, 0.95, 1.05, 1.10, 1.144):
        cases.append((f"realistic noise, tE x {f}", None, f, n_bias))
    out = []
    for lab, ns, fac, nr in cases:
        ns = truth["noise_scale"] if ns is None else ns
        t1 = time.perf_counter()
        rec = np.empty((nr, 2, 7))
        for k in range(nr):
            y = model_true + ns * fc.sF * rng.standard_normal(len(fc.t))
            r = search(fc, truth["tE"] * fac, y=y)
            for a, name in enumerate(NAMES):
                pr = G.profile_1d(r["chi2"], a)
                b, lo, hi, *_ = G.interval(r["axes"][name], pr, 1.0)
                _, los, his, *_ = G.interval(r["axes"][name], pr, max(r["chi2_red"], 1.0))
                rec[k, a] = [b, lo, hi, los, his, r["chi2_red"], r["total_runtime_s"]]
        dt = time.perf_counter() - t1
        row = dict(case=lab, noise_scale=ns, tE_factor=fac, n_real=nr, runtime_s=dt)
        for a, name in enumerate(NAMES):
            tr = truth[name]
            b = rec[:, a, 0]
            row[name] = dict(bias=float(b.mean() - tr), bias_err=float(b.std(ddof=1) / np.sqrt(nr)),
                             scatter=float(b.std(ddof=1)),
                             mean_halfwidth_raw=float(np.mean(rec[:, a, 2] - rec[:, a, 1]) / 2),
                             mean_halfwidth_rescaled=float(np.mean(rec[:, a, 4] - rec[:, a, 3]) / 2),
                             cover_raw=float(np.mean((rec[:, a, 1] <= tr) & (tr <= rec[:, a, 2]))),
                             cover_rescaled=float(np.mean((rec[:, a, 3] <= tr) & (tr <= rec[:, a, 4]))))
        row["mean_chi2_red"] = float(rec[:, 0, 5].mean())
        print(f"  sim {lab:32s} n={nr} {dt:5.1f}s  " + "  ".join(
            f"{n}: bias={row[n]['bias']:+.5f}±{row[n]['bias_err']:.5f} sd={row[n]['scatter']:.5f} "
            f"cov raw={row[n]['cover_raw']:.3f} resc={row[n]['cover_rescaled']:.3f}" for n in NAMES) +
            f"  <chi2_red>={row['mean_chi2_red']:.2f}")
        out.append(row)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", action="store_true")
    ap.add_argument("--ntE", type=float, default=3.0)
    a = ap.parse_args()
    fc = FC.load("E1", ntE=a.ntE)
    out = dict(event=fc.name, T_ref=fc.T_ref, partA=fc.partA, ogle=fc.ogle)
    r, axes, chi2 = main_run(fc, out)
    rows, scan_tE, scan = ladder(fc, out)
    r3 = lsq_checks(fc, out)
    print("  lsq tE fixed:", out["lsq_tE_fixed"])
    print("  lsq tE free :", out["lsq_tE_free"]["x"], out["lsq_tE_free"]["sig_rescaled"], out["lsq_tE_free"]["chi2_red"])
    m = out["main"]["best"]
    out["B5"] = [lr_test(fc, (m["t0"], m["u0"], fc.partA["tE"]), "main (tE fixed, Part A)"),
                 lr_test(fc, tuple(r3.x), "tE free, f_bl = 1")]
    for b in out["B5"]:
        print(f"  B5 {b['label']}: before={b['before']['mean_resid']:+.5f}±{b['before']['sig']:.5f} "
              f"after={b['after']['mean_resid']:+.5f}±{b['after']['sig']:.5f} diff={b['diff_nsig']:+.2f} sigma")
    out["B6"] = {k: dict(partA=fc.partA[k], partA_sig=fc.partA["sig_" + k], grid=m[k],
                         grid_sig=out["main"]["interval_rescaled"][k]["minus"] * 0.5 +
                         out["main"]["interval_rescaled"][k]["plus"] * 0.5) for k in NAMES}
    for k in NAMES:
        b6 = out["B6"][k]
        b6["nsig"] = abs(b6["grid"] - b6["partA"]) / np.hypot(b6["partA_sig"], b6["grid_sig"])
        og = fc.ogle
        b6["nsig_ogle"] = abs(b6["grid"] - og[k]) / np.hypot(b6["grid_sig"], og["sig_" + k])
    print("  B6:", json.dumps(out["B6"], indent=None))
    red = out["main"]["chi2_red"]
    fig_heatmap(fc, axes, chi2, red, fc.partA, fc.ogle, fc.partA["tE"], "partB_E1_heatmap")
    fig_corner(fc, axes, chi2, red, fc.ogle, "partB_E1_corner")
    fig_slices(fc, axes, chi2, red, "partB_E1_slices")
    fig_ladder(fc, scan_tE, scan, rows, r3, "partB_E1_tE_ladder")
    fig_lightcurve(fc, m, r3, "partB_E1_lightcurve")
    # the same heat map at the tE the full curve prefers, for comparison
    rr = search(fc, float(r3.x[2]))
    ax2, c2, _ = display_grid(fc, float(r3.x[2]), rr["best"], rr["sigma"])
    fig_heatmap(fc, ax2, c2, rr["chi2_red"], fc.partA, fc.ogle, float(r3.x[2]), "partB_E1_heatmap_tEfree")
    if a.sims:
        truth = dict(t0=float(r3.x[0]), u0=float(r3.x[1]), tE=float(r3.x[2]),
                     noise_scale=float(np.sqrt(out["lsq_tE_free"]["chi2_red"])))
        out["B4_truth"] = truth
        out["B4"] = sims(fc, truth)
    json.dump(out, open("results/partB/partB_E1.json", "w"), indent=1, default=float)
    print("done")
