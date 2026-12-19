"""Part C (plan 3.3): 4D grid fit (t0, u0, tE, f_bl) for E1 and E2, f_bl free.

  python run_partC.py            # both events
  python run_partC.py E2         # one event

F_base is fixed to the Part A value; OGLE's f_bl is not used anywhere (C1).
Checks: exact 3D grid with f_bl profiled analytically (C2), scipy least_squares,
F_base +-1 sigma and window +-2/+-4 tE sensitivity (least_squares).
Outputs: results/partC/partC_<E>.json, results/partC/partC_<E>_grid.npz, figures/partC/partC_<E>_corner.*
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

from microlens import core, grid as G, fullcurve as FC

NAMES = ["t0", "u0", "tE", "f_bl"]
LABELS = [r"$t_0$ [HJD$-T_{\rm ref}$]", r"$u_0$", r"$t_E$ [d]", r"$f_{bl}$"]


def lsq(fc, F_base=None, mask=None, fit=False):
    """scipy least_squares cross-check; fit=True adds F_base as a 5th parameter."""
    F_base = fc.F_base if F_base is None else F_base
    m = np.ones(len(fc.t), bool) if mask is None else mask
    t, y, s = fc.t[m], fc.F[m], fc.sF[m]
    p = fc.partA
    if fit:
        f = lambda q: (core.flux_model(t, *q[:4], F_base=q[4]) - y) / s
        x0, xs, nm = [p["t0"], 0.5, p["tE"], 0.8, F_base], [0.1, 0.01, 1, 0.05, 0.001], NAMES + ["F_base"]
    else:
        f = lambda q: (core.flux_model(t, *q, F_base=F_base) - y) / s
        x0, xs, nm = [p["t0"], 0.5, p["tE"], 0.8], [0.1, 0.01, 1, 0.05], NAMES
    r = least_squares(f, x0, x_scale=xs)
    C = np.linalg.inv(r.jac.T @ r.jac)
    red = 2 * r.cost / (len(t) - len(x0))
    return dict(x=dict(zip(nm, r.x.tolist())), sig=dict(zip(nm, np.sqrt(np.diag(C) * red).tolist())),
                corr=(C / np.sqrt(np.outer(np.diag(C), np.diag(C)))).tolist(), chi2=2 * r.cost, chi2_red=red,
                n=int(m.sum()))


def run(key, mode):
    """mode: "fixed" = F_base fixed to the Part A all-season mean (plan);
    "free" = F_base fitted in every cell (closed form)."""
    fit = mode == "free"
    tag = f"{key}_{mode}"
    fc = FC.load(key)
    p = fc.partA
    print(f"\n=== {key} {fc.name}: N={len(fc.t)}  F_base={fc.F_base:.5f}  T_ref={fc.T_ref}")
    ranges = dict(t0=(p["t0"] - 3, p["t0"] + 3), u0=(0.05, 1.5), tE=(5.0, 60.0), f_bl=(0.05, 1.3))
    bounds = dict(u0=(1e-3, 5.0), tE=(1.0, 300.0), f_bl=(0.01, 3.0))
    t1 = time.perf_counter()
    r = G.nested_search(fc.t, fc.F, fc.sF, ranges, dict(F_base=fc.F_base), n=(15, 21), n_final=41,
                        bounds=bounds, max_levels=25, log=print, fit_F_base=fit)
    print(f"  nested total: {r['total_cells']:,} cells, {r['total_runtime_s']:.1f} s, converged={r['converged']}")
    red = r["chi2_red"]
    best, sig = r["best"], r["sigma"]

    # C2: exact 3D grid with f_bl profiled analytically, on the converged axes
    ax3 = {k: r["axes"][k] for k in NAMES[:3]}
    t2 = time.perf_counter()
    c3, fb3, Fb3 = G.profile_fbl(fc.t, fc.F, fc.sF, ax3, fc.F_base, fit_F_base=fit)
    dt3 = time.perf_counter() - t2
    i3 = np.unravel_index(np.argmin(c3), c3.shape)
    prof3 = dict(chi2_min=float(c3.min()), runtime_s=dt3,
                 best={**{k: float(ax3[k][i]) for k, i in zip(NAMES[:3], i3)}, "f_bl": float(fb3[i3]), "F_base": float(Fb3[i3])})
    print(f"  3D profiled (f_bl analytic): chi2min={c3.min():.3f} vs 4D {r['chi2_min']:.3f}; best {prof3['best']}")

    # Step 2 (degeneracy-aligned grids). u0, tE and f_bl are >99% correlated,
    # so an axis-aligned grid cannot resolve the narrow valley at a useful
    # resolution. Orient the grid with the local chi^2 curvature (numerical
    # Hessian at the nested-search minimum) and evaluate chi^2 exactly there.
    x0 = np.array([best[k] for k in NAMES])
    t2 = time.perf_counter()
    C = G.hessian_cov(fc.t, fc.F, fc.sF, x0, 0.3 * np.array([sig[k] for k in NAMES]), fc.F_base, fit)
    nsig_prof = 3.0 * np.sqrt(max(red, 1.0))          # covers the rescaled interval
    prof, prof_raw, res = {}, {}, {}
    pr_curves = {}
    gmin = r["chi2_min"]
    for i, k in enumerate(NAMES):
        xk, pk = G.conditional_profile(fc.t, fc.F, fc.sF, x0, C, i, fc.F_base, fit, nsig=nsig_prof,
                                       n_k=61, n_z=29, zmax=6.0)
        pr_curves[k] = (xk, pk)
        gmin = min(gmin, pk.min())
    for k in NAMES:
        xk, pk = pr_curves[k]
        pk = pk - pk.min() + gmin                      # common minimum
        prof[k] = G.interval(xk, pk, red)
        prof_raw[k] = G.interval(xk, pk, 1.0)
    dtp = time.perf_counter() - t2
    # 4D aligned grid for the marginalised posterior / corner plot (rescaled errors).
    # The Hessian at the minimum underestimates the valley length (the chi^2 is
    # flatter than a parabola near the floor; for E1 by a factor ~2.2 in sigma),
    # so a box sized from it alone cuts the tails and narrows the marginal.
    # Widen the box until it covers nsig profile sigmas on every axis.
    nsig, n = 4.5, 35
    ratio = [0.5 * (prof[k][2] - prof[k][1]) / np.sqrt(C[i, i] * max(red, 1.0)) for i, k in enumerate(NAMES)]
    box_scale = max(1.0, max(ratio)) ** 2
    C = C * box_scale
    t2 = time.perf_counter()
    S, chi2 = G.aligned_grid(fc.t, fc.F, fc.sF, x0, C * max(red, 1.0), fc.F_base, fit, nsig=nsig, n=n)
    dtd = time.perf_counter() - t2
    w = np.exp(-(chi2 - chi2.min()) / (2 * red))
    w /= w.sum()
    print(f"  aligned grids: profiles 4 x 61 x 29^3 in {dtp:.1f} s; 4D {n}^4 = {chi2.size:,} cells in {dtd:.1f} s; "
          f"chi2min profiles={gmin:.3f} aligned={chi2.min():.3f} nested={r['chi2_min']:.3f}")
    red = gmin / (len(fc.t) - 4)
    for i, k in enumerate(NAMES):
        b, lo, hi, o1, o2 = prof[k]
        q = G.weighted_quantiles(S[:, i], w)
        res[k] = dict(best=b, lo=lo, hi=hi, minus=b - lo, plus=hi - b, open=bool(o1 or o2),
                      sig=0.5 * (hi - lo), raw_sig=0.5 * (prof_raw[k][2] - prof_raw[k][1]),
                      marg_median=q[1], marg_p16=q[0], marg_p84=q[2], nested_best=best[k], nested_sig=sig[k])
    mu = w @ S
    cov = (S - mu).T @ ((S - mu) * w[:, None])
    corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
    q = G.weighted_quantiles(S[:, 1] * S[:, 2], w)
    derived = dict(u0tE=dict(median=q[1], p16=q[0], p84=q[2],
                             rel_sig=0.5 * (q[2] - q[0]) / q[1],
                             rel_sig_tE=res["tE"]["sig"] / res["tE"]["best"]))
    axes = {k: (S[:, i].min(), S[:, i].max()) for i, k in enumerate(NAMES)}
    np.savez_compressed(f"results/partC/partC_{tag}_profiles.npz", **{f"{k}_x": pr_curves[k][0] for k in NAMES},
                        **{f"{k}_chi2": pr_curves[k][1] for k in NAMES}, C_hessian=C)
    # Nsigma against OGLE (D4); f_bl only meaningful where OGLE fitted it
    nsg = {}
    for k in NAMES:
        og, sog = fc.ogle[k], fc.ogle["sig_" + k]
        nsg[k] = abs(res[k]["best"] - og) / np.hypot(res[k]["sig"], sog)
    L = lsq(fc, fit=fit)
    sens = {}
    if not fit:
        sens = dict(F_base_plus=lsq(fc, fc.F_base + fc.sig_F_base)["x"], F_base_minus=lsq(fc, fc.F_base - fc.sig_F_base)["x"])
    for ntE in (2.0, 4.0):
        fc2 = FC.load(key, ntE=ntE)
        sens[f"window_{ntE:g}tE"] = lsq(fc2, fit=fit)["x"]
    Fb_best = G.best_F_base(fc.t, fc.F, fc.sF, *[best[k] for k in NAMES]) if fit else fc.F_base
    res["F_base"] = dict(best=Fb_best, sig=L["sig"].get("F_base", fc.sig_F_base), fitted=fit)
    out = dict(event=fc.name, key=key, F_base_mode=mode, T_ref=fc.T_ref, n_points=len(fc.t), F_base=fc.F_base, sig_F_base=fc.sig_F_base,
               nested=dict(levels=r["levels"], converged=r["converged"], total_cells=r["total_cells"],
                           total_runtime_s=r["total_runtime_s"], wall_s=time.perf_counter() - t1,
                           first_ranges=ranges),
               chi2_min=r["chi2_min"], chi2_red=red, dof=len(fc.t) - 4,
               result=res, nsigma_ogle=nsg, ogle=fc.ogle, partA=fc.partA,
               corr_marginal=corr.tolist(), derived=derived, profiled3D=prof3,
               aligned_grid=dict(n=n, nsig=nsig, box_scale=box_scale, runtime_s=dtd, cells=int(chi2.size), profile_runtime_s=dtp,
                                 hessian_cov=C.tolist()),
               lsq=L, sensitivity=sens)
    np.savez_compressed(f"results/partC/partC_{tag}_grid.npz", points=S, chi2=chi2, chi2_red=red, T_ref=fc.T_ref,
                        names=np.array(NAMES))
    json.dump(out, open(f"results/partC/partC_{tag}.json", "w"), indent=1, default=float)
    print("  result:")
    print(f"   F_base {res['F_base']}")
    for k in NAMES:
        print(f"   {k:5s} {res[k]['best']:.5f} -{res[k]['minus']:.5f} +{res[k]['plus']:.5f} "
              f"(raw ±{res[k]['raw_sig']:.5f}; marg {res[k]['marg_median']:.5f} [{res[k]['marg_p16']:.5f},{res[k]['marg_p84']:.5f}])"
              f"  OGLE {fc.ogle[k]:.4f}±{fc.ogle['sig_' + k]:.4f}  Nσ={nsg[k]:.2f}  lsq {L['x'][k]:.5f}±{L['sig'][k]:.5f}")
    print("   u0*tE:", derived["u0tE"])
    print("   sensitivity:", json.dumps(sens))
    # corner plot: draw samples from the lattice weights and jitter each one
    # uniformly inside its (rotated) cell, so histograms do not alias the lattice
    rng = np.random.default_rng(4)
    Lc = np.linalg.cholesky(C * max(red, 1.0))
    dz = 2 * nsig / (n - 1)
    idx = rng.choice(len(w), 400000, p=w)
    samp = S[idx] + ((rng.random((len(idx), 4)) - 0.5) * dz) @ Lc.T
    np.save(f"results/partC/partC_{tag}_samples.npy", samp.astype(np.float32))
    fig_corner(fc, samp, np.ones(len(samp)), axes, tag)
    fig_lc(fc, res, tag, fit)
    return out


def _rng(x):
    return (x.min(), x.max())


def fig_corner(fc, S, w, axes, key):
    import corner
    keep = np.ones(len(w), bool)
    S2 = S[keep].copy()
    S2[:, 0] = S2[:, 0]
    truths = [fc.ogle["t0"], fc.ogle["u0"], fc.ogle["tE"], fc.ogle["f_bl"]]
    fig = corner.corner(S2, weights=w[keep], bins=30, smooth=1.0,
                        range=[_rng(S[keep][:, i]) for i in range(4)],
                        labels=[LABELS[0].replace(r"T_{\rm ref}", f"{fc.T_ref:.0f}")] + LABELS[1:],
                        levels=(0.393, 0.865), quantiles=[0.15865, 0.5, 0.84135], show_titles=True,
                        title_fmt=".3f", title_kwargs=dict(fontsize=8), plot_datapoints=False,
                        truths=truths, truth_color="C3", label_kwargs=dict(fontsize=9))
    fig.suptitle(f"{key.replace('_', ', F_base ')} ({fc.name})\n4D grid, marginalised posterior\nred = OGLE EWS values", fontsize=10, x=0.62, y=0.80, ha="left")
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partC/partC_{key}_corner.{ext}", dpi=200)
    plt.close(fig)


def fig_lc(fc, res, key, fit):
    q = [res[k]["best"] for k in NAMES]
    Fb = res["F_base"]["best"]
    tt = np.linspace(fc.t.min(), fc.t.max(), 2000)
    fig, axs = plt.subplots(2, 1, figsize=(6.4, 4.4), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.2]))
    axs[0].errorbar(fc.t, fc.F, fc.sF, fmt=".", ms=2, color="0.4", elinewidth=0.5, label="OGLE-IV I")
    axs[0].plot(tt, core.flux_model(tt, *q, F_base=Fb), "C3-", lw=1.1, label="4D grid best")
    axs[0].set_ylabel(r"$F/F_{I_{bl}}$")
    axs[0].legend(fontsize=7)
    r = fc.F - core.flux_model(fc.t, *q, F_base=Fb)
    axs[1].plot(fc.t, r, ".", ms=2, color="0.4")
    axs[1].axhline(0, color="k", lw=0.6)
    axs[1].set_xlabel(f"HJD $-$ {fc.T_ref:.0f}")
    axs[1].set_ylabel("resid.")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partC/partC_{key}_lightcurve.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    args = sys.argv[1:]
    modes = [a for a in args if a in ("fixed", "free")] or ["free", "fixed"]
    keys = [a for a in args if a in ("E1", "E2")] or ["E1", "E2"]
    for k in keys:
        for m in modes:
            run(k, m)
