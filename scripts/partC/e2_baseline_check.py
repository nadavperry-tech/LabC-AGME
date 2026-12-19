"""Is E2's higher 2019 baseline a flat season offset or the event's own wings?

Fit a point-lens model to the WHOLE 2019 season of E2 twice: (a) F_base
fitted, (b) F_base fixed to the 2016-2018 median. If the 2019 excess were
magnification in the wings of a longer event, (b) would fit as well as (a)
with a longer tE. If it is a flat offset, (b) leaves residuals that are flat
and positive far from the peak and negative in the near wings.
Outputs: results/partC/e2_baseline_check.json, figures/partC/e2_baseline_check.{pdf,png}
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]
_sys.path.insert(0, str(_ROOT)); _os.chdir(_ROOT)
import json
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

I_REF, T_REF = 16.816, 2458670.0
d = np.loadtxt("data/OGLE2019_BLG0888_phot.dat")
t, I, e = d[:, 0], d[:, 1], d[:, 2]
F = 10 ** (-0.4 * (I - I_REF)); sF = 0.4 * np.log(10) * F * e
season = np.floor((t - 2457389.5) / 365.25).astype(int) + 2016


def A(u):
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


def model(p, tt, Fb):
    t0, u0, tE, fbl = p[:4]
    Fb = p[4] if Fb is None else Fb
    return Fb * (fbl * A(np.sqrt(u0 ** 2 + ((tt - T_REF - t0) / tE) ** 2)) + 1 - fbl)


def fit(mask, Fb, p0):
    r = least_squares(lambda p: (F[mask] - model(p, t[mask], Fb)) / sF[mask], p0, x_scale="jac")
    chi2 = 2 * r.cost; dof = int(mask.sum()) - len(p0)
    C = np.linalg.inv(r.jac.T @ r.jac) * chi2 / dof
    return dict(x=r.x.tolist(), sig=np.sqrt(np.diag(C)).tolist(), chi2=chi2, dof=dof, chi2_red=chi2 / dof)


F_prev = float(np.median(F[season < 2019]))
per_season = {int(y): float(np.median(F[(season == y) & (np.abs(t - T_REF) > 60)])) for y in range(2016, 2020)}
s19 = season == 2019
fits = {"F_base fitted": fit(s19, None, [-1.86, 0.65, 15.8, 0.9, 1.02]),
        "F_base = 2016-18 level": fit(s19, F_prev, [-1.86, 0.32, 27.0, 0.32])}
bins = np.array([-150, -120, -90, -60, -40, -20, -8, 8, 20, 40, 60, 90, 120])
binned = {}
for lab, fr in fits.items():
    Fb = None if lab == "F_base fitted" else F_prev
    r = F - model(np.array(fr["x"]), t, Fb)
    tc, mu, er = [], [], []
    for a, b in zip(bins[:-1], bins[1:]):
        m = s19 & (t - T_REF >= a) & (t - T_REF < b)
        if m.sum() < 4:
            continue
        w = 1 / sF[m] ** 2
        tc.append(0.5 * (a + b)); mu.append(float((r[m] * w).sum() / w.sum()))
        er.append(float(np.sqrt(fr["chi2_red"] / w.sum())))     # rescaled error of the bin mean
    binned[lab] = dict(t=tc, mean_resid=mu, err=er)
out = dict(F_prev=F_prev, per_season_median_baseline=per_season, fits=fits, binned=binned,
           dchi2=fits["F_base = 2016-18 level"]["chi2"] - fits["F_base fitted"]["chi2"])
json.dump(out, open("results/partC/e2_baseline_check.json", "w"), indent=1)

fig, ax = plt.subplots(figsize=(3.4, 2.6))
for (lab, b), c, mk in zip(binned.items(), ("C0", "C3"), ("o", "s")):
    fr = fits[lab]
    ax.errorbar(b["t"], 1e3 * np.array(b["mean_resid"]), 1e3 * np.array(b["err"]), fmt=mk, ms=3.5, color=c, capsize=2,
                label=f"{lab.replace('F_base', '$F_{{\\rm base}}$')}: $t_{{\\rm E}}$={fr['x'][2]:.1f} d, $\\chi^2_{{\\rm red}}$={fr['chi2_red']:.2f}")
ax.axhline(0, color="0.5", lw=0.6)
ax.set_xlabel("$t - 2458670$ (d)")
ax.set_ylabel("mean residual ($10^{-3}F_{\\rm base}$)")
ax.set_ylim(-15, 34)
ax.legend(fontsize=5.5, frameon=False, loc="upper center")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/partC/e2_baseline_check.{ext}", dpi=200)
print(json.dumps({k: v for k, v in out.items() if k != "binned"}, indent=1, default=float))
for lab, b in binned.items():
    print(lab, [f"{x:+.0f}:{1e3*m:+.1f}+-{1e3*s:.1f}" for x, m, s in zip(b["t"], b["mean_resid"], b["err"])])
