"""Part D, branch C: annual parallax for E1 and E2.

  python run_partD_parallax.py            # C0 injection-recovery, then fits and pi_E grids

Data: the full 2019 season (Feb-Oct 2019), F_base fitted (as in Part C), so
the parallax has the longest lever arm OGLE offers. The no-parallax model is
refitted on the same points so that Delta chi^2 compares like with like.
Delta chi^2 is quoted raw and divided by chi2_nu (rescaled; decision BC4).

C0: a parallax counts as recoverable for this cadence if injected signals
reach Delta chi^2_rescaled >= 9 in >= 80 % of realisations. (A first version
also required |pi_E|/sigma >= 3; that is ill-defined for a 1D parallax, where
one component is unconstrained, so S/N is now measured along the
best-constrained direction and reported separately.)
Detection claim on real data: Delta chi^2_rescaled >= 9, both u0 signs.
Otherwise we report an upper limit on |pi_E| (Delta chi^2_rescaled = 4, 95 %).

Outputs: results/partD/partD_parallax.json, results/partD/partD_piE_grid_<E>.npz,
figures/partD/partD_piE_grid.(pdf|png), figures/partD/partD_C0.(pdf|png)
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import least_squares

from microlens import core, pipeline as P, parallax as PX, fullcurve as FC

SEASON = 2458480.0


def load_season(key):
    ev = FC.EVENTS[key]
    cfg = P.load_config(FC.ROOT / ev["cfg"])
    ph = P.load_phot(f"{cfg['_dir']}/{cfg['phot_file']}")
    og = cfg["ogle"]
    F, sF = core.mag_to_flux(ph["m"], ph["sm"], og["Ibl"][0])
    m = ph["t"] > SEASON
    c = SkyCoord(cfg["coords"]["ra"], cfg["coords"]["dec"], unit=(u.hourangle, u.deg))
    pc = json.load(open(FC.ROOT / f"results/partC/partC_{key}_free.json"))
    T_ref = pc["T_ref"]
    t0par = round(T_ref + pc["result"]["t0"]["best"])
    t = ph["t"][m]
    dN, dE = PX.sun_offsets(t, c.ra.deg, c.dec.deg, t0par)
    return dict(key=key, name=cfg["name"], t=t - T_ref, F=F[m], sF=sF[m], dN=dN, dE=dE, T_ref=T_ref,
                t0par=t0par, l=c.galactic.l.deg, b=c.galactic.b.deg, ra=c.ra.deg, dec=c.dec.deg,
                partC={k: pc["result"][k]["best"] for k in ("t0", "u0", "tE", "f_bl")})


def fit(d, F=None, par=True, x0=None, fixed_pi=None):
    """least_squares; params t0, u0, tE, f_bl, F_base [, piEN, piEE]."""
    F = d["F"] if F is None else F
    t, s, dN, dE = d["t"], d["sF"], d["dN"], d["dE"]

    def model(q):
        t0, u0, tE, fb, Fb = q[:5]
        if fixed_pi is not None:
            pn, pe = fixed_pi
        elif par:
            pn, pe = q[5], q[6]
        else:
            pn = pe = 0.0
        return PX.flux_par(t, t0, u0, tE, fb, pn, pe, dN, dE, Fb)

    n = 7 if (par and fixed_pi is None) else 5
    if x0 is None:
        p = d["partC"]
        x0 = [p["t0"], p["u0"], p["tE"], p["f_bl"], 1.0] + ([0.0, 0.0] if n == 7 else [])
    x0 = list(x0)[:n] + ([0.0] * (n - len(x0)) if len(x0) < n else [])
    r = least_squares(lambda q: (model(q) - F) / s, x0, x_scale=[0.05, 0.02, 0.5, 0.05, 0.002, 0.05, 0.05][:n],
                      bounds=([-50, -3, 1, 0.01, 0.5, -5, -5][:n], [50, 3, 300, 3, 1.5, 5, 5][:n]))
    return r


def summarize_fit(r, n_pts):
    C = np.linalg.pinv(r.jac.T @ r.jac)
    chi2 = 2 * r.cost
    red = chi2 / (n_pts - len(r.x))
    return dict(x=r.x.tolist(), sig=np.sqrt(np.diag(C) * red).tolist(), chi2=chi2, chi2_red=red)


def best_par_fit(d, F=None):
    """Parallax fit from both u0 signs; returns best result and both."""
    out = []
    for sgn in (+1, -1):
        p = d["partC"]
        x0 = [p["t0"], sgn * abs(p["u0"]), p["tE"], p["f_bl"], 1.0, 0.0, 0.0]
        out.append(fit(d, F, True, x0))
    return min(out, key=lambda r: r.cost), out


# ------------------------------------------------------------------ C0
def c0_injection(d, nreal=40, amps=(0.1, 0.2, 0.3, 0.5), angles=(0, 45, 90, 135, 180, 270), seed=11):
    """Inject a parallax on the event's real timestamps/errors, refit with and
    without parallax, record Delta chi^2 (rescaled) and |pi_E|/sigma."""
    rng = np.random.default_rng(seed)
    r0 = fit(d, par=False)
    base = r0.x.copy()
    ns = np.sqrt(2 * r0.cost / (len(d["t"]) - 5))
    rows = []
    for A in amps:
        for ang in angles:
            pn, pe = A * np.cos(np.radians(ang)), A * np.sin(np.radians(ang))
            truth = PX.flux_par(d["t"], *base[:4], pn, pe, d["dN"], d["dE"], base[4])
            dchi, snr = [], []
            for _ in range(nreal):
                y = truth + ns * d["sF"] * rng.standard_normal(len(d["t"]))
                rn = fit(d, y, par=False, x0=base)
                rp = fit(d, y, par=True, x0=list(base) + [pn, pe])
                red = 2 * rp.cost / (len(d["t"]) - 7)
                C = np.linalg.pinv(rp.jac.T @ rp.jac) * red
                # annual parallax from a short event is a 1D measurement: only the
                # component along the projected Earth acceleration is constrained.
                # S/N is taken along the best-constrained direction of the 2x2 covariance.
                lam, vec = np.linalg.eigh(C[5:7, 5:7])
                e = vec[:, 0]
                dchi.append(2 * (rn.cost - rp.cost) / red)
                snr.append(abs(np.array([rp.x[5], rp.x[6]]) @ e) / np.sqrt(lam[0]))
            dchi, snr = np.array(dchi), np.array(snr)
            rows.append(dict(piE=A, angle_deg=ang, median_dchi2_resc=float(np.median(dchi)),
                             frac_recovered=float(np.mean(dchi >= 9)),
                             frac_snr3=float(np.mean(snr >= 3)),
                             median_snr=float(np.median(snr))))
    return dict(noise_scale=float(ns), nreal=nreal, rows=rows)


# ------------------------------------------------------------------ pi_E grid
def piE_grid(d, lim=1.5, n=61):
    """Profile chi^2 over (pi_EN, pi_EE): for every cell optimise the other
    five parameters (both u0 signs, warm-started along the grid)."""
    g = np.linspace(-lim, lim, n)
    chi = np.full((n, n), np.inf)
    t1 = time.perf_counter()
    for sgn in (+1, -1):
        p = d["partC"]
        start = [p["t0"], sgn * abs(p["u0"]), p["tE"], p["f_bl"], 1.0]
        for i, pn in enumerate(g):
            x = list(start)
            order = range(n) if i % 2 == 0 else range(n - 1, -1, -1)    # snake path for warm starts
            for j in order:
                r = fit(d, par=False, x0=x, fixed_pi=(pn, g[j]))
                if np.sign(r.x[1]) == sgn or abs(r.x[1]) < 1e-3:
                    chi[i, j] = min(chi[i, j], 2 * r.cost)
                x = r.x
            if i == 0:
                start = list(x)
    return g, chi, time.perf_counter() - t1


def main():
    out = {}
    grids = {}
    for key in ("E1", "E2"):
        d = load_season(key)
        print(f"=== {key} {d['name']}: N={len(d['t'])} (2019 season), l={d['l']:.3f}, b={d['b']:.3f}, t0par={d['t0par']}")
        r0 = fit(d, par=False)
        s0 = summarize_fit(r0, len(d["t"]))
        rb, both = best_par_fit(d)
        sb = summarize_fit(rb, len(d["t"]))
        red = sb["chi2_red"]
        dchi = s0["chi2"] - sb["chi2"]
        print(f"  no parallax: chi2={s0['chi2']:.1f} red={s0['chi2_red']:.3f} x={np.round(r0.x, 4)}")
        for r in both:
            ss = summarize_fit(r, len(d["t"]))
            print(f"  parallax u0{'+' if r.x[1] > 0 else '-'}: chi2={ss['chi2']:.1f} piE=({r.x[5]:.3f}±{ss['sig'][5]:.3f}, "
                  f"{r.x[6]:.3f}±{ss['sig'][6]:.3f}) tE={r.x[2]:.2f} u0={r.x[1]:.3f} fbl={r.x[3]:.3f}")
        print(f"  Delta chi2 = {dchi:.1f} raw, {dchi / red:.1f} rescaled")
        t1 = time.perf_counter()
        c0 = c0_injection(d)
        print(f"  C0 done in {time.perf_counter() - t1:.0f} s")
        for row in c0["rows"]:
            print(f"    piE={row['piE']:.2f} ang={row['angle_deg']:3d}: med dchi2_resc={row['median_dchi2_resc']:7.1f} "
                  f"recovered={row['frac_recovered']:.2f} S/N>=3: {row['frac_snr3']:.2f} med S/N={row['median_snr']:.1f}")
        g, chi, dt = piE_grid(d)
        print(f"  pi_E grid {chi.size} cells x 2 signs in {dt:.0f} s; min chi2={chi.min():.1f}")
        cm = min(chi.min(), sb["chi2"])
        dres = (chi - cm) / red
        # 95 % upper limit on |pi_E|: largest radius inside dchi2_resc < 4
        prof_E = dres.min(axis=0)                     # profile over pi_EN, as a function of pi_EE
        inside = g[prof_E <= 1.0]
        inside95 = g[prof_E <= 4.0]
        piEE_1d = dict(best=float(g[np.argmin(prof_E)]), lo1=float(inside.min()), hi1=float(inside.max()),
                       lo95=float(inside95.min()), hi95=float(inside95.max()),
                       dchi2_resc_at_zero=float(np.interp(0.0, g, prof_E)))
        print(f"  pi_EE (profiled over pi_EN): best {piEE_1d['best']:.3f}, 68% [{piEE_1d['lo1']:.3f}, {piEE_1d['hi1']:.3f}], "
              f"95% [{piEE_1d['lo95']:.3f}, {piEE_1d['hi95']:.3f}]; dchi2_resc(pi_EE=0) = {piEE_1d['dchi2_resc_at_zero']:.1f}")
        R = np.hypot(*np.meshgrid(g, g, indexing="ij"))
        ul = float(R[dres < 4].max()) if np.any(dres < 4) else float("nan")
        # limit per direction (the constraint is usually 1D: along / across the ecliptic)
        np.savez_compressed(f"results/partD/partD_piE_grid_{key}.npz", piEN=g, piEE=g, chi2=chi, chi2_red=red)
        grids[key] = (g, dres, rb.x)
        out[key] = dict(name=d["name"], l=d["l"], b=d["b"], ra=d["ra"], dec=d["dec"], t0par=d["t0par"],
                        T_ref=d["T_ref"], n_points=len(d["t"]), no_parallax=s0, parallax_best=sb,
                        parallax_both=[summarize_fit(r, len(d["t"])) for r in both],
                        dchi2_raw=dchi, dchi2_rescaled=dchi / red, C0=c0, grid_runtime_s=dt,
                        piE_upper_95_radius=ul, piEE_profile=piEE_1d,
                        piE_min_on_grid=dict(zip(("piEN", "piEE"), [float(g[i]) for i in np.unravel_index(np.argmin(chi), chi.shape)])))
        print(f"  |pi_E| 95% region extends to radius {ul:.2f}")
    json.dump(out, open("results/partD/partD_parallax.json", "w"), indent=1, default=float)
    fig_grids(grids)
    fig_c0(out)


def fig_grids(grids):
    fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.8))
    for ax, (key, (g, dres, xb)) in zip(axs, grids.items()):
        im = ax.pcolormesh(g, g, np.minimum(dres, 50).T, cmap="viridis_r", shading="auto")
        cs = ax.contour(g, g, dres.T, levels=[2.30, 6.18, 11.8], colors=["w", "w", "0.8"],
                        linestyles=["-", "--", ":"], linewidths=1)
        ax.plot(xb[5], xb[6], "r+", ms=10)
        ax.set_xlabel(r"$\pi_{E,N}$")
        ax.set_ylabel(r"$\pi_{E,E}$")
        ax.set_title(key, fontsize=9)
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, label=r"$\Delta\chi^2/\chi^2_\nu$ (capped 50)")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partD/partD_piE_grid.{ext}", dpi=200)
    plt.close(fig)


def fig_c0(out):
    fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.0), sharey=True)
    for ax, key in zip(axs, ("E1", "E2")):
        rows = out[key]["C0"]["rows"]
        for ang in sorted({r["angle_deg"] for r in rows}):
            rr = [r for r in rows if r["angle_deg"] == ang]
            ax.plot([r["piE"] for r in rr], [r["median_dchi2_resc"] for r in rr], "o-", ms=3, label=f"{ang}°")
        ax.axhline(9, color="k", ls="--", lw=0.8)
        ax.set_yscale("log")
        ax.set_xlabel(r"injected $|\pi_E|$")
        ax.set_title(key, fontsize=9)
    axs[0].set_ylabel(r"median $\Delta\chi^2/\chi^2_\nu$")
    axs[0].legend(fontsize=6, title="direction (N→E)", title_fontsize=6)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partD/partD_C0.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
