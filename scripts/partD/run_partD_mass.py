"""Part D, branch A: Bayesian lens mass and distance from tE (+ the parallax constraint).

Monte Carlo Galactic model (simplified, all choices stated in the decision log):
  geometry   R0 = 8.2 kpc (GRAVITY 2019); event at its (l, b)
  disk       rho = rho0 exp(-(R - R0)/hR - |z|/hz), rho0 = 0.05 Msun/pc^3, hR = 2.75 kpc, hz = 0.27 kpc
             flat rotation 240 km/s, dispersions (sigma_l, sigma_b) = (30, 20) km/s
  bulge      Dwek et al. (1995) G2 bar: rho ∝ exp(-rs^2/2),
             rs^4 = [(x/x0)^2 + (y/y0)^2]^2 + (z/z0)^4, (x0, y0, z0) = (1.58, 0.62, 0.43) kpc,
             bar angle 27°, total mass 1.6e10 Msun; no net rotation, dispersions 100 km/s
  source     drawn from the bulge density x D^2 along the line of sight, bulge kinematics
  observer   Sun moves (U, V, W) = (11.1, 12.24 + 240, 7.25) km/s (Schoenrich et al. 2010)
  masses     Kroupa (2001) broken power law, 0.01-1 Msun (brown dwarfs included, no remnants)
  rate       weight = rho(D_L) D_L^2 / <M> x theta_E mu_rel (lenses drawn by number from the IMF)
Likelihoods:
  tE         histogram of the Part C posterior samples (F_base fitted, main)
  pi_E       exp(-Delta chi^2_rescaled / 2) from the parallax grid (geocentric pi_E vector)
Near the Galactic centre l-direction ≈ Galactic rotation (y), b-direction ≈ z; we use that.

Outputs: results/partD/partD_mass.json, figures/partD/partD_mass_distance.(pdf|png)
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
import astropy.units as u

KAPPA = 8.144          # mas / Msun
R0 = 8.2
AU_KMS_YR = 4.740      # mu[mas/yr] = v[km/s] * pi[mas] / 4.74


def disk_rho(x, y, z):
    R = np.hypot(x, y)
    return 0.05e9 * np.exp(-(R - R0) / 2.75 - np.abs(z) / 0.27)          # Msun / kpc^3


_BAR = np.radians(27.0)


def bulge_shape(x, y, z):
    # x, y Galactocentric with the Sun on -x axis; rotate into the bar frame
    xb = x * np.cos(_BAR) + y * np.sin(_BAR)
    yb = -x * np.sin(_BAR) + y * np.cos(_BAR)
    rs = (((xb / 1.58) ** 2 + (yb / 0.62) ** 2) ** 2 + (z / 0.43) ** 4) ** 0.25
    return np.exp(-0.5 * rs ** 2)


def _bulge_norm(M=1.6e10):
    g = np.linspace(-5, 5, 161)
    X, Y, Z = np.meshgrid(g, g, np.linspace(-3, 3, 121), indexing="ij")
    vol = (g[1] - g[0]) ** 2 * (6 / 120)
    return M / (bulge_shape(X, Y, Z).sum() * vol)


BULGE_N = _bulge_norm()


def bulge_rho(x, y, z):
    return BULGE_N * bulge_shape(x, y, z)


def los_xyz(D, l, b):
    lr, br = np.radians(l), np.radians(b)
    return D * np.cos(br) * np.cos(lr) - R0, D * np.cos(br) * np.sin(lr), D * np.sin(br)


def kroupa(n, rng):
    """Masses by number from Kroupa (2001), 0.01-1 Msun."""
    edges, alphas = [0.01, 0.08, 0.5, 1.0], [0.3, 1.3, 2.3]
    # piecewise power law normalised continuous at the breaks
    w, k = [], 1.0
    ks = []
    for i, a in enumerate(alphas):
        if i > 0:
            k *= edges[i] ** (alphas[i] - alphas[i - 1])
        ks.append(k)
        m1, m2 = edges[i], edges[i + 1]
        w.append(k * (m2 ** (1 - a) - m1 ** (1 - a)) / (1 - a))
    w = np.array(w) / np.sum(w)
    seg = rng.choice(3, n, p=w)
    out = np.empty(n)
    for i, a in enumerate(alphas):
        m = seg == i
        m1, m2 = edges[i], edges[i + 1]
        r = rng.random(m.sum())
        out[m] = (m1 ** (1 - a) + r * (m2 ** (1 - a) - m1 ** (1 - a))) ** (1 / (1 - a))
    return out


def galactic_pa(ra, dec):
    """Position angle (from equatorial N towards E) of Galactic north at (ra, dec)."""
    c = SkyCoord(ra * u.deg, dec * u.deg)
    g = c.galactic
    c2 = SkyCoord(l=g.l, b=g.b + 1 * u.arcmin, frame="galactic").icrs
    return c.position_angle(c2).rad


def earth_vperp(ra, dec, t0par):
    """Earth's velocity projected on the sky (N, E) at t0par, km/s."""
    _, v = get_body_barycentric_posvel("earth", Time(t0par, format="jd", scale="tdb"))
    v = v.xyz.to(u.km / u.s).value
    a, d = np.radians(ra), np.radians(dec)
    eN = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    eE = np.array([-np.sin(a), np.cos(a), 0.0])
    return v @ eN, v @ eE


def simulate(ev, n=3_000_000, seed=7):
    rng = np.random.default_rng(seed)
    l, b = ev["l"], ev["b"]
    # source distance: bulge density x D^2 along the line of sight (inverse CDF on a fine grid)
    Dg = np.linspace(4.0, 13.0, 4000)
    ps = bulge_rho(*los_xyz(Dg, l, b)) * Dg ** 2
    cs = np.cumsum(ps)
    cs /= cs[-1]
    DS = np.interp(rng.random(n), cs, Dg)
    DL = rng.random(n) * DS
    x, y, z = los_xyz(DL, l, b)
    rd, rb = disk_rho(x, y, z), bulge_rho(x, y, z)
    is_disk = rng.random(n) < rd / (rd + rb)
    rho = rd + rb
    M = kroupa(n, rng)
    # velocities (l, b components, km/s)
    vL_l = np.where(is_disk, 240.0 + 30.0 * rng.standard_normal(n), 100.0 * rng.standard_normal(n))
    vL_b = np.where(is_disk, 20.0 * rng.standard_normal(n), 100.0 * rng.standard_normal(n))
    vS_l, vS_b = 100.0 * rng.standard_normal(n), 100.0 * rng.standard_normal(n)
    vO_l, vO_b = 240.0 + 12.24, 7.25
    piS, piL = 1 / DS, 1 / DL                                         # mas
    pirel = piL - piS
    # heliocentric relative proper motion mu_L - mu_S (mas/yr)
    mul = (vL_l - vO_l) * piL / AU_KMS_YR - (vS_l - vO_l) * piS / AU_KMS_YR
    mub = (vL_b - vO_b) * piL / AU_KMS_YR - (vS_b - vO_b) * piS / AU_KMS_YR
    # rotate (l, b) -> (E, N) and go to the geocentric frame at t0par
    pa = galactic_pa(ev["ra"], ev["dec"])          # angle of +b from N towards E
    muN = mub * np.cos(pa) - mul * np.sin(pa)
    muE = mub * np.sin(pa) + mul * np.cos(pa)
    vN, vE = earth_vperp(ev["ra"], ev["dec"], ev["t0par"])
    muN_g, muE_g = muN - vN * pirel / AU_KMS_YR, muE - vE * pirel / AU_KMS_YR
    mu = np.hypot(muN_g, muE_g)
    thE = np.sqrt(KAPPA * M * pirel)
    tE = thE / mu * 365.25
    piE = pirel / thE
    piEN, piEE = piE * muN_g / mu, piE * muE_g / mu
    w_prior = rho * DL ** 2 * thE * mu                                # event rate (lenses by number)
    return dict(DS=DS, DL=DL, M=M, tE=tE, thE=thE, mu=mu, piE=piE, piEN=piEN, piEE=piEE,
                disk=is_disk, w=w_prior)


def tE_like(samples, tE):
    h, e = np.histogram(samples, bins=60, density=True)
    c = 0.5 * (e[1:] + e[:-1])
    return np.interp(tE, c, h, left=0, right=0)


def piE_like(key, piEN, piEE):
    g = np.load(f"results/partD/partD_piE_grid_{key}.npz")
    chi, red = g["chi2"], float(g["chi2_red"])
    d = (chi - chi.min()) / red
    f = RegularGridInterpolator((g["piEN"], g["piEE"]), np.exp(-0.5 * d), bounds_error=False, fill_value=0.0)
    return f(np.column_stack([piEN, piEE]))


# ---------------------------------------------------------------- branch B: is the blend the lens?
# Main-sequence absolute I magnitude vs mass (approximate, interpolated from the
# Pecaut & Mamajek 2013 dwarf table); objects below 0.08 Msun are treated as dark.
_ML_M = np.array([0.08, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00])
_ML_I = np.array([12.5, 11.3, 10.2, 9.6, 8.7, 8.0, 7.3, 6.6, 5.9, 5.2, 4.6, 4.0])
A_I_TOT = {"E1": 1.25, "E2": 1.14}       # KMTNet event table (extinction to the bulge)
H_DUST = 0.10                            # kpc, dust scale height


def lens_I(M, DL, DS, key, b):
    MI = np.interp(M, _ML_M, _ML_I)
    sb = np.sin(np.radians(abs(b)))
    AI = A_I_TOT[key] * (1 - np.exp(-DL * sb / H_DUST)) / (1 - np.exp(-8.2 * sb / H_DUST))
    I = MI + 5 * np.log10(DL * 100.0) + AI
    return np.where(M < 0.08, np.inf, I)


def blend_like(key, mode, M, DL, DS, b, I_ref, F_base):
    """P(blend flux >= lens flux): the lens cannot be brighter than all the
    unmagnified light that is not the source. Blend flux samples from the
    Part C posterior: F_blend = F_base (1 - f_bl), in units of the I_bl flux."""
    fbl = np.load(f"results/partC/partC_{key}_{mode}_samples.npy")[:, 3]
    Fb = np.sort(F_base * (1 - fbl))
    FL = 10 ** (-0.4 * (lens_I(M, DL, DS, key, b) - I_ref))
    L = 1.0 - np.searchsorted(Fb, FL) / len(Fb)
    L0 = 1.0 - np.searchsorted(Fb, 0.0) / len(Fb)     # same quantity for a dark lens
    return L / L0                                     # relative to a dark lens (brown dwarf / remnant)


def wq(x, w, q=(0.15865, 0.5, 0.84135)):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return np.interp(np.asarray(q) * c[-1], c, x[o]).tolist()


def main():
    par = json.load(open("results/partD/partD_parallax.json"))
    out, sims = {}, {}
    cases = [("E1", "partA", "E1: tE from Part A (peak parabola, 23.5 ± 1.1 d)"),
             ("E1", "free", "E1: tE from Part C"), ("E2", "free", "E2: tE from Part C (F_base fitted)"),
             ("E2", "fixed", "E2: tE with all-season baseline (OGLE-like)")]
    for key, mode, lab in cases:
        ev = dict(par[key])
        if key not in sims:
            sims[key] = simulate(ev)
        s = sims[key]
        if mode == "partA":     # Gaussian Part A result (bootstrap mu, sigma)
            tes = np.random.default_rng(1).normal(23.4596, 1.1379, 400000)
        else:
            tes = np.load(f"results/partC/partC_{key}_{mode}_samples.npy")[:, 2]
        LtE = tE_like(tes, s["tE"])
        res = {}
        Lpi = piE_like(key, s["piEN"], s["piEE"]) if mode == "free" else None
        Lbl = None
        if mode == "free":
            pc = json.load(open(f"results/partC/partC_{key}_free.json"))
            I_ref = 15.626 if key == "E1" else 16.816
            Lbl = blend_like(key, mode, s["M"], s["DL"], s["DS"], ev["b"], I_ref, pc["result"]["F_base"]["best"])
        variants = [("prior", s["w"]), ("tE", s["w"] * LtE)]
        if Lpi is not None:
            variants += [("tE+piE", s["w"] * LtE * Lpi), ("tE+piE+blend", s["w"] * LtE * Lpi * Lbl)]
        for tag, w in variants:
            res[tag] = dict(M=wq(s["M"], w), DL=wq(s["DL"], w), thetaE=wq(s["thE"], w), piE=wq(s["piE"], w),
                            mu=wq(s["mu"], w), P_disk=float(np.sum(w * s["disk"]) / np.sum(w)),
                            n_eff=float(np.sum(w) ** 2 / np.sum(w ** 2)))
            print(f"{lab:45s} {tag:7s} M={np.round(res[tag]['M'], 3)} DL={np.round(res[tag]['DL'], 2)} "
                  f"piE={np.round(res[tag]['piE'], 3)} P(disk)={res[tag]['P_disk']:.2f} n_eff={res[tag]['n_eff']:.0f}")
        if Lbl is not None:
            w1 = s["w"] * LtE * Lpi
            res["blend_excluded_fraction"] = float(1 - np.sum(w1 * Lbl) / np.sum(w1))
            print(f"   blend constraint removes {100 * res['blend_excluded_fraction']:.1f}% of the tE+piE posterior")
        out[f"{key}_{mode}"] = dict(label=lab, tE_median=float(np.median(tes)), **res)
    json.dump(out, open("results/partD/partD_mass.json", "w"), indent=1)
    fig(sims, out)


def fig(sims, out):
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.3), sharey=True)
    panels = [("E1", "free", True), ("E2", "free", True), ("E2", "fixed", False)]
    for ax, (key, mode, usepi) in zip(axs, panels):
        s = sims[key]
        tes = np.load(f"results/partC/partC_{key}_{mode}_samples.npy")[:, 2]
        w = s["w"] * tE_like(tes, s["tE"])
        if usepi:
            w = w * piE_like(key, s["piEN"], s["piEE"])
        H, xe, ye = np.histogram2d(s["DL"], np.log10(s["M"]), bins=(50, 50), range=((0, 9), (-2, 0)), weights=w)
        ax.pcolormesh(xe, ye, H.T, cmap="Greys", shading="auto")
        r = out[f"{key}_{mode}"]["tE+piE" if usepi else "tE"]
        ax.set_title(f"{key}, tE≈{np.median(tes):.1f} d{' + πE' if usepi else ''}\n"
                     f"M = {r['M'][1]:.2f} (+{r['M'][2]-r['M'][1]:.2f} −{r['M'][1]-r['M'][0]:.2f}) M☉, "
                     f"D_L = {r['DL'][1]:.1f} kpc", fontsize=8)
        ax.set_xlabel(r"$D_L$ [kpc]")
    axs[0].set_ylabel(r"$\log_{10} M/M_\odot$")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partD/partD_mass_distance.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
