"""Grid chi^2 machinery for Parts B and C (plan section 3.0).

One function evaluates chi^2 on a regular grid with any number of axes
(2 for Part B, 4 for Part C), vectorised over chunks of grid cells.
`nested_search` runs the coarse-to-fine strategy (plan B2 / C2) and logs
every level so that ranges, resolution, cells and runtime can be reported.

Model: F(t) = F_base [f_bl A(u) + 1 - f_bl], u^2 = u0^2 + ((t - t0)/tE)^2.
"""
import time
import itertools

import warnings

import numpy as np

from . import core

PARAMS = ("t0", "u0", "tE", "f_bl")


def chi2_grid(t, F, sF, axes, fixed, chunk_cells=None, max_elems=2e7, fit_F_base=False):
    """chi^2 on the Cartesian product of `axes` (dict name -> 1D array).

    `fixed` holds the remaining model parameters (any of t0, u0, tE, f_bl,
    plus F_base). Returns an array whose shape is (len(ax) for ax in axes),
    in the insertion order of `axes`.
    fit_F_base: if True, F_base is not taken from `fixed` but fitted in every
    cell in closed form (the model is linear in F_base), i.e. chi^2 is
    profiled over F_base.
    """
    names = list(axes)
    shape = tuple(len(axes[n]) for n in names)
    mesh = np.meshgrid(*[np.asarray(axes[n], float) for n in names], indexing="ij")
    flat = {n: m.ravel() for n, m in zip(names, mesh)}
    ncell = flat[names[0]].size
    t = np.asarray(t, float)
    w = 1.0 / np.asarray(sF, float)
    Fw = np.asarray(F, float) * w
    if chunk_cells is None:
        chunk_cells = max(1, int(max_elems // len(t)))
    out = np.empty(ncell)
    Fb = fixed.get("F_base", 1.0)
    for s in range(0, ncell, chunk_cells):
        e = min(ncell, s + chunk_cells)
        p = {k: (flat[k][s:e, None] if k in flat else fixed[k]) for k in PARAMS}
        u2 = p["u0"] ** 2 + ((t[None, :] - p["t0"]) / p["tE"]) ** 2
        A = (u2 + 2) / np.sqrt(u2 * (u2 + 4))
        g = p["f_bl"] * A + 1.0 - p["f_bl"]
        if fit_F_base:      # F_base linear: closed-form best value per cell
            gw = g * w[None, :]
            a = (gw @ Fw) / np.einsum("ij,ij->i", gw, gw)
            r = a[:, None] * gw - Fw[None, :]
        else:
            r = Fb * g * w[None, :] - Fw[None, :]
        out[s:e] = np.einsum("ij,ij->i", r, r)
    return out.reshape(shape)


def profile_fbl(t, F, sF, axes, F_base, fit_F_base=False):
    """Exact 3D grid over (t0, u0, tE) with the linear parameters solved in
    closed form per cell (plan C2):
      fixed F_base:  F - F_base = a (A - 1),          a = F_base f_bl
      free F_base:   F = a (A - 1) + b,               b = F_base, f_bl = a / b
    Returns (chi2, f_bl_best, F_base_best) arrays. Used to check the 4D grid."""
    names = ["t0", "u0", "tE"]
    mesh = np.meshgrid(*[np.asarray(axes[n], float) for n in names], indexing="ij")
    shape = mesh[0].shape
    flat = [m.ravel() for m in mesh]
    w2 = 1.0 / np.asarray(sF, float) ** 2
    F = np.asarray(F, float)
    nc = flat[0].size
    chi2, fbl, fb = np.empty(nc), np.empty(nc), np.empty(nc)
    chunk = max(1, int(2e7 // len(t)))
    for s in range(0, nc, chunk):
        e = min(nc, s + chunk)
        t0, u0, tE = (f[s:e, None] for f in flat)
        u2 = u0 ** 2 + ((t[None, :] - t0) / tE) ** 2
        g = (u2 + 2) / np.sqrt(u2 * (u2 + 4)) - 1.0
        if fit_F_base:
            Sgg, Sg, S1 = (w2 * g * g).sum(1), (w2 * g).sum(1), w2.sum()
            Sgy, Sy = (w2 * g * F).sum(1), (w2 * F).sum()
            det = Sgg * S1 - Sg ** 2
            a = (Sgy * S1 - Sg * Sy) / det
            b = (Sgg * Sy - Sg * Sgy) / det
        else:
            y = F - F_base
            a = (w2 * g * y).sum(1) / (w2 * g * g).sum(1)
            b = np.full(e - s, F_base)
        r = F[None, :] - b[:, None] - a[:, None] * g
        chi2[s:e] = (w2 * r * r).sum(1)
        fbl[s:e], fb[s:e] = a / b, b
    return chi2.reshape(shape), fbl.reshape(shape), fb.reshape(shape)


def best_F_base(t, F, sF, t0, u0, tE, f_bl):
    """Closed-form best F_base for given nonlinear parameters."""
    g = core.flux_model(t, t0, u0, tE, f_bl, 1.0)
    w2 = 1.0 / np.asarray(sF, float) ** 2
    return float(np.sum(w2 * g * F) / np.sum(w2 * g * g))


def profile_1d(chi2, axis):
    """Profile chi^2 along one axis (minimise over all others)."""
    other = tuple(i for i in range(chi2.ndim) if i != axis)
    return chi2.min(axis=other) if other else chi2


def marginal_1d(chi2, axis, scale=1.0):
    """Marginal likelihood along one axis, L = exp(-(chi2 - min)/(2 scale)),
    flat priors in the grid parameters (plan 3.0)."""
    L = np.exp(-(chi2 - chi2.min()) / (2.0 * scale))
    other = tuple(i for i in range(chi2.ndim) if i != axis)
    m = L.sum(axis=other) if other else L
    return m / m.sum()


def interval(x, prof, level=1.0):
    """Best value and the Delta-chi^2 = `level` interval of a 1D profile,
    found by linear interpolation of the profile crossing. Returns
    (best, lo, hi, open_lo, open_hi): open_* flags an interval that hits the
    grid edge (i.e. is not closed inside the grid)."""
    d = prof - prof.min()
    i = int(np.argmin(d))
    # local parabola for a sub-grid best value
    if 0 < i < len(x) - 1:
        x3, y3 = x[i - 1:i + 2] - x[i], d[i - 1:i + 2]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c = np.polyfit(x3, y3, 2)
        best = x[i] - c[1] / (2 * c[0]) if c[0] > 0 else x[i]
        best = float(np.clip(best, x[i - 1], x[i + 1]))
    else:
        best = x[i]
    lo_open = hi_open = False
    j = i
    while j > 0 and d[j] < level:
        j -= 1
    if d[j] < level:
        lo, lo_open = x[0], True
    else:
        lo = np.interp(level, [d[j + 1], d[j]], [x[j + 1], x[j]])
    j = i
    while j < len(x) - 1 and d[j] < level:
        j += 1
    if d[j] < level:
        hi, hi_open = x[-1], True
    else:
        hi = np.interp(level, [d[j - 1], d[j]], [x[j - 1], x[j]])
    return float(best), float(lo), float(hi), lo_open, hi_open


def marginal_stats(x, m):
    """Median and 16-84 % of a 1D marginal on a grid (linear CDF interp)."""
    c = np.cumsum(m)
    c = c / c[-1]
    q = np.interp([0.15865, 0.5, 0.84135], c, x)
    return float(q[1]), float(q[0]), float(q[2])


def nested_search(t, F, sF, ranges, fixed, n=(41,), shrink_sig=5.0, max_levels=8,
                  bounds=None, stop_frac=20.0, res_frac=10.0, log=None, fit_F_base=False, n_final=None):
    """Coarse-to-fine grid search (plan B2/C2).

    ranges: dict name -> (lo, hi) of the first (wide) level.
    n: points per axis for level 0, 1, 2, ...; the last entry is reused for
       all further levels.
    Each refinement is centred on the current minimum with half-width
    `shrink_sig` x (profile Delta-chi^2 = 1 half-width, raw errors, scaled
    by chi2_red), clipped to `bounds`.
    Stops when the minimum moves by < sigma/stop_frac on every axis AND the
    step is <= sigma/res_frac on every axis.
    Returns dict(levels=[...], best, sigma, grid=last grid, axes, chi2).
    """
    names = list(ranges)
    bounds = bounds or {}
    levels = []
    cur = {k: np.linspace(*ranges[k], n[0]) for k in names}
    prev_best = None
    for L in range(max_levels):
        t1 = time.perf_counter()
        chi2 = chi2_grid(t, F, sF, cur, fixed, fit_F_base=fit_F_base)
        dt = time.perf_counter() - t1
        idx = np.unravel_index(np.argmin(chi2), chi2.shape)
        best = {k: float(cur[k][i]) for k, i in zip(names, idx)}
        cmin = float(chi2.min())
        red = cmin / (len(t) - len(names))
        sig, steps, edge = {}, {}, {}
        for a, k in enumerate(names):
            prof = profile_1d(chi2, a)
            b, lo, hi, lo_o, hi_o = interval(cur[k], prof, level=max(red, 1.0))
            best[k] = b
            sig[k] = 0.5 * (hi - lo)
            steps[k] = float(cur[k][1] - cur[k][0])
            edge[k] = bool(lo_o or hi_o)
        moved = ({k: abs(best[k] - prev_best[k]) for k in names} if prev_best else None)
        lev = dict(level=L, axes={k: [float(cur[k][0]), float(cur[k][-1]), len(cur[k])] for k in names},
                   cells=int(chi2.size), runtime_s=dt, chi2_min=cmin, chi2_red=red,
                   best=dict(best), sigma=dict(sig), step=steps, edge=edge, moved=moved)
        levels.append(lev)
        if log:
            log(f"  level {L}: cells={chi2.size:,} t={dt:.2f}s chi2min={cmin:.2f} red={red:.3f} " +
                " ".join(f"{k}={best[k]:.5f}±{sig[k]:.5f}(step {steps[k]:.2e}{' EDGE' if edge[k] else ''})"
                         for k in names))
        conv = (moved is not None and not any(edge.values()) and
                all(moved[k] < sig[k] / stop_frac for k in names) and
                all(steps[k] <= 1.05 * sig[k] / res_frac for k in names))  # 5 % float slack
        if conv:
            break
        prev_best = dict(best)
        npts = n[min(L + 1, len(n) - 1)]
        hws = {}
        any_edge = any(edge.values())
        for k in names:
            prev_hw = 0.5 * (cur[k][-1] - cur[k][0])
            if edge[k]:            # interval not closed on this axis: widen it
                hw = 2.0 * prev_hw
            else:
                # target: halve the window each level, down to +-2 sigma ...
                hw = max(shrink_sig * sig[k] / 2 ** L, 2.0 * sig[k], 2.0 * steps[k])
                # ... but shrink by at most 2x per level, and not at all while
                # another axis is still open: in a narrow, tilted (degenerate)
                # valley a coarse grid underestimates the profile widths, and
                # shrinking too fast makes the search creep along the valley
                hw = max(hw, prev_hw if any_edge else 0.5 * prev_hw)
            hws[k] = hw
        # the dense final resolution is only paid for once the window has
        # shrunk to ~+-2 sigma on every axis
        if n_final and all((not edge[k]) and hws[k] <= 2.5 * sig[k] for k in names):
            npts = n_final
        nxt = {}
        for k in names:
            lo, hi = best[k] - hws[k], best[k] + hws[k]
            if k in bounds:
                lo, hi = max(lo, bounds[k][0]), min(hi, bounds[k][1])
            nxt[k] = np.linspace(lo, hi, npts)
        cur = nxt
    return dict(levels=levels, best=levels[-1]["best"], sigma=levels[-1]["sigma"],
                chi2_min=levels[-1]["chi2_min"], chi2_red=levels[-1]["chi2_red"],
                converged=conv, axes=cur, chi2=chi2,
                total_cells=int(sum(l["cells"] for l in levels)),
                total_runtime_s=float(sum(l["runtime_s"] for l in levels)))


# ---------------------------------------------------------------- degeneracy-aligned grids
def chi2_points(t, F, sF, P, F_base, fit_F_base=False, max_elems=2e7):
    """chi^2 at an arbitrary list of parameter points P (M, 4) = (t0, u0, tE, f_bl)."""
    t = np.asarray(t, float)
    w = 1.0 / np.asarray(sF, float)
    Fw = np.asarray(F, float) * w
    out = np.empty(len(P))
    ch = max(1, int(max_elems // len(t)))
    for s in range(0, len(P), ch):
        q = P[s:s + ch]
        u2 = q[:, 1:2] ** 2 + ((t[None, :] - q[:, 0:1]) / q[:, 2:3]) ** 2
        A = (u2 + 2) / np.sqrt(u2 * (u2 + 4))
        gw = (q[:, 3:4] * A + 1.0 - q[:, 3:4]) * w[None, :]
        a = (gw @ Fw) / np.einsum("ij,ij->i", gw, gw) if fit_F_base else F_base
        r = (a[:, None] if fit_F_base else a) * gw - Fw[None, :]
        out[s:s + ch] = np.einsum("ij,ij->i", r, r)
    return out


def hessian_cov(t, F, sF, best, steps, F_base, fit_F_base=False):
    """Covariance (2 H^-1, raw errors) from a numerical Hessian of chi^2 at
    `best` (central differences with the given steps). Only used to orient
    and scale the aligned grids; the grids themselves give the results."""
    x0 = np.asarray(best, float)
    h = np.asarray(steps, float)
    n = len(x0)
    pts = [x0]
    for i in range(n):
        for j in range(i, n):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                p = x0.copy()
                p[i] += si * h[i]
                p[j] += sj * h[j]
                pts.append(p)
    c = chi2_points(t, F, sF, np.array(pts), F_base, fit_F_base)
    H = np.empty((n, n))
    k = 1
    for i in range(n):
        for j in range(i, n):
            pp, pm, mp, mm = c[k:k + 4]
            H[i, j] = H[j, i] = (pp - pm - mp + mm) / (4 * h[i] * h[j])
            k += 4
    return 2.0 * np.linalg.inv(H)


def aligned_grid(t, F, sF, best, C, F_base, fit_F_base=False, nsig=5.0, n=25):
    """4D grid on the lattice best + L z, z in [-nsig, nsig]^4 (L = chol C):
    the grid axes follow the degeneracy directions. All cells have the same
    volume in parameter space, so exp(-dchi2/2) are valid posterior weights
    (flat priors). Returns (points (M,4), chi2 (M,))."""
    L = np.linalg.cholesky(C)
    z1 = np.linspace(-nsig, nsig, n)
    Z = np.stack(np.meshgrid(z1, z1, z1, z1, indexing="ij"), -1).reshape(-1, 4)
    P = np.asarray(best) + Z @ L.T
    return P, chi2_points(t, F, sF, P, F_base, fit_F_base)


def conditional_profile(t, F, sF, best, C, k, F_base, fit_F_base=False, nsig=5.0, n_k=61, n_z=15, zmax=4.0):
    """Profile chi^2 of parameter k: for each value x_k (axis-aligned, n_k
    points over +-nsig sigma) minimise over the other three on a grid aligned
    with their conditional covariance given x_k (centred on the conditional
    mean). Resolves narrow tilted valleys that an axis-aligned grid misses."""
    o = [i for i in range(4) if i != k]
    s_k = np.sqrt(C[k, k])
    xk = best[k] + np.linspace(-nsig, nsig, n_k) * s_k
    reg = C[np.ix_(o, [k])][:, 0] / C[k, k]                   # regression of others on x_k
    Cc = C[np.ix_(o, o)] - np.outer(C[o, k], C[k, o]) / C[k, k]
    Lc = np.linalg.cholesky(Cc)
    z1 = np.linspace(-zmax, zmax, n_z)
    Z = np.stack(np.meshgrid(z1, z1, z1, indexing="ij"), -1).reshape(-1, 3)
    prof = np.empty(n_k)
    for i, x in enumerate(xk):
        P = np.empty((len(Z), 4))
        P[:, k] = x
        P[:, o] = np.asarray(best)[o] + reg * (x - best[k]) + Z @ Lc.T
        prof[i] = chi2_points(t, F, sF, P, F_base, fit_F_base).min()
    return xk, prof


def weighted_quantiles(x, w, q=(0.15865, 0.5, 0.84135)):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return np.interp(np.asarray(q) * c[-1], c, x[o])
