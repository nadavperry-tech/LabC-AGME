"""Core numerics for Part A: magnitude/flux conversion, weighted linear least
squares with arbitrary basis functions, point-lens model and the mapping from
parabola coefficients to (t0, u0, tE).

Conventions (see the decision log):
  F(t) = F_base [f_bl A(u) + 1 - f_bl],  u^2 = u0^2 + ((t - t0)/tE)^2
  parabola  F = c0 + c1*tau + c2*tau^2,  tau = t - t_ref
"""
import numpy as np

LN10_04 = 0.4 * np.log(10.0)


# ---------------------------------------------------------------- transforms
def mag_to_flux(m, sig_m, m_ref):
    """Flux relative to m_ref and its first-order error (D6)."""
    F = 10.0 ** (-0.4 * (np.asarray(m) - m_ref))
    return F, LN10_04 * F * np.asarray(sig_m)


def flux_to_mag(F, m_ref):
    return m_ref - 2.5 * np.log10(F)


# ---------------------------------------------------------------- linear fit
def poly_basis(degree):
    """Basis functions 1, x, ..., x^degree (any number of parameters, D5)."""
    return [lambda x, k=k: x ** k for k in range(degree + 1)]


def design_matrix(x, basis):
    return np.column_stack([f(np.asarray(x, float)) for f in basis])


def linfit(x, y, sigma, basis):
    """Weighted linear least squares for an arbitrary list of basis functions.

    Returns dict(p, cov, chi2, dof). Solved via QR of the weighted design
    matrix (numerically safer than forming A^T W A directly); the covariance is
    (A^T W A)^-1 as in the analysis plan.
    """
    A = design_matrix(x, basis)
    w = 1.0 / np.asarray(sigma, float)
    Aw, yw = A * w[:, None], np.asarray(y, float) * w
    Q, R = np.linalg.qr(Aw)
    p = np.linalg.solve(R, Q.T @ yw)
    Rinv = np.linalg.inv(R)
    cov = Rinv @ Rinv.T
    r = yw - Aw @ p
    dof = len(y) - len(basis)
    return dict(p=p, cov=cov, chi2=float(r @ r), dof=dof)


def batch_quadfit(tau, y, sigma):
    """Vectorised weighted parabola fit for many resampled data sets.

    tau, y, sigma: arrays of shape (B, N). Returns coefficients (B, 3) and the
    chi^2 per set. Normal equations are fine here because tau is centred (D7).
    """
    w = 1.0 / sigma ** 2
    S = [np.sum(w * tau ** k, axis=1) for k in range(5)]
    M = np.empty(tau.shape[:1] + (3, 3))
    for i in range(3):
        for j in range(3):
            M[:, i, j] = S[i + j]
    b = np.stack([np.sum(w * y * tau ** k, axis=1) for k in range(3)], axis=1)
    c = np.linalg.solve(M, b[..., None])[..., 0]
    model = c[:, :1] + c[:, 1:2] * tau + c[:, 2:3] * tau ** 2
    chi2 = np.sum(w * (y - model) ** 2, axis=1)
    return c, chi2


# ---------------------------------------------------------------- lensing
def magnification(u):
    u = np.asarray(u, float)
    return (u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4))


def flux_model(t, t0, u0, tE, f_bl=1.0, F_base=1.0):
    u = np.sqrt(u0 ** 2 + ((np.asarray(t) - t0) / tE) ** 2)
    return F_base * (f_bl * magnification(u) + 1.0 - f_bl)


def u_from_A(A):
    A = np.asarray(A, float)
    return np.sqrt(2.0 * (A / np.sqrt(A ** 2 - 1.0) - 1.0))


def params_to_coeffs(t0, u0, tE, f_bl, F_base, t_ref):
    """Exact second-order expansion of the point-lens flux at its peak."""
    A0 = magnification(u0)
    F_peak = F_base * (f_bl * A0 + 1 - f_bl)
    c2 = -4 * F_base * f_bl / (tE ** 2 * u0 ** 3 * (u0 ** 2 + 4) ** 1.5)
    d = t0 - t_ref
    return np.array([F_peak + c2 * d ** 2, -2 * c2 * d, c2])


def coeffs_to_params(c, t_ref, F_base, f_bl):
    """(c0, c1, c2) -> (t0, u0, tE, A0). Works element-wise on arrays.

    Non-physical inputs (c2 >= 0, A0 <= 1) give NaN; callers count them as
    rejected (D13).
    """
    c = np.asarray(c, float)
    c0, c1, c2 = c[..., 0], c[..., 1], c[..., 2]
    with np.errstate(invalid="ignore", divide="ignore"):
        t0 = t_ref - c1 / (2 * c2)
        F_peak = c0 - c1 ** 2 / (4 * c2)
        A0 = 1 + (F_peak / F_base - 1) / f_bl
        u0 = u_from_A(A0)
        tE = np.sqrt(-4 * F_base * f_bl / (c2 * u0 ** 3 * (u0 ** 2 + 4) ** 1.5))
    bad = (c2 >= 0) | (A0 <= 1) | ~np.isfinite(tE)
    out = np.stack([t0, u0, tE, A0], axis=-1)
    out[bad] = np.nan
    return out


def analytic_errors(c, cov_c, t_ref, F_base, sig_Fb, f_bl, sig_f):
    """Propagate the full coefficient covariance plus the F_base and f_bl
    uncertainties to (t0, u0, tE) with a numerical Jacobian (D16)."""
    x0 = np.r_[c, F_base, f_bl]
    C = np.zeros((5, 5))
    C[:3, :3] = cov_c
    C[3, 3], C[4, 4] = sig_Fb ** 2, sig_f ** 2

    def g(x):
        return coeffs_to_params(x[:3], t_ref, x[3], x[4])[:3]

    J = np.empty((3, 5))
    for j in range(5):
        h = 1e-6 * max(abs(x0[j]), 1e-8)
        xp, xm = x0.copy(), x0.copy()
        xp[j] += h
        xm[j] -= h
        J[:, j] = (g(xp) - g(xm)) / (2 * h)
    Cp = J @ C @ J.T
    return g(x0), np.sqrt(np.diag(Cp)), Cp
