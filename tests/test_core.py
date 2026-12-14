import numpy as np
from microlens import core, pipeline


def test_mag_flux_roundtrip():
    m = np.array([15.0, 16.2, 17.5])
    F, sF = core.mag_to_flux(m, 0.01, 16.0)
    assert np.allclose(core.flux_to_mag(F, 16.0), m)
    assert np.allclose(sF, 0.4 * np.log(10) * F * 0.01)


def test_linfit_exact_polynomial_any_degree():
    x = np.linspace(-3, 3, 40)
    for deg in (1, 2, 4):
        true = np.arange(1, deg + 2) * 0.3
        y = sum(c * x ** k for k, c in enumerate(true))
        r = core.linfit(x, y, np.full_like(x, 0.1), core.poly_basis(deg))
        assert np.allclose(r["p"], true, atol=1e-10)
        assert r["dof"] == 40 - (deg + 1) and r["chi2"] < 1e-15


def test_linfit_covariance_matches_normal_equations():
    rng = np.random.default_rng(0)
    x = rng.uniform(-2, 2, 30); s = rng.uniform(0.5, 2, 30)
    A = core.design_matrix(x, core.poly_basis(2))
    C = np.linalg.inv(A.T @ np.diag(1 / s ** 2) @ A)
    r = core.linfit(x, rng.normal(size=30), s, core.poly_basis(2))
    assert np.allclose(r["cov"], C)


def test_batch_quadfit_matches_linfit():
    rng = np.random.default_rng(1)
    x = rng.uniform(-2, 2, (5, 25)); y = rng.normal(size=(5, 25)); s = rng.uniform(.5, 1, (5, 25))
    c, chi2 = core.batch_quadfit(x, y, s)
    for i in range(5):
        r = core.linfit(x[i], y[i], s[i], core.poly_basis(2))
        assert np.allclose(c[i], r["p"]) and np.isclose(chi2[i], r["chi2"])


def test_coeff_param_roundtrip_with_blending():
    for t0, u0, tE, f in [(3.0, 0.78, 20.5, 1.0), (-1.2, 0.32, 26.7, 0.325), (0.4, 0.15, 50, 0.2)]:
        c = core.params_to_coeffs(t0, u0, tE, f, 1.3, 0.0)
        t0r, u0r, tEr, A0 = core.coeffs_to_params(c, 0.0, 1.3, f)
        assert np.allclose([t0r, u0r, tEr], [t0, u0, tE], rtol=1e-10)
        assert np.isclose(A0, core.magnification(u0))


def test_degeneracy_table_from_plan():
    """Plan section 1: these (f_bl, u0, tE) sets give the same parabola."""
    ref = core.params_to_coeffs(0, 0.489, 16.5, 1.0, 1.0, 0)
    for f in (0.8, 0.5, 0.3, 0.2):
        u0, tE = core.coeffs_to_params(ref, 0, 1.0, f)[1:3]
        assert np.allclose(core.params_to_coeffs(0, u0, tE, f, 1.0, 0), ref)
    u0, tE = core.coeffs_to_params(ref, 0, 1.0, 0.5)[1:3]
    assert abs(u0 - 0.300) < 2e-3 and abs(tE - 25.0) < 0.1


def test_nonphysical_rejected():
    assert np.all(np.isnan(core.coeffs_to_params([1.2, 0, +0.01], 0, 1, 1)))   # c2 > 0
    assert np.all(np.isnan(core.coeffs_to_params([0.9, 0, -0.01], 0, 1, 1)))   # A0 < 1


def test_bootstrap_noiseless_returns_truth():
    t = np.r_[np.linspace(-3, 3, 41), np.linspace(300, 400, 200)]
    F = np.ones_like(t)  # exact baseline
    F[:41] = np.polyval(core.params_to_coeffs(0.1, .8, 20., 1., 1., 0)[::-1], t[:41])
    win = np.abs(t) < 5; base = t > 200
    b = pipeline.bootstrap(t, F, np.full_like(t, 1e-3), win, base, 0.0, 1.0, n_boot=500)
    assert b["reject_frac"] == 0
    assert np.allclose(b["tE"], 20.0, rtol=1e-6) and np.allclose(b["u0"], .8, rtol=1e-6)
