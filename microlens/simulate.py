"""Synthetic data for simulations S1-S3 (plan section 3).

Number of points, SNR, noise distribution and error mis-scaling are all
arguments, as the brief requires.
"""
import numpy as np

from . import core, pipeline


def noise(rng, shape, kind="gauss", nu=3):
    """Unit-variance noise. 'student' = Student-t with nu dof rescaled to unit
    variance (heavy tails, same rms)."""
    if kind == "gauss":
        return rng.standard_normal(shape)
    if kind == "student":
        return rng.standard_t(nu, shape) / np.sqrt(nu / (nu - 2))
    raise ValueError(kind)


# ---------------------------------------------------------------- S1
def s1_run(n_pts=50, snr=10.0, n_sets=10000, noise_kind="gauss", err_scale=1.0,
           hetero=False, seed=0):
    """Fit many synthetic parabolas y = c0 + c1 x + c2 x^2, x in [-1, 1].

    SNR = |c2| * 1^2 / sigma: curvature drop from centre to window edge in
    units of the per-point error. err_scale = true noise / reported sigma.
    hetero: reported sigma varies x0.5-x2 between points.
    """
    rng = np.random.default_rng(seed)
    true = np.array([1.0, 0.05, -0.1])
    sig0 = abs(true[2]) / snr
    x = np.tile(np.linspace(-1, 1, n_pts), (n_sets, 1))
    sig = np.full_like(x, sig0)
    if hetero:
        sig = sig0 * np.exp(rng.uniform(np.log(0.5), np.log(2), x.shape))
    y = true[0] + true[1] * x + true[2] * x ** 2 + err_scale * sig * noise(rng, x.shape, noise_kind)
    c, chi2 = core.batch_quadfit(x, y, sig)
    # analytic covariance per set (same x, so per-set only through sigma)
    w = 1 / sig ** 2
    S = [np.sum(w * x ** k, axis=1) for k in range(5)]
    M = np.stack([np.stack([S[i + j] for j in range(3)], -1) for i in range(3)], -2)
    cov = np.linalg.inv(M)
    sc = np.sqrt(np.diagonal(cov, axis1=1, axis2=2))
    pulls = (c - true) / sc
    return dict(c=c, sig=sc, pulls=pulls, chi2=chi2, dof=n_pts - 3, true=true)


# ---------------------------------------------------------------- S2 / S3
def synthetic_event(ev, f_bl, rng, n_sets, err_scale=1.0, noise_kind="gauss"):
    """Point-lens light curves with the event's OGLE parameters, on the real
    timestamps with the real error bars (true noise = err_scale * sigma)."""
    og = ev.ogle
    F0 = core.flux_model(ev.t, og["Tmax"][0], og["umin"][0], og["tau"][0], f_bl, 1.0)
    return F0[None, :] + err_scale * ev.sF[None, :] * noise(rng, (n_sets, ev.t.size), noise_kind)


def s2_scan(cfg, ks, n_sets=4000, err_scale=1.0, seed=0):
    """Bias and scatter of (t0, u0, tE) vs window half-width k (real cadence)."""
    rng = np.random.default_rng(seed)
    og = cfg["ogle"]
    f = og["fbl"][0]
    truth = np.array([og["Tmax"][0], og["umin"][0], og["tau"][0]])
    ev_all = pipeline.prepare(cfg, k=max(ks))
    rows = []
    # one noise realisation set per scan, reused for every k (paired comparison)
    sims = synthetic_event(ev_all, f, rng, n_sets, err_scale)
    base = ev_all.base
    wb = 1 / ev_all.sF[base] ** 2
    Fb = (sims[:, base] * wb).sum(1) / wb.sum()
    F0 = core.flux_model(ev_all.t, *truth, f, 1.0)
    for k in ks:
        win = np.abs(ev_all.t - ev_all.t_ref) < k * og["umin"][0] * og["tau"][0]
        n, nl = int(win.sum()), int((win & (ev_all.t < ev_all.t_ref)).sum())
        if n < 5 or nl < 2 or n - nl < 2:
            rows.append(dict(k=k, n=n, n_left=nl)); continue
        tau = np.broadcast_to(ev_all.t[win] - ev_all.t_ref, (n_sets, n))
        s = np.broadcast_to(ev_all.sF[win], (n_sets, n))
        c, _ = core.batch_quadfit(tau, sims[:, win], s)
        p = core.coeffs_to_params(c, ev_all.t_ref, Fb, f)[:, :3]
        good = np.all(np.isfinite(p), 1)
        # noiseless fit on the same cadence: pure model (parabola) bias
        r0 = core.linfit(tau[0], F0[win], ev_all.sF[win], core.poly_basis(2))
        p0 = core.coeffs_to_params(r0["p"], ev_all.t_ref, 1.0, f)[:3]
        pg = p[good]
        rows.append(dict(
            k=k, n=n, n_left=nl, reject=float(1 - good.mean()),
            bias0=(p0 - truth).tolist(), rel_bias0=((p0 - truth) / truth).tolist(),
            mean=pg.mean(0).tolist(), median=np.median(pg, 0).tolist(),
            std=pg.std(0, ddof=1).tolist(),
            rmse=np.sqrt(((pg - truth) ** 2).mean(0)).tolist()))
    return dict(truth=truth.tolist(), err_scale=err_scale, n_sets=n_sets, rows=rows)


def s3_bootstrap_check(cfg, k, n_data=200, n_boot=1000, err_scale=1.0, seed=0):
    """Compare bootstrap sigma, analytic sigma and the true (MC) scatter."""
    rng = np.random.default_rng(seed)
    og = cfg["ogle"]
    f = og["fbl"][0]
    ev = pipeline.prepare(cfg, k=k)
    ev.extra["sig_Fb_sys"] = 0.0  # synthetic baselines have no season offsets
    sims = synthetic_event(ev, f, rng, n_data, err_scale)
    est, s_an, s_bs = [], [], []
    for i in range(n_data):
        ev.F = sims[i]
        r = pipeline.fit_event(ev, f)
        est.append([r["params"][q] for q in ("t0", "u0", "tE")])
        s_an.append([r["sig"][q] for q in ("t0", "u0", "tE")])
        b = pipeline.bootstrap(ev.t, ev.F, ev.sF, ev.win, ev.base, ev.t_ref, f,
                               n_boot=n_boot, seed=seed + 1000 + i, chunk=n_boot)
        s_bs.append([np.nanstd(b[q], ddof=1) for q in ("t0", "u0", "tE")])
    est, s_an, s_bs = map(np.array, (est, s_an, s_bs))
    ok = np.all(np.isfinite(est), 1)
    s_mc = est[ok].std(0, ddof=1)
    return dict(k=k, err_scale=err_scale, n_data=n_data, n_boot=n_boot,
                sigma_mc=s_mc.tolist(),
                sigma_an_median=np.median(s_an[ok], 0).tolist(),
                sigma_bs_median=np.median(s_bs[ok], 0).tolist(),
                ratio_an=(np.median(s_an[ok], 0) / s_mc).tolist(),
                ratio_bs=(np.median(s_bs[ok], 0) / s_mc).tolist(),
                coverage_bs=np.mean(np.abs(est[ok] - np.array([og["Tmax"][0], og["umin"][0], og["tau"][0]])
                                           - (est[ok].mean(0) - np.array([og["Tmax"][0], og["umin"][0], og["tau"][0]])))
                                    < s_bs[ok], 0).tolist())
