"""Event pipeline (plan section 2): load -> clean -> flux -> baseline ->
window -> linear fit -> derived parameters -> bootstrap -> OGLE comparison."""
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import core


# ---------------------------------------------------------------- io
def load_config(path):
    with open(path) as f:
        cfg = json.load(f)
    cfg["_dir"] = str(Path(path).resolve().parent)
    return cfg


def load_phot(path):
    """OGLE phot.dat: HJD, I [mag], sigma_I, seeing [pix], sky level."""
    d = np.loadtxt(path)
    ok = np.all(np.isfinite(d), axis=1) & (d[:, 2] > 0)  # D12: drop only unusable rows
    return dict(t=d[ok, 0], m=d[ok, 1], sm=d[ok, 2], seeing=d[ok, 3], sky=d[ok, 4],
                n_dropped=int((~ok).sum()))


@dataclass
class EventData:
    name: str
    t: np.ndarray
    F: np.ndarray
    sF: np.ndarray
    seeing: np.ndarray
    win: np.ndarray        # boolean mask, peak window (D8)
    base: np.ndarray       # boolean mask, baseline set (D9)
    t_ref: float
    half_width: float
    ogle: dict
    m_ref: float
    extra: dict = field(default_factory=dict)


def prepare(cfg, k=None):
    """Load an event and select the window and baseline points."""
    ph = load_phot(Path(cfg["_dir"]) / cfg["phot_file"])
    og = cfg["ogle"]
    m_ref = og["Ibl"][0]
    F, sF = core.mag_to_flux(ph["m"], ph["sm"], m_ref)
    k = cfg["k"] if k is None else k
    t_ref = og["Tmax"][0]                                  # D7
    hw = k * og["umin"][0] * og["tau"][0]                  # D8
    win = np.abs(ph["t"] - t_ref) < hw
    base = np.abs(ph["t"] - og["Tmax"][0]) > cfg.get("base_ntE", 10) * og["tau"][0]
    seasons = season_means(ph["t"][base], F[base], sF[base])
    sys = float(np.std([s[2] for s in seasons], ddof=1)) if len(seasons) > 1 else 0.0
    return EventData(cfg["name"], ph["t"], F, sF, ph["seeing"], win, base, t_ref, hw,
                     og, m_ref, dict(n_dropped=ph["n_dropped"], k=k, seasons=seasons,
                                     sig_Fb_sys=sys if cfg.get("baseline_sys", True) else 0.0))


def season_means(t, F, sF, gap=60.0):
    """Split the baseline into observing seasons (gaps > `gap` days) and return
    (t_start, n, weighted mean, error) per season. Used for the season-to-season
    systematic on F_base (ruling R1 in the decision log)."""
    o = np.argsort(t)
    t, F, sF = t[o], F[o], sF[o]
    cuts = np.r_[0, np.nonzero(np.diff(t) > gap)[0] + 1, len(t)]
    out = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b - a >= 20:
            mu, s = weighted_mean(F[a:b], sF[a:b])
            out.append((float(t[a]), int(b - a), float(mu), float(s)))
    return out


def weighted_mean(F, sF):
    w = 1 / sF ** 2
    mu = np.sum(w * F) / np.sum(w)
    return mu, 1 / np.sqrt(np.sum(w))


# ---------------------------------------------------------------- single fit
def fit_event(ev, f_bl, sig_f=0.0):
    """Linear chi^2 parabola fit on the window and analytic parameter errors."""
    Fb, sFb_stat = weighted_mean(ev.F[ev.base], ev.sF[ev.base])
    sFb = float(np.hypot(sFb_stat, ev.extra.get("sig_Fb_sys", 0.0)))
    tau = ev.t[ev.win] - ev.t_ref
    res = core.linfit(tau, ev.F[ev.win], ev.sF[ev.win], core.poly_basis(2))
    p, sp, Cp = core.analytic_errors(res["p"], res["cov"], ev.t_ref, Fb, sFb, f_bl, sig_f)
    red = res["chi2"] / res["dof"]
    return dict(c=res["p"], cov_c=res["cov"], chi2=res["chi2"], dof=res["dof"],
                chi2_red=red, F_base=Fb, sig_F_base=sFb, sig_F_base_stat=sFb_stat,
                params=dict(zip(["t0", "u0", "tE"], p)),
                sig=dict(zip(["t0", "u0", "tE"], sp)),
                sig_scaled=dict(zip(["t0", "u0", "tE"], sp * np.sqrt(max(red, 1.0)))),  # D11
                corr=(Cp / np.outer(sp, sp)).tolist(),
                n_win=int(ev.win.sum()),
                n_left=int((ev.win & (ev.t < ev.t_ref)).sum()),
                n_base=int(ev.base.sum()))


# ---------------------------------------------------------------- bootstrap
def bootstrap(t, F, sF, win, base, t_ref, f_bl, sig_f=0.0, n_boot=20000, seed=1,
              chunk=2000, sig_Fb_sys=0.0):
    """Pairs bootstrap (D13): resample (t, F, sigma) with replacement,
    separately inside the window and inside the baseline set; refit; derive
    (t0, u0, tE). f_bl is drawn from N(f_bl, sig_f) per iteration (D10), and
    the season-to-season baseline systematic is added as N(0, sig_Fb_sys) (R1).

    Returns dict with arrays t0, u0, tE (NaN = rejected) and the reject fraction.
    """
    rng = np.random.default_rng(seed)
    tw, Fw, sw = t[win] - t_ref, F[win], sF[win]
    Fbs, wbs = F[base], 1 / sF[base] ** 2
    nw, nb = len(tw), len(Fbs)
    out = np.empty((n_boot, 3))
    fbl_draws = np.empty(n_boot)
    for s in range(0, n_boot, chunk):
        B = min(chunk, n_boot - s)
        iw = rng.integers(0, nw, (B, nw))
        ib = rng.integers(0, nb, (B, nb))
        Fb = np.sum(wbs[ib] * Fbs[ib], axis=1) / np.sum(wbs[ib], axis=1)
        if sig_Fb_sys > 0:
            Fb = Fb + sig_Fb_sys * rng.standard_normal(B)
        c, _ = core.batch_quadfit(tw[iw], Fw[iw], sw[iw])
        fb = f_bl + sig_f * rng.standard_normal(B) if sig_f > 0 else np.full(B, f_bl)
        fbl_draws[s:s + B] = fb
        out[s:s + B] = core.coeffs_to_params(c, t_ref, Fb, fb)[:, :3]
    rej = ~np.all(np.isfinite(out), axis=1)
    return dict(t0=out[:, 0], u0=out[:, 1], tE=out[:, 2], f_bl=fbl_draws,
                reject_frac=float(rej.mean()), n_boot=n_boot)


def summarize(x, nbins=80):
    """D14: Gaussian fit to the histogram (main) + median and 16-84 % (check)."""
    from scipy.optimize import curve_fit
    from scipy.stats import skew
    x = x[np.isfinite(x)]
    med, lo, hi = np.percentile(x, [50, 15.865, 84.135])
    cnt, edges = np.histogram(x, bins=nbins, range=(med - 5 * (hi - lo), med + 5 * (hi - lo)))
    ctr = 0.5 * (edges[1:] + edges[:-1])
    g = lambda z, a, mu, s: a * np.exp(-0.5 * ((z - mu) / s) ** 2)
    m = cnt > 0
    popt, pcov = curve_fit(g, ctr[m], cnt[m], p0=[cnt.max(), med, 0.5 * (hi - lo)],
                           sigma=np.sqrt(np.maximum(cnt[m], 1)), absolute_sigma=True)
    return dict(mu=float(popt[1]), sigma=float(abs(popt[2])), mean=float(x.mean()),
                std=float(x.std(ddof=1)), median=float(med), p16=float(lo), p84=float(hi),
                skew=float(skew(x)), gauss_popt=popt.tolist(), edges=edges, counts=cnt)


def nsigma(p, sp, p_ogle, sp_ogle):
    """D4: |p - p_OGLE| / sqrt(sigma^2 + sigma_OGLE^2)."""
    return abs(p - p_ogle) / np.hypot(sp, sp_ogle)
