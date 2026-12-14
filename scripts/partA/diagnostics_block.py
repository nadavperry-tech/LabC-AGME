"""Diagnostic for the Discussion: night-block bootstrap vs pairs bootstrap,
and influence of the single largest outlier (D12). Not part of the main result."""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json, numpy as np
from microlens import pipeline as P, core
out = {}
for f in ["configs/E1_OGLE-2019-BLG-0397.json", "configs/E2_OGLE-2019-BLG-0888.json"]:
    cfg = P.load_config(f); og = cfg["ogle"]; ev = P.prepare(cfg)
    fb, sf = og["fbl"][0], og["fbl"][1] if cfg["fbl_mode"] == "gauss" else 0.0
    t, F, s = ev.t[ev.win] - ev.t_ref, ev.F[ev.win], ev.sF[ev.win]
    night = np.floor(ev.t[ev.win] - 0.5).astype(int)            # HJD night index (Chile)
    nights = np.unique(night); idx = [np.nonzero(night == n)[0] for n in nights]
    Fb, sFb = P.weighted_mean(ev.F[ev.base], ev.sF[ev.base])
    rng = np.random.default_rng(5); res = []
    for _ in range(20000):
        pick = np.concatenate([idx[i] for i in rng.integers(0, len(idx), len(idx))])
        if len(pick) < 6: continue
        r = core.linfit(t[pick], F[pick], s[pick], core.poly_basis(2))
        fbi = fb + sf * rng.standard_normal() if sf else fb
        res.append(core.coeffs_to_params(r["p"], ev.t_ref, Fb + ev.extra["sig_Fb_sys"] * rng.standard_normal(), fbi)[:3])
    res = np.array(res); res = res[np.all(np.isfinite(res), 1)]
    p16, p50, p84 = np.percentile(res, [15.865, 50, 84.135], axis=0)
    # nightly-mean residual scatter vs expectation
    r0 = P.fit_event(ev, fb, sf); mod = np.polyval(r0["c"][::-1], t)
    z = []
    for ii in idx:
        w = 1 / s[ii] ** 2
        z.append(np.sum(w * (F[ii] - mod[ii])) / np.sum(w) * np.sqrt(np.sum(w)))
    # drop the largest |pull| point
    pull = (F - mod) / s; j = np.argmax(np.abs(pull)); keep = np.arange(len(t)) != j
    ev2 = P.prepare(cfg); wi = np.nonzero(ev2.win)[0]; ev2.win[wi[j]] = False
    r2 = P.fit_event(ev2, fb, sf)
    out[cfg["name"]] = dict(n_nights=len(nights), pts_per_night=float(len(t) / len(nights)),
                            block_median=p50.tolist(), block_sigma68=((p84 - p16) / 2).tolist(),
                            nightly_mean_pull_rms=float(np.std(z, ddof=1)),
                            drop_max_pull=dict(pull=float(pull[j]), tau=float(t[j]),
                                               params=r2["params"]))
    print(cfg["name"], json.dumps(out[cfg["name"]], indent=0))
json.dump(out, open("results/partA/diagnostics_block_outlier.json", "w"), indent=1)
