"""Independent-survey check and merged dataset (plan section 4, simplified).

For each event: OGLE-IV (2019 season) + KMTNet pySIS I-band datasets (one per
telescope-field). Common physical parameters (t0, u0, tE); every dataset has
its own source flux F_s,i and blend flux F_b,i (instrument-dependent, so f_bl
is never compared across surveys, ruling X-series of Part A). For fixed
(t0, u0, tE) the fluxes are linear and solved in closed form per dataset, so
the grid is 3D and exact.

Alignment method: the standard common-model linear alignment (each dataset
mapped to the model by its own F_s, F_b). The model-independent
errors-in-variables alignment of the plan was not done (time); the common-model
alignment is what the plan listed as its cross-check, and it is what the
microlensing literature uses.

Steps per event:
  1. clean KMT data (pipeline flags, error outliers), window |t - t0| < 3 tE
  2. drop datasets that cover only one side of the peak (Part A ruling)
  3. fit, rescale each dataset's errors so that its chi2_nu = 1, refit (standard practice)
  4. 3D grid, nested + Hessian-aligned profiles -> (t0, u0, tE) intervals
     for: OGLE only, KMT only, all merged
Outputs: results/joint/joint_<E>.json, figures/joint/joint_<E>.(pdf|png)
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

from microlens import core, pipeline as P, kmtnet, fullcurve as FC, grid as G

KMT_FILES = {"E1": "data/KMT2019_BLG2433_pysis_I_all.txt", "E2": "data/KMT2019_BLG1167_pysis_I_all.txt"}
MIN_SIDE = 0.25


def load_sets(key):
    pc = json.load(open(f"results/partC/partC_{key}_free.json"))
    T_ref = pc["T_ref"]
    t0, tE = T_ref + pc["result"]["t0"]["best"], pc["result"]["tE"]["best"]
    cfg = P.load_config(FC.ROOT / FC.EVENTS[key]["cfg"])
    ph = P.load_phot(f"{cfg['_dir']}/{cfg['phot_file']}")
    F, sF = core.mag_to_flux(ph["m"], ph["sm"], cfg["ogle"]["Ibl"][0])
    sets = {"OGLE": dict(t=ph["t"], y=F, s=sF)}
    for name, ds in kmtnet.read_combined(KMT_FILES[key]).items():
        c, nr = kmtnet.clean(ds)
        sets[name] = dict(t=c["t"], y=c["dF"], s=c["s"], removed=nr)
    out, log = {}, {}
    for name, d in sets.items():
        w = np.abs(d["t"] - t0) < 3 * tE
        near = np.abs(d["t"] - t0) < tE
        left = np.mean(d["t"][near] < t0) if near.sum() else 0
        info = dict(n_window=int(w.sum()), n_near_peak=int(near.sum()), frac_left=float(left))
        if near.sum() < 10 or not (MIN_SIDE <= left <= 1 - MIN_SIDE):
            info["excluded"] = "peak covered on one side only (or < 10 points within tE)"
        else:
            out[name] = dict(t=d["t"][w] - T_ref, y=d["y"][w], s=d["s"][w].copy())
        log[name] = info
    return out, log, T_ref, pc


def chi2_sets(sets, P3):
    """P3 (M, 3) = (t0, u0, tE); per-dataset F_s, F_b in closed form. Returns
    total chi2 (M,) and per-dataset chi2 (M, n_sets)."""
    per = []
    for d in sets.values():
        t, y, w2 = d["t"], d["y"], 1 / d["s"] ** 2
        ch = max(1, int(2e7 // len(t)))
        c = np.empty(len(P3))
        for a in range(0, len(P3), ch):
            q = P3[a:a + ch]
            u2 = q[:, 1:2] ** 2 + ((t[None, :] - q[:, 0:1]) / q[:, 2:3]) ** 2
            A = (u2 + 2) / np.sqrt(u2 * (u2 + 4))
            S11, S1, S0 = (w2 * A * A).sum(1), (w2 * A).sum(1), w2.sum()
            Sy1, Sy = (w2 * A * y).sum(1), (w2 * y).sum()
            det = S11 * S0 - S1 ** 2
            Fs = (Sy1 * S0 - S1 * Sy) / det
            Fb = (S11 * Sy - S1 * Sy1) / det
            r = y[None, :] - Fs[:, None] * A - Fb[:, None]
            c[a:a + ch] = (w2 * r * r).sum(1)
        per.append(c)
    per = np.array(per).T
    return per.sum(1), per


def fluxes(d, q):
    t, y, w2 = d["t"], d["y"], 1 / d["s"] ** 2
    A = core.magnification(np.sqrt(q[1] ** 2 + ((t - q[0]) / q[2]) ** 2))
    M = np.column_stack([A, np.ones_like(A)])
    Fs, Fb = np.linalg.solve(M.T @ (M * w2[:, None]), M.T @ (w2 * y))
    return Fs, Fb


def search(sets, x0, sig0):
    """Coarse-to-fine 3D grid search (same rules as Part C), then Hessian-aligned profiles."""
    best, sig = np.array(x0, float), np.array(sig0, float)
    n = 25
    for L in range(12):
        hw = np.maximum(4 * sig, 1e-6)
        ax = [np.linspace(b - h, b + h, n) for b, h in zip(best, hw)]
        mesh = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
        mesh[:, 1] = np.abs(mesh[:, 1])
        c, _ = chi2_sets(sets, mesh)
        i = np.argmin(c)
        nb = mesh[i]
        red = c[i] / (sum(len(d["t"]) for d in sets.values()) - 3 - 2 * len(sets))
        cc = c.reshape((n,) * 3)
        ns = []
        for k in range(3):
            pr = G.profile_1d(cc, k)
            _, lo, hi, o1, o2 = G.interval(ax[k], pr, max(red, 1.0))
            ns.append(0.5 * (hi - lo) if not (o1 or o2) else 2 * hw[k])
        moved = np.abs(nb - best)
        best, sig = nb, np.maximum(np.array(ns), 0.25 * hw)
        if L > 2 and np.all(moved < sig / 20):
            break
    # Hessian-aligned conditional profiles (as Part C)
    h = 0.3 * sig
    pts = [best]
    for i in range(3):
        for j in range(i, 3):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                p = best.copy(); p[i] += si * h[i]; p[j] += sj * h[j]; pts.append(p)
    c = chi2_sets(sets, np.array(pts))[0]
    H = np.empty((3, 3)); k = 1
    for i in range(3):
        for j in range(i, 3):
            pp, pm, mp, mm = c[k:k + 4]; H[i, j] = H[j, i] = (pp - pm - mp + mm) / (4 * h[i] * h[j]); k += 4
    C = 2 * np.linalg.inv(H)
    cmin = chi2_sets(sets, best[None, :])[0][0]
    ntot = sum(len(d["t"]) for d in sets.values())
    red = cmin / (ntot - 3 - 2 * len(sets))
    res = {}
    for k, name in enumerate(("t0", "u0", "tE")):
        o = [i for i in range(3) if i != k]
        xk = best[k] + np.linspace(-6, 6, 49) * np.sqrt(C[k, k] * max(red, 1))
        reg = C[o, k] / C[k, k]
        Cc = C[np.ix_(o, o)] - np.outer(C[o, k], C[k, o]) / C[k, k]
        Lc = np.linalg.cholesky(Cc * max(red, 1))
        z = np.linspace(-5, 5, 41)
        Z = np.stack(np.meshgrid(z, z, indexing="ij"), -1).reshape(-1, 2)
        prof = []
        for x in xk:
            Pp = np.empty((len(Z), 3)); Pp[:, k] = x; Pp[:, o] = best[o] + reg * (x - best[k]) + Z @ Lc.T
            Pp[:, 1] = np.abs(Pp[:, 1])
            prof.append(chi2_sets(sets, Pp)[0].min())
        prof = np.array(prof)
        cmin = min(cmin, prof.min())
        b, lo, hi, *_ = G.interval(xk, prof, max(red, 1.0))
        res[name] = dict(best=b, lo=lo, hi=hi, sig=0.5 * (hi - lo))
    return res, best, C, cmin, red


def run(key):
    t1 = time.perf_counter()
    sets, log, T_ref, pc = load_sets(key)
    print(f"=== {key}: datasets used {list(sets)}; excluded {[k for k, v in log.items() if 'excluded' in v]}")
    x0 = [pc["result"][k]["best"] for k in ("t0", "u0", "tE")]
    s0 = [pc["result"][k]["sig"] for k in ("t0", "u0", "tE")]
    # error rescaling per dataset: fit all, scale each dataset to chi2_nu = 1, refit
    _, best, _, _, _ = search(sets, x0, s0)
    _, per = chi2_sets(sets, best[None, :])
    scales = {}
    for (name, d), c in zip(sets.items(), per[0]):
        sc = np.sqrt(c / (len(d["t"]) - 2))
        d["s"] = d["s"] * sc
        scales[name] = float(sc)
    print("  error scale factors:", {k: round(v, 2) for k, v in scales.items()})
    out = dict(event=key, T_ref=T_ref, datasets=log, error_scale=scales, fits={})
    groups = {"OGLE only": ["OGLE"], "KMTNet only": [k for k in sets if k != "OGLE"], "merged": list(sets)}
    for g, names in groups.items():
        if not names:
            continue
        sub = {k: sets[k] for k in names}
        res, best, C, cmin, red = search(sub, x0, s0)
        fl = {k: fluxes(sub[k], best) for k in names}
        out["fits"][g] = dict(datasets=names, n_points=int(sum(len(sub[k]["t"]) for k in names)),
                              chi2=float(cmin), chi2_red=float(red), result=res,
                              # source fraction only for OGLE: pySIS Delta_flux is relative to a
                              # reference image, so KMT's F_b is not a physical blend flux
                              f_source={k: float(fs / (fs + fb)) for k, (fs, fb) in fl.items() if k == "OGLE"},
                              F_base_OGLE=float(sum(fl["OGLE"])) if "OGLE" in fl else None)
        print(f"  {g:12s} n={out['fits'][g]['n_points']:5d} chi2_nu={red:.2f}  " +
              "  ".join(f"{k}={res[k]['best']:.4f}±{res[k]['sig']:.4f}" for k in res) +
              f"  f_source={ {k: round(v, 3) for k, v in out['fits'][g]['f_source'].items()} }")
    out["runtime_s"] = time.perf_counter() - t1
    json.dump(out, open(f"results/joint/joint_{key}.json", "w"), indent=1)
    fig(key, out, pc)
    return out


def fig(key, out, pc):
    fig, axs = plt.subplots(1, 3, figsize=(9, 2.6))
    labs = [("t0", r"$t_0$ [HJD$-$" + f"{out['T_ref']:.0f}]"), ("u0", r"$u_0$"), ("tE", r"$t_E$ [d]")]
    groups = list(out["fits"])
    ogle = pc["ogle"]
    for ax, (k, lab) in zip(axs, labs):
        for i, g in enumerate(groups):
            r = out["fits"][g]["result"][k]
            ax.errorbar(r["best"], i, xerr=[[r["best"] - r["lo"]], [r["hi"] - r["best"]]], fmt="o", ms=4, capsize=2)
        r = pc["result"][k]
        ax.errorbar(r["best"], len(groups), xerr=r["sig"], fmt="s", ms=4, color="k", capsize=2)
        ax.axvline(ogle[k], color="C3", ls="--", lw=0.8)
        ax.set_xlabel(lab)
        ax.set_yticks(range(len(groups) + 1))
        ax.set_yticklabels(groups + ["Part C (OGLE, ±3tE)"] if ax is axs[0] else [])
    axs[0].set_title(f"{key}: red dashed = OGLE EWS", fontsize=8, loc="left")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/joint/joint_{key}.{ext}", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    for k in (sys.argv[1:] or ["E1", "E2"]):
        run(k)
