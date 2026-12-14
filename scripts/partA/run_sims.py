"""Simulations S1-S3. Usage: python run_sims.py [s1] [s2] [s3]"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from microlens import simulate as S, pipeline as P

CFGS = ["configs/E1_OGLE-2019-BLG-0397.json", "configs/E2_OGLE-2019-BLG-0888.json"]
plt.rcParams.update({"font.size": 9, "savefig.bbox": "tight"})
todo = sys.argv[1:] or ["s1", "s2", "s3"]


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/partA/{name}.{ext}", dpi=150)
    plt.close(fig)


if "s1" in todo:
    rows = []
    variants = [dict()] + [dict(n_pts=n) for n in (10, 30, 100, 300)] \
        + [dict(snr=s) for s in (1, 3, 30)] \
        + [dict(noise_kind="student"), dict(err_scale=1.5), dict(err_scale=0.7), dict(hetero=True)]
    for v in variants:
        r = S.s1_run(**v, seed=len(rows))
        chi2 = r["chi2"]
        rows.append(dict(config={**dict(n_pts=50, snr=10, noise_kind="gauss", err_scale=1.0, hetero=False), **v},
                         bias_over_sig=((r["c"].mean(0) - r["true"]) / r["sig"].mean(0)).tolist(),
                         scatter_over_sig=(r["c"].std(0, ddof=1) / r["sig"].mean(0)).tolist(),
                         pull_mean=r["pulls"].mean(0).tolist(), pull_std=r["pulls"].std(0, ddof=1).tolist(),
                         chi2_red_mean=float((chi2 / r["dof"]).mean()),
                         ks_p_chi2=float(stats.kstest(chi2, "chi2", args=(r["dof"],)).pvalue),
                         frac_out_3sig=(np.abs(r["pulls"]) > 3).mean(0).tolist()))
        if not v:
            fig, ax = plt.subplots(1, 4, figsize=(11, 2.6))
            z = np.linspace(-4.5, 4.5, 200)
            for i, lab in enumerate(["$c_0$", "$c_1$", "$c_2$"]):
                ax[i].hist(r["pulls"][:, i], 60, range=(-4.5, 4.5), density=True, color="0.7")
                ax[i].plot(z, stats.norm.pdf(z), "k")
                ax[i].set_xlabel(f"pull of {lab}")
            x = np.linspace(chi2.min(), chi2.max(), 200)
            ax[3].hist(chi2, 60, density=True, color="0.7")
            ax[3].plot(x, stats.chi2.pdf(x, r["dof"]), "k")
            ax[3].set_xlabel(r"$\chi^2$  (dof = %d)" % r["dof"])
            save(fig, "S1_pulls_chi2")
    json.dump(rows, open("results/partA/S1_fitter_validation.json", "w"), indent=1)
    print("S1 done")
    for row in rows:
        c = row["config"]
        print(f"{str({k: c[k] for k in c}):95s} pull std {np.round(row['pull_std'], 2)}  chi2r {row['chi2_red_mean']:.2f}  KS p {row['ks_p_chi2']:.2g}")

if "s2" in todo:
    ks = list(np.round(np.arange(0.1, 1.01, 0.05), 2))
    out = {}
    fig, axs = plt.subplots(2, 3, figsize=(11, 5.5), sharex=True)
    for j, f in enumerate(CFGS):
        cfg = P.load_config(f)
        ev = P.prepare(cfg)
        r0 = P.fit_event(ev, cfg["ogle"]["fbl"][0])
        scale = float(np.sqrt(max(r0["chi2_red"], 1)))  # realistic noise (R2)
        res = {s: S.s2_scan(cfg, ks, err_scale=s, seed=7 + j) for s in (1.0, round(scale, 2))}
        out[cfg["name"]] = {str(s): v for s, v in res.items()}
        truth = np.array(res[1.0]["truth"])
        for i, q in enumerate(["t0", "u0", "tE"]):
            ax = axs[j, i]
            for s, v in res.items():
                rr = [r for r in v["rows"] if "mean" in r and r["k"] >= 0.2]  # k<0.2: too few points, see JSON
                kk = [r["k"] for r in rr]
                if s == 1.0:
                    ax.plot(kk, [r["bias0"][i] / (1 if q == "t0" else truth[i]) * (1 if q == "t0" else 100) for r in rr], "k-", label="noiseless (model bias)")
                rm = [r["rmse"][i] / (1 if q == "t0" else truth[i]) * (1 if q == "t0" else 100) for r in rr]
                sd = [r["std"][i] / (1 if q == "t0" else truth[i]) * (1 if q == "t0" else 100) for r in rr]
                ax.plot(kk, sd, "--", label="scatter, " + ("reported errors" if s == 1.0 else r"errors $\times\sqrt{\chi^2/\nu}$"))
                ax.plot(kk, rm, ":", label="RMSE, " + ("reported errors" if s == 1.0 else r"errors $\times\sqrt{\chi^2/\nu}$"))
            ax.axvline(cfg["k"], color="0.6", lw=0.8)
            ax.set_ylabel(f"{q}: " + ("[d]" if q == "t0" else "[%]"))
            ax.set_title(cfg["name"] if i == 1 else "")
            if j == 1:
                ax.set_xlabel(r"window half-width $k$  [$u_0 t_E$]")
        axs[0, 0].legend(fontsize=7)
    save(fig, "S2_bias_vs_window")
    json.dump(out, open("results/partA/S2_window_scan.json", "w"), indent=1)
    for name, v in out.items():
        for s, vv in v.items():
            print(name, "noise x", s)
            for r in vv["rows"]:
                if "mean" in r:
                    print(f"  k={r['k']:.2f} n={r['n']:3d} ({r['n_left']:2d}L) rej={r['reject']:.3f} "
                          f"relbias0 u0={100*r['rel_bias0'][1]:+.2f}% tE={100*r['rel_bias0'][2]:+.2f}% t0={r['bias0'][0]:+.3f}d | "
                          f"std t0={r['std'][0]:.3f} u0={r['std'][1]:.4f} tE={r['std'][2]:.2f} | rmse tE={r['rmse'][2]:.2f} mean tE={r['mean'][2]:.2f} med tE={r['median'][2]:.2f}")

if "s3" in todo:
    out = []
    for f in CFGS:
        cfg = P.load_config(f)
        for s in (1.0, 1.5):
            r = S.s3_bootstrap_check(cfg, cfg["k"], err_scale=s, seed=11)
            r["event"] = cfg["name"]
            out.append(r)
            print(cfg["name"], "noise x", s, "MC", np.round(r["sigma_mc"], 4), "an/MC", np.round(r["ratio_an"], 2),
                  "bs/MC", np.round(r["ratio_bs"], 2), "cov68", np.round(r["coverage_bs"], 2))
    json.dump(out, open("results/partA/S3_bootstrap_validation.json", "w"), indent=1)
