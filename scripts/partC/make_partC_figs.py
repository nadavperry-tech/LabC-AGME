"""Re-draw the Part C corner plots and light curves from the saved grids
(no grid re-evaluation). Run after run_partC.py."""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
from microlens import fullcurve as FC
import run_partC as RC

for key in ("E1", "E2"):
    for mode in ("free", "fixed"):
        tag = f"{key}_{mode}"
        try:
            g = np.load(f"results/partC/partC_{tag}_grid.npz")
            pr = np.load(f"results/partC/partC_{tag}_profiles.npz")
            out = json.load(open(f"results/partC/partC_{tag}.json"))
        except FileNotFoundError:
            continue
        fc = FC.load(key)
        S, chi2, red = g["points"], g["chi2"], float(g["chi2_red"])
        n, nsig = out["aligned_grid"]["n"], out["aligned_grid"]["nsig"]
        w = np.exp(-(chi2 - chi2.min()) / (2 * red))
        w /= w.sum()
        rng = np.random.default_rng(4)
        Lc = np.linalg.cholesky(pr["C_hessian"] * max(red, 1.0))
        dz = 2 * nsig / (n - 1)
        idx = rng.choice(len(w), 400000, p=w)
        samp = S[idx] + ((rng.random((len(idx), 4)) - 0.5) * dz) @ Lc.T
        np.save(f"results/partC/partC_{tag}_samples.npy", samp.astype(np.float32))
        RC.fig_corner(fc, samp, np.ones(len(samp)), None, tag)
        RC.fig_lc(fc, out["result"], tag, mode == "free")
        print("drew", tag)
