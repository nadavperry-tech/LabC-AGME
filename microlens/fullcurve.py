"""Data preparation for the full-curve grid fits (Parts B and C, plan 3.0).

- Flux relative to OGLE's baseline magnitude I_bl (same as Part A, D6).
- F_base fixed to the Part A value (weighted mean of the baseline set, with
  the season-to-season systematic R1 in its error).
- Window: |t - t0_A| < ntE * tE_A, with t0_A, tE_A our own Part A values
  (bootstrap Gaussian mu). Default ntE = 3 (plan P6).
- Times are returned relative to T_REF (a round number near the peak) so
  that t0 grids are well conditioned.
"""
import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import core, pipeline as P

ROOT = Path(__file__).resolve().parent.parent

EVENTS = {
    "E1": dict(cfg="configs/E1_OGLE-2019-BLG-0397.json", run="OGLE-2019-BLG-0397"),
    "E2": dict(cfg="configs/E2_OGLE-2019-BLG-0888.json", run="OGLE-2019-BLG-0888"),
}


@dataclass
class FullCurve:
    key: str
    name: str
    t: np.ndarray          # days, relative to T_ref
    F: np.ndarray
    sF: np.ndarray
    T_ref: float
    F_base: float
    sig_F_base: float
    partA: dict            # our Part A values: t0 (relative), u0, tE and their sigmas
    ogle: dict             # OGLE EWS values, t0 relative
    ntE: float
    n_all: int


def partA_values(run):
    out = {}
    with open(ROOT / "results/partA/partA_summary.csv") as f:
        for row in csv.DictReader(f):
            if row["run"] == run:
                out[row["param"]] = float(row["ours"])
                out["sig_" + row["param"]] = float(row["sigma_boot"])
    return out


def load(key, ntE=3.0, F_base_shift=0.0):
    ev = EVENTS[key]
    cfg = P.load_config(ROOT / ev["cfg"])
    ph = P.load_phot(Path(cfg["_dir"]) / cfg["phot_file"])
    og = cfg["ogle"]
    F, sF = core.mag_to_flux(ph["m"], ph["sm"], og["Ibl"][0])
    res = json.load(open(ROOT / f"results/partA/{ev['run']}.json"))
    Fb, sFb = res["fit"]["F_base"], res["fit"]["sig_F_base"]
    A = partA_values(ev["run"])
    T_ref = float(np.round(A["t0"], -1))
    win = np.abs(ph["t"] - A["t0"]) < ntE * A["tE"]
    partA = dict(t0=A["t0"] - T_ref, u0=A["u0"], tE=A["tE"],
                 sig_t0=A["sig_t0"], sig_u0=A["sig_u0"], sig_tE=A["sig_tE"])
    ogle = dict(t0=og["Tmax"][0] - T_ref, sig_t0=og["Tmax"][1],
                u0=og["umin"][0], sig_u0=og["umin"][1],
                tE=og["tau"][0], sig_tE=og["tau"][1],
                f_bl=og["fbl"][0], sig_f_bl=og["fbl"][1])
    return FullCurve(key, cfg["name"], ph["t"][win] - T_ref, F[win], sF[win], T_ref,
                     Fb + F_base_shift * sFb, sFb, partA, ogle, ntE, int(win.sum()))
