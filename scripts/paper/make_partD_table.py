"""Paper table of the lens physical parameters (Results, Part D).

Reads results/partC (tE), results/partD (parallax and Galactic-model posteriors)
and re-runs the Part D Monte Carlo (same seed and weights as run_partD_mass.py)
for the M-dwarf probability. Intervals are written as median and 68% range,
with the quantiles rounded first, as in the text.
Output: results/paper/partD_table.tex
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_ROOT / "scripts" / "partD")); _os.chdir(_ROOT)
import json
import numpy as np
import run_partD_mass as D


def jload(p):
    return json.load(open(p))


def iv(q, nd):
    lo, me, hi = (round(x, nd) for x in q)
    f = f"{{:.{nd}f}}"
    return f"${f.format(me)}^{{+{f.format(hi - me)}}}_{{-{f.format(me - lo)}}}$"


def p_mdwarf(key, sims, par):
    s = sims[key]
    tes = np.load(f"results/partC/partC_{key}_free_samples.npy")[:, 2]
    w = s["w"] * D.tE_like(tes, s["tE"]) * D.piE_like(key, s["piEN"], s["piEE"])
    m = (s["M"] >= 0.08) & (s["M"] <= 0.6)
    return float(np.sum(w * m) / np.sum(w))


def main():
    par = jload("results/partD/partD_parallax.json")
    mass = jload("results/partD/partD_mass.json")
    sims = {k: D.simulate(dict(par[k])) for k in ("E1", "E2")}
    col = {}
    for key in ("E1", "E2"):
        c = jload(f"results/partC/partC_{key}_free.json")["result"]["tE"]
        r = mass[f"{key}_free"]["tE+piE"]
        pe = par[key]["piEE_profile"]
        col[key] = dict(
            tE=f"${c['best']:.2f}^{{+{c['plus']:.2f}}}_{{-{c['minus']:.2f}}}$",
            pibound=(f"$\\pi_{{{{\\rm E}},E}} \\in [{pe['lo95']:.2f}, {pe['hi95']:.2f}]$" if key == "E1"
                     else "none"),
            dchi=f"{par[key]['dchi2_rescaled']:.1f}",
            thetaE=iv(r["thetaE"], 2), mu=iv(r["mu"], 1), piE=iv(r["piE"], 2),
            M=iv(r["M"], 2), DL=iv(r["DL"], 1),
            Pdisk=f"{r['P_disk']:.2f}", Pmd=f"{p_mdwarf(key, sims, par):.2f}",
            MtE=f"{mass[f'{key}_free']['tE']['M'][1]:.2f}")
    col["E2"]["MtE"] += f" ({mass['E2_fixed']['tE']['M'][1]:.2f})"
    rows = [
        ("$\\tE$ (d), Part C", "tE"),
        ("Parallax bound (95\\%)", "pibound"),
        ("Parallax $\\dchisq/\\chisqred$", "dchi"),
        ("$\\theta_{\\rm E}$ (mas)", "thetaE"),
        ("$\\mu_{\\rm rel}$ (mas\\,yr$^{-1}$)", "mu"),
        ("$\\pi_{\\rm E}$", "piE"),
        ("$\\ML$ ($\\Msun$)", "M"),
        ("$\\DL$ (kpc)", "DL"),
        ("$P$(disk)", "Pdisk"),
        ("$P$(M dwarf)", "Pmd"),
        ("$\\ML$ from $\\tE$ only ($\\Msun$)", "MtE"),
    ]
    body = "\n".join(f"{lab} & {col['E1'][k]} & {col['E2'][k]} \\\\" for lab, k in rows)
    tex = r"""\begin{deluxetable}{lcc}[htb!]
\tabletypesize{\scriptsize}
\tablecaption{Physical parameters of the lenses from the Galactic model:
posterior medians and 68\% intervals, using $\tE$ and the
$\boldsymbol{\pi}_{\rm E}$ grid.\label{tab:physD}}
\tablehead{\colhead{Quantity} & \colhead{E1} & \colhead{E2}}
\startdata
""" + body + r"""
\enddata
\tablecomments{Only $\tE$ and the parallax bound are measured;
$\theta_{\rm E}$, $\mu_{\rm rel}$ and $\pi_{\rm E}$ follow mainly from the
distances and velocities of the Galactic model. M dwarf:
$0.08\le\ML\le0.6\,\Msun$. Last row: $\tE$ alone, with $\Fbase$ fitted;
in parentheses, the all-season baseline.}
\end{deluxetable}
"""
    _os.makedirs("results/paper", exist_ok=True)
    open("results/paper/partD_table.tex", "w").write(tex)
    print(tex)


if __name__ == "__main__":
    main()
