"""Abridged data table for the paper (AASTeX deluxetable): first rows of each
event's OGLE photometry around the peak; the full files are in data/ (repo)."""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import numpy as np

rows = []
for ev, f, t0 in (("OGLE-2019-BLG-0397", "data/OGLE2019_BLG0397_phot.dat", 2458604.13),
                  ("OGLE-2019-BLG-0888", "data/OGLE2019_BLG0888_phot.dat", 2458668.14)):
    d = np.loadtxt(f)
    i = np.argmin(abs(d[:, 0] - t0))
    for r in d[i - 3:i + 3]:
        rows.append(f"{ev} & {r[0]:.5f} & {r[1]:.3f} & {r[2]:.3f} & {r[3]:.2f} & {r[4]:.0f} \\\\")
tex = r"""\begin{deluxetable*}{lccccc}
\tablecaption{OGLE-IV $I$-band photometry of the two events (abridged; six epochs around each peak).\label{tab:data}}
\tablehead{\colhead{Event} & \colhead{HJD} & \colhead{$I$ [mag]} & \colhead{$\sigma_I$ [mag]} & \colhead{Seeing [pix]} & \colhead{Sky [ADU]}}
\startdata
""" + "\n".join(rows) + r"""
\enddata
\tablecomments{Table \ref{tab:data} is published in its entirety (3354 and 3883 epochs) in the GitHub repository; a portion is shown here for guidance regarding its form and content. Seeing in pixels of 0.26$''$. Source: OGLE-IV Early Warning System.}
\end{deluxetable*}
"""
open("results/paper/data_table_abridged.tex", "w").write(tex)
print(tex)
