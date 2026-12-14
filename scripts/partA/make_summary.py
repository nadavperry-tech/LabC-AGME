"""Collect results into the meeting-2 table (CSV + LaTeX) and a 2x3 histogram figure."""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]  # repository root
_sys.path.insert(0, str(_ROOT)); _sys.path.insert(0, str(_pl.Path(__file__).resolve().parent)); _os.chdir(_ROOT)
import json, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from microlens import pipeline as P
runs = [("OGLE-2019-BLG-0397", "E1, $f_{bl}=1$"), ("OGLE-2019-BLG-0888", "E2, $f_{bl}=0.325\\pm0.011$"),
        ("OGLE-2019-BLG-0888_fbl1", "E2, $f_{bl}=1$ (comparison)")]
rows = []
for tag, lab in runs:
    R = json.load(open(f"results/partA/{tag}.json"))
    for q in ("t0", "u0", "tE"):
        c = R["comparison"][q]
        rows.append(dict(run=tag, label=lab, param=q, ours=c["ours"], sigma_boot=c["sigma_boot"],
                         sigma_an=c["sigma_an"], sigma_an_scaled=c["sigma_an_scaled"],
                         model_bias=c.get("model_bias", ""), ogle=c["ogle"], sigma_ogle=c["sigma_ogle"],
                         nsigma=c["nsigma_stat"], nsigma_sys=c.get("nsigma_stat+sys", ""),
                         chi2_red=R["fit"]["chi2_red"], n_win=R["fit"]["n_win"], k=R["k"]))
with open("results/partA/partA_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)

fmt = dict(t0=("%.3f", 2458000), u0=("%.4f", 0), tE=("%.2f", 0))
sym = dict(t0="$t_0-2458000$", u0="$u_0$", tE="$t_E$ [d]")
L = [r"\begin{tabular}{llcccc}", r"\hline", r"Event & Param. & This work (bootstrap) & OGLE & $N_\sigma$ & $N_\sigma$ (+model bias) \\", r"\hline"]
for r in rows:
    fm, off = fmt[r["param"]]
    ns2 = "%.1f" % r["nsigma_sys"] if r["nsigma_sys"] != "" else "--"
    L.append(f"{r['label'] if r['param']=='t0' else ''} & {sym[r['param']]} & ${fm % (r['ours']-off)} \\pm {fm % r['sigma_boot']}$ & "
             f"${fm % (r['ogle']-off)} \\pm {fm % r['sigma_ogle']}$ & {r['nsigma']:.1f} & {ns2} \\\\")
    if r["param"] == "tE": L.append(r"\hline")
L.append(r"\end{tabular}")
open("results/partA/partA_summary_table.tex", "w").write("\n".join(L) + "\n")

plt.rcParams.update({"font.size": 9, "savefig.bbox": "tight"})
fig, axs = plt.subplots(2, 3, figsize=(11, 5.6))
for i, (tag, lab) in enumerate(runs[:2]):
    R = json.load(open(f"results/partA/{tag}.json")); b = np.load(f"results/partA/{tag}_bootstrap.npz")
    for j, q in enumerate(("t0", "u0", "tE")):
        fm, off = fmt[q]; s = P.summarize(b[q]); ax = axs[i, j]
        ax.stairs(s["counts"], s["edges"] - off, fill=True, color="0.8")
        xg = np.linspace(s["edges"][0], s["edges"][-1], 400); A, mu, sg = s["gauss_popt"]
        ax.plot(xg - off, A * np.exp(-0.5 * ((xg - mu) / sg) ** 2), "C3-", lw=1)
        ax.axvline(R["comparison"][q]["ogle"] - off, color="k", ls="--", lw=0.8)
        ax.set_title((f"{q} = {fm} ± {fm}") % (s["mu"] - off, s["sigma"]), fontsize=9)
        ax.set_xlabel(sym[q])
    axs[i, 0].set_ylabel(lab.replace("$", "").replace("_{bl}", "_bl").replace("\\pm", "±") + "\ncounts")
fig.tight_layout(); fig.savefig("figures/partA/partA_bootstrap_6hist.pdf"); fig.savefig("figures/partA/partA_bootstrap_6hist.png", dpi=150)
print(open("results/partA/partA_summary_table.tex").read())
