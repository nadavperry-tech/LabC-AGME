"""Paper figures, final layout (2026-12-19).

Redraws the figures the paper uses, sized for their place on the page so the
fonts print at the same size everywhere (7 pt at 100%). Paper numbers in brackets.
  fig2  partA_bootstrap_3x2        [3]  one column: rows t0, u0, tE; columns E1, E2
  fig3  partB_E1_contours          [4]  one column: confidence regions + 1D profiles
  fig4  partC_corner_centrepiece   [2]  full width: Part C posteriors of both events
  figLC lightcurves                [5]  one column: 2019 light curves, Part C fits, residuals
  fig5  tE_summary                 [6]  one column: tE and u0 of both events, all methods
  fig6  mass_distance_summary      [7]  one column: M-D_L contours + mass posteriors
  fig7  appendix_convergence       [8]  half page width (side by side with figPI)
  figPI parallax_maps              [9]  half page width: pi_E chi^2 maps
  fig8  e2_baseline_check          [10] full width: season baselines + E2 2019 residuals
Colours: E1 blue, E2 orange (validated categorical pair); OGLE EWS black dashed;
the comparison variant of a result is dashed or open, the main result solid.
Reads only saved results (no refits), except fig6, which re-runs the Part D
Monte Carlo (same seed, same weights as run_partD_mass.py) to get the samples.
Usage: python make_paper_figs.py [2 3 4 LC 5 6 7 PI 8]   (no argument: all)
Outputs: figures/paper/*.pdf|png
"""
import os as _os, sys as _sys, pathlib as _pl
_ROOT = _pl.Path(__file__).resolve().parents[2]
_sys.path.insert(0, str(_ROOT)); _os.chdir(_ROOT)
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

C1, C2 = "#257de0", "#f47230"          # E1, E2
T1, T2 = "#bcd6f5", "#fbcdb5"          # light tints for fills
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",   # same font as the corner plots
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "lines.linewidth": 1.0, "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02, "pdf.fonttype": 42, "axes.edgecolor": INK,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
})
OUT = "figures/paper"
_os.makedirs(OUT, exist_ok=True)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=300)
    plt.close(fig)
    print("wrote", name)


def jload(p):
    return json.load(open(p))


# ------------------------------------------------------------------ fig 2
def fig2():
    from microlens import pipeline as P
    runs = [("OGLE-2019-BLG-0397", r"E1, $f_{\rm bl}=1$", C1, T1, 2458600),
            ("OGLE-2019-BLG-0888", r"E2, $f_{\rm bl}=0.325$ (OGLE)", C2, T2, 2458670)]
    rows = [("t0", r"$t_0-%d$ (d)", None, "%.2f"), ("u0", r"$u_0$", 0, "%.4f"),
            ("tE", r"$t_{\rm E}$ (d)", 0, "%.2f")]
    fig, axs = plt.subplots(3, 2, figsize=(3.4, 4.25))
    for j, (tag, lab, c, tint, tref) in enumerate(runs):
        R = jload(f"results/partA/{tag}.json")
        b = np.load(f"results/partA/{tag}_bootstrap.npz")
        for i, (q, xl, off, fm) in enumerate(rows):
            ax = axs[i, j]
            if off is None:
                off, xl = tref, xl % tref
            s = P.summarize(b[q])
            ax.stairs(s["counts"], s["edges"] - off, fill=True, color=tint, lw=0)
            ax.stairs(s["counts"], s["edges"] - off, color=c, lw=0.6)
            xg = np.linspace(s["edges"][0], s["edges"][-1], 400)
            A, mu, sg = s["gauss_popt"]
            ax.plot(xg - off, A * np.exp(-0.5 * ((xg - mu) / sg) ** 2), color=INK, lw=0.8)
            ax.axvline(R["comparison"][q]["ogle"] - off, ymax=0.8, color=INK, ls="--", lw=0.8)
            ax.text(0.03, 0.95, (fm + r" $\pm$ " + fm) % (mu - off, sg), transform=ax.transAxes,
                    va="top", ha="left", fontsize=6.3)
            ax.set_xlabel(xl, labelpad=1)
            ax.set_yticks([])
            ax.set_ylim(0, 1.32 * max(s["counts"].max(), A))
            og = R["comparison"][q]["ogle"]
            lo, hi = min(mu - 4.2 * sg, og - 0.5 * sg), max(mu + 4.2 * sg, og + 0.5 * sg)
            ax.set_xlim(lo - off, hi - off)
            for sp in ("top", "right", "left"):
                ax.spines[sp].set_visible(False)
            ax.locator_params(axis="x", nbins=4)
        axs[0, j].set_title(lab, color=INK, pad=4)
    from matplotlib.legend_handler import HandlerTuple
    hand = [(plt.Rectangle((0, 0), 1, 1, color=T1, ec=C1, lw=0.6), plt.Rectangle((0, 0), 1, 1, color=T2, ec=C2, lw=0.6)),
            Line2D([], [], color=INK, lw=0.8), Line2D([], [], color=INK, lw=0.8, ls="--")]
    fig.legend(hand, ["bootstrap (E1, E2)", "Gaussian fit", "OGLE EWS"], loc="lower center", ncol=3,
               frameon=False, bbox_to_anchor=(0.5, -0.01), handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)},
               handlelength=2.6)
    fig.tight_layout(h_pad=1.7, w_pad=1.6, rect=(0, 0.04, 1, 1))
    save(fig, "partA_bootstrap_3x2")


# ------------------------------------------------------------------ fig 3
def fig3():
    g = np.load("results/partB/partB_E1_grid.npz")
    t0 = g["t0"] - 2458600                             # the npz stores absolute HJD
    u0 = g["u0"]
    red = float(g["chi2_red"])
    d = (g["chi2"] - g["chi2"].min()) / red            # rescaled
    draw = g["chi2"] - g["chi2"].min()                  # raw
    i, j = np.unravel_index(np.argmin(d), d.shape)
    # 1D profiles (minimum over the other axis) and their 1-sigma intervals
    pt, pu = d.min(axis=1), d.min(axis=0)

    def interval(x, p):
        k = np.argmin(p)
        lo = np.interp(1, p[:k + 1][::-1], x[:k + 1][::-1])
        hi = np.interp(1, p[k:], x[k:])
        return lo, hi
    (tl, th), (ul, uh) = interval(t0, pt), interval(u0, pu)
    st, su = 0.5 * (th - tl), 0.5 * (uh - ul)
    tb, ub = t0[i], u0[j]

    fig = plt.figure(figsize=(3.4, 3.3))
    gs = fig.add_gridspec(2, 2, width_ratios=(4, 1.15), height_ratios=(1.15, 4), wspace=0.06, hspace=0.06)
    ax = fig.add_subplot(gs[1, 0])
    axt = fig.add_subplot(gs[0, 0], sharex=ax)
    axr = fig.add_subplot(gs[1, 1], sharey=ax)
    levels = [0, 2.30, 6.18, 11.8]
    cols = ["#1f5fae", "#6fa6e8", "#cfe1f8"]          # one hue, dark = most probable
    ax.contourf(t0, u0, d.T, levels=levels, colors=cols)
    ax.contour(t0, u0, d.T, levels=levels[1:], colors="white", linewidths=0.5)
    ax.contour(t0, u0, d.T, levels=[1], colors=INK, linewidths=0.9, linestyles="--")
    ax.contour(t0, u0, draw.T, levels=[1], colors="#ec4647", linewidths=0.9)
    ax.plot(tb, ub, marker="o", color="white", ms=1.6, mew=0)
    # 1-sigma interval guides from the dashed contour to the axes
    for x in (tl, th):
        ax.axvline(x, color=INK2, lw=0.5, ls=":")
    for y in (ul, uh):
        ax.axhline(y, color=INK2, lw=0.5, ls=":")
    ax.set_xlim(tb - 4.6 * st, tb + 4.6 * st)
    ax.set_ylim(ub - 4.6 * su, ub + 4.6 * su)
    ax.set_xlabel(r"$t_0$ (HJD $-$ 2458600)")
    ax.set_ylabel(r"$u_0$")
    ax.locator_params(axis="x", nbins=5)
    # side profiles
    axt.plot(t0, pt, color=C1, lw=1.0)
    axt.axhline(1, color=INK2, lw=0.5)
    axt.axvspan(tl, th, color=T1, lw=0)
    axt.set_ylim(0, 12); axt.set_yticks([1, 4, 9])
    axt.set_ylabel(r"$\Delta\chi^2/\chi^2_{\rm red}$", fontsize=6)

    axr.plot(pu, u0, color=C1, lw=1.0)
    axr.axvline(1, color=INK2, lw=0.5)
    axr.axhspan(ul, uh, color=T1, lw=0)
    axr.set_xlim(0, 12); axr.set_xticks([1, 4, 9])
    axr.set_xlabel(r"$\Delta\chi^2/\chi^2_{\rm red}$", fontsize=6)
    cx = fig.add_subplot(gs[0, 1]); cx.axis("off")
    cx.text(0.08, 0.5, "best fit\n" + r"$t_0 = %.3f$" % tb + "\n" + r"$\;\;\;\pm %.3f$" % st + "\n"
            + r"$u_0 = %.4f$" % ub + "\n" + r"$\;\;\;\pm %.4f$" % su, transform=cx.transAxes,
            ha="left", va="center", fontsize=6.0, linespacing=1.25)
    plt.setp(axt.get_xticklabels(), visible=False)
    plt.setp(axr.get_yticklabels(), visible=False)
    for a in (axt, axr):
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    hand = [plt.Rectangle((0, 0), 1, 1, color=c) for c in cols] + \
           [Line2D([], [], color=INK, lw=0.9, ls="--"), Line2D([], [], color="#ec4647", lw=0.9)]
    labs = ["68%", "95%", "99.7%", r"$1\sigma$ (one parameter)", r"raw $\Delta\chi^2=1$"]
    fig.legend(hand, labs, loc="upper center", frameon=False, fontsize=6, handlelength=1.4,
               ncol=3, bbox_to_anchor=(0.5, 0.0), columnspacing=1.0, handletextpad=0.4)
    save(fig, "partB_E1_contours")
    print(f"  fig3: t0 {tb:.4f} +- {st:.4f}, u0 {ub:.5f} +- {su:.5f}")


# ------------------------------------------------------------------ fig 4
def _hpd_levels(H, qs=(0.95, 0.68)):
    h = np.sort(H.ravel())[::-1]
    c = np.cumsum(h) / h.sum()
    return [h[min(np.searchsorted(c, q), len(h) - 1)] for q in qs]


def _local_hist2d(x, y, nb=70, sm=1.4):
    from scipy.ndimage import gaussian_filter
    xr = np.quantile(x, [0.0003, 0.9997]); yr = np.quantile(y, [0.0003, 0.9997])
    dx, dy = np.ptp(xr) * 0.15, np.ptp(yr) * 0.15
    H, xe, ye = np.histogram2d(x, y, bins=nb, range=((xr[0] - dx, xr[1] + dx), (yr[0] - dy, yr[1] + dy)))
    H = gaussian_filter(H, sm)
    return 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), H


def _local_hist1d(x, nb=80, sm=1.3):
    from scipy.ndimage import gaussian_filter1d
    r = np.quantile(x, [0.0003, 0.9997]); d = np.ptp(r) * 0.15
    h, e = np.histogram(x, bins=nb, range=(r[0] - d, r[1] + d))
    h = gaussian_filter1d(h.astype(float), sm)
    return 0.5 * (e[1:] + e[:-1]), h / h.max()


def fig4():
    """Centre-piece corner plot: (u0, tE, f_bl) for both events, F_base fitted
    (filled, main result) vs the all-season baseline (grey), OGLE as stars;
    t0 (uncorrelated, the same in every fit) as a 1D panel in the free corner."""
    from matplotlib.gridspec import GridSpecFromSubplotSpec
    P = [1, 2, 3]                                    # u0, tE, f_bl columns of the samples
    LAB = {0: None, 1: r"$u_0$", 2: r"$t_{\rm E}$ (d)", 3: r"$f_{\rm bl}$"}
    KEY = {0: "t0", 1: "u0", 2: "tE", 3: "f_bl"}
    FMT = {0: "%.3f", 1: "%.3f", 2: "%.2f", 3: "%.2f"}
    NAME = {0: r"t_0", 1: r"u_0", 2: r"t_{\rm E}", 3: r"f_{\rm bl}"}
    GREY = "#555555"
    events = [("E1", "OGLE-2019-BLG-0397", 2458600, C1, T1), ("E2", "OGLE-2019-BLG-0888", 2458670, C2, T2)]
    fig = plt.figure(figsize=(7.1, 3.95))
    outer = fig.add_gridspec(1, 2, wspace=0.16, left=0.07, right=0.99, top=0.93, bottom=0.17)
    for e, (key, name, tref, c, tint) in enumerate(events):
        Sf = np.load(f"results/partC/partC_{key}_free_samples.npy")
        Sx = np.load(f"results/partC/partC_{key}_fixed_samples.npy")
        Jf = jload(f"results/partC/partC_{key}_free.json")
        og = Jf["ogle"]
        rho = np.array(Jf["corr_marginal"])
        rng = {}
        for p in range(4):
            lo = min(np.quantile(Sf[:, p], 0.0005), np.quantile(Sx[:, p], 0.0005), og[KEY[p]])
            hi = max(np.quantile(Sf[:, p], 0.9995), np.quantile(Sx[:, p], 0.9995), og[KEY[p]])
            pad = 0.08 * (hi - lo)
            rng[p] = (lo - pad, hi + pad)
        gs = GridSpecFromSubplotSpec(3, 3, subplot_spec=outer[e], wspace=0.08, hspace=0.08)
        axes = {}
        for i in range(3):
            for j in range(i + 1):
                ax = fig.add_subplot(gs[i, j])
                axes[i, j] = ax
                px, py = P[j], P[i]
                if i == j:                               # 1D marginals
                    for S, col, fill in ((Sx, GREY, False), (Sf, c, True)):
                        xc, h = _local_hist1d(S[:, px])
                        if fill:
                            ax.fill_between(xc, h, color=tint, lw=0)
                        ax.plot(xc, h, color=col, lw=1.0)
                    ax.axvline(og[KEY[px]], color=INK, ls="--", lw=0.8)
                    r = Jf["result"][KEY[px]]
                    ax.set_title(r"$%s = " % NAME[px] + FMT[px] % r["best"] + r"^{+" + FMT[px] % r["plus"]
                                 + r"}_{-" + FMT[px] % r["minus"] + r"}$", fontsize=7, color=c, pad=3)
                    ax.set_ylim(0, 1.12); ax.set_yticks([])
                    for sp in ("top", "right", "left"):
                        ax.spines[sp].set_visible(False)
                else:                                     # 2D credible regions
                    for S, mode in ((Sf, "free"), (Sx, "fixed")):
                        xc, yc, H = _local_hist2d(S[:, px], S[:, py])
                        lev = _hpd_levels(H)
                        if mode == "free":
                            ax.contourf(xc, yc, H.T, levels=[lev[0], lev[1], H.max() * 1.01], colors=[tint, c],
                                        alpha=0.9)
                            ax.contour(xc, yc, H.T, levels=lev, colors=[c, c], linewidths=[0.5, 0.7])
                        else:
                            ax.contour(xc, yc, H.T, levels=lev, colors=[GREY, GREY], linewidths=[0.7, 1.0],
                                       linestyles=[(0, (2.5, 1.5)), "-"], zorder=4)
                    ax.plot(og[KEY[px]], og[KEY[py]], marker="*", ms=8, color=INK, mec="white", mew=0.5,
                            zorder=5)
                    ax.text(0.96, 0.94 if rho[px, py] < 0 else 0.06, r"$\rho = %.3f$" % rho[px, py],
                            transform=ax.transAxes, ha="right", va="top" if rho[px, py] < 0 else "bottom",
                            fontsize=6, color=INK2)
                    ax.set_ylim(rng[py])
                ax.set_xlim(rng[px])
                ax.locator_params(axis="x", nbins=3)
                if i < 2:
                    ax.set_xticklabels([])
                else:
                    ax.set_xlabel(LAB[px], labelpad=1.5)
                if j == 0 and i > 0:
                    ax.set_ylabel(LAB[py], labelpad=1.5)
                    ax.locator_params(axis="y", nbins=3)
                elif i != j:
                    ax.set_yticklabels([])
                    ax.locator_params(axis="y", nbins=3)
                ax.tick_params(labelsize=6.3)
        # free corner: event name, t0 panel
        tx = fig.add_subplot(gs[1, 2]); tx.axis("off")
        tx.text(0.97, 0.55, f"{key}", color=c, fontsize=12, fontweight="bold", ha="right", va="bottom",
                transform=tx.transAxes)
        tx.text(0.97, 0.47, name, color=INK2, fontsize=6.5, ha="right", va="top", transform=tx.transAxes)
        t0ax = fig.add_subplot(gs[0, 2])
        for S, col, fill in ((Sx, GREY, False), (Sf, c, True)):
            xc, h = _local_hist1d(S[:, 0])
            if fill:
                t0ax.fill_between(xc - 0, h, color=tint, lw=0)
            t0ax.plot(xc, h, color=col, lw=1.0)
        t0ax.axvline(og["t0"], color=INK, ls="--", lw=0.8)
        r = Jf["result"]["t0"]
        t0ax.set_title(r"$t_0 = %.3f \pm %.3f$" % (r["best"], r["sig"]), fontsize=7, color=c, pad=3)
        t0ax.set_xlim(rng[0]); t0ax.set_ylim(0, 1.12); t0ax.set_yticks([])
        t0ax.locator_params(axis="x", nbins=3); t0ax.tick_params(labelsize=6.3)
        t0ax.set_xlabel(r"$t_0 - %d$ (d)" % tref, labelpad=1.5)
        for sp in ("top", "right", "left"):
            t0ax.spines[sp].set_visible(False)
        if key == "E2":                                   # name the two solutions where they separate
            ax = axes[1, 0]
            fr, fx = Jf["result"], jload("results/partC/partC_E2_fixed.json")["result"]
            ax.annotate(r"fitted $F_{\rm base}$", (fr["u0"]["best"], fr["tE"]["best"]),
                        xytext=(0, 9), textcoords="offset points", ha="center", va="bottom", fontsize=6,
                        color=c)
            ax.annotate("all-season\n" + r"$F_{\rm base}$ ($\approx$ OGLE)", (fx["u0"]["best"], fx["tE"]["best"]),
                        xytext=(0, -12), textcoords="offset points", ha="left", va="top", fontsize=6,
                        color=GREY)
    from matplotlib.legend_handler import HandlerTuple
    R = lambda col: plt.Rectangle((0, 0), 1, 1, color=col)
    hand = [(R(C1), R(T1)), (R(C2), R(T2)),
            (Line2D([], [], color=GREY, lw=1.0), Line2D([], [], color=GREY, lw=0.7, ls=(0, (2.5, 1.5)))),
            Line2D([], [], marker="*", color=INK, ls="--", ms=8, lw=0.8, mec="white", mew=0.5)]
    fig.legend(hand, [r"E1, fitted $F_{\rm base}$ (main result): 68%, 95%",
                      r"E2, fitted $F_{\rm base}$: 68%, 95%",
                      r"all-season $F_{\rm base}$: 68%, 95%", "OGLE EWS"],
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.3)},
               loc="lower center", ncol=4, frameon=False, fontsize=6.5, bbox_to_anchor=(0.53, -0.005),
               handlelength=2.4, columnspacing=1.6)
    save(fig, "partC_corner_centrepiece")


# ------------------------------------------------------------------ fig 5
def fig5():
    def partA(tag):
        R = jload(f"results/partA/{tag}.json")
        c = R["comparison"]
        return dict(tE=(c["tE"]["ours"], c["tE"]["sigma_boot"], c["tE"]["sigma_boot"], abs(c["tE"]["model_bias"])),
                    u0=(c["u0"]["ours"], c["u0"]["sigma_boot"], c["u0"]["sigma_boot"], 0),
                    ogle=dict(tE=(c["tE"]["ogle"], c["tE"]["sigma_ogle"]), u0=(c["u0"]["ogle"], c["u0"]["sigma_ogle"])))

    def partC(key, mode):
        r = jload(f"results/partC/partC_{key}_{mode}.json")["result"]
        return {q: (r[q]["best"], r[q]["minus"], r[q]["plus"], 0) for q in ("tE", "u0")}

    def joint(key, which):
        r = jload(f"results/joint/joint_{key}.json")["fits"][which]["result"]
        return {q: (r[q]["best"], r[q]["best"] - r[q]["lo"], r[q]["hi"] - r[q]["best"], 0) for q in ("tE", "u0")}

    events = [("E1", "OGLE-2019-BLG-0397", C1, T1), ("E2", "OGLE-2019-BLG-0888", C2, T2)]
    rowlab = ["Part A (peak parabola)", r"Part C, all-season $F_{\rm base}$",
              r"Part C, fitted $F_{\rm base}$", "KMTNet only", "OGLE + KMTNet"]
    fig, axs = plt.subplots(2, 2, figsize=(3.4, 2.9), gridspec_kw=dict(width_ratios=(1.25, 1)))
    for i, (key, tag, c, tint) in enumerate(events):
        A = partA(tag)
        res = [A, partC(key, "fixed"), partC(key, "free"), joint(key, "KMTNet only"), joint(key, "merged")]
        for jq, q in enumerate(("tE", "u0")):
            ax = axs[i, jq]
            og, sog = A["ogle"][q]
            ax.axvspan(og - max(sog, 1e-9), og + max(sog, 1e-9), color="0.88", lw=0)
            ax.axvline(og, color=INK, ls="--", lw=0.8)
            for k, r in enumerate(res):
                y = len(res) - 1 - k
                v, m, p, sysb = r[q]
                kmt = k >= 3
                alt = k in (0, 1)                 # comparison variants: open markers
                if sysb > 0:                      # Part A tE: stat + sys added linearly as a thin whisker
                    ax.plot([v - m - sysb, v + p + sysb], [y, y], color=c, lw=0.6)
                ax.errorbar(v, y, xerr=[[m], [p]], fmt="s" if kmt else "o", ms=3.6, color=c,
                            mfc="white" if alt else c, mew=0.9, elinewidth=1.1, capsize=0)
            ax.set_yticks(range(len(res)))
            ax.set_yticklabels(rowlab[::-1] if jq == 0 else [])
            ax.set_ylim(-0.6, len(res) - 0.4)
            ax.locator_params(axis="x", nbins=4)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            ax.tick_params(axis="y", length=0)
        axs[i, 0].text(-0.02, 1.02, key, transform=axs[i, 0].transAxes, ha="right", va="bottom",
                       fontsize=7.5, fontweight="bold", color=c)
    axs[1, 0].set_xlabel(r"$t_{\rm E}$ (d)")
    axs[1, 1].set_xlabel(r"$u_0$")
    hand = [Line2D([], [], color=INK, ls="--", lw=0.8),
            Line2D([], [], marker="o", color=INK2, mfc="white", ls="", ms=3.6),
            Line2D([], [], marker="o", color=INK2, ls="", ms=3.6),
            Line2D([], [], marker="s", color=INK2, ls="", ms=3.6)]
    fig.legend(hand, ["OGLE EWS", "comparison fit", "OGLE data (main)", "with KMTNet"],
               loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.55, -0.02),
               handletextpad=0.3, columnspacing=0.9, fontsize=6)
    fig.tight_layout(h_pad=1.0, w_pad=0.6, rect=(0, 0.05, 1, 1))
    save(fig, "tE_summary")


# ------------------------------------------------------------------ fig 6
def fig6():
    from scipy.ndimage import gaussian_filter
    _sys.path.insert(0, str(_ROOT / "scripts" / "partD"))
    import run_partD_mass as D
    _os.chdir(_ROOT)
    par = jload("results/partD/partD_parallax.json")
    out = jload("results/partD/partD_mass.json")
    sims = {k: D.simulate(dict(par[k])) for k in ("E1", "E2")}

    def weights(key, mode, usepi):
        s = sims[key]
        if mode == "partA":
            tes = np.random.default_rng(1).normal(23.4596, 1.1379, 400000)
        else:
            tes = np.load(f"results/partC/partC_{key}_{mode}_samples.npy")[:, 2]
        w = s["w"] * D.tE_like(tes, s["tE"])
        if usepi:
            w = w * D.piE_like(key, s["piEN"], s["piEE"])
        return w

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(3.4, 4.3), gridspec_kw=dict(height_ratios=(1.25, 1)))
    # (a) M-D_L plane, main results (tE + piE)
    ax.axhspan(np.log10(0.08), np.log10(0.6), color="0.93", lw=0, zorder=0)
    ax.text(0.25, np.log10(0.55), "M dwarfs", fontsize=6, color=INK2, va="top")
    ax.axvline(8.2, color=INK2, lw=0.5, ls=":")
    ax.text(8.15, -1.93, "Galactic\ncentre", fontsize=5.6, color=INK2, ha="right", va="bottom")
    for key, c in (("E1", C1), ("E2", C2)):
        s = sims[key]
        w = weights(key, "free", True)
        H, xe, ye = np.histogram2d(s["DL"], np.log10(s["M"]), bins=(60, 60), range=((0, 9.5), (-2, 0.2)),
                                   weights=w)
        H = gaussian_filter(H, 1.2)
        h = np.sort(H.ravel())[::-1]
        cs = np.cumsum(h) / h.sum()
        lev = [h[np.searchsorted(cs, q)] for q in (0.95, 0.68)]
        xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
        ax.contour(xc, yc, H.T, levels=lev, colors=[c, c], linewidths=[0.8, 1.3], linestyles=[(0, (3, 2)), "-"])
        r = out[f"{key}_free"]["tE+piE"]
        ax.plot(r["DL"][1], np.log10(r["M"][1]), "x", color=c, ms=5, mew=1.2)
    ax.set_xlim(0, 9.5); ax.set_ylim(-2, 0.2)
    ax.set_xlabel(r"$D_{\rm L}$ (kpc)")
    ax.set_ylabel(r"$\log_{10}(M_{\rm L}/M_\odot)$")
    hand = [Line2D([], [], color=C1, lw=1.1), Line2D([], [], color=C2, lw=1.1),
            Line2D([], [], color=INK2, lw=1.3), Line2D([], [], color=INK2, lw=0.8, ls=(0, (3, 2)))]
    ax.legend(hand, ["E1", "E2", "68%", "95%"], loc="lower left", frameon=False, ncol=2,
              bbox_to_anchor=(0.0, 0.0), columnspacing=1.0)
    ax.text(0.02, 0.98, r"(a) $t_{\rm E}$ and $\pi_{\rm E}$", transform=ax.transAxes, va="top", fontsize=6.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    # (b) mass posteriors: what the analysis choices do
    edges = np.linspace(-2, 0.2, 71)
    xc = 0.5 * (edges[1:] + edges[:-1])
    cases = [("E1", "free", False, C1, (0, (3, 2)), r"E1, $t_{\rm E}$ only"),
             ("E1", "free", True, C1, "-", r"E1, $t_{\rm E}+\pi_{\rm E}$"),
             ("E2", "fixed", False, C2, (0, (3, 2)), r"E2, all-season $F_{\rm base}$"),
             ("E2", "free", False, C2, "-", r"E2, fitted $F_{\rm base}$")]
    for key, mode, usepi, c, ls, lab in cases:
        s = sims[key]
        w = weights(key, mode, usepi)
        h, _ = np.histogram(np.log10(s["M"]), bins=edges, weights=w)
        h = gaussian_filter(h.astype(float), 1.0)
        h /= h.max()
        med = out[f"{key}_{mode}"]["tE+piE" if usepi else "tE"]["M"][1]
        bx.plot(xc, h, color=c, ls=ls, lw=1.1, label=f"{lab}: {med:.2f}")
        bx.plot([np.log10(med)] * 2, [0, np.interp(np.log10(med), xc, h)], color=c, ls=ls, lw=0.6)
    bx.set_xlim(-2, 0.2); bx.set_ylim(0, 1.55)
    bx.set_yticks([])
    bx.set_xlabel(r"$\log_{10}(M_{\rm L}/M_\odot)$")
    bx.legend(loc="upper left", frameon=False, fontsize=5.9, title=r"median $M_{\rm L}$ ($M_\odot$)",
              title_fontsize=5.9, alignment="left", handlelength=2.2)
    bx.text(0.98, 0.98, "(b) effect of analysis choices", transform=bx.transAxes, va="top", ha="right",
            fontsize=6.5)
    for sp in ("top", "right", "left"):
        bx.spines[sp].set_visible(False)
    fig.tight_layout(h_pad=1.2)
    save(fig, "mass_distance_summary")


# ------------------------------------------------------------------ fig 7
def fig7():
    fig, axs = plt.subplots(2, 1, figsize=(3.4, 3.4), sharex=True)
    styles = {"E1_free": (C1, "-", "o", r"E1, $F_{\rm base}$ fitted"),
              "E1_fixed": (C1, (0, (3, 2)), "o", r"E1, $F_{\rm base}$ all-season"),
              "E2_free": (C2, "-", "o", r"E2, $F_{\rm base}$ fitted"),
              "E2_fixed": (C2, (0, (3, 2)), "o", r"E2, $F_{\rm base}$ all-season")}
    for tag, (c, ls, mk, lab) in styles.items():
        d = jload(f"results/partC/partC_{tag}.json")
        lv = d["nested"]["levels"]
        L = [x["level"] for x in lv]
        tE = [x["best"]["tE"] for x in lv]
        ref = min([x["chi2_min"] for x in lv] + [d["chi2_min"], d["profiled3D"]["chi2_min"]])
        dchi = [max((x["chi2_min"] - ref) / d["chi2_red"], 1e-2) for x in lv]
        alt = "fixed" in tag
        kw = dict(color=c, ls=ls, marker=mk, ms=2.6, lw=0.9, mfc="white" if alt else c, mew=0.7)
        axs[0].plot(L, tE, label=lab, **kw)
        axs[1].plot(L, dchi, **kw)
    axs[0].set_ylabel(r"$t_{\rm E}$ at the minimum (d)")
    axs[1].set_ylabel(r"$(\chi^2_{\rm min,level}-\chi^2_{\rm best})/\chi^2_{\rm red}$", fontsize=6.3)
    axs[1].set_yscale("log")
    axs[1].axhline(1, color=INK2, lw=0.5, ls=":")
    axs[1].set_xlabel("refinement level")
    axs[1].set_xticks(range(0, 20, 2))
    axs[0].legend(frameon=False, fontsize=6, loc="upper right")
    for a in axs:
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.tight_layout(h_pad=0.5)
    save(fig, "appendix_convergence")


# ------------------------------------------------------------------ fig 8
def fig8():
    """(a) baseline level per season for both events; (b) mean residuals of
    whole-2019-season fits of E2 with the baseline fitted or at the 2016-18 level."""
    from microlens import pipeline as P
    fig, (ax0, ax) = plt.subplots(1, 2, figsize=(7.1, 2.45), gridspec_kw=dict(width_ratios=[1, 1.45]))
    # (a) season levels: 2016-18 weighted means of the Part A baseline set, 2019 = F_base fitted in Part C
    for key, cfgp, col, dx in (("E1", "configs/E1_OGLE-2019-BLG-0397.json", C1, -0.06),
                               ("E2", "configs/E2_OGLE-2019-BLG-0888.json", C2, 0.06)):
        ev = P.prepare(P.load_config(cfgp))
        yrs = [2016, 2017, 2018]
        lev = [x[2] for x in ev.extra["seasons"]]
        err = [x[3] for x in ev.extra["seasons"]]
        fr = jload(f"results/partC/partC_{key}_free.json")
        allseason = fr["F_base"]
        ax0.axhline(allseason, color=col, lw=0.8, ls=(0, (4, 2)), zorder=1)
        ax0.errorbar(np.array(yrs) + dx, lev, err, fmt="o", ms=3.6, color=col, mew=0, elinewidth=0.8, zorder=3)
        ax0.errorbar([2019 + dx], [fr["result"]["F_base"]["best"]], [fr["result"]["F_base"]["sig"]], fmt="D",
                     ms=3.8, color=col, mfc="white", mew=1.0, elinewidth=0.8, zorder=3)
        ax0.text(2016.2, allseason + (0.0012 if key == "E1" else -0.0012), f"{key} all-season",
                 color=col, fontsize=6, va="bottom" if key == "E1" else "top")
    ax0.annotate("E2, 2019:\n+2% above\nall-season", xy=(2019.06, 1.0176), xytext=(2018.25, 1.0135),
                 fontsize=6, color=INK, ha="center", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
    ax0.set_xticks([2016, 2017, 2018, 2019])
    ax0.set_xlim(2015.55, 2019.45)
    ax0.set_ylabel("baseline flux (OGLE baseline = 1)")
    ax0.set_xlabel("season")
    ax0.set_title("(a) baseline per season", fontsize=7, loc="left")
    h = [Line2D([], [], marker="o", ls="", color=INK2, ms=3.6, mew=0),
         Line2D([], [], marker="D", ls="", color=INK2, mfc="white", ms=3.8, mew=1.0)]
    ax0.legend(h, ["2016\u201318: mean of baseline data", r"2019: $F_{\rm base}$ fitted (Part C)"],
               frameon=False, fontsize=6, loc="upper left")
    # (b) as before
    d = jload("results/partC/e2_baseline_check.json")
    spec = [("F_base fitted", C2, "o", C2, r"fitted $F_{\rm base}$"),
            ("F_base = 2016-18 level", INK2, "s", "white", "$F_{\\rm base}$ = 2016\u201318 level")]
    for k, (lab, c, mk, mfc, nice) in enumerate(spec):
        bb, fr = d["binned"][lab], d["fits"][lab]
        dx = -1.2 if k == 0 else 1.2           # small horizontal offset so the bars do not overlap
        ax.errorbar(np.array(bb["t"]) + dx, 1e3 * np.array(bb["mean_resid"]), 1e3 * np.array(bb["err"]),
                    fmt=mk, ms=3.4, color=c, mfc=mfc, mew=0.9, elinewidth=0.9, capsize=0,
                    label=rf"{nice}: $t_{{\rm E}}$ = {fr['x'][2]:.1f} d, $\chi^2_{{\rm red}}$ = {fr['chi2_red']:.2f}")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlabel(r"$t - 2458670$ (d)")
    ax.set_ylabel(r"mean residual ($10^{-3}F_{\rm base}$)")
    ax.set_ylim(-15, 32)
    ax.legend(frameon=False, loc="upper center", fontsize=6)
    ax.set_title("(b) E2, whole 2019 season", fontsize=7, loc="left")
    for a_ in (ax0, ax):
        for sp in ("top", "right"):
            a_.spines[sp].set_visible(False)
    fig.tight_layout(w_pad=2.0)
    save(fig, "e2_baseline_check")


# ------------------------------------------------------------------ parallax maps (Appendix)
def figPI():
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("g", ["#4a4a4a", "#9a9a9a", "#e6e6e6", "#ffffff"])
    par = jload("results/partD/partD_parallax.json")
    fig = plt.figure(figsize=(3.4, 2.15))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.06], hspace=0.55, wspace=0.12,
                          left=0.12, right=0.98, top=0.93, bottom=0.14)
    cap = 20
    for k, (key, col) in enumerate((("E1", C1), ("E2", C2))):
        z = np.load(f"results/partD/partD_piE_grid_{key}.npz")
        g, chi, red = z["piEN"], z["chi2"], float(z["chi2_red"])
        cm = min(chi.min(), par[key]["parallax_best"]["chi2"])
        dres = (chi - cm) / red                              # [i = pi_EN, j = pi_EE]
        ax = fig.add_subplot(gs[0, k])
        im = ax.pcolormesh(g, g, np.minimum(dres, cap), cmap=cmap, vmin=0, vmax=cap, shading="auto",
                           rasterized=True)
        if key == "E1":                                      # 95% bound on pi_EE (profiled over pi_EN)
            pe = par[key]["piEE_profile"]
            for xv in (pe["lo95"], pe["hi95"]):
                ax.axvline(xv, color=col, lw=1.0, ls=(0, (3, 2)))
        xb = par[key]["parallax_best"]["x"]
        ax.plot(xb[6], xb[5], "+", color=INK, ms=6, mew=1.0)
        ax.plot(0, 0, "o", color=INK, mfc="white", ms=3.2, mew=0.8)
        ax.set_aspect("equal")
        ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.5, 1.5)
        ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1])
        ax.set_xlabel(r"$\pi_{{\rm E},E}$")
        if k == 0:
            ax.set_ylabel(r"$\pi_{{\rm E},N}$")
        else:
            ax.tick_params(labelleft=False)
        dc = par[key]["dchi2_rescaled"]
        ax.set_title(rf"{key}: $\Delta\chi^2/\chi^2_{{\rm red}}$ = {dc:.1f} (< 9)", fontsize=6.5, color=INK)
    cax = fig.add_subplot(gs[1, :])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="max")
    cb.set_label(r"$\Delta\chi^2/\chi^2_{\rm red}$ from the best fit", fontsize=6.3)
    cb.set_ticks([0, 5, 10, 15, 20]); cb.ax.tick_params(labelsize=6)
    save(fig, "parallax_maps")


# ------------------------------------------------------------------ light curves (Results C)
def _binned(t, r, s, edges, scale=1.0):
    tc, mu, er = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (t >= a) & (t < b)
        if m.sum() < 3:
            continue
        w = 1 / s[m] ** 2
        tc.append(np.average(t[m], weights=w)); mu.append((r[m] * w).sum() / w.sum())
        er.append(scale / np.sqrt(w.sum()))
    return np.array(tc), np.array(mu), np.array(er)


def figLC():
    """Both 2019 light curves in the Part C window, best fits and residuals."""
    from microlens import core, fullcurve as FC
    from matplotlib.legend_handler import HandlerTuple
    fig = plt.figure(figsize=(3.4, 4.5))
    gs = fig.add_gridspec(5, 1, height_ratios=[2.3, 1.0, 0.42, 2.3, 1.0], hspace=0.0,
                          top=0.925, bottom=0.075, left=0.14, right=0.98)
    edges = np.r_[np.arange(-90, -20, 8), np.arange(-20, 20, 3), np.arange(20, 91, 8)]
    lines = {}
    for k, (key, col) in enumerate((("E1", C1), ("E2", C2))):
        fc = FC.load(key)
        free = jload(f"results/partC/partC_{key}_free.json")
        fixd = jload(f"results/partC/partC_{key}_fixed.json")
        q = [free["result"][n]["best"] for n in ("t0", "u0", "tE", "f_bl")]
        Fb = free["result"]["F_base"]["best"]
        qx = [fixd["result"][n]["best"] for n in ("t0", "u0", "tE", "f_bl")]
        Fbx = fixd["F_base"]
        t = fc.t - q[0]
        tt = np.linspace(t.min(), t.max(), 1500)
        mod = core.flux_model(tt + q[0], *q, F_base=Fb)
        modx = core.flux_model(tt + q[0], *qx, F_base=Fbx)
        a0 = fig.add_subplot(gs[3 * k]); a1 = fig.add_subplot(gs[3 * k + 1], sharex=a0)
        lines["data"] = a0.errorbar(t, fc.F, fc.sF, fmt="o", ms=1.4, color="#9a9a9a", mew=0,
                                    elinewidth=0.35, zorder=1)
        lines[key], = a0.plot(tt, mod, color=col, lw=1.2, zorder=3)
        if key == "E2":
            lines["x"], = a0.plot(tt, modx, color=INK, lw=1.0, ls=(0, (4, 2)), zorder=4)
        a0.text(0.03, 0.92, key, transform=a0.transAxes, fontsize=8, fontweight="bold", color=col, va="top")
        a0.set_ylabel(r"flux $F$")
        a0.set_ylim(0.95, fc.F.max() * 1.06)
        # residuals in % of the baseline: raw points faint, weighted bins (rescaled errors) bold
        r = 100 * (fc.F - core.flux_model(fc.t, *q, F_base=Fb)) / Fb
        s = 100 * fc.sF / Fb
        a1.plot(t, r, "o", ms=1.2, color="#bdbdbd", mew=0, zorder=1)
        tc, mu, er = _binned(t, r, s, edges, np.sqrt(free["chi2_red"]))
        a1.errorbar(tc, mu, er, fmt="o", ms=2.6, color=col, elinewidth=0.8, capsize=0, zorder=3)
        a1.axhline(0, color=col, lw=0.8, zorder=2)
        if key == "E2":
            a1.plot(tt, 100 * (modx - mod) / Fb, color=INK, lw=1.0, ls=(0, (4, 2)), zorder=4)
        a1.set_ylim(-3.2, 3.2)
        a1.set_yticks([-2, 0, 2])
        a1.set_ylabel("resid. (%)")
        a0.tick_params(labelbottom=False)
        a1.set_xlim(t.min() - 2, t.max() + 2)
        if key == "E2":
            a1.set_xlabel(r"$t - t_0$ (d)")
        for a in (a0, a1):
            for sp in ("top", "right"):
                a.spines[sp].set_visible(False)
    fig.legend([(lines["E1"], lines["E2"]), lines["data"], lines["x"]],
               [r"fitted $F_{\rm base}$ (E1, E2)", "OGLE-IV data", r"all-season $F_{\rm base}$ (E2)"],
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.3)}, loc="upper center",
               bbox_to_anchor=(0.56, 1.0), ncol=2, frameon=False, fontsize=6.3, handlelength=2.6,
               columnspacing=1.2)
    fig.align_ylabels()
    fig.savefig(f"{OUT}/lightcurves.pdf", bbox_inches=None)
    fig.savefig(f"{OUT}/lightcurves.png", dpi=300, bbox_inches=None)
    plt.close(fig)
    print("wrote lightcurves")


if __name__ == "__main__":
    which = _sys.argv[1:] or ["2", "3", "4", "5", "6", "7", "8", "LC", "PI"]
    for w in which:
        globals()[f"fig{w}"]()
