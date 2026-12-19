<!--
Edited 2026-12-14 on top of Elad's draft.
What changed: Parts B, C, D, the merged KMTNet set, the flowchart (now TikZ code),
the data table and the repository URL are filled in from the decision log
("Parts B-C - results and decision log.md"). Every number below is from that log.
Red TODOs left on purpose: Introduction prose, OGLE/KMTNet instrument details,
Conclusions wording, acknowledgments, and new bibliography entries (list at the end).
Elad's original is kept as paper/main_elad_original.md.
-->

# Introduction {#sec:intro}

## Gravitational microlensing surveys {#sec:intro_context}

General relativity predicts that light is deflected by mass
[@Einstein1936]. When a foreground star passes close to the line of
sight to a background star, this deflection magnifies the background
star for a period of days to months, an effect known as gravitational
microlensing [@Paczynski1986].

## Point-source point-lens model with blending {#sec:intro_model}

The magnification of a point source by a point lens depends only on the
projected lens--source separation $u$, in units of the angular Einstein
radius [@Paczynski1986]: $$\begin{equation}
    A(u) = \frac{u^{2}+2}{u\sqrt{u^{2}+4}} ,
    \label{eq:magnification}
\end{equation}$$ where, for rectilinear relative motion,
$$\begin{equation}
    u^{2}(t) = u_{0}^{2} + \left(\frac{t-t_{0}}{t_{\rm E}}\right)^{2} .
    \label{eq:u_of_t}
\end{equation}$$ Here $u_{0}$ is the impact parameter, $t_{0}$ the time
of closest approach and $t_{\rm E}$ the Einstein time scale. Light from
unresolved stars that are not magnified (blending) dilutes the signal,
so the observed flux is $$\begin{equation}
    F(t) = F_{\rm base}\left[\, f_{\rm bl}\, A(u) + 1 - f_{\rm bl}\,\right] ,
    \label{eq:flux_model}
\end{equation}$$ with $F_{\rm base}$ the baseline flux and $f_{\rm bl}$
the fraction of it that comes from the lensed source. In
difference-imaging photometry the baseline is measured against a
reference image, so a fitted $f_{\rm bl}$ slightly above 1 is possible
and is not unphysical; we therefore allow $f_{\rm bl}>1$ in the fits.

The time scale connects the light curve to the lens:
$t_{\rm E}= \theta_{\rm E}/\mu_{\rm rel}$, with
$\theta_{\rm E}^{2} = \kappa M_{\rm L}\pi_{\rm rel}$,
$\kappa = 4G/(c^{2}\,{\rm au}) \simeq 8.14\,{\rm mas}\,M_\odot^{-1}$ and
$\pi_{\rm rel} = {\rm au}\,(D_{\rm L}^{-1}-D_{\rm S}^{-1})$
[@Gould2000]. A single $t_{\rm E}$ therefore mixes the lens mass
$M_{\rm L}$, its distance $D_{\rm L}$ and the relative proper motion
$\mu_{\rm rel}$. The orbital motion of the Earth adds a second observable,
the microlens parallax $\boldsymbol{\pi}_{\rm E}$, of length
$\pi_{\rm rel}/\theta_{\rm E}$, which bends the straight trajectory of
Eq. ([\[eq:u_of_t\]](#eq:u_of_t){reference-type="ref"
reference="eq:u_of_t"}) and makes the light curve asymmetric
[@Gould2004].

## This work {#sec:intro_thiswork}

[\[TODO (Nadav/Elad): What survey pipelines give, why an independent
validation is worth doing. Suggested hook: the E1 $t_{\rm E}$ tension of
Part A, and the E2 blending that turns out to depend on the baseline.
End with: "In this paper we ..." and a one-line road map of
Sections [2](#sec:data){reference-type="ref"
reference="sec:data"}--[5](#sec:conclusions){reference-type="ref"
reference="sec:conclusions"}.\]]{style="color: red"}

# Data {#sec:data}

## The OGLE-IV survey {#sec:data_ogle}

[\[TODO: Telescope (1.3 m Warsaw Telescope, Las Campanas), camera,
field of view, cadence (about 5--6 points per night near the peak for
both events), I band, difference-imaging photometry
[@Udalski2015; @Wozniak2000; @Alard1998]; Early Warning System
[@Udalski2003]. Why it suits our test.\]]{style="color: red"}

## Additional surveys {#sec:data_other}

Both events were also observed by the Korea Microlensing Telescope
Network [KMTNet, three 1.6 m telescopes in Chile, South Africa and
Australia; @Kim2016]. E1 is KMT-2019-BLG-2433 and E2 is KMT-2019-BLG-1167 (also MOA-2019-BLG-269). We use the public
pySIS [@Albrow2009] $I$-band light curves from each site and field (six
data sets per event). MOA data were not used, because the MOA server was
unreachable during this work.

## Event selection and cleaning {#sec:data_selection}

[\[TODO (short, from the Part A log): screening of the 1526 OGLE-IV 2019
EWS events by $1.5 \le A_{\max} \le 4$ and $15 \le t_{\rm E} \le 100$ d,
points on both sides of the peak, baseline coverage, and coverage by
another survey. E1 = OGLE-2019-BLG-0397 (no significant blending in
OGLE's fit), E2 = OGLE-2019-BLG-0888 (blended, $f_{\rm bl}=0.325$ in
OGLE's fit). Magnitudes are converted to flux,
$F = 10^{-0.4(I-I_0)}$, $\sigma_F = 0.4\ln 10\,F\,\sigma_I$.\]]{style="color: red"}
No points were removed: E1 has 7 points with $|{\rm pull}|>3$, and
removing the largest one (5.2$\sigma$) moves the Part A $t_{\rm E}$ by
0.46 d, well inside its error; the residuals show no significant
correlation with seeing.

```{=latex}
\input{tables/data_table_abridged.tex}
```

Table [\[tab:data\]](#tab:data){reference-type="ref"
reference="tab:data"} shows the form of the photometry: time (HJD), $I$
magnitude, its error, and the seeing and sky level of each frame. The
full light curves (3354 epochs for E1 and 3883 for E2, 2016--2019),
the KMTNet data and all the analysis code are available at
<https://github.com/nadavperry-tech/LabC-AGME>.

# Methods and Analysis {#sec:methods}

## Statistical framework {#sec:methods_stats}

We define $$\begin{equation}
    \chi^{2}= \sum_{i=1}^{N}\left(\frac{F_i - F_{{\rm model},i}}{\sigma_i}\right)^{2} .
    \label{eq:chi2}
\end{equation}$$ For one parameter, the $1\sigma$ interval is where the
profile $\chi^{2}$ (minimised over all other parameters) rises by
$\Delta\chi^{2}=1$. A joint region for two parameters that contains the
truth with 68% probability needs $\Delta\chi^{2}=2.30$ (6.18 and 11.8
for 95% and 99.7%), and for four parameters $\Delta\chi^{2}=4.72$
[@Avni1976]. We draw both kinds in the figures so that the difference
is visible. As a check on the profile intervals we also compute
marginal intervals, by integrating $\exp(-\Delta\chi^{2}/2)$ over the
other parameters with flat priors; the two agree when the surface is
close to Gaussian.

The OGLE error bars are under-reported, as is known for
difference-imaging photometry [@Skowron2016]: the best fits have
$\chi^{2}_\nu = 3.4$ (E1) and 2.4 (E2). We therefore quote
*rescaled* intervals, $\Delta\chi^{2} = \chi^{2}_{\nu,\min}$, which is
the same as multiplying every $\sigma_i$ by $\sqrt{\chi^{2}_\nu}$. The
simulations of Section [3.3](#sec:methods_B){reference-type="ref"
reference="sec:methods_B"} show that this is needed: with realistic
noise the raw $\Delta\chi^{2}=1$ interval covers the truth only about
40% of the time. In Part A the errors come from a pairs bootstrap
[@Efron1979].

All comparisons with OGLE use
$N\sigma = |p - p_{\rm OGLE}|/\sqrt{\sigma^{2}+\sigma_{\rm OGLE}^{2}}$.
Two caveats apply: both values come from the same photometry, and the
EWS errors are formal (for some parameters listed as $\pm0.000$), so
$N\sigma$ is driven by our errors.

```{=latex}
\input{figures/flowchart.tex}
```

Figure [1](#fig:flowchart){reference-type="ref"
reference="fig:flowchart"} summarises the pipeline. All fits use the
model of Eq. ([\[eq:flux_model\]](#eq:flux_model){reference-type="ref"
reference="eq:flux_model"}) in flux, and from Part B on the data window
is $|t-t_{0,A}| < 3\,t_{{\rm E},A}$ around *our* Part A values (E1:
$\pm70$ d, 453 points; E2: $\pm85$ d, 664 points), so no OGLE parameter
is used as input. Section [7](#app:sensitivity){reference-type="ref"
reference="app:sensitivity"} varies the window.

## Part A: parabolic fit to the peak {#sec:methods_A}

[\[TODO: Short; details already in the Part A log: parabola in flux over
$|t-t_0| < k\,u_0 t_{\rm E}$ (E1 $k=0.30$, 53 points; E2 $k=0.40$, 40
points), linear least squares, pairs bootstrap with $N_B = 2\times10^4$,
model bias from simulations reported as a systematic. E2 uses OGLE's
$f_{\rm bl}=0.325\pm0.011$, drawn in each bootstrap
iteration.\]]{style="color: red"}

## Part B: two-parameter grid ($t_{0}$, $u_{0}$) {#sec:methods_B}

For E1 we fix $f_{\rm bl}=1$ and $t_{\rm E}$ to our Part A value,
23.46 d, and evaluate $\chi^{2}$ on a grid in $(t_0, u_0)$. The first
level is a wide $41\times41$ scan ($t_{0,A}\pm5$ d, $u_0 = 0.5$--1.1),
wide enough to reveal a second minimum; none exists. Each further level
is recentred on the minimum with half-width
$\max(5\sigma/2^{L}, 2\sigma, 2\,\text{old steps})$ and 41 points per
axis, so it never shrinks by more than a factor of 2. If the interval
reaches the edge of the grid, that axis is widened instead. The search
stops when the minimum moves by less than $\sigma/20$ on every axis and
the step is at most $\sigma/10$. The final minimum is refined by a
parabola through the neighbouring cells. Four levels (6724 cells) take
0.07 s for 453 points; a non-linear least-squares fit (scipy) reaches
the same minimum to $10^{-6}$ d in 0.005 s.

To see how the result depends on the fixed time scale, we repeat the
grid for a ladder of $t_{\rm E}$ values (Table
[\[tab:tEladder\]](#tab:tEladder){reference-type="ref"
reference="tab:tEladder"}) and scan $\chi^{2}_{\min}(t_{\rm E})$ from
18 to 26 d.

**Validation.** We simulate E1 light curves on the real 453 time stamps
and error bars, with the truth set to the best free fit
($t_0 = 2458604.127$, $u_0=0.781$, $t_{\rm E}=20.54$ d), and run the same
grid on each. With noise equal to the reported $\sigma$ (1000
realisations) the grid is unbiased and the $\Delta\chi^{2}=1$ interval
covers the truth in 66--69% of cases. With realistic noise
($1.85\,\sigma$, which reproduces the observed $\chi^{2}_\nu$), the raw
coverage drops to 39--43% and the rescaled one is 68%. Finally, we fix
$t_{\rm E}$ to a wrong value (0.90--1.144 times the truth) to measure
the bias this causes in $t_0$ and $u_0$.

## Part C: four-parameter grid {#sec:methods_C}

For both events we grid $(t_0, u_0, t_{\rm E}, f_{\rm bl})$.
OGLE's $f_{\rm bl}$ is never used. $F_{\rm base}$ is fitted together
with the curve: because the model is linear in $F_{\rm base}$, its best
value in each cell has a closed form, so the grid stays four-dimensional
at almost no extra cost. We made this choice because the baseline of E2
drifts between seasons (0.993, 1.006, 1.002 and 1.019 in units of the
OGLE baseline for 2016--2019), so the all-season mean of Part A is 2%
too faint for the 2019 event; fitting it lowers $\chi^{2}$ by about
880. The run with $F_{\rm base}$ fixed to the all-season mean is kept as
a comparison.

The search starts at $t_{0,A}\pm3$ d, $u_0 = 0.05$--1.5,
$t_{\rm E} = 5$--60 d, $f_{\rm bl} = 0.05$--1.3 with $15^4$ cells, then
refines with $21^4$ and finally $41^4$ cells (2.8 M cells per level)
under the rules of Part B. One extra rule was needed: no axis shrinks
while any axis interval is still open. Without it the first run for E2
stopped at $t_{\rm E}=39.5$ d, about 25$\sigma$ from the true minimum,
because $u_0$, $t_{\rm E}$ and $f_{\rm bl}$ are almost perfectly
correlated ($\rho\approx0.995$): $\chi^{2}$ forms a long, narrow,
tilted valley that a coarse axis-aligned grid steps over.

The same valley makes axis-aligned intervals about a factor 2 too
small, because the profile misses the valley floor between grid points.
The intervals therefore come from grids aligned with the degeneracy. At
the minimum we compute the numerical Hessian of $\chi^{2}$; for each
parameter we then step through 61 values and, at each, minimise over
the other three on a $29^3$ grid oriented along their conditional
covariance. For the corner plots we use a $25^4$ grid on the rotated
axes. $\chi^{2}$ is still computed exactly in every cell; the Hessian
only orients the grid. As checks, an exact three-dimensional grid over
$(t_0, u_0, t_{\rm E})$ with $f_{\rm bl}$ and $F_{\rm base}$ in closed
form reaches the same $\chi^{2}_{\min}$ (to 0.03), and the grid
intervals agree with least squares to within 5%. The nested 4D search
takes 2.4--6.2 min per event (5--12 M cells) on four cores, against
less than 0.1 s for least squares.

## Merged multi-survey data set {#sec:methods_merged}

We fit OGLE and the six KMTNet data sets of each event together, with
common $(t_0, u_0, t_{\rm E})$ and a separate source and blend flux for
each data set, both solved in closed form. The grid is then exact in
three dimensions and uses the same nested search and aligned profiles as
Part C. The errors of each data set are rescaled to $\chi^{2}_\nu = 1$
after a first fit (factors 1.5--1.9 for OGLE and 1.9--8.3 for KMTNet).
We do not compare $f_{\rm bl}$ across surveys: pySIS fluxes are
measured relative to a reference image, so the KMTNet blend term is not
a physical blend flux.

## Physical interpretation {#sec:methods_D}

**Annual parallax.** We fit the geocentric parallax model
[@Gould2004], with the Earth's position from the astropy ephemeris and
$t_{0,\rm par}$ fixed at the rounded Part C $t_0$, to the whole 2019
season (826 and 828 points), for both signs of $u_0$. We map $\chi^{2}$
over $(\pi_{{\rm E},N}, \pi_{{\rm E},E}) \in [-1.5, 1.5]^2$ on a
$61\times61$ grid, optimising the other parameters in each cell.
Before fitting the real data we ran an injection-recovery test on the
real time stamps and errors (40 realisations for each
$|\boldsymbol{\pi}_{\rm E}| = 0.1$--0.5 and 6 directions) and fixed the
detection rule in advance: $\Delta\chi^{2}/\chi^{2}_\nu \ge 9$.

**Mass and distance.** We simulate $3\times10^{6}$ events along each
line of sight with a Galactic model: a double-exponential disk and the
G2 bar of @Dwek1995, $R_0 = 8.2$ kpc [@GRAVITY2019], the solar motion
of @Schonrich2010, and lens masses from the @Kroupa2001 IMF between
0.01 and 1 $M_\odot$ (no stellar remnants). Each simulated event is
weighted by its rate, $\propto \rho(D_{\rm L})D_{\rm L}^{2}\theta_{\rm E}\mu_{\rm rel}$,
and then by the likelihood of our $t_{\rm E}$ (the Part C samples) and
of our $\boldsymbol{\pi}_{\rm E}$ grid. Table
[\[tab:galmodel\]](#tab:galmodel){reference-type="ref"
reference="tab:galmodel"} lists the parameters.

**Is the blend the lens?** The lens cannot be brighter than the
unmagnified light. For each simulated lens we compute
$I_{\rm L} = M_I(M_{\rm L}) + 5\log_{10}(D_{\rm L}/10\,{\rm pc}) + A_I(D_{\rm L})$,
with $M_I(M)$ from @Pecaut2013 and total extinction $A_I = 1.25$ (E1)
and 1.14 (E2), and keep the fraction of the posterior that is fainter
than the blend allowed by the Part C $f_{\rm bl}$ samples. We decided in
advance to report this test only if it removes at least 10% of the
posterior.

| Ingredient | Choice |
|:---|:---|
| $R_0$ | 8.2 kpc [@GRAVITY2019] |
| Disk | double exponential, $\rho_0 = 0.05\,M_\odot\,{\rm pc}^{-3}$, $h_R = 2.75$ kpc, $h_z = 0.27$ kpc; rotation 240 km s$^{-1}$; dispersions (30, 20) km s$^{-1}$ |
| Bulge | G2 bar [@Dwek1995], scale lengths (1.58, 0.62, 0.43) kpc, angle $27^\circ$, $1.6\times10^{10}\,M_\odot$; dispersion 100 km s$^{-1}$, no rotation |
| Sun | $(U,V,W) = (11.1, 252.2, 7.25)$ km s$^{-1}$ [@Schonrich2010] |
| Lens mass | @Kroupa2001 IMF, 0.01--1 $M_\odot$, no remnants |
| Source | bulge density $\times D^2$ along the line of sight |

: Galactic model used in Part D. {#tab:galmodel}

# Results {#sec:results}

## Part A {#sec:results_A}

[\[TODO: Histograms, Fig. [2](#fig:histA){reference-type="ref"
reference="fig:histA"}, and the Part A rows of Table
[\[tab:results\]](#tab:results){reference-type="ref"
reference="tab:results"}. Key numbers: E1 $t_{\rm E} = 23.5\pm1.1$ d,
2.6$\sigma$ above OGLE's 20.54 d (2.2$\sigma$ with the model bias); E2
consistent with OGLE when $f_{\rm bl}$ is taken from
OGLE.\]]{style="color: red"}

![Bootstrap distributions of $t_0$, $u_0$, $t_{\rm E}$ for both events.
[\[TODO: caption\]]{style="color: red"}](figures/partA_bootstrap_6hist.pdf){#fig:histA width="\columnwidth"}

## Part B {#sec:results_B}

With $t_{\rm E}$ fixed to our Part A value, the grid gives
$t_0 = 2458604.267\pm0.099$ and $u_0 = 0.8091\pm0.0023$ (rescaled
profile intervals; the raw $\Delta\chi^{2}=1$ intervals are $\pm0.023$
d and $\pm0.0005$). The surface has a single smooth minimum and the two
parameters are uncorrelated ($\rho = 0.01$), so slice, profile and
marginal intervals agree (Figure [3](#fig:gridB){reference-type="ref"
reference="fig:gridB"}). The fit, however, is poor: $\chi^{2}_\nu = 34.5$.
With $t_{\rm E} = 23.46$ d the model is too wide in the wings and too
low at the peak, by about 3% in each.

The $t_{\rm E}$ ladder (Table
[\[tab:tEladder\]](#tab:tEladder){reference-type="ref"
reference="tab:tEladder"}) shows that the full light curve prefers
OGLE's time scale: $\chi^{2}_{\min}(t_{\rm E})$ has its minimum at
$t_{\rm E} = 20.54$ d, where $\chi^{2}_\nu = 3.42$, the same value as in
the Part A peak window (3.56), i.e. only the under-reported errors
remain. Our Part A value is excluded by $\Delta\chi^{2}\approx 14\,000$.

The simulations explain the offset of Part B from OGLE completely. A
fixed $t_{\rm E}$ that is 14.4% too long (23.46/20.54) shifts $t_0$ by
$+0.127$ d and $u_0$ by $+0.028$ and gives $\chi^{2}_\nu = 35$; we
observe $+0.139$ d, $+0.028$ and 34.5. At OGLE's $t_{\rm E}$ the grid
gives $t_0 = 2458604.127$ and $u_0 = 0.7811$, both equal to OGLE's
values. A left--right residual test (mean residual within $2t_{\rm E}$
before versus after the peak) finds no asymmetry ($0.3\sigma$ in the main
run, $-1.05\sigma$ at the best $t_{\rm E}$).

![$\chi^{2}$ map over ($t_0$, $u_0$) for OGLE-2019-BLG-0397 with
$f_{\rm bl}=1$ and $t_{\rm E}=23.46$ d fixed. Contours: $\Delta\chi^{2}=1$
(one parameter at a time) and 2.30, 6.18, 11.8 (joint 68, 95, 99.7%),
after error rescaling. [\[TODO: one-sentence
take-away\]]{style="color: red"}](figures/partB_E1_heatmap.pdf){#fig:gridB width="\columnwidth"}

| $t_{\rm E}$ (d) | Source | $\chi^{2}_\nu$ | $t_0 - 2458600$ | $u_0$ |
|:---|:---|:---:|:---:|:---:|
| 23.46 | This work (Part A) | 34.5 | $4.267\pm0.099$ | $0.8091\pm0.0023$ |
| 22.77 | Part A minus parabola bias | 22.1 | $4.236\pm0.078$ | $0.8024\pm0.0018$ |
| 22.54 | OGLE+KMTNet peak fit (Part A) | 18.7 | $4.225\pm0.071$ | $0.8002\pm0.0017$ |
| 20.54 | OGLE | 3.42 | $4.127\pm0.029$ | $0.7811\pm0.0007$ |

: Part B results for E1 with $f_{\rm bl}=1$ and $t_{\rm E}$ fixed to
different values (451 degrees of freedom). Errors are rescaled. {#tab:tEladder}

## Part C {#sec:results_C}

Table [\[tab:results\]](#tab:results){reference-type="ref"
reference="tab:results"} and Figure [4](#fig:cornerC){reference-type="ref"
reference="fig:cornerC"} give the four-parameter results.

**E1.** With $F_{\rm base}$ fitted, all four parameters agree with OGLE
within $1.3\sigma$, and $f_{\rm bl} = 1.15^{+0.16}_{-0.13}$ is consistent
with no blending, as in OGLE's fit. The fit with the fixed all-season
baseline agrees with OGLE within $0.6\sigma$. The price of freeing
$t_{\rm E}$ and $f_{\rm bl}$ is precision: the error on $u_0$ grows from
0.002 (Part B) to 0.05 because the $u_0$--$t_{\rm E}$--$f_{\rm bl}$
degeneracy opens up. The data constrain the product
$u_0 t_{\rm E} = 16.45\pm0.26$ d to 1.5%, while $t_{\rm E}$ alone is
known to 4.4%.

**E2.** Here the result depends on the baseline. With the all-season
$F_{\rm base}$ we reproduce OGLE: $t_{\rm E} = 27.17\pm0.83$ d and
$f_{\rm bl} = 0.319\pm0.019$, within $0.6\sigma$. With $F_{\rm base}$
fitted to the 2019 data ($\Delta\chi^{2}\approx880$ better), the source is
barely blended, $f_{\rm bl} = 0.91^{+0.10}_{-0.09}$, and
$t_{\rm E} = 15.81^{+0.62}_{-0.64}$ d, $14\sigma$ from OGLE. Only $t_0$
is the same in every version. The fitted baseline result is stable to the
window ($t_{\rm E} = 16.0$, 15.8 and 15.6 d for $\pm2$, 3 and
$4\,t_{\rm E}$).

**KMTNet.** The independent KMTNet photometry of E2 gives
$t_{\rm E} = 15.85\pm0.57$ d on its own, which confirms the fitted
baseline result and is inconsistent with OGLE's 26.7 d at about
$15\sigma$. KMTNet covers only the 2019 season, so it cannot test the
baseline drift itself, but it tests the same-season answer with
independent telescopes and photometry. For E1, the merged OGLE+KMTNet
set gives $t_{\rm E} = 19.27\pm0.37$ d, 2.3 times tighter than OGLE alone
(Figure [5](#fig:joint){reference-type="ref" reference="fig:joint"}).
Its peak is 1.2 h earlier than OGLE's model.

| Event | Parameter | Part A | Part C ($F_{\rm base}$ fitted) | Part C ($F_{\rm base}$ fixed) | OGLE+KMTNet | OGLE EWS | $N\sigma$ |
|:---|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| E1 | $t_0 - 2458600$ | $3.96\pm0.11$ | $4.124\pm0.029$ | $4.127\pm0.029$ | $4.077\pm0.011$ | $4.127\pm0.016$ | 0.1 |
| E1 | $u_0$ | $0.784\pm0.003$ | $0.844^{+0.057}_{-0.051}$ | $0.798\pm0.030$ | $0.852\pm0.024$ | 0.781 | 1.2 |
| E1 | $t_{\rm E}$ (d) | $23.5\pm1.1$ | $19.45^{+0.87}_{-0.85}$ | $20.27\pm0.47$ | $19.27\pm0.37$ | $20.54\pm0.02$ | 1.3 |
| E1 | $f_{\rm bl}$ | 1 (fixed) | $1.15^{+0.16}_{-0.13}$ | $1.04\pm0.07$ | --- | 1.000 | 1.1 |
| E2 | $t_0 - 2458670$ | $-1.74\pm0.10$ | $-1.860\pm0.036$ | $-1.866\pm0.046$ | $-1.856\pm0.018$ | $-1.864\pm0.024$ | 0.1 |
| E2 | $u_0$ | $0.321\pm0.009$ | $0.655^{+0.043}_{-0.038}$ | $0.314\pm0.014$ | $0.644\pm0.029$ | $0.320\pm0.008$ | 8.1 |
| E2 | $t_{\rm E}$ (d) | $28.3\pm1.5$ | $15.81^{+0.62}_{-0.64}$ | $27.17\pm0.83$ | $15.96\pm0.50$ | $26.68\pm0.45$ | 14.0 |
| E2 | $f_{\rm bl}$ | 0.325 (OGLE) | $0.91^{+0.10}_{-0.09}$ | $0.319\pm0.019$ | --- | $0.325\pm0.011$ | 6.2 |

: Best-fit parameters. Part C errors are rescaled profile intervals from
the degeneracy-aligned grids. $N\sigma$ compares Part C ($F_{\rm base}$
fitted) with OGLE. $\chi^{2}_\nu$ of the Part C fits: 3.42 (E1), 2.36
(E2). $f_{\rm bl}$ is not compared across surveys (see text). {#tab:results}

![Four-parameter posteriors from the aligned $25^4$ grids for
OGLE-2019-BLG-0397 (left) and OGLE-2019-BLG-0888 (right), with
$F_{\rm base}$ fitted. Red lines: OGLE's values. The tilted, elongated
$u_0$--$t_{\rm E}$--$f_{\rm bl}$ contours are the degeneracy that
makes axis-aligned grids fail. [\[TODO: decide whether to show both
events side by side or E1 only plus E2 in an
appendix\]]{style="color: red"}](figures/partC_E1_free_corner.pdf){#fig:cornerC width="\textwidth"}

![OGLE and KMTNet light curves of E1 with the joint model.
[\[TODO: caption; possibly add E2 as a second
panel\]]{style="color: red"}](figures/joint_E1.pdf){#fig:joint width="\columnwidth"}

## Physical parameters of the lens {#sec:results_D}

**Parallax.** The injection test shows that E1 can detect an
East--West parallax of $|\boldsymbol{\pi}_{\rm E}| \ge 0.2$ (95% of
injections pass), but not a North--South one, and that E2 cannot detect
parallax at all. E2 peaked two weeks after the bulge was at opposition,
when the Earth's acceleration projected on the sky is close to zero; E1
peaked about 50 days before opposition and is also longer. On the real
data, the best E1 fit has $\boldsymbol{\pi}_{\rm E} = (0.11, 0.14)$
(N, E) with $\Delta\chi^{2}/\chi^{2}_\nu = 8.2$, below the threshold of
9 set in advance, so we report no detection. It gives the bound
$\pi_{{\rm E},E} \in [-0.10, 0.30]$ (95%). E2 gives
$\Delta\chi^{2}/\chi^{2}_\nu = 2.2$, as the test predicted. Both results
agree with the absence of asymmetry found in Part B.

**Mass and distance.** Figure [6](#fig:massD){reference-type="ref"
reference="fig:massD"} shows the posteriors. Using $t_{\rm E}$ and the
$\boldsymbol{\pi}_{\rm E}$ grid, the lens of E1 has
$M_{\rm L} = 0.27^{+0.24}_{-0.13}\,M_\odot$ at
$D_{\rm L} = 6.8^{+1.3}_{-1.8}$ kpc, and that of E2
$M_{\rm L} = 0.26^{+0.29}_{-0.16}\,M_\odot$ at
$D_{\rm L} = 7.1^{+1.1}_{-1.9}$ kpc: most likely M dwarfs in the bulge
or inner disk. The posteriors are broad, about a factor of 4 in mass,
because one time scale mixes mass, distance and velocity. Even without a
detection, the parallax bound helps for E1: it excludes nearby low-mass
disk lenses and lowers the median mass from 0.35 to 0.27 $M_\odot$.

The analysis choices of the earlier parts carry through to the physics.
For E1 the peak-only $t_{\rm E}$ of Part A would give
$0.40\,M_\odot$. For E2 the all-season baseline (OGLE-like
$t_{\rm E} = 27.2$ d) gives $0.44\,M_\odot$ against $0.29\,M_\odot$ with
the fitted baseline; this 35% change is larger than the effect of the
parallax bound. The blend-light test removes only 5.3% (E1) and 1.9%
(E2) of the posterior, below the 10% we set in advance: a
$0.3\,M_\odot$ dwarf at 7 kpc behind $A_I\approx1.2$ has $I\approx24$,
far fainter than the blend.

![Posterior of lens mass and distance for E1 (left) and E2 (right) from
the Galactic model, weighted by $t_{\rm E}$ and $\boldsymbol{\pi}_{\rm E}$.
[\[TODO: caption take-away\]]{style="color: red"}](figures/partD_mass_distance.pdf){#fig:massD width="\columnwidth"}

# Conclusions {#sec:conclusions}

[\[TODO (Nadav/Elad write these; suggested content):\]]{style="color: red"}

[\[Part A: a parabola to the peak gives $t_0$ and $u_0$ well, but
$t_{\rm E}$ is biased high (E1: 23.5 vs 20.5 d), because the true peak
falls off more slowly than a parabola.\]]{style="color: red"}

[\[Part B: fixing a wrong $t_{\rm E}$ gives precise but wrong $t_0$ and
$u_0$; simulations reproduce the shifts exactly. The full curve prefers
OGLE's $t_{\rm E}$. Raw errors need rescaling.\]]{style="color: red"}

[\[Part C: E1 agrees with OGLE. For E2 the blending depends on the
baseline: a same-season baseline gives $t_{\rm E}\approx16$ d and almost
no blending, and KMTNet confirms it. Cite
@Skowron2016 for baseline systematics.\]]{style="color: red"}

[\[Part D: both lenses are most likely $\sim0.3\,M_\odot$ M dwarfs at
6--8 kpc; parallax is not detected (E2 blind near opposition), but it
still narrows E1's posterior.\]]{style="color: red"}

[\[Limits: simplified Galactic model; OGLE's formal errors; the cause of
E2's baseline drift is unknown. Reflection: validating gave more than
reproducing.\]]{style="color: red"}

::: contribution
All authors contributed equally to the data analysis and the writing of
this paper. [\[TODO: Adjust if the course guide asks for more
detail.\]]{style="color: red"}
:::

::: acknowledgments
We thank the OGLE collaboration for making their photometry public.
This research has made use of the KMTNet system operated by the Korea
Astronomy and Space Science Institute (KASI), and the data were obtained
at three host sites of CTIO in Chile, SAAO in South Africa, and SSO in
Australia. [\[TODO: check the exact KMTNet wording on their site; thank
the TA and the course.\]]{style="color: red"}
:::

# Grid convergence {#app:convergence}

[\[TODO: minimum position versus refinement level (data in
`results/partB_E1.json` and `results/partC_<E>_free.json`). Key points:
Part B converges in 4 levels; Part C needed the "no shrink while open"
rule (E2 first ended at $t_{\rm E}=39.5$ d); 4D and exact 3D minima agree
to $\Delta\chi^{2}<0.04$.\]]{style="color: red"}

# Sensitivity to the fit window and baseline {#app:sensitivity}

| Window | E1 $t_{\rm E}$ (d) | E1 $f_{\rm bl}$ | E2 $t_{\rm E}$ (d) |
|:---|:---:|:---:|:---:|
| $\pm2\,t_{\rm E}$ | 21.04 | 0.96 | 16.0 |
| $\pm3\,t_{\rm E}$ (main) | 19.47 | 1.15 | 15.8 |
| $\pm4\,t_{\rm E}$ | 19.89 | 1.09 | 15.6 |

: Part C results ($F_{\rm base}$ fitted, least squares) for different
data windows. {#tab:window}

The window moves E1's $t_{\rm E}$ by up to 1.6 d (about $2\sigma$),
through the same degeneracy: with fewer points in the wings $f_{\rm bl}$
is less constrained. We treat this as a systematic. E2 is stable. The
baseline choice matters much more for E2 (Section
[4.3](#sec:results_C){reference-type="ref" reference="sec:results_C"}).

<!--
New bibliography keys used above (add to the .bib):
Gould2000 (ApJ 542, 785), Gould2004 (ApJ 606, 319), Albrow2009 (MNRAS 397, 2099),
Skowron2016 (AcA 66, 1), Dwek1995 (ApJ 445, 716), GRAVITY2019 (A&A 625, L10),
Schonrich2010 (MNRAS 403, 1829), Kroupa2001 (MNRAS 322, 231), Pecaut2013 (ApJS 208, 9).
Files the LaTeX needs: figures/flowchart.tex (preamble: \usepackage{tikz,bm}
\usetikzlibrary{positioning,arrows.meta,calc}), tables/data_table_abridged.tex,
figures/partB_E1_heatmap.pdf, partC_E1_free_corner.pdf, joint_E1.pdf, partD_mass_distance.pdf.
-->
