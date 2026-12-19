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
the fraction of it that comes from the lensed source. [\[TODO: Define
$f_{\rm bl}>1$ possible in difference imaging.\]]{style="color: red"}

[\[TODO: If Part D uses it: $t_{\rm E}= \theta_{\rm E}/\mu_{\rm rel}$
and $\theta_{\rm E}^{2} = \kappa M_{\rm L}\pi_{\rm rel}$, so
$M_{\rm L}\propto t_{\rm E}^{2}$.\]]{style="color: red"}

## This work {#sec:intro_thiswork}

[\[TODO: What survey pipelines give, why an independent validation is
worth doing, the E1 $t_{\rm E}$ tension. End with: "In this paper we
..." and a one-line road map of
Sections [2](#sec:data){reference-type="ref"
reference="sec:data"}--[5](#sec:conclusions){reference-type="ref"
reference="sec:conclusions"}.\]]{style="color: red"}

# Data {#sec:data}

## The OGLE-IV survey {#sec:data_ogle}

[\[TODO: Telescope, camera, field of view, cadence, I band,
difference-imaging photometry [@Udalski2015; @Wozniak2000; @Alard1998];
Early Warning System [@Udalski2003]. Why it suits our
test.\]]{style="color: red"}

## Additional surveys {#sec:data_other}

[\[TODO: KMTNet sites and fields [@Kim2016]; MOA [@Bond2001]; keep only
if the merged data set passed gate G1.\]]{style="color: red"}

## Event selection and cleaning {#sec:data_selection}

[\[TODO: How E1 and E2 were chosen (Part A screening, in brief). Cuts,
with numbers: how many points kept/removed and why. Conversion magnitude
$\to$ flux.\]]{style="color: red"}

::: deluxetable
cccc & 00.000 & 0.000 & 0.000\
0000.00000 & 00.000 & 0.000 & 0.000\
& & &\
:::

[\[TODO: One paragraph explaining
Table [\[tab:data\]](#tab:data){reference-type="ref"
reference="tab:data"}: columns, how many rows in total, time span. Give
the repository URL here:
<https://github.com/USER/REPO>.\]]{style="color: red"}

# Methods and Analysis {#sec:methods}

## Statistical framework {#sec:methods_stats}

We define $$\begin{equation}
    \chi^{2}= \sum_{i=1}^{N}\left(\frac{F_i - F_{{\rm model},i}}{\sigma_i}\right)^{2} .
    \label{eq:chi2}
\end{equation}$$ [\[TODO: Profile $\Delta\chi^{2}=1$ (one parameter,
1$\sigma$) versus joint regions $\Delta\chi^{2}=2.30$ (2 parameters) and
$4.72$ (4 parameters) [@Avni1976]; error rescaling by
$\chi^{2}_{\rm red}$; bootstrap [@Efron1979].\]]{style="color: red"}

<figure id="fig:flowchart" data-latex-placement="t!">
<span class="image placeholder" data-original-image-src="example-image"
data-original-image-title="" width="\columnwidth"></span>
<figcaption>Flowchart of the analysis pipeline. <span
style="color: red">[TODO: caption]</span></figcaption>
</figure>

## Part A: parabolic fit to the peak {#sec:methods_A}

[\[TODO: Short; details already in the Part A
log.\]]{style="color: red"}

## Part B: two-parameter grid ($t_{0}$, $u_{0}$) {#sec:methods_B}

[\[TODO: E1 only, $f_{\rm bl}=1$, $t_{\rm E}$ fixed to OUR value. Grid
ranges, nested refinement, stopping rule, cells, runtime. Validation on
simulated light curves.\]]{style="color: red"}

## Part C: four-parameter grid {#sec:methods_C}

[\[TODO: Axes $t_{0},u_{0},t_{\rm E},f_{\rm bl}$; ranges; analytic
profiling cross-check; runtime. OGLE's $f_{\rm bl}$ is never used as
input.\]]{style="color: red"}

## Merged multi-survey data set {#sec:methods_merged}

[\[TODO: Only if gate G1 = go. Otherwise one
sentence.\]]{style="color: red"}

## Physical interpretation {#sec:methods_D}

[\[TODO: Galactic model assumptions, mass--distance posterior from Part
C samples, blend-as-lens limit.\]]{style="color: red"}

::: deluxetable*
llll Fit window & $\pm3\,t_{\rm E}$ around peak & include wings & see
App. [7](#app:sensitivity){reference-type="ref"
reference="app:sensitivity"}\
Baseline flux $F_{\rm base}$ & Part A value & [\[TODO:
\]]{style="color: red"} & [\[TODO: \]]{style="color: red"}\
Bootstrap resamplings & [\[TODO: 20 000\]]{style="color: red"} &
[\[TODO: \]]{style="color: red"} & [\[TODO: \]]{style="color: red"}\
:::

# Results {#sec:results}

## Part A {#sec:results_A}

[\[TODO: Histograms, Fig. [2](#fig:histA){reference-type="ref"
reference="fig:histA"}.\]]{style="color: red"}

<figure id="fig:histA" data-latex-placement="t!">
<span class="image placeholder" data-original-image-src="example-image"
data-original-image-title="" width="\columnwidth"></span>
<figcaption>Bootstrap distributions of <span
class="math inline"><em>t</em><sub>0</sub></span>, <span
class="math inline"><em>u</em><sub>0</sub></span>, <span
class="math inline">$t_{\rm E}$</span> for both events. <span
style="color: red">[TODO: caption]</span></figcaption>
</figure>

## Part B {#sec:results_B}

[\[TODO: Heat map with $\Delta\chi^{2}=1$ region and contours,
Fig. [3](#fig:gridB){reference-type="ref" reference="fig:gridB"};
$t_{\rm E}$ ladder,
Table [\[tab:tEladder\]](#tab:tEladder){reference-type="ref"
reference="tab:tEladder"}.\]]{style="color: red"}

<figure id="fig:gridB" data-latex-placement="t!">
<span class="image placeholder" data-original-image-src="example-image"
data-original-image-title="" width="\columnwidth"></span>
<figcaption><span class="math inline"><em>χ</em><sup>2</sup></span> map
over (<span class="math inline"><em>t</em><sub>0</sub></span>, <span
class="math inline"><em>u</em><sub>0</sub></span>) for
OGLE-20XX-BLG-XXXX with <span class="math inline">$f_{\rm bl}=1$</span>
and <span class="math inline">$t_{\rm E}$</span> fixed. <span
style="color: red">[TODO: caption]</span></figcaption>
</figure>

::: deluxetable
lccc This work (Part A) & 23.46 & [\[TODO: \]]{style="color: red"} &
[\[TODO: \]]{style="color: red"}\
OGLE & 20.54 & [\[TODO: \]]{style="color: red"} & [\[TODO:
\]]{style="color: red"}\
:::

## Part C {#sec:results_C}

[\[TODO: Corner plots, Fig. [4](#fig:cornerC){reference-type="ref"
reference="fig:cornerC"}; comparison with OGLE,
Table [\[tab:results\]](#tab:results){reference-type="ref"
reference="tab:results"}.\]]{style="color: red"}

<figure id="fig:cornerC" data-latex-placement="t!">
<span class="image placeholder" data-original-image-src="example-image"
data-original-image-title="" width="\textwidth"></span>
<figcaption>Four-parameter posterior for OGLE-20XX-BLG-XXXX (left) and
OGLE-20XX-BLG-YYYY (right). <span style="color: red">[TODO: caption:
what, how, the key take-away in one sentence.]</span></figcaption>
</figure>

::: deluxetable*
lcccccc E1 & $t_{0}$ (HJD$'$) & [\[TODO: \]]{style="color: red"} &
[\[TODO: \]]{style="color: red"} & [\[TODO: \]]{style="color: red"} &
[\[TODO: \]]{style="color: red"} & [\[TODO: \]]{style="color: red"}\
E1 & $u_{0}$ & [\[TODO: \]]{style="color: red"} & [\[TODO:
\]]{style="color: red"} & [\[TODO: \]]{style="color: red"} & [\[TODO:
\]]{style="color: red"} & [\[TODO: \]]{style="color: red"}\
E1 & $t_{\rm E}$ (d) & [\[TODO: \]]{style="color: red"} & --- & [\[TODO:
\]]{style="color: red"} & [\[TODO: \]]{style="color: red"} & [\[TODO:
\]]{style="color: red"}\
E1 & $f_{\rm bl}$ & --- & --- & [\[TODO: \]]{style="color: red"} &
[\[TODO: \]]{style="color: red"} & [\[TODO: \]]{style="color: red"}\
:::

## Physical parameters of the lens {#sec:results_D}

[\[TODO: Mass--distance posterior,
Fig. [5](#fig:massD){reference-type="ref"
reference="fig:massD"}.\]]{style="color: red"}

<figure id="fig:massD" data-latex-placement="t!">
<span class="image placeholder" data-original-image-src="example-image"
data-original-image-title="" width="\columnwidth"></span>
<figcaption>Posterior of lens mass and distance. <span
style="color: red">[TODO: caption]</span></figcaption>
</figure>

# Conclusions {#sec:conclusions}

[\[TODO: Part A: meaning, with citation.\]]{style="color: red"}

[\[TODO: Part B: meaning, with citation.\]]{style="color: red"}

[\[TODO: Part C: meaning, with citation.\]]{style="color: red"}

[\[TODO: Part D: what the lens mass/distance tells us about the event,
with citation.\]]{style="color: red"}

[\[TODO: Limits of this work, and a short reflection on validating
rather than reproducing OGLE.\]]{style="color: red"}

::: contribution
All authors contributed equally to the data analysis and the writing of
this paper. [\[TODO: Adjust if the course guide asks for more
detail.\]]{style="color: red"}
:::

::: acknowledgments
We thank the OGLE collaboration for making their photometry public.
[\[TODO: TA, course, KMTNet/MOA data acknowledgments as their sites
require.\]]{style="color: red"}
:::

# Grid convergence {#app:convergence}

[\[TODO: Minimum position versus refinement
level.\]]{style="color: red"}

# Sensitivity to the fit window and baseline {#app:sensitivity}

[\[TODO: $\pm 2$, $\pm 3$, $\pm 4\,t_{\rm E}$;
$F_{\rm base}\pm 1\sigma$.\]]{style="color: red"}
