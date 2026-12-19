# Parts B and C: results and decision log

*Started 2026-12-14. Companion to "Parts B-C-D - analysis and paper plan" (the plan) and the Part A decision log. Same tags: **[I]** brief/notebook/TA · **[D]** decided by Nadav · **[P]** proposed · **[R]** ruling made during the analysis where the plan left it open (cheap to change). Every number here comes from `results/partB_E1.json` and `results/partC_<E>_<mode>.json` in the code package.*

Code added to the Part A package (`ogle_partA/`; since 2026-12-14 reorganised as the LabC-AGME repository, scripts under `scripts/<part>/`, outputs under `results/<part>/` and `figures/<part>/`):

| File | What it does |
|---|---|
| `microlens/grid.py` | χ² on a grid with any number of axes (vectorised in chunks); the nested coarse-to-fine search; exact 3D grid with the linear parameters solved in closed form; degeneracy-aligned grids; profile and marginal intervals |
| `microlens/fullcurve.py` | loads an event for full-curve fits: flux, window, F_base, our Part A values, OGLE values (times relative to T_ref) |
| `run_partB.py` | Part B: main run, tE ladder, least-squares cross-check, B5 left-right test, B6, figures; `--sims` adds the B4 simulations |
| `run_partC.py` | Part C: 4D grid for E1 and E2, with F_base fitted (`free`) or fixed (`fixed`); 3D exact check; least-squares check; window sensitivity; figures |
| `make_partC_figs.py` | redraws the Part C corner plots from the saved grids |

---

## 1. Shared set-up (both parts)

| ID | Decision | Status | Why / effect |
|---|---|---|---|
| BC1 | Model F(t) = F_base [f_bl A(u) + 1 − f_bl], fitted in flux | [I] | Same as Part A (D6). |
| BC2 | Data window: \|t − t0_A\| < 3 tE_A around **our** Part A t0 and tE (E1: ±70 d, 453 points; E2: ±85 d, 664 points) | [P] P6 | Includes the wings, which carry the tE information that the peak alone lacks. We centre on our own values, not OGLE's, so nothing is borrowed. Sensitivity to ±2 and ±4 tE is in sections 2 and 3. |
| BC3 | Times relative to a round T_ref (E1: 2458600, E2: 2458670) inside the code | [R] | Numerical: with t0 ≈ 2.46 × 10⁶ the sub-grid parabola that refines the minimum lost all precision (first test run gave garbage). Purely internal; results are reported in HJD. |
| BC4 | Errors: OGLE σ as reported; the quoted interval is the **rescaled** one, Δχ² = χ²_ν,min (equivalent to multiplying σ by √χ²_ν). The raw Δχ² = 1 interval is also stored and shown | [P] D11 | OGLE errors are under-reported (χ²_ν ≈ 3.4 for E1). **B4 proves this is needed:** with realistic noise the raw interval covers the truth only 39–43% of the time, the rescaled one 68% (section 2.4). |
| BC5 | Two kinds of interval: **profile** (minimise over the other parameters, Δχ² = 1 rule from the notebook) as the main one; **marginal** (integrate exp(−Δχ²/2), flat priors) as a check | [P] | They agree when the surface is close to Gaussian; differences flag skew or degeneracy. |
| BC6 | Joint contours: Δχ² = 2.30, 6.18, 11.8 (68 / 95 / 99.7% for 2 parameters) drawn next to Δχ² = 1 | [P] | **Teaching point:** Δχ² = 1 is the 1σ interval for *one* parameter at a time. The 2D region that contains the true pair with 68% probability is Δχ² = 2.30. For 4 parameters it is 4.72. |

---

## 2. Part B: E1, f_bl = 1, tE fixed, grid over (t0, u0)

### 2.1 Grid algorithm (B2)

| ID | Decision | Status | Why / effect |
|---|---|---|---|
| B-a | Level 0: wide 41 × 41 scan, t0_A ± 5 d, u0 = 0.5–1.1 | [P] | Wide enough to see any second minimum. **None found:** the surface has one smooth bowl (figure `partB_E1_heatmap`). |
| B-b | Refinement: recentre on the minimum, half-width = max(5σ/2^L, 2σ, 2 old steps), 41 points per axis; widen an axis instead if its interval hits the grid edge | [R] | Shrinks fast but never by more than 2× per level, so it cannot lose the minimum. |
| B-c | Stopping rule: minimum moves < σ/20 on every axis **and** step ≤ σ/10 | [P] P7 | Plan rule. |
| B-d | Display grid for the figures: 201 × 201 over ±6σ | [R] | Smooth contours; 0.7 s. |

**Runtime:** 4 levels, 6,724 cells, 0.07 s total (453 points). The display grid takes 0.7 s. scipy `least_squares` takes 0.005 s (6 model calls) and lands on the same minimum to 10⁻⁶ d. So for 2 parameters the grid is cheap, and its cost is what you pay for seeing the whole surface. It grows as n^(number of parameters), which is why Part C needs a smarter grid.

### 2.2 Main result (tE fixed to our Part A value, 23.46 d) [D P3]

| | grid best | rescaled 1σ (profile) | raw Δχ² = 1 | OGLE |
|---|---|---|---|---|
| t0 [HJD] | 2458604.267 | ±0.099 | ±0.023 | 2458604.127 ± 0.016 |
| u0 | 0.8091 | ±0.0023 | ±0.0005 | 0.781 |

χ²_min = 15,540 for 451 dof, **χ²_ν = 34.5**. Correlation of t0 and u0 from the grid likelihood: ρ = 0.01 (essentially none). Slice and profile intervals are equal, as expected when ρ ≈ 0 (figure `partB_E1_slices`). Profile and marginal agree to < 1%.

**The fit is bad**, and the light-curve figure shows why: with tE = 23.46 d the model is too wide in the wings and too low at the peak (residuals of −3% in the wings and +3% at the peak; figure `partB_E1_lightcurve`).

### 2.3 tE ladder (B1)

| fixed tE [d] | source | χ²_min | χ²_ν | t0 − 2458600 | u0 |
|---|---|---|---|---|---|
| 23.46 | Part A (ours) | 15,540 | 34.5 | 4.267 ± 0.099 | 0.8091 ± 0.0023 |
| 22.77 | Part A minus parabola bias (D15) | 9,979 | 22.1 | 4.236 ± 0.078 | 0.8024 ± 0.0018 |
| 22.54 | KMT/OGLE cross-survey | 8,426 | 18.7 | 4.225 ± 0.071 | 0.8002 ± 0.0017 |
| 20.54 | OGLE EWS | 1,541 | 3.42 | 4.127 ± 0.029 | 0.7811 ± 0.0007 |

A continuous scan of χ²_min(tE) from 18 to 26 d has its minimum at **tE = 20.54 d** (free fit with f_bl = 1: 20.54 ± 0.04 d), which is OGLE's value (figure `partB_E1_tE_ladder`). At that tE the χ²_ν drops to 3.42, the same level as the Part A peak window (3.56), i.e. just the under-reported errors.

**What this means (for the paper's reflection section):** the Part A tE (23.5 ± 1.1 d) came from the curvature of the peak alone. The full light curve rules it out decisively (Δχ² ≈ 14,000). The 2.6σ tension in Part A was therefore real but belonged to the *method* (the peak shape is slightly flatter than a single-lens curve, so a peak-only fit overestimates tE), not to OGLE. The cross-survey check also measured the peak, so it inherited the same effect.

### 2.4 Validation simulations (B4)

Synthetic E1 curves on the real 453 timestamps and error bars; truth = (t0, u0, tE) of the free f_bl = 1 fit (4.127, 0.781, 20.54 d); the same grid algorithm on each.

| case | realisations | t0 bias [d] | u0 bias | raw Δχ² = 1 coverage (t0, u0) | rescaled coverage (t0, u0) | ⟨χ²_ν⟩ |
|---|---|---|---|---|---|---|
| noise = reported σ, tE correct | 1000 | +0.0003 ± 0.0005 | −0.00001 ± 0.00001 | 0.66, 0.69 | 0.67, 0.70 | 1.00 |
| noise = 1.85 σ (realistic), tE correct | 1000 | −0.0002 ± 0.0009 | +0.00006 ± 0.00002 | **0.43, 0.39** | **0.68, 0.68** | 3.44 |
| realistic, tE × 0.90 | 300 | −0.080 | −0.0185 | 0.01, 0.00 | 0.46, 0.00 | 23.3 |
| realistic, tE × 0.95 | 300 | −0.046 | −0.0094 | 0.15, 0.00 | 0.46, 0.00 | 8.2 |
| realistic, tE × 1.05 | 300 | +0.046 | +0.0097 | 0.14, 0.00 | 0.49, 0.00 | 7.6 |
| realistic, tE × 1.10 | 300 | +0.092 | +0.0196 | 0.01, 0.00 | 0.23, 0.00 | 19.4 |
| realistic, tE × **1.144** (= 23.46/20.54) | 300 | **+0.127** | **+0.0284** | 0.00, 0.00 | 0.21, 0.00 | **35.1** |

Conclusions:
1. The grid is unbiased and its Δχ² = 1 interval has the right 68% coverage when the errors are right.
2. With realistic (under-reported) errors only the rescaled interval has the right coverage. This justifies BC4 with numbers.
3. A wrong fixed tE biases u0 almost linearly (+0.0020 per 1% of tE) and t0 too, and the interval no longer covers the truth. **The last row reproduces the real data:** the predicted shifts (+0.127 d, +0.028) and χ²_ν (35) match what we observed (+0.139 d, +0.028, 34.5). So Part B's offset from OGLE is fully explained by the fixed tE.

Runtime: about 0.07 s per fit; 4,600 fits in 4.5 min.

### 2.5 Other checks

- **B5 left-right residual test** (weighted mean residual within 2 tE before vs after the peak). Main run: difference 0.3σ. Free tE fit: −1.05σ. **No significant asymmetry** in the OGLE light curve, so the parallax branch (D-C) has no motivation from OGLE alone.
- **B6 Part A vs Part B.** t0: 2458603.963 ± 0.113 (A) vs 2458604.267 ± 0.099 (B), 2.0σ. u0: 0.7837 ± 0.0028 vs 0.8091 ± 0.0023, 7.2σ. Both shifts come from the fixed tE (section 2.4). At OGLE's tE, Part B gives t0 = 2458604.127 and u0 = 0.7811, which match OGLE.

---

## 3. Part C: 4D grid over (t0, u0, tE, f_bl)

### 3.1 Decisions

| ID | Decision | Status | Why / effect |
|---|---|---|---|
| C-a | OGLE's f_bl is not used anywhere | [I] | Brief and notebook. |
| C-b | **F_base fitted with the curve** in every grid cell (closed form, since the model is linear in F_base); the all-season F_base of Part A kept only as a comparison run | **[D]** 2026-12-14 (Nadav) | E2's baseline drifts between seasons: 0.993 (2016), 1.006 (2017), 1.002 (2018), 1.019 (2019) in units of the OGLE baseline flux. A fixed all-season mean is 2% too low for the 2019 event. Fitting it lowers E2's χ² by about 880. With F_base fixed, moving it by ±1σ alone shifts E2's tE from 22 to 33 d, so a fixed value would drive the answer. Fitting F_base is also standard practice (source and blend fluxes are fitted per dataset). |
| C-c | The grid stays 4D in the physical parameters; F_base (and, in the check, f_bl) are solved analytically per cell | [R] | Keeps the brief's 4D grid; the extra linear parameter costs almost nothing. |
| C-d | First level: t0_A ± 3 d, u0 = 0.05–1.5, tE = 5–60 d, f_bl = 0.05–1.3, 15⁴ = 50,625 cells; refinement 21⁴; final resolution levels 41⁴ (2.8 M cells, about 1.5 min each) | [P] P7 | f_bl > 1 allowed (possible in difference imaging). |
| C-e | **Degeneracy-aligned grids** for the intervals and the corner plot (section 3.2) | [R] | Needed because u0, tE and f_bl are 99.5% correlated. |

### 3.2 What went wrong first, and the fix (good material for Methods and for the defence)

The plain nested search (axis-aligned boxes shrinking around the minimum) **failed** on the first try for E2: it ended at tE = 39.5 d, f_bl = 0.16, about 25σ from the true minimum, and claimed tiny errors. Cause: u0, tE and f_bl are almost perfectly correlated (ρ ≈ 0.995), so χ² has a long, narrow, tilted valley. A coarse axis-aligned grid steps over the valley floor, underestimates the widths, shrinks too fast, and then creeps along the valley one level at a time.

Fixes, in order:
1. Shrink by at most 2× per level, and not at all while any axis interval is still open. After this the search converges for both events (E2 all-season run: tE = 27.2 d, f_bl = 0.317, same as least-squares to < 0.1σ).
2. Check: an **exact 3D grid** over (t0, u0, tE) with f_bl (and F_base) solved in closed form must reach the same χ²_min. It does: E2 4D 2442.47 vs 3D 2442.44; E1 1539.52 vs 1539.51.
3. Even when converged, axis-aligned **intervals** came out about 2× too small (E1 tE: ±0.40 d vs ±0.86 d from least-squares), because the profile over the other axes misses the valley floor between grid points. So the intervals now come from grids **aligned with the degeneracy**: at the minimum we take the χ² curvature (numerical Hessian), and (a) for each parameter value we minimise over the other three on a grid aligned with their conditional covariance (61 × 29³ cells per parameter), and (b) for the corner plot we use a 25⁴ grid on the rotated axes. χ² is still evaluated exactly at every cell; the Hessian only orients the grid. After this, the grid intervals agree with least-squares to within 5%.

### 3.3 Results

**E1 (OGLE-2019-BLG-0397), F_base fitted (main):** χ²_min = 1535.1, χ²_ν = 3.42, F_base = 1.0009 ± 0.0010.

| | grid best (profile, rescaled) | marginal median [16–84%] | OGLE | Nσ |
|---|---|---|---|---|
| t0 − 2458600 | 4.124 ± 0.029 | 4.125 [4.092, 4.158] | 4.127 ± 0.016 | 0.1 |
| u0 | 0.844 −0.051 +0.057 | 0.847 [0.809, 0.885] | 0.781 | 1.2 |
| tE [d] | 19.45 −0.85 +0.87 | 19.41 [18.80, 20.09] | 20.538 ± 0.024 | 1.3 |
| f_bl | 1.15 −0.13 +0.16 | 1.16 [1.06, 1.26] | 1.000 (fixed by OGLE) | 1.1 |

u0·tE = 16.45 [16.19, 16.70] d, known to 1.5% while tE alone is known to 4.4%: the data pin down the combination, not u0 and tE separately (the "banana" of branch D-D).

**E1, F_base fixed (comparison):** χ²_min = 1539.5. t0 4.127 ± 0.029, u0 0.798 ± 0.030, tE 20.27 ± 0.47 d, f_bl 1.04 ± 0.07; all within 0.6σ of OGLE.

So for E1 both baseline choices agree with OGLE and with each other within 1σ. f_bl is consistent with 1, which supports OGLE's "no significant blending" (Part A section 9).

**E2 (OGLE-2019-BLG-0888), F_base fitted (main):** χ²_min = 1559.9, χ²_ν = 2.36, F_base = 1.0176 ± 0.0009 (the 2019 baseline).

| | grid best (profile, rescaled) | marginal median [16–84%] | OGLE | Nσ |
|---|---|---|---|---|
| t0 − 2458670 | −1.860 ± 0.036 | −1.861 [−1.902, −1.820] | −1.864 ± 0.024 | 0.1 |
| u0 | 0.655 −0.038 +0.043 | 0.657 [0.623, 0.702] | 0.320 ± 0.008 | 8.1 |
| tE [d] | 15.81 −0.64 +0.62 | 15.73 [15.18, 16.34] | 26.68 ± 0.45 | 14.0 |
| f_bl | 0.91 −0.09 +0.10 | 0.92 [0.84, 1.02] | 0.325 ± 0.011 | 6.2 |

u0·tE = 10.38 [10.17, 10.59] d (2.0%; tE alone 4.0%).

**E2, F_base fixed to the all-season mean (comparison):** χ²_min = 2442.4 (χ²_ν = 3.70). t0 −1.866 ± 0.046, u0 0.314 ± 0.014, tE 27.17 ± 0.83 d, f_bl 0.319 ± 0.019, all within 0.6σ of OGLE. Window sensitivity with F_base fitted: tE = 16.0 (±2 tE), 15.8 (±3), 15.6 (±4) d, so the E2 result is stable.

**What this means.** For E2, the blending we "measure" depends on which baseline we trust. With the all-season baseline we reproduce OGLE exactly (heavily blended, tE ≈ 27 d). With the baseline the 2019 data themselves prefer (Δχ² ≈ 880 better), the source is barely blended and tE ≈ 16 d. The most likely reading: OGLE's EWS fit uses a long multi-season baseline, so it inherits the drift, and the "blending" partly absorbs a 2% baseline offset. This is a real result of "validate, don't reproduce", but it should be stated with care:
- the cause of the drift is unknown (a variable blend star, DIA reference/calibration changes, or a slow trend);
- an independent dataset (KMTNet photometry of E2, deferred in Part A) would settle it, since its baseline is independent.

t0 is identical in every version for both events (it depends only on the peak position).

**Runtimes (Part C, 4 cores, numpy, no parallelism):** nested 4D search 2.4–6.2 min (5–12 M cells); exact 3D check < 30 s; degeneracy-aligned profiles 2–4 min; aligned 25⁴ corner grid 10–16 s. scipy least-squares: < 0.1 s, same answer. So the grid costs about 10⁴× more than a non-linear optimiser in 4D, in exchange for seeing the whole surface (degeneracies, possible second minima) and getting intervals without a Gaussian assumption.

**C5 (Part B vs Part C, E1).** Fixing f_bl = 1 and tE = 23.46 d (Part B) gave χ²_ν = 34.5 and u0 shifted by +0.028 at a falsely small error (±0.002). Freeing tE and f_bl (Part C) gives χ²_ν = 3.42, u0 = 0.84 ± 0.05: the error grows 20× because the u0–tE–f_bl degeneracy opens up. Fixing parameters buys precision only if the fixed values are right.

### 3.4 Sensitivity (least-squares, same model)

| | E1 tE (F_base fitted) | E1 f_bl |
|---|---|---|
| window ±2 tE | 21.04 | 0.96 |
| window ±3 tE (main) | 19.47 | 1.15 |
| window ±4 tE | 19.89 | 1.09 |

The window moves E1's tE by up to 1.6 d (about 2σ). That is the same degeneracy: fewer wing points → f_bl less constrained. Report as a systematic.

---

## 4. Open items

- Part D: which branch(es). With 5 days left, the suggestion was A (lens mass-distance from tE) plus D (u0·tE), and dropping parallax (B5 found no asymmetry) and the merged dataset.
- The paper's reflection section now has a clear story: the peak-only tE (Part A) was biased; the full curve (B, C) recovers OGLE for E1; for E2 the baseline choice decides the blending.

---

## 5. Part D: physical interpretation (started 2026-12-14)

**Nadav's choice (2026-12-14) [D]:** do the lens mass-distance estimate, **and** try annual parallax and report the outcome even if it is a null result (the lack of asymmetry is itself a finding). The aim is to show willingness to go beyond the obvious derivation. Merged multi-survey dataset: not started (time).

Code: `microlens/parallax.py`, `run_partD_parallax.py`, `run_partD_mass.py`. Event coordinates added to the configs, from the OGLE EWS pages: E1 RA 18:02:37.07, Dec −27:52:14.8 (l = 2.81°, b = −2.68°); E2 RA 18:01:27.28, Dec −28:57:57.5 (l = 1.73°, b = −3.00°).

### 5.1 Parallax (branch C)

| ID | Decision | Status | Why / effect |
|---|---|---|---|
| D-p1 | Geocentric parallax model (Gould 2004): τ = (t − t0)/tE + π_E·Δs, β = u0 + π_E×Δs; Earth ephemeris from astropy (built-in ERFA); t0par = rounded Part C t0 | [R] | Standard formalism; geocentric frame keeps t0, u0, tE close to the no-parallax values. Both signs of u0 are fitted (with parallax they are different trajectories). |
| D-p2 | Data: the whole 2019 season (826 / 828 points), F_base fitted | [R] | Parallax needs the longest lever arm; the no-parallax fit is redone on the same points so Δχ² is like-for-like. |
| D-p3 | Map: grid over (π_E,N, π_E,E) ∈ [−1.5, 1.5]², 61 × 61 cells, the other 5 parameters optimised in each cell (both u0 signs) | [R] | Keeps the grid theme of the lab; 15–26 s per event. |
| D-p4 | **C0 test first** (injection-recovery on the real timestamps and errors, noise 1.7–1.85 σ, 40 realisations per case, |π_E| = 0.1–0.5, 6 directions). Detection rule set before the real fit: Δχ²/χ²_ν ≥ 9. | [P] → done | **Honest note:** the first version also required |π_E|/σ ≥ 3, which turned out to be ill-defined because annual parallax from a short event constrains only one component of π_E (the other has σ ≈ 2–70). S/N is now taken along the best-constrained direction and reported separately. |

**C0 results.**
- **E1 can detect parallax, but only in the East-West component.** At |π_E| = 0.2 pointing East, 95% of injections pass Δχ²/χ²_ν ≥ 9 (median 22); at 0.3 and 0.5, 100%. A North-pointing parallax is invisible even at 0.5 (median Δχ²/χ²_ν ≈ 1–3). A typical disk lens has |π_E| ≈ 0.1–0.3, so E1 is at the edge of sensitivity.
- **E2 cannot detect parallax at all** (median Δχ²/χ²_ν ≈ 2 even at |π_E| = 0.5). Physical reason: E2 peaked on 3 July 2019, about two weeks after the bulge was at opposition (~19 June). Near opposition the Sun-Earth line is almost along the line of sight, so the Earth's acceleration *projected on the sky* (which is what causes the parallax distortion) is nearly zero. E1 peaked on 30 April, ~50 days before opposition, where the projected acceleration is about 3× larger, and E1 is also longer (tE ≈ 20 vs 16 d; the effect grows as tE²).

**Real data.**
- **E1:** best parallax fit π_E = (π_E,N, π_E,E) = (0.11, 0.14), Δχ² = 24.3 raw = **8.2 rescaled**, for 2 extra parameters (p ≈ 0.017, about 2.4σ). **Below the pre-set threshold of 9: no detection.** Profiled over the unconstrained π_E,N, π_E,E = 0.15, 68% [0.05, 0.20], 95% [−0.10, 0.30]. So: a mild hint of an East-pointing parallax of the size expected for a disk lens, plus a 95% bound |π_E,E| < 0.3. The parallax fit moves t0 earlier by 0.07 d (1.7 h), in the same direction as the "peak ~6 h early" seen in the Part A cross-survey check, but it explains only part of it.
- **E2:** Δχ² = 5.3 raw = 2.2 rescaled; nothing, as C0 predicted. π_E is unconstrained over the whole grid (95% range ±1.5).
- This agrees with the B5 left-right test (no significant asymmetry) and with the general expectation that parallax is rarely measurable for tE ≲ 30 d.

### 5.2 Lens mass and distance (branch A)

Monte Carlo Galactic model with 3 million simulated events per line of sight, weighted by event rate, then by the likelihood of our tE (Part C posterior samples) and, where it adds information, of our π_E grid. All assumptions (state each in the paper with a citation):

| Ingredient | Choice |
|---|---|
| R0 | 8.2 kpc (GRAVITY Collaboration 2019) |
| Disk | double exponential, ρ0 = 0.05 M☉ pc⁻³, h_R = 2.75 kpc, h_z = 0.27 kpc; flat rotation 240 km/s; dispersions (30, 20) km/s in (l, b) |
| Bulge | Dwek et al. (1995) G2 bar, (x0, y0, z0) = (1.58, 0.62, 0.43) kpc, bar angle 27°, M = 1.6 × 10¹⁰ M☉; no net rotation; dispersions 100 km/s |
| Source | drawn from bulge density × D² along the line of sight; bulge kinematics |
| Sun | (U, V, W) = (11.1, 12.24 + 240, 7.25) km/s (Schönrich et al. 2010) |
| Lens masses | Kroupa (2001) IMF, 0.01–1 M☉, brown dwarfs included; **no stellar remnants** (simplification) |
| Event rate | ∝ ρ(D_L) D_L² θ_E μ_rel, lenses drawn by number |
| Geometry | near the Galactic centre: l-direction ≈ rotation direction, b ≈ z; μ_rel rotated to (N, E) and moved to the geocentric frame at t0par for the π_E likelihood |

Results (median and 68% interval):

| Case | M [M☉] | D_L [kpc] | P(disk lens) |
|---|---|---|---|
| prior only (no data) | 0.22 [0.07, 0.57] | 7.5 [5.9, 8.6] | 0.35 |
| E1, Part A tE = 23.5 d | 0.40 [0.17, 0.71] | 7.2 [5.4, 8.3] | 0.38 |
| E1, Part C tE = 19.4 d | 0.35 [0.15, 0.65] | 7.3 [5.7, 8.4] | 0.35 |
| **E1, Part C tE + π_E** | **0.27 [0.14, 0.51]** | **6.8 [5.0, 8.1]** | 0.54 |
| E2, Part C tE = 15.8 d (F_base fitted) | 0.29 [0.12, 0.58] | 7.2 [5.9, 8.3] | 0.30 |
| **E2, Part C tE + π_E** | **0.26 [0.10, 0.55]** | **7.1 [5.2, 8.2]** | 0.43 |
| E2, all-season baseline tE = 27.2 d (OGLE-like) | 0.44 [0.19, 0.75] | 6.9 [5.0, 8.1] | 0.37 |

What this says:
1. With tE alone, the lens of each event is most likely an M dwarf of ~0.3 M☉ in the bulge or inner disk, 6–8 kpc away. The posterior is broad (a factor ~4 in mass) because one measured timescale mixes mass, distance and velocity.
2. **How our analysis choices propagate to physics (the "twist" in the plan).** E1: the Part A peak-only tE (23.5 d) would give 0.40 M☉; the full-curve tE (19.4 d) gives 0.35 M☉. E2: the baseline choice (Part C) moves the mass from 0.44 to 0.29 M☉, a 35% change, larger than the shift from adding parallax.
3. Even a non-detection of parallax is informative for E1: it excludes large East-pointing π_E, which removes the nearby, low-mass disk lenses and moves the posterior to M ≈ 0.27 M☉, D_L ≈ 6.8 kpc, and makes a disk lens about as likely as a bulge lens (54%). For E2, π_E barely changes anything, as C0 predicted.
4. Caveats for the paper: the model is simplified (no remnants, no bulge rotation, IMF cut at 1 M☉, which slightly truncates the high-mass tail); tE and π_E are treated as independent likelihoods (the parallax fit moves tE by < 1%, so this is a small approximation).

Figures: `partD_C0`, `partD_piE_grid`, `partD_mass_distance`.

### 5.3 Is the blend the lens? (branch B)

The lens cannot be brighter than all the non-source light (the blend). For each simulated lens: I_L = M_I(M) + 5 log10(D_L/10 pc) + A_I(D_L), with M_I(M) from the main-sequence table of Pecaut & Mamajek (2013) (approximate interpolation; < 0.08 M☉ treated as dark), total extinction to the bulge A_I = 1.25 (E1) and 1.14 (E2) from the KMTNet event table, and dust in a 0.10 kpc exponential layer. Likelihood = P(blend flux ≥ lens flux) from the Part C f_bl samples, relative to a dark lens.

**Result: fails its pre-set criterion (exclude ≥ 10% of the branch-A posterior).** It removes 5.3% (E1) and 1.9% (E2). Reason: a 0.3 M☉ M dwarf at 7 kpc behind A_I ≈ 1.2 has I ≈ 24, far fainter than the blend limits (I ≳ 18). Only nearby, massive disk lenses are excluded. → One sentence in the paper. Mass estimates barely move (E1 0.26, E2 0.26 M☉).

### 5.4 KMTNet independent check of E2, and the merged dataset (plan section 4)

**[D] 2026-12-14 (Nadav):** "do everything, drop what doesn't add". KMTNet event matched by coordinates: **KMT-2019-BLG-1167** (= OGLE-2019-BLG-0888, also MOA-2019-BLG-269). Six pySIS I-band datasets (KMTA/C/S × fields 03/43) downloaded from the public event page through Nadav's browser into `data/`.

Method (`run_joint.py`) [R]: common (t0, u0, tE); every dataset has its own source and blend flux, solved in closed form (so the grid is 3D and exact); window ±3 tE; datasets covering one side of the peak only are dropped (none were, with this window); each dataset's errors rescaled to χ²_ν = 1 after a first fit (standard practice; scale factors 1.5–1.9 for OGLE, 1.9–8.3 for KMTNet); same nested grid + Hessian-aligned profiles as Part C. The plan's model-independent alignment was **not** done (time); this is the standard common-model alignment, which the plan listed as its cross-check. f_bl is not compared across surveys (pySIS Δflux is relative to a reference image, so KMTNet's blend term is not a physical blend flux).

| | E1 tE [d] | E1 u0 | E1 t0 − 2458600 | E2 tE [d] | E2 u0 | E2 t0 − 2458670 |
|---|---|---|---|---|---|---|
| OGLE only | 19.43 ± 1.13 | 0.846 ± 0.071 | 4.125 ± 0.031 | 16.41 ± 1.03 | 0.623 ± 0.055 | −1.862 ± 0.035 |
| **KMTNet only** | 19.26 ± 0.40 | 0.852 ± 0.026 | 4.070 ± 0.012 | **15.85 ± 0.57** | 0.648 ± 0.033 | −1.855 ± 0.022 |
| **merged (7 datasets)** | **19.27 ± 0.37** | 0.852 ± 0.024 | 4.077 ± 0.011 | **15.96 ± 0.50** | 0.644 ± 0.029 | −1.856 ± 0.018 |
| OGLE EWS | 20.538 ± 0.024 | 0.781 | 4.127 ± 0.016 | 26.68 ± 0.45 | 0.320 ± 0.008 | −1.864 ± 0.024 |
| KMTNet quick fit (event page) | 21.48 | 0.723 | 4.241 | 17.39 | 0.557 | −1.816 |

What this says:
1. **E2: the independent KMTNet photometry confirms our result**, tE = 15.9 ± 0.6 d and a barely blended source, and is inconsistent with OGLE's catalogue tE = 26.7 d at about 15σ. Together with the season-to-season drift of OGLE's baseline (section 3.1), the most likely explanation is that the EWS fit used a multi-season baseline that is ~2% too faint for 2019, and the fitted "blending" absorbed it. Caveat to state: KMTNet also only has the 2019 season, so it cannot test the drift itself; it tests the same-season-baseline answer with independent cameras and photometry.
2. **E1: the merged dataset is 2.3× tighter in tE than OGLE alone** (± 0.37 vs ± 0.86 d in Part C), which passes the plan's "lands as main story if ≥ 20% tighter" criterion. It sits 3.4σ below OGLE's 20.54 ± 0.02 d (OGLE's formal error is under-estimated, D4 caveat). The merged peak time is 0.05 d (1.2 h) earlier than OGLE's, the same direction as the "early peak" of the Part A cross-survey check and of the E1 parallax hint.
3. Statistical significance against OGLE should be quoted with care: OGLE's EWS errors are formal (often ±0.000) and under-estimated.

### 5.5 Paper-support outputs

- `figures/flowchart.(pdf|png)`, made by `make_flowchart.py` (algorithm flowchart the brief asks for).
- `results/data_table_abridged.tex`, made by `make_data_table.py` (AASTeX `deluxetable*`, six epochs around each peak, "published in its entirety in the repository").
- README: Parts B–D commands, new files, KMTNet E2 data source.

### 5.6 Paper draft and flowchart (2026-12-14, later)

- **Flowchart is now TikZ code** (`figures/flowchart.tex`, a `figure*` with `\label{fig:flowchart}`), replacing the matplotlib image at Nadav's request. Preamble: `\usepackage{tikz,bm}` and `\usetikzlibrary{positioning,arrows.meta,calc}`. Colours: blue = data, orange = fits (A–C), green = checks, violet = Part D; dashed = cross-checks. `make_flowchart.py` is obsolete.
- **Elad's draft (`/mnt/project-files/main.md`) edited**: Methods B, C, merged set, Part D; Results B, C, D; tE-ladder, results and Galactic-model tables; window-sensitivity appendix; data paragraph with the repo URL (github.com/nadavperry-tech/LabC-AGME). Left as red TODOs for Nadav/Elad: Intro "This work", OGLE instrument paragraph, event-selection paragraph, Part A methods/results, Conclusions wording, acknowledgments check, convergence appendix, 9 new bib entries (listed at the end of main.md). Original kept as `paper/main_elad_original.md`.
- [R] Results table compares Part C (F_base fitted) with OGLE for Nσ, matching decision C-b. The corner figure shows E1 only for now (TODO: both events or E2 in an appendix).

## 2026-12-16: marginal-grid box fix (from Elad's review note 5)

**Problem.** Elad noticed the corner plot (marginal) gives a narrower tE than Table 5 (profile): E1 ±0.64 vs ±0.86 d. In the Gaussian limit the two must agree.
**Cause.** The 4D aligned grid for the marginal was sized from the Hessian at the minimum (nsig = 4.5). The χ² valley is flatter than a parabola near its floor, so the Hessian underestimates its length: by a factor 2.2 in σ for E1 (free), 1.35 for E2 (free), ~1.1–1.15 for the fixed-baseline runs. The box covered only ±2.5 profile σ in tE for E1 and cut off the tails.
**Fix.** `run_partC.py` now widens the box by box_scale = (max profile σ / Hessian σ)², so it spans ±4.5 profile σ on every axis, with 35⁴ cells instead of 25⁴. Applied to the saved runs without redoing the nested search or the profiles (both unchanged). Old files kept in `backup/2026-12-16_before_marginal_box_fix/`.
**Result.** E1 marginal tE 19.36 +0.82/−0.77 (profile 19.45 +0.87/−0.85). The remaining ~10% difference is real: beyond ~1σ the valley rises faster than a parabola. E2 free: marginal 15.73 +0.62/−0.60 (profile 15.81 ±0.63). Part D rerun on the new samples: all masses and distances unchanged to 2 digits; E1 blend-light test now removes 2.6% (was 5.3%), still below the 10% bar.
**Paper.** Profile values stay the main numbers. Corner caption says titles are marginal; Results C has one sentence on why marginal < profile; Methods C describes the box.

## 2026-12-17: E2 2019 baseline, offset or wings? (overnight check)

**Question (likely Q&A objection).** Is E2's higher 2019 baseline (+2.2% over 2016–18) just the magnified wings of a longer event? If yes, the same-season F_base absorbs real signal and our short tE would be the biased one (and KMTNet, 2019-only, would share the bias).
**Test.** `scripts/partC/e2_baseline_check.py`: point-lens fits to the whole 2019 season (828 points, ±150 d) with (a) F_base fitted, (b) F_base fixed to the 2016–18 median (0.998).
**Result.** (a) tE 15.76 ± 0.60 d, f_bl 0.92, χ²_red 2.43, binned residuals flat within ±0.4%. (b) tE 27.98 ± 0.83 d, f_bl 0.30 (≈ OGLE), χ²_red 4.28, Δχ² = +1524; residuals +1.4 to +2.0% at |t − t0| > 60 d and −0.6 to −1.0% at 15–30 d: a point-lens wing cannot have that shape. So the 2019 excess is a flat season offset (like 2016 −0.6%, 2017 +0.7%), not part of the event. Cause (season calibration or variable blend) unknown.
**Paper.** Paragraph + figure added to Appendix B (draft), one pointer sentence in Results C.

## 2026-12-19: paper review v6 (figures and wording)

- **Figures redrawn for print size** (`scripts/paper/make_paper_figs.py`, outputs in `figures/paper/`): Fig. 2 as 3×2 (rows t0, u0, tE; columns E1, E2); Fig. 3 as filled 68/95/99.7% regions + Δχ² = 1 projections + 1D profiles; Fig. 5 replaced by a tE/u0 summary of both events over all methods; Fig. 6 replaced by M–D_L contours (tE + πE) + mass posteriors under analysis choices; Figs. 7–8 side by side. Reason (Nadav's review): the old figures were drawn at 10–11 in wide and shrunk to one column, so the text printed at about 3 pt. One font (DejaVu Sans), E1 blue / E2 orange in every new figure.
- **"No OGLE parameter as input" narrowed** to the four-parameter fits: Part A uses OGLE's t0 and u0·tE for the window (D7/D8) and OGLE's f_bl for E2; Part B uses f_bl = 1 because OGLE found no blending.
- **Lens location**: "in the bulge" changed to "bulge or inner disk" (P(disk) = 0.55 E1, 0.43 E2, tE + πE weighting).
- **M-dwarf probability** (same posterior, 0.08–0.6 Msun): 0.86 (E1), 0.77 (E2); P(M < 0.08) = 0.04 / 0.10; P(M > 0.6) = 0.09 / 0.12. Computed with run_partD_mass.simulate (seed 7), not stored in partD_mass.json.
- emcee removed from the software list (never used; parallax is a grid).

## 2026-12-19: paper review v7 (round 2)
- Title chosen: "A 2% Baseline Drift Changes a Microlensing Time Scale by a Factor of 1.7: Independent Fits of Two OGLE-IV Events".
- Selection cuts now listed with reasons (season, 1.5<=Amax<=4, 15<=tE<=100 d, I<18, anomaly cut chi2_red<20 within +-2tE rejected 4 of 82).
- Conclusions: parallax non-detection explained with the injection test (projected Earth acceleration ~0 at opposition; E2 two weeks after, E1 50 d before), the bound used as a measurement (E1 mass 0.35 -> 0.27 Msun).
- Corner plot redrawn as the centrepiece (scripts/paper/make_paper_figs.py fig4 -> partC_corner_centrepiece.pdf): fitted-F_base filled HPD regions, all-season grey contours, OGLE stars, rho per panel.
- Abridged data table: 4 rows per event, E1/E2 labels, one column (scripts/paper/make_data_table.py).
- Flowchart compacted to 4 rows, no text removed. All comments stripped from the LaTeX sources.

## 2026-12-19: paper v8 (round 3)
- Added (Nadav): light-curve figure (Fig 5, `figLC` in make_paper_figs.py), Part D physical-parameters table (Table 6, make_partD_table.py), Appendix B parallax maps (Fig 9, `figPI`), season baselines as Fig 10a.
- Parallax maps show only the colour map plus the E1 95% pi_EE bound: the 68/95% contours of the grid were jagged (optimiser noise between cells) and added nothing to the bound.
- Season baseline levels in Fig 10a: 2016-18 = weighted means of the Part A baseline set (pipeline.season_means); 2019 = F_base fitted in Part C (1.0176). The Methods text now says 1.018 for 2019 (was 1.019, from an earlier estimate); 2016/2017 offsets in Appendix C now quoted from the all-season mean (-0.5%, +0.8%).
- Part D table intervals: quantiles rounded first, then differenced, as in the text.
- Repo: run_all.py added (full run and --paper mode); README lists every script with input and output; final LaTeX in paper/, Markdown drafts in paper/drafts/; make_convergence_fig.py removed (superseded by make_paper_figs fig7); backup/ ignored by git.
