# Part A (linear / parabola fit): analysis plan and decision log

*Started 2026-11-30. Last updated 2026-12-06 (v4: Part A executed). Update this file whenever a decision changes. It feeds the Methods, Results and Discussion sections of the paper.*

**Status tags:** **[I]** set by the brief (ml.pdf) or by the instructor (lab notebook) · **[D]** decided by us · **[P]** proposed, not yet confirmed · **[O]** open question · **[R]** ruling made during execution (2026-12-06), Nadav to confirm

---

## 0. What Part A has to deliver

**From the brief (ml.pdf, Part A):**
1. Linear χ² code that fits a parabola to the peak region and works with a variable number of parameters.
2. Synthetic-data simulations: many fake data sets with noise and error bars chosen in advance. Compare the fitted parameters and errors with the true ones. Number of points, SNR and error distribution must be easy to change.
3. Run the fit on a real OGLE event with f_bl = 1 and dense, continuous sampling around the peak. Compare with OGLE's parameters. (OGLE data are in magnitudes.)
4. Discuss the real-data results in light of the simulations.

**From the instructor (lab notebook, meeting 1):**
- Bootstrap: resample with replacement, about 10⁴–10⁵ iterations, then fit a Gaussian to each parameter's distribution.
- **For meeting 2:** 6 histograms, one each for u0, tE (OGLE "tau") and t0, for **two events**, with values and uncertainties. Event 1 has f_bl = 1, event 2 has f_bl ≠ 1. Both events carry into Part B.
- The code must accept any event.
- Compare with OGLE's parameters using an Nσ test or similar.
- Write down the assumption behind every data-processing choice (that is what section 7 is for).
- *Extra credit:* pick events also observed by other surveys (KMTNet, MOA) and compare. Choosing events using OGLE's own model biases a comparison against OGLE.
- The year is our free choice. The instructor advised choosing events with lower A (peak magnification).
  - **Our reading (Nadav, 2026-11-30):** A doesn't need to be very low, just not so high that the peak becomes too narrow and we lose data.

**Status 2026-12-06:** items 1–4 and the meeting-2 histograms are done (section 11). Still open: D19 (KMTNet/MOA cross-check) and the public GitHub repo.

---

## 1. Model and equations (Theory section)

- **Magnitude to flux:** F = 10^(−0.4 (m − m_ref)), with σ_F = 0.4 ln10 · F · σ_m ≈ 0.921 F σ_m (first order, fine for σ_m ≲ 0.05). We use m_ref = OGLE Ibl, so F_base ≈ 1.
- **Blended light curve:** F(t) = F_base [f_bl A(u(t)) + 1 − f_bl]
  - F_base is the total baseline flux (OGLE **Ibl**).
  - f_bl = F_source / F_base (OGLE's definition, "fraction of lensed light to total blend light"). OGLE **I0** is the source's own baseline magnitude.
- **Point lens:** A(u) = (u² + 2) / (u √(u² + 4)), with u² = u0² + ((t − t0)/tE)².
- **Expansion near the peak:** dA/d(u²) = −4 / [u³ (u² + 4)^(3/2)], so
  F(t) ≈ F_peak − 4 F_base f_bl (t − t0)² / [tE² u0³ (u0² + 4)^(3/2)].
- **Fitted model:** F = c0 + c1 τ + c2 τ², with τ = t − t_ref.
- **From coefficients to physical parameters:**
  - t0 = t_ref − c1 / (2 c2)
  - F_peak = c0 − c1² / (4 c2)
  - A0 = 1 + (F_peak / F_base − 1) / f_bl
  - u0² = 2 [A0 / √(A0² − 1) − 1]
  - tE = √( −4 F_base f_bl / [c2 u0³ (u0² + 4)^(3/2)] )
- **Linear χ²:** â = (AᵀWA)⁻¹ AᵀW y, covariance C = (AᵀWA)⁻¹, W = diag(1/σᵢ²). Goodness of fit: χ²/dof with dof = N − 3. (Implemented via QR of the weighted design matrix, which gives the same â and C but is numerically safer.)
- **Errors on derived parameters:** C_p = J C Jᵀ, where J is the Jacobian of (t0, u0, tE) with respect to (c0, c1, c2, F_base, f_bl), with the F_base and f_bl variances on the diagonal.

**Degeneracy (key point for the paper).** A parabola gives 3 numbers: peak time, peak flux and curvature. Even with F_base known, that is 3 equations for 4 unknowns (t0, u0, tE, f_bl), so the parabola alone cannot determine f_bl.
- **Numerical example (2026-11-30, verified by unit test 2026-12-06):** these (f_bl, u0, tE) sets all produce the **exactly identical** parabola:

  | f_bl | u0 | tE |
  |---|---|---|
  | 1.0 | 0.489 | 16.5 d |
  | 0.8 | 0.421 | 18.7 d |
  | 0.5 | 0.300 | 25.0 d |
  | 0.3 | 0.200 | 35.9 d |
  | 0.2 | 0.142 | 49.4 d |

- **The bootstrap does not fix this.** Each resample again gives only 3 coefficients and therefore the same infinite family of solutions. Resampling measures how much an estimate scatters; it cannot add information the model cannot extract.
- **What breaks the degeneracy** is the shape of the wings, so it needs the full light curve. That is Part B.3.
- **Applied to E2 (OGLE-2019-BLG-0888: f_bl = 0.325 ± 0.011, u0 = 0.320, tE = 26.68 d), working from OGLE's own parabola:**
  - Assuming f_bl = 1 gives u0 = 0.672 and tE = 14.47 d. That is roughly a factor of 2 off in both, in the expected direction (u0 too large, tE too short).
  - OGLE's ±0.011 on f_bl alone shifts u0 by ±0.008 and tE by ±0.6 d (about 2%). That is not negligible, which is why D10 propagates it.
  - **Confirmed on the real data (2026-12-06):** the f_bl = 1 run gives u0 = 0.673 ± 0.006 and tE = 15.3 ± 0.7 d (section 11).

**Preliminary check (2026-11-30).** Noiseless Paczyński curves, dense symmetric sampling, parabola fitted over a half-window of k · u0 · tE:
- t0 comes out unbiased.
- u0 bias is ≤ 0.2% for k ≤ 0.5.
- **tE comes out biased high:** +1.3% (k = 0.2), +2.9% (0.3), +7.5% (0.5), +15% (0.75), +25% (1.0). This is nearly independent of u0.
- **What this means:** the window has to be narrow (about ±0.3 u0 tE). High A means small u0 and a narrow window in days, so few points fall inside it. This is the concrete reason to avoid very high-A events.
- **Physical reason for the sign (for the paper):** the 4th-order term of A(u) near the peak is positive, so the true light curve falls off more slowly than the parabola further from the peak. A parabola fitted over a finite window therefore under-estimates the curvature |c2|, and tE ∝ 1/√|c2| comes out high. The wider the window, the larger the effect.

---

## 2. Pipeline (basis for the flowchart the brief requires)

1. **Load** phot.dat (columns: HJD, I mag, σ_I, seeing [pix], sky level) and the event's OGLE parameters from a per-event config file.
2. **Clean:** drop only unusable rows (non-finite values, σ ≤ 0). None were dropped for E1 or E2. Outlier policy is in D12.
3. **Convert** magnitudes to flux, relative to OGLE Ibl.
4. **Baseline:** F_base is the weighted mean flux of points with |t − t0_OGLE| > 10 tE_OGLE (there A − 1 < 0.02%). In practice this is the 2016–2018 seasons. A season-to-season systematic is added (R1). Cross-check against OGLE Ibl.
5. **Window:** keep points with |t − t_ref| < k · u0_OGLE · tE_OGLE (D8; k per event from S2).
6. **Linear fit:** gives c, C and χ²/dof.
7. **Derive** t0, u0, tE and their analytic errors. For event 2, f_bl is handled as in D10.
8. **Bootstrap** steps 4–7 N_B times, histogram each parameter and fit a Gaussian.
9. **Compare with OGLE** (Nσ). Optionally also compare with KMTNet/MOA (D19).
10. **Export** figures (PDF) and tables (LaTeX + CSV).

---

## 3. Simulations (brief, Part A.2)

- **S1: does the fitter work?** Generate synthetic parabolas with known coefficients and Gaussian noise, 10⁴ sets per configuration. Check that:
  - the mean fitted coefficients equal the true ones (no bias);
  - the scatter of the fits equals the analytic σ;
  - the pulls (â − a)/σ follow N(0, 1);
  - χ² follows a χ² distribution with N − 3 degrees of freedom.
  Then vary the number of points, the SNR, the noise distribution (Gaussian vs. heavy-tailed) and the error bars (true noise ≠ reported σ) and watch what breaks.
- **S2: is the parabola approximation good enough?** Generate synthetic Paczyński light curves using the chosen event's OGLE parameters, the **real timestamps** and the **real error bars**. Fit the parabola over half-windows k = 0.1–1.0 × u0 tE. Plot the bias and scatter of t0, u0 and tE against k, and choose k from that plot (D8). Asymmetric real sampling can also bias t0, and S2 will show it.
- **S3: does the bootstrap work?** On synthetic sets, compare the bootstrap σ with the MC σ (the true scatter) and the analytic σ.

Results of all three are in section 11.

---

## 4. Event selection (season 2019, screened 2026-11-30)

### Screening procedure

**1. Parameter cuts** on the OGLE-IV EWS 2019 table (1526 events):

| Cut | Why |
|---|---|
| Tmax between HJD 2458540 and 2458770 | The peak and both wings fall inside the bulge observing season, so there are no seasonal gaps near the peak |
| 1.5 ≤ Amax ≤ 4 | The instructor's advice, as we read it. Below 1.5 the peak is too flat, so the curvature has low SNR. Above about 4, u0 is small and the parabola window gets too short (section 1) |
| 15 ≤ tE ≤ 100 d | Short events give too few points in the window. Very long events risk parallax distortion and a baseline that overlaps the season |
| Ibl ≤ 18.0 | Brighter stars have smaller photometric errors, so the curvature has better SNR |

This left **82 events**: 27 with f_bl = 1.000 and 38 with 0.2 ≤ f_bl ≤ 0.85. (The 0.2–0.85 range means clearly blended, but with enough source light to fit.)

**2. For each event, from its phot.dat:**
- number of points inside ±0.3 u0 tE of the peak, left and right separately. 0.3 is the window that keeps the model bias near 3% (section 1). Both sides need points, or the t0 and curvature estimates become unstable;
- number inside ±0.5 u0 tE;
- number of baseline points;
- χ²/dof of OGLE's own model within ±2 tE, with reported errors used as given. Because OGLE's errors run about 1.2–1.5× too small, values up to about 5 are normal. Values of 20 or more flag anomalies (binary lenses, parallax, variable sources) and lead to rejection. Values of 5–20 mean "check the residuals before using".

**3. Cross-match** against the full KMTNet 2019 event list (3303 events, "Related event" column, coordinates within 2″). This also gives the MOA IDs.

**4. f_bl error** for each candidate, read from its OGLE event page.

### Shortlist

Columns: "Pts ±0.3 u0tE" is points left / right of the peak; "OGLE χ²/dof" is OGLE's model against the data within ±2 tE.

| OGLE-2019-BLG | Role | Field | Amax | tE [d] | u0 | f_bl (OGLE) | Ibl | ±0.3 u0tE [d] | Pts ±0.3 u0tE | Baseline pts | OGLE χ²/dof | Other surveys |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **0397** | **E1 ✔** | BLG511.05 | 1.556 | 20.54 | 0.781 | 1.000 | 15.63 | 4.8 | 27 / 26 | 2512 | 3.9 | KMT-2019-BLG-2433, MOA-2019-BLG-113 |
| 0035 | E1 alt | BLG534.23 | 1.717 | 60.80 | 0.679 | 1.000 | 14.54 | 12.4 | 53 / 43 | 1078 | 9.1 (check) | KMT-2019-BLG-0080 |
| 0166 | E1 alt | BLG654.29 | 2.233 | 20.16 | 0.487 | 1.000 | 17.79 | 2.9 | 9 / 9 | 740 | 2.0 | KMT-2019-BLG-0055 |
| 1122 | E1 alt | BLG504.27 | 2.971 | 18.11 | 0.352 | 1.000 | 16.20 | 1.9 | 11 / 6 | 3076 | 4.3 | KMT-2019-BLG-1720, MOA-2019-BLG-346 |
| **0888** | **E2 ✔** | BLG512.06 | 3.247 | 26.68 | 0.320 | 0.325 ± 0.011 | 16.82 | 2.6 | 14 / 20 | 3042 | 2.8 | KMT-2019-BLG-1167, MOA-2019-BLG-269 |
| 0212 | E2 alt | BLG519.25 | 1.522 | 41.66 | 0.808 | 0.619 ± 0.051 | 15.58 | 10.1 | 19 / 18 | 586 | 3.2 | KMT-2019-BLG-2992, MOA-2019-BLG-070 |
| 0966 | E2 alt | BLG675.07 | 1.907 | 45.82 | 0.591 | 0.326 ± 0.033 | 16.86 | 8.1 | 42 / 48 | 557 | 2.8 | KMT-2019-BLG-2562 |
| 1124 | E2 alt | BLG505.27 | 1.933 | 18.00 | 0.580 | 0.311 ± 0.051 | 17.39 | 3.1 | 22 / 20 | 3069 | 2.1 | KMT-2019-BLG-1769 |

**Rejected after screening:**
- 0252, 0084, 0148, 0011: OGLE-model χ²/dof of 45–102 (anomalous or non-standard).
- 0631: KMTNet's quick fit (tE ≈ 199 d) disagrees strongly with OGLE's (69 d), which suggests a degenerate or non-standard event.
- 1262, 1248: f_bl error of about 35%, too poorly constrained for the f_bl ≠ 1 role.
- Several others: too few points near the peak, or the peak covered on one side only.

### Choice [D] 2026-11-30, confirmed by Nadav 2026-12-06

- **E1 = OGLE-2019-BLG-0397.**
  - Low A (1.56) and bright (I = 15.6).
  - High-cadence field, with 53 points within ±4.8 d, evenly split on both sides of the peak.
  - Plenty of baseline data (2512 points).
  - OGLE-model χ²/dof of 3.9, within the normal range for underestimated errors.
  - Observed by OGLE, KMTNet and MOA.
  - KMTNet's quick fit (tE = 21.5 d, u0 = 0.72, source ≈ total flux) independently agrees with the f_bl ≈ 1 picture.
- **E2 = OGLE-2019-BLG-0888**, chosen over 0212.
  - Strongly blended, with the best-measured blending of any candidate (f_bl = 0.325 ± 0.011, 3%). This matters most for Part B.3, where f_bl is fitted freely: blending is hardest to constrain in low-A events, so a well-measured f_bl gives a meaningful comparison.
  - A = 3.2 is moderate rather than extreme. The high-cadence field (BLG512) still puts 34 points inside the narrow ±2.6 d window.
  - Observed by all three surveys.
  - Strong blending also makes the f_bl = 1 comparison run (D10) clearly visible.
  - 0212 was the alternative (lower A, three surveys) but is only mildly blended (0.62 ± 0.05).

### OGLE parameters used (event pages, read 2026-12-06)

| | Tmax [HJD] | tau [d] | umin | Amax | fbl | Ibl | I0 |
|---|---|---|---|---|---|---|---|
| E1 0397 | 2458604.127 ± 0.016 | 20.538 ± 0.024 | 0.781 ± 0.000 | 1.556 ± 0.001 | 1.000 ± 0.000 | 15.626 | 15.626 |
| E2 0888 | 2458668.136 ± 0.024 | 26.683 ± 0.448 | 0.320 ± 0.008 | 3.247 ± 0.076 | 0.325 ± 0.011 | 16.816 | 18.035 ± 0.036 |

phot.dat: E1 3354 rows, E2 3883 rows, both HJD 2457424.9–2458787.5 (seasons 2016–2019). Saved in the code package (`data/`) and in Nadav's Downloads folder.

---

## 5. Code layout (Python: numpy, scipy, matplotlib)

The plan's 8 modules were merged into 3 plus scripts (same functions, fewer files):

| File | What it does |
|---|---|
| `microlens/core.py` | mag ↔ flux and errors; `linfit` (weighted LSQ for any list of basis functions, any polynomial degree) returning parameters, C, χ² and dof; vectorised parabola fit for the bootstrap; A(u), flux model; coefficients ↔ (t0, u0, tE) with f_bl; analytic errors with numerical Jacobian |
| `microlens/pipeline.py` | reads phot.dat and the per-event JSON config; window, baseline and season split; single fit; bootstrap (logs rejected resamples; draws f_bl and the baseline systematic per iteration); Gaussian summary of histograms; Nσ |
| `microlens/simulate.py` | S1, S2, S3, with configurable N, SNR, noise distribution and error mis-scaling |
| `run_event.py` | one command per event, reproducible from the config; `--fbl 1` for the D10 comparison run |
| `run_sims.py`, `diagnostics_block.py`, `make_summary.py` | simulations, night-block/outlier diagnostics, summary table and 6-histogram figure |
| `tests/test_core.py` | 8 unit tests (all pass), including the degeneracy table of section 1 |

All code goes in a public GitHub repo with a README, as the writing guide requires. **README written; repo not yet created (Nadav).**

---

## 6. Outputs

**For meeting 2 (done 2026-12-06):**
- 6 bootstrap histograms (u0, tE, t0 × 2 events), each with its Gaussian fit and value ± σ: `figures/partA_bootstrap_6hist.pdf` (and one 3-panel figure per event). For E2, these use the main f_bl treatment from D10.
- An OGLE comparison table with Nσ: `results/partA_summary_table.tex` / `.csv`.
- For E2, the f_bl = 1 result as extra table rows (an overlaid histogram is not useful: u0 = 0.67 vs 0.32 do not share an axis range).

**For the paper (Part A):**
- Algorithm flowchart. *(not drawn yet)*
- Light curve with the window, the fit and the residuals: `figures/<event>_lightcurve.pdf` ✔
- S1 validation figure (pulls and χ²): `figures/S1_pulls_chi2.pdf` ✔
- S2 bias-vs-window figure: `figures/S2_bias_vs_window.pdf` ✔
- Bootstrap histograms ✔
- Results table: ours vs. OGLE, with Nσ ✔ (KMTNet/MOA pending D19).
- The E2 blending comparison ✔ (table rows).

---

## 7. Decision log

| ID | Decision | Status | Why / assumption | Alternatives considered | Paper section |
|---|---|---|---|---|---|
| D1 | Part A model: a parabola fitted to the peak region by linear χ² | [I] | Brief, Part A | — | Theory, Methods |
| D2 | Two events, both reused in Part B: **E1 = OGLE-2019-BLG-0397** (f_bl = 1), **E2 = OGLE-2019-BLG-0888** (f_bl = 0.325) | [I] structure, **[D] events** 2026-11-30, confirmed 2026-12-06 | Notebook; screening and reasons in section 4 | Alternates listed in section 4 (0212 was the runner-up for E2) | Data |
| D3 | Uncertainties from a bootstrap with N_B = 20,000 | [I] method, **[D] N_B** 2026-12-06 | The relative error of a σ estimated from N samples is about 1/√(2N), so 0.5% here. A linear fit is cheap (vectorised, a few seconds per event). | 10⁴; 10⁵ | Methods |
| D4 | OGLE comparison: Nσ = \|p − p_OGLE\| / √(σ² + σ_OGLE²). Under 2 means consistent, 2–3 means tension, over 3 means inconsistent | [I] test, [D] thresholds | Notebook. Thresholds are the usual 95% / 99.7% convention for Gaussian errors. **Caveats:** (1) both estimates come from the same photometry, so they are correlated and the quadrature sum makes Nσ look smaller than it is. (2) OGLE's formal errors are often listed as ±0.000 (u0 for E1) or very small (tE ± 0.024 d for E1), so Nσ is driven by our σ. A second column adds the S2 model bias in quadrature (R3). | — | Results, Discussion |
| D5 | Code is general: a per-event config file and a variable number of fit parameters | [I] | Brief and notebook. `linfit` takes any list of basis functions; unit test checks degrees 1, 2, 4. | — | Methods (repo) |
| D6 | Fit in **flux**, not magnitude | **[D]** 2026-11-30 | The peak is parabolic in magnification, the mapping to u0 and tE is clean, and blending enters linearly in flux. The cost: Gaussian errors in magnitude become slightly non-Gaussian in flux (negligible for σ_m ~ 0.01). | Fit the magnitude parabola directly | Methods |
| D7 | Time origin t_ref = OGLE Tmax (τ = t − t_ref) | **[D]** 2026-12-06 | HJD is about 2.46×10⁶, which makes the normal equations ill-conditioned. Centering reduces the c0–c1–c2 correlations; the derived-parameter correlations stay small (E1: corr(t0, tE) = −0.25). | HJD − 2450000 | Methods |
| D8 | Window half-width k · u0_OGLE · tE_OGLE, k per event from S2: **E1 k = 0.30 (±4.81 d, 53 points, 27 left / 26 right); E2 k = 0.40 (±3.42 d, 40 points, 17 / 23)**. The window stays fixed during the bootstrap. | **[D]** 2026-12-06 (criterion = R2) | Bias–variance trade-off from S2 (section 11). Keeping the window fixed means the bootstrap measures the noise only, not window jitter. Real cadence has nightly clusters and gaps, so the point count changes in steps (E1: identical window for k = 0.30–0.53; E2: identical for 0.45–0.60). | Same k for both events; magnification threshold (A > A_cut); iterating the window on our own t0, u0, tE | Methods, Discussion |
| D9 | F_base from our own data at \|t − t0\| > 10 tE (A − 1 < 0.02%), bootstrapped together with the peak; OGLE Ibl used as a cross-check | **[D]** 2026-12-06, extended by R1 | Keeps the analysis independent of OGLE's fit and carries the baseline uncertainty into u0 and tE. In practice uses the 2016–2018 seasons only (2019 is too close to the peak). Result: F_base = 0.99955 (E1) and 0.99781 (E2) of the Ibl flux, i.e. within 0.05% and 0.2% of OGLE. | Take OGLE Ibl as given | Methods |
| D10 | f_bl for E2 in Part A. **Main result** (the meeting-2 histograms and the Nσ comparison): fix f_bl to OGLE's value, drawing f_bl from N(0.325, 0.011) in each bootstrap iteration. **Comparison run:** the same pipeline with f_bl = 1, reported as the bias from ignoring blending. | **[D]** approved by Nadav 2026-12-06 | (1) The parabola cannot determine f_bl (section 1). (2) Only the fixed-f_bl version estimates the physical u0 and tE, so only it can be compared with OGLE meaningfully. With f_bl = 1, u0 ≈ 0.67 vs. OGLE's 0.32 fails Nσ by construction (confirmed: 34σ). (3) Taking an un-fittable parameter from OGLE matches the brief's own practice: Part B.2 allows taking t0 from OGLE. (4) The f_bl = 1 run is what sets up Part B.3. The brief says the model "may need to be adapted to include the blending parameter", so the intended story seems to be "the simple model fails on a blended event, so add f_bl". (5) Propagating σ_f matters: it is the dominant term in σ(u0) for E2 (σ_u0 = 0.009 with it vs ≈ 0.001 from the photometry alone). (6) Cost: one config flag. **Assumption:** OGLE's f_bl is correct. **The TA's intent is not written down anywhere; confirm at meeting 2 (Q5).** | Fixed f_bl with no uncertainty; f_bl = 1 only; ask the TA before running | Methods, Discussion |
| D11 | Error bars: use OGLE's σ as reported and report χ²/dof. Report three errors: bootstrap (main), analytic, analytic × √(χ²/dof). | **[D]** 2026-12-06 | OGLE DIA errors are known to be underestimated (Skowron et al. 2016, typically by ×1.2–1.5). Confirmed here: χ²/dof in the window = 3.56 (E1), 1.74 (E2); baseline scatter / median σ = 1.6–1.8 per season. S3 shows the bootstrap tracks the true scatter even when σ is under-reported, while the analytic error does not. | Skowron et al. field coefficients | Methods, Discussion |
| D12 | Outliers: no clipping. Inspect the residuals (and their correlation with seeing). Log every removal here with its reason. | **[D]** 2026-12-06 | Clipping is a choice that has to be justified. Checked: E1 has 7 points at \|pull\| > 3 and one at 5.2σ (τ = −0.43 d); removing it moves tE from 23.40 to 23.86 d, well inside σ. E2 has none above 2.7σ. Residual–seeing Spearman ρ = +0.22 (p = 0.12) for E1 and −0.16 (p = 0.32) for E2: no significant seeing dependence. **No points removed.** | 5σ single pass | Methods |
| D13 | Bootstrap: resample (t, F, σ) triplets with replacement, separately within the window and within the baseline set, so each set keeps its size. Reject non-physical resamples (c2 ≥ 0 or A0 ≤ 1) and record the rejected fraction. | **[D]** 2026-12-06 | Standard pairs bootstrap. Resampling each set separately keeps the number of peak points fixed. Assumes independent points (no correlated noise). Rejected fraction: 0 for both events. A night-block bootstrap (resampling whole nights; ~5.3–5.7 points per night) was run as a diagnostic: σ_tE grows by 19% for E1 (1.14 → 1.36 d) and 13% for E2; σ_t0 and σ_u0 change little. Mention in Discussion. | Residual bootstrap; block bootstrap (diagnostic only) | Methods, Discussion |
| D14 | Summary of each histogram: a Gaussian fit (μ, σ) as the main result, plus the median and 16–84% interval as a check. If the two disagree noticeably, report the skewness. | [I] Gaussian, **[D]** check | tE ∝ 1/√c2 and t0 = −c1/(2c2) are nonlinear, so their distributions can be skewed. Result: t0 and u0 symmetric (\|skew\| < 0.1); tE right-skewed (skew 0.44 for E1, 0.81 for E2), but Gaussian μ and median agree within 0.07 d. | — | Results |
| D15 | Bias from the parabola model (from S2 at the chosen k, noiseless, real cadence): report it as a separate systematic uncertainty, without correcting for it | **[D]** 2026-12-06 | Keeps the statistical and model errors separate. Values: E1 tE +3.4% (+0.69 d), t0 +0.005 d, u0 +0.03%; E2 tE +4.9% (+1.30 d), t0 −0.022 d, u0 +0.05%. | Correct by the simulated bias factor | Results, Discussion |
| D16 | Analytic error propagation with a numerical Jacobian and the full covariance, checked against MC (S1/S3) and the bootstrap | **[D]** 2026-12-06 | The coefficients are correlated, so the off-diagonal terms matter. Checked in S3: analytic/MC = 0.92–1.03 when errors are correctly reported. | Analytic derivatives | Methods |
| D17 | Tools: Python (numpy, scipy, matplotlib), in a public GitHub repo | [D] tools, repo pending | Writing guide | — | Data/Methods |
| D18 | Season: **OGLE-IV 2019** | **[D]** | The last full season before the COVID gap, with OGLE, KMTNet and MOA all running. KMTNet 2019 data have been public since July 2020. Every shortlisted event has a KMTNet counterpart and several have MOA counterparts. | 2023–2025 seasons | Data |
| D19 | Extra-credit cross-check: run the **same** code on KMTNet (and MOA) photometry of the same events, and compare **t0, u0, tE** across surveys. These are physical, so they should agree. **Do not compare f_bl**: blending depends on the instrument (PSF, seeing, reference image), so each survey has its own f_bl. Use KMTNet's quick-fit table values only as a sanity check, not as a reference. | **E1 done 2026-12-06** (KMTNet; MOA server unreachable), E2 deferred to B.3. Details, rulings X1–X4 and results: project doc "Part A - extra credit cross-survey check (E1)". Headline: KMT tE_eff = 22.4 ± 1.6 d, OGLE − KMT = 0.3 ± 2.1 d (0.15σ). | Independent data give an unbiased test (the notebook's selection-bias argument). In Part A this is cleanest for E1 (KMTNet's quick fit gives source ≈ total flux). For E2, KMTNet's f_bl is unknown in Part A, so its cross-check fits better in Part B.3, where f_bl is fitted per dataset. Particularly useful now that E1 tE is in 2.6σ tension with OGLE. | Compare only with OGLE | Results, Discussion |
| **R1** | **Baseline systematic.** The per-season baseline means differ by much more than their formal errors: E1 1.00136 / 0.99835 / 0.99764 (2016/17/18, each ±0.00015), E2 0.99260 / 1.00549 / 1.00236 (±0.0003). Add the std of the season means (E1 0.0020, E2 0.0067) in quadrature to σ(F_base), and add N(0, σ_sys) to F_base in every bootstrap iteration. | **[R]** 2026-12-06 | D9 assumed a constant baseline; the data say it moves between seasons (DIA reference/calibration changes or low-level variability). Without this, σ(F_base) ≈ 10⁻⁴ would be unrealistically small. Effect on results is small (E1 tE ±0.1 d; E2 u0 ±0.005, tE ±0.4 d) but it is honest. Cost if wrong: errors on u0/tE slightly too large. | Use only the 2018 season (closest to the event); use 2019 post-event tail (contaminated by A − 1 ≈ 0.3% at u ≈ 5) | Methods, Discussion |
| **R2** | **Criterion for k (D8).** For each event: S2 on the real timestamps, noise = reported σ × √(χ²/dof of the window fit) (realistic noise). Take the k with minimum RMSE of tE; if several k are within 5% of the minimum, take the smallest (least model bias). | **[R]** 2026-12-06 | tE is the parameter most sensitive to the window; u0 and t0 are nearly flat in k. E1: RMSE minimum 1.09 d on the plateau k = 0.30–0.53 → 0.30. E2: minimum 1.83 d at k ≥ 0.45; k = 0.40 gives 1.89 d (within 5%) with less bias (4.9% vs 5.5%) → 0.40. Cost if wrong: small; the alternative k shifts tE by less than 1σ. | Minimise bias only (k → small, huge scatter); same k for both events | Methods |
| **R3** | **Second Nσ column** with the D15 model bias added in quadrature: Nσ = \|p − p_OGLE\| / √(σ² + σ_OGLE² + bias²). The main column stays stat-only. | **[R]** 2026-12-06 | D15 says report the bias as a systematic without correcting; the natural use of a systematic in a consistency test is in quadrature. Cost if wrong: only presentation. | Subtract the bias before comparing | Results |
| **R4** | **Data access.** The analysis workspace cannot reach the OGLE server, so phot.dat files were downloaded through a browser into Nadav's Downloads folder and copied to `data/`. | **[R]** 2026-12-06 | Practical. The files are byte-identical to the server copies (127,586 and 147,696 bytes). | — | Data |

---

## 8. Open questions

- ~~**Q2:** How should Part A handle E2's f_bl (D10)?~~ **Resolved 2026-12-06:** Nadav approved D10.
- **Q5:** Ask the TA at meeting 2 what was intended for the f_bl ≠ 1 event in Part A.
- **Q6 (new):** E1 tE = 23.5 ± 1.1 d vs OGLE 20.54 ± 0.02 d (2.6σ stat; 2.2σ with model bias; ≈ 2.1σ with the night-block σ). Worth asking the TA whether this level of tension is expected for a parabola fit. Candidate explanations in section 11. **Update 2026-12-06:** KMTNet confirms our value, not a fluke of OGLE photometry; with forward modelling and night-block errors the tension with OGLE's catalogue tE is 1.1σ (KMT alone) to 1.9σ (all data). All datasets also put the peak ~6 h earlier than OGLE's model (2.6σ): a hint of light-curve asymmetry to test in Part B. See the cross-survey doc.
- **Q7 (new):** Confirm rulings R1–R3 (Nadav).
- ~~**Q8:** D19 needs KMTNet/MOA photometry.~~ **Done for E1 with KMTNet (2026-12-06).** MOA alert server unreachable; E2 deferred to Part B.3.
- **Q9 (new):** Confirm rulings X1–X4 of the cross-survey check (Nadav).

---

## 9. Notes for the paper

- **What OGLE's f_bl = 1.000 means.** The EWS includes blending only when f_bl + 3σ < 1 and f_bl > σ; otherwise it reports 1.000. So "f_bl = 1" means blending was not significant, not that it was measured as exactly 1. State this as an assumption inherited from OGLE.
- **Selection bias** (notebook): our events were chosen using OGLE's fit. The KMTNet/MOA cross-check (D19) is the remedy.
- **Notation:** OGLE tau = tE, Tmax = t0, umin = u0. Narayan & Bartelmann use t0 for the timescale and τ for the optical depth.
- **Flowchart:** the brief requires a schematic of the algorithm.
- **Data section** (the writing guide's "Optical Setup" equivalent): OGLE-IV, the 1.3 m Warsaw Telescope at Las Campanas, I band, DIA photometry, cadence of the chosen fields (about 5–6 points per night near the peak for both events), and the GitHub URL. If D19 is done, also KMTNet (three 1.6 m telescopes: CTIO, SAAO, SSO) and MOA (1.8 m, Mt John).
- **Correlated sampling:** points come in nightly clusters (E1: 53 points in 10 nights; E2: 40 points in 7 nights). The effective number of independent samples of the curvature is closer to the number of nights. This is why the night-block bootstrap gives larger σ_tE.
- **Citation candidates for Intro and Theory** (verify each before citing; at least 10 needed, and no lab handouts):
  - Paczyński 1986 (ApJ 304, 1)
  - Udalski et al. 1994 (AcA 44, 227; the EWS)
  - Udalski 2003 (AcA 53, 291)
  - Udalski, Szymański & Szymański 2015 (AcA 65, 1; OGLE-IV)
  - Skowron et al. 2016 (AcA 66, 1; error bars)
  - Kim et al. 2016 (JKAS 49, 37; KMTNet)
  - Bond et al. 2001 (MOA)
  - Efron 1979 (Ann. Stat. 7, 1; the bootstrap)
  - Press et al., *Numerical Recipes* (§15.4, §15.6)
  - Barlow, *Statistics* (ch. 4, 6)
  - Narayan & Bartelmann, *Lectures on Gravitational Lensing*
  - Maoz, *Astrophysics in a Nutshell*
  - Mao 2012 (RAA 12, 947)
  - Gaudi 2012 (ARA&A 50, 411)

---

## 10. Change log

- **2026-11-30 (v1):**
  - Plan drafted.
  - D6 (flux) decided.
- **2026-11-30 (v2):**
  - Season 2019 screened; shortlist added.
  - Degeneracy example added.
  - D19 (cross-survey check) added.
- **2026-11-30 (v3):**
  - E1 = 0397 and E2 = 0888 decided.
  - Reasons for the screening cuts added.
  - D10 recommendation expanded with the TA-intent reasoning and the 0888 bias numbers.
  - Our reading of the instructor's "lower A" advice recorded.
- **2026-12-06 (v4):**
  - Nadav approved D10 and confirmed E1 = 0397, E2 = 0888.
  - Code written and tested; S1–S3 run; both events and the E2 f_bl = 1 comparison run.
  - D3, D7–D9, D11–D16 moved to [D] with the numbers that justify them.
  - Rulings R1–R4 added (baseline season systematic, k criterion, second Nσ column, data access).
  - Section 11 (results) added; Q2 closed; Q6–Q8 opened.
- **2026-12-06 (v5):**
  - Extra credit (D19) done for E1 with KMTNet; new project doc "Part A - extra credit cross-survey check (E1)". Q6 updated, Q8 closed, Q9 opened.

---

## 11. Results (run of 2026-12-06)

### 11.1 Main table (meeting 2)

Bootstrap (N_B = 20,000, Gaussian-fit μ ± σ). Nσ per D4; "+bias" per R3.

| Event | Param | This work | OGLE | Nσ | Nσ (+bias) |
|---|---|---|---|---|---|
| E1 0397, f_bl = 1 | t0 − 2458000 | 603.963 ± 0.113 | 604.127 ± 0.016 | 1.4 | 1.4 |
| | u0 | 0.7837 ± 0.0028 | 0.7810 ± 0.0000 | 1.0 | 1.0 |
| | tE [d] | 23.46 ± 1.14 | 20.54 ± 0.02 | **2.6** | 2.2 |
| E2 0888, f_bl = 0.325 ± 0.011 | t0 − 2458000 | 668.258 ± 0.104 | 668.136 ± 0.024 | 1.1 | 1.1 |
| | u0 | 0.3206 ± 0.0090 | 0.3200 ± 0.0080 | 0.1 | 0.1 |
| | tE [d] | 28.27 ± 1.53 | 26.68 ± 0.45 | 1.0 | 0.8 |
| E2 0888, f_bl = 1 (comparison) | t0 − 2458000 | 668.257 ± 0.103 | 668.136 ± 0.024 | 1.1 | — |
| | u0 | 0.673 ± 0.006 | 0.320 ± 0.008 | **34.5** | — |
| | tE [d] | 15.31 ± 0.73 | 26.68 ± 0.45 | **13.3** | — |

Fit details:

| | k | half-width | N (left/right) | χ²/dof | F_base (rel. to Ibl) | σ_boot / σ_an / σ_an·√(χ²/ν) for tE |
|---|---|---|---|---|---|---|
| E1 | 0.30 | 4.81 d | 53 (27/26) | 3.56 | 0.99955 ± 0.0020 | 1.14 / 0.58 / 1.09 d |
| E2 | 0.40 | 3.42 d | 40 (17/23) | 1.74 | 0.99781 ± 0.0067 | 1.53 / 1.23 / 1.62 d |

- The bootstrap σ ≈ the χ²-rescaled analytic σ, as S3 predicts for under-reported errors. The unscaled analytic σ is too small by about √(χ²/dof).
- Rejected bootstrap resamples: 0 for both events.
- t0 is the same with either f_bl (it depends only on c1/c2), as expected.

### 11.2 Simulations

**S1 (fitter validation, 10⁴ sets per configuration, base case N = 50, SNR = 10, Gaussian):**
- Bias of every coefficient < 0.03σ; pull std 0.98–1.01 for N = 10–300, SNR = 1–30 and heteroscedastic errors; χ² consistent with χ²(N − 3) (KS p = 0.27–0.85, one p = 0.01 among 9 tests).
- Heavy-tailed noise (Student-t, ν = 3, same rms): pull std still 1.00, but 2.5–3× more >3σ pulls (0.7% vs 0.25%) and the χ² distribution is rejected (KS p ≈ 0).
- Mis-scaled errors: true noise 1.5× reported → pull std 1.50, ⟨χ²/ν⟩ = 2.25; 0.7× → pull std 0.70, ⟨χ²/ν⟩ = 0.49. So χ²/ν diagnoses error scaling directly, and the coefficients stay unbiased.

**S2 (window scan, real cadence; 4000 realisations per k):**

| | k | model bias tE | model bias t0 | model bias u0 | scatter tE (reported σ / realistic σ) | RMSE tE (realistic) |
|---|---|---|---|---|---|---|
| E1 | 0.30 | +3.4% | +0.005 d | +0.03% | 0.42 / 0.80 d | 1.09 d |
| E2 | 0.40 | +4.9% | −0.022 d | +0.05% | 0.97 / 1.29 d | 1.89 d |

- Model bias in tE grows quickly with k: E1 +13% at k = 0.6 and +28% at k = 1.0; E2 +14% at 0.75 and +25% at 1.0 (matches the preliminary check).
- At k = 0.1 the fit breaks: few points, up to 40% of resamples non-physical, and tE scatter of order 100%.
- u0 is nearly insensitive to k (it is set mainly by the peak flux).

**S3 (bootstrap check, 200 synthetic data sets × 1000 resamples, at the chosen k):**

| | noise / reported σ | σ_an / σ_MC (t0, u0, tE) | σ_boot / σ_MC (t0, u0, tE) |
|---|---|---|---|
| E1 | 1.0 | 0.92, 1.03, 0.97 | 0.90, 0.99, 0.95 |
| E1 | 1.5 | 0.61, 0.69, 0.64 | 0.90, 0.99, 0.94 |
| E2 | 1.0 | 0.99, 1.00, 0.94 | 1.11, 0.98, 1.10 |
| E2 | 1.5 | 0.65, 0.66, 0.61 | 1.15, 0.99, 1.15 |

- The bootstrap σ tracks the true scatter within about 10–15% whether or not the errors are correctly reported; the analytic σ is right only when they are. This is the main argument for using the bootstrap σ as the quoted error.

### 11.3 Discussion points (to develop in the paper)

1. **E2 agrees with OGLE** in all three parameters once OGLE's f_bl is used. Ignoring blending gives u0 doubled and tE nearly halved (34σ and 13σ), exactly as the degeneracy analysis predicted. This motivates fitting f_bl in Part B.3.
2. **E1 tE is high by 2.9 d (14%), 2.6σ.** Accounted for: +0.7 d model bias (S2). Remaining ≈ 2.2 d ≈ 2σ. Things checked that do *not* explain it: the baseline (±0.1 d), the single 5σ outlier (removing it raises tE), the window choice (k = 0.30–0.53 select identical points). Candidate explanations: (a) a statistical fluctuation: with only 10 nights the curvature is effectively measured from ~10 independent samples, and the night-block σ is 1.36 d (≈ 2.1σ); (b) OGLE's ±0.024 d is a formal error from a full-curve fit with under-estimated photometric errors, so the true OGLE uncertainty is larger; (c) the near-peak shape is slightly flatter than Paczyński (visible in the light-curve figure), which a full-curve fit averages over but a peak-only fit does not. Note that unmodelled blending (f_bl < 1) would make our tE even larger, so it cannot be the explanation; negative blending (f_bl > 1, possible in DIA) would reduce it. The KMTNet/MOA cross-check (D19) is the cleanest test.
3. **Error bars:** χ²/dof = 3.6 (E1) and 1.7 (E2) confirm under-reported OGLE errors; the bootstrap handles this automatically (S3).
4. **t0** differs from OGLE by 1.1–1.4σ for both events, with small model bias. *Update (cross-survey doc):* for E1 every OGLE and KMTNet dataset puts the parabola peak earlier than the model-predicted one, combined −6 ± 2.3 h (2.6σ), so the E1 t0 offset looks real; see point 2.
6. **Update after the KMTNet cross-check (v5):** for point 2, explanation (a) is now unlikely (independent KMTNet data give the same tE, 0.15σ from OGLE's peak data), and (c), a near-peak shape that differs from the global symmetric fit, is favoured together with the earlier peak. The cleaned-up tension with OGLE's catalogue tE is 1.1σ (KMT alone) to 1.9σ (all data). Full numbers in "Part A - extra credit cross-survey check (E1)".
5. **Skewness:** tE histograms are right-skewed (expected from tE ∝ 1/√|c2|); Gaussian μ and median agree, so the Gaussian summary is adequate.
