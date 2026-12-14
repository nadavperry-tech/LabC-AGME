# Part A extra credit: cross-survey check of E1 (OGLE-2019-BLG-0397 = KMT-2019-BLG-2433)

*Run 2026-12-06. Companion to "Part A - analysis plan and decision log" (this is D19 for E1). Code: `cross_survey.py`, `microlens/kmtnet.py`; results `results/E1_cross_survey.json`; figure `figures/E1_cross_survey.pdf`.*

**Why:** E1's parabola tE (23.46 ± 1.14 d) was 2.6σ above OGLE's 20.54 d (Q6). Two questions: is this an OGLE-data fluctuation, and is it a property of the method or of the event? Independent photometry of the same event answers both, and it removes the selection-bias concern from the notebook (events were chosen using OGLE's model).

---

## 1. Data

- **KMTNet** (event page `kmtnet.kasi.re.kr/~ulens/event/2019/view.php?event=KMT-2019-BLG-2433`): pySIS I-band, three 1.6 m telescopes (KMTC = CTIO Chile, KMTS = SAAO South Africa, KMTA = SSO Australia), each in two overlapping fields (BLG03, BLG43) = 6 datasets, 2019 season only (HJD 2458534–2458778), ~2400 points each. KMT's own quick fit: t0 = 8604.241, tE = 21.48 d, u0 = 0.723, Isource 15.77 vs Ibase 15.74.
  - pySIS columns: HJD−2450000, Δflux, σ, mag, σ_mag, FWHM, sky, airmass. **Δflux = reference − image** (brighter is more negative; checked against the mag column), so we use −Δflux.
  - Saved as `data/KMT2019_BLG2433_pysis_I_all.txt` (and in Nadav's Downloads).
- **MOA** (MOA-2019-BLG-113): the MOA alert server did not respond (browser and fetch both failed, 2026-12-06). Not used.

## 2. Method: two observables that blending cannot touch

A parabola gives three numbers: t0, peak excess flux ΔF_peak = F_peak − F_base, curvature c2. Each telescope has its own flux scale, reference image and blending, so u0 and tE cannot be compared directly without aligning the photometry. But

- **t0** does not depend on flux scale or blending;
- **Q ≡ −c2 / ΔF_peak** (fractional curvature of the excess, d⁻²) = 4 / [tE² u0³ (u0²+4)^{3/2} (A0 − 1)]. The source flux F_s cancels, so Q is independent of f_bl, of the DIA reference-flux calibration and of the units. For fixed u0, Q measures tE.

**Forward modelling instead of bias correction.** The noiseless OGLE model is put through the *identical* pipeline (same timestamps, errors, window, baseline rule) for every dataset, giving Q_model and t0_model. Then

  tE_eff = tE_OGLE · √(Q_model / Q_data),  Δt0 = t0_data − t0_model.

The parabola model bias (S2) and any cadence-specific bias cancel by construction, so no separate systematic is needed. tE_eff is "the timescale the data prefer at OGLE's u0".

**Errors:** pairs bootstrap and night-block bootstrap (whole nights resampled with replacement), 5000 each; quoted σ = 68% half-width (robust to the few wild resamples). Block errors are the conservative ones and are used for all combinations.

### Rulings (Nadav to confirm)

| ID | Ruling | Why | Cost if wrong |
|---|---|---|---|
| X1 | Same window rule for all datasets: k = 0.30 (±4.81 d around OGLE Tmax), baseline = same-season points with \|t − t0\| > 5 tE (A − 1 < 0.33%). OGLE re-analysed with its 2019 season only, for a like-for-like comparison. | KMT has only the 2019 season, so the 10 tE baseline of D9 is impossible. Forward modelling cancels the small wing magnification. | None found: OGLE gives tE_eff = 22.67, consistent with the main result minus its S2 bias (23.46 − 0.69 = 22.77). |
| X2 | Dataset quality cuts, fixed before looking at tE: drop points with FWHM ≤ 0 or σ > 3× dataset median (≈ 10% per dataset); drop a dataset if the window covers one side of the peak only (< 25% of points on one side) or window χ²/dof > 20 (the same threshold as the event screening). | Objective, pre-existing thresholds. | KMTA03/43 (only pre-peak points, 5–6 nights; also visibly noisy) and KMTC03 (χ²/dof = 30.7; the peak shows two parallel tracks, a pySIS systematic) are excluded. KMTC03 alone would give tE_eff = 36 d, so including it would mislead. |
| X3 | Fields BLG03 and BLG43 of one telescope are interleaved on the same nights, so they are not independent. Main combination: per-site value = mean of the fields, per-site σ = mean of the field σ's (fully correlated, conservative). The "fields independent" version is shown as the optimistic bound. | Same telescope, nights and weather. | Only affects σ of the combination (1.18 vs 1.61 d). |
| X4 | u0 fixed to OGLE's 0.781 when turning Q into tE_eff. | Q alone cannot separate u0 and tE. d ln tE_eff / d ln u0 = −0.77, so our OGLE u0 (0.7837) would change tE_eff by −0.3%; KMT's quick-fit u0 (0.723) would raise all tE_eff by +6%. | Direction of the conclusion unchanged. |

## 3. Results

| Dataset | N window (left) | nights | χ²/dof | tE_eff [d] | σ pairs / block | Δt0 [h] (block σ) |
|---|---|---|---|---|---|---|
| OGLE (2019 only) | 53 (27) | 10 | 3.6 | **22.67** | 1.15 / 1.36 | −4.0 ± 3.3 |
| KMTC43 | 83 (32) | 10 | 3.2 | 25.04 | 1.46 / 3.73 | −13.0 ± 5.8 |
| KMTS03 | 113 (53) | 10 | 3.4 | 21.22 | 1.03 / 1.61 | −3.6 ± 3.6 |
| KMTS43 | 113 (54) | 10 | 3.8 | 22.26 | 1.31 / 1.97 | −7.6 ± 4.0 |
| KMTC03 | 128 (56) | 10 | 30.7 | (36.0) | excluded (X2) | |
| KMTA03 / A43 | 72 / 70 (all left) | 6 / 5 | — | — | excluded (X2) | |

**Combinations (block errors):**

| | tE_eff [d] | χ²/dof (p) | Nσ vs OGLE model 20.54 | Nσ vs our Part A 23.46 ± 1.14 |
|---|---|---|---|---|
| KMT, sites (main) | 22.36 ± 1.61 | 0.64/1 (0.43) | 1.1 | 0.6 |
| KMT, fields independent | 21.98 ± 1.18 | 0.92/2 (0.63) | 1.2 | 0.9 |
| KMT sites + OGLE | 22.54 ± 1.04 | 0.66/2 (0.72) | 1.9 | 0.6 |
| OGLE − KMT | +0.32 ± 2.11 | | **0.15σ** | |

**Peak time:** every dataset puts the parabola peak *earlier* than the model-predicted one. Weighted mean Δt0 = −0.25 ± 0.10 d (−6 h), χ² = 1.8/2; 2.6σ from zero (2.4σ from KMT alone, which is independent of OGLE photometry).

**Window robustness (tE_eff vs k):** KMTS03 and KMTS43 stay within 21.0–22.6 d for k = 0.25–0.5 (KMTS03 23.9 at k = 0.2); OGLE 22.3–22.7 for k ≥ 0.25. KMTC43 is unstable for k ≤ 0.25 (too few right-side points) and settles at 22–23 d for k ≥ 0.4.

## 4. What this means (for the TA meeting and the Discussion)

1. **The OGLE result is not a fluke of OGLE's photometry.** KMTNet, with different telescopes, sites, detectors and reduction, gives the same answer: OGLE − KMT = 0.3 ± 2.1 d (0.15σ), and all datasets are mutually consistent (χ² p = 0.4–0.7).
2. **The tension with OGLE's catalogue tE is ~1–2σ, not 2.6σ, once handled properly.** KMT alone: 1.1σ; everything: 1.9σ. The earlier 2.6σ used only OGLE's statistical error and a separate bias term; forward modelling plus block errors is the cleaner test.
3. **The independent-data Nσ is the honest one.** OGLE-data vs OGLE-model Nσ is optimistic because both come from the same photometry (D4 caveat 1); KMT vs OGLE-model has no shared noise.
4. **A coherent pattern:** every peak-region estimate prefers a slightly flatter peak (tE_eff ≈ 22.5 d vs 20.5) and an earlier peak (−6 h) than OGLE's global symmetric point-lens fit. A symmetric model fitted to the whole curve compromises between peak and wings; a small asymmetry (e.g. annual microlens parallax, or a slight non-point-lens effect) would produce exactly this kind of local disagreement. This is a hypothesis to test in Part B (full-curve fit, residuals left vs right of the peak); it is not established here.
5. **Statistics worth naming at the meeting:**
   - *blending-invariant observable* (Q) instead of fighting the f_bl degeneracy;
   - *forward modelling* (simulation-based comparison) instead of an additive bias correction;
   - *night-block bootstrap*: OGLE and KMT both take ~5–10 points per night, so the effective sample size for the curvature is the number of nights (~10), and the block σ is 20–150% larger than the pairs σ (largest for KMTC43);
   - *prospective quality cuts* (X2) applied before looking at tE, to avoid choosing datasets by their answer;
   - *consistency χ² / Birge ratio* across telescopes (≈ 0.6–0.8: no hidden excess scatter between surveys);
   - *correlated datasets* (two fields per telescope) combined conservatively.

## 5. Not done / next

- MOA data (server unreachable).
- E2 cross-check: deferred to Part B.3 as planned (KMT's f_bl for E2 is unknown; Q and t0 could already be compared, if wanted).
- Seeing/airmass decorrelation that might rescue KMTC03.
