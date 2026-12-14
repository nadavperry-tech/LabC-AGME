# Parts B, C, D: analysis plan and paper plan

*Drafted 2026-12-06 (v1), for Nadav's approval. Companion to "Part A - analysis plan and decision log" and "Part A - extra credit cross-survey check (E1)". Deadline: **2026-12-19** (13 days). Update this file whenever a decision changes.*

**Status tags:** **[I]** set by the brief, the guide or the TA · **[D]** decided by Nadav · **[P]** proposed, not yet confirmed · **[O]** open question

---

## 0. Principles

1. **Validate, do not reproduce.** The goal is to confirm OGLE with our own analysis, so OGLE's values are checks, never inputs (notebook, Part B and C). [I]
2. **Assumptions are written down as we make them.** Every choice goes in the decision log with its reason and its measured effect. The TA wants each assumption stated with numbers in the paper. [I]
3. **Everything stays an option until it lands.** Part D branches and the merged dataset are all explored, but each has "lands if" criteria **written before we look at the results** (sections 5 and 6). At gate G3 we commit only what landed to the main text. Everything else becomes an appendix item or one sentence. [D, criteria P]

---

## 1. What the TA and the brief require (traceability)

| Requirement | Source | Where it is handled |
|---|---|---|
| Part B: E1 only, f_bl = 1; fit t0 and u0 on a grid (t0 columns, u0 rows); χ² per cell; best cell; uncertainties | notebook | 3.2 |
| Fix tE to **our own** value from the same event, not OGLE's | notebook | 3.2 (ladder, D-P3) |
| Choose grid size, resolution, start value, initial guesses, stopping rule; report runtime | notebook, brief | 3.2 |
| 1σ boundary at χ²_min + 1; heat map with that boundary highlighted; at least one contour | notebook | 3.2 |
| Fix one parameter and scan the other; look for correlation / degeneracy | notebook | 3.2 |
| Corner-style plot in Part B and Part C (python `corner`); work out how to show it in the paper, even across both columns | notebook | 3.2, 3.3, 7 |
| Simulations to test the algorithm, then the real event; compare with OGLE; discuss linear vs non-linear (runtime, resolution) | brief B.2 | 3.2 (B4) |
| Part C: 4D grid (u0, t0, tE, f_bl), both events (f_bl = 1 and f_bl ≠ 1); do not use OGLE's f_bl | notebook, brief B.3 | 3.3 |
| Part D: a physical parameter of the system, woven into the paper, not stuck at the end; include any extra knowledge/data needed; say what it means for the event | TA (notebook) | 5 |
| Unified multi-survey dataset idea (E1 discrepancy line) | notebook | 4 |
| ApJ format throughout, including citations; two columns; Intro / Data / Methods-analysis / Results / Conclusion | notebook | 7 |
| Informative, eye-catching title; abstract that includes results | notebook | 7 |
| State packages, functions and every assumption with numbers; assume the reader knows nothing about our choices | notebook | 7, 8 |
| Data section: source, changes, what was dropped; abridged data table in the paper; full data in git | notebook | 7 |
| One large, readable "hero" figure | notebook | 7 |
| Appendix only for technical or side analyses, not a dump | notebook | 7 |
| Describe OGLE (and every other tool) technically in the system section | notebook | 7 |
| Algorithm flowchart; parameter-space bounds, resolution, stopping rule, runtime | brief | 3, 7 |
| ≥ 10 academic citations in Intro; ≥ 1 per part in Conclusion; no copied text or figures; equal-contribution footnote, PI last; public GitHub with README | guide | 7 |

---

## 2. Timeline to 19 December (proposed)

| Dates | Stage | Output | Gate |
|---|---|---|---|
| Sun 6 - Wed 9 | **S1** shared core + Part B + validation sims; scout data for the merged set; Nadav collects 6 example papers (arXiv + ADS) | Part B figures and table; dataset inventory | |
| Wed 9 - Sat 12 | **S2** Part C (E1, E2); alignment of surveys; Nadav drafts Intro + Data | Part C corner plots; aligned datasets | **G1 (Thu 10):** merged set go / no-go |
| Sat 12 - Tue 15 | **S3** Part D branches (one day each, timeboxed); merged re-runs of B and C | branch results against pre-set criteria | **G2 (Sat 12):** which D branches to pursue. **G3 (Tue 15):** commit to the main text |
| Tue 15 - Thu 17 | **S4** freeze results; Methods, Results, Conclusion; final figures; repo + README | full draft | |
| Thu 17 - Fri 19 | **S5** polish, guide checklist, submit. Presentation prep runs from Tue 15 | submitted paper; slides | |

**Cut order if time runs short:** parallax branch first, then merged-set-as-main-story, then D-B, then the 2.30 joint-contour extras. Parts B, C and D-A are the spine and are never cut.

---

## 3. Analysis plan

### 3.0 Shared core (extends the Part A package; D5 "flexible code" applies)

- **Model** [I]: F(t) = F_base [f_bl A(u) + 1 - f_bl], A(u) = (u² + 2) / (u √(u² + 4)), u² = u0² + ((t - t0)/tE)². Fit in flux (D6).
- **χ²** = Σ ((F_i - F_model,i) / σ_i)². One grid function takes any number of axes (2 for B, 4 for C), evaluates in vectorised chunks, and returns the full χ² array.
- **Data range for full-curve fits** [P]: points within ±3 tE of the peak (about ±70 d), so the wings are included. Sensitivity to ±2 and ±4 tE goes in an appendix.
- **F_base** [P]: fixed to the Part A value (D9, with the R1 baseline systematic). A sensitivity run moves it by ±1σ.
- **Errors** [P]: OGLE σ as reported; the grid χ² is rescaled by χ²_red,min (OGLE errors are under-reported, D11). Both the raw Δχ² = 1 and the rescaled boundary are shown, and the paper says which is the main one.
- **Interval rule (teaching point).** The profile Δχ² = 1 interval gives 1σ for **one** parameter. The **joint** 68% region is Δχ² = 2.30 for 2 parameters and 4.72 for 4 parameters. The notebook's "χ²_min + 1" is the right per-parameter rule; we also draw the joint contour. [P]
- **Likelihood and priors:** L = exp(-Δχ²/2) with flat priors in the grid parameters. Marginalised and profiled intervals are both shown, since they differ for skewed or degenerate surfaces. [P]

### 3.1 Carry-over from Part A (housekeeping; needed for the paper)

- [O] Nadav to confirm rulings R1-R3 and X1-X4.
- [O] What did the TA say about E2's f_bl handling (Q5) and the E1 tE tension (Q6)?
- To do: algorithm flowchart; public GitHub repo with README (guide requires it); the MOA retry belongs in 4.

### 3.2 Part B: 2D grid, E1, f_bl = 1, tE fixed

- **B1 tE ladder** [D strategy, rungs P]. Main run uses our Part A value, tE = 23.46 d. Check runs: (a) bias-corrected 22.77 d (D15); (b) KMT/OGLE combined 22.54 d; (c) OGLE catalogue 20.54 d. Each rung gives χ²_min and the (t0, u0) intervals. The comparison goes in a small table, and the last paper section reflects on what this way of working taught us. Part C (tE free) closes the question.
- **B2 Grid design** [P, final values set with the data]:
  - Start from a coarse wide scan (about 41 × 41) to check for several local minima. Centre on the Part A bootstrap t0 and u0.
  - Refine in nested grids until the minimum moves by less than σ/20 between levels. Final resolution ≤ σ/10 per axis.
  - Record in the paper: axis ranges, resolution per level, cells evaluated, stopping rule, runtime.
- **B3 Outputs:** χ² table (CSV); heat map with the χ²_min + 1 region highlighted and contours at Δχ² = 1, 2.30, 6.18, 11.8; slices (fix one parameter, scan the other) and the correlation coefficient; corner-style figure (2D map plus marginals) via `corner`.
- **B4 Validation (brief B.2):**
  - Synthetic E1-like curves on the **real timestamps and error bars** with known truth; coverage of the Δχ² = 1 interval over about 1000 realisations; bias when the fixed tE is wrong by 5% and 10%. This shows what the fixed tE costs us.
  - Compare the grid minimum with `scipy.optimize.least_squares`.
- **B5 Left-right residual test** (cheap): do residuals before and after the peak differ? This motivates or kills the parallax branch (D-C).
- **B6 Part A consistency:** the parabola t0 and u0 versus the full-curve grid t0 and u0.

### 3.3 Part C: 4D grid, E1 and E2, f_bl free

- **C1 Grid:** axes t0, u0, tE, f_bl. Do **not** use OGLE's f_bl as input or as a prior. The f_bl range is wide (about 0.05 to 1.3) so that f_bl > 1 (possible in difference imaging) is visible [P].
- **C2 Strategy:** nested coarse-to-fine; chunked numpy. Cross-check: F_source and F_blend are linear, so profiling them out analytically gives an exact 3D grid whose minimum must agree with the 4D grid. Report runtimes (the brief asks).
- **C3 Outputs:** 4D corner plot (profiled and marginalised) per event; best values and intervals; Nσ against OGLE per parameter; the combination u0·tE (D-D).
- **C4 Expectations to test, not assume:** E1 has A_max = 1.56, so a long f_bl-u0-tE degeneracy is expected. E2 has a strongly blended star and should be better constrained. If E1's f_bl is poorly constrained, that is itself a result: OGLE's "f_bl = 1.000" means "blending not significant" (Part A section 9).
- **C5 Comparison B vs C** for E1 (the brief asks for the comparison with the 2-parameter fit): what fixing f_bl = 1 and tE cost.

---

## 4. Merged multi-survey dataset (M)

**Idea (Nadav):** put all available data for the same event on one flux scale, then run B and C on it once. **Method (Nadav):** model-independent alignment. Aim for more than 2-3 sources. [D]

- **M0 Scout (S1).** Datasets per event: OGLE-IV; KMTNet (3 sites × 2 fields = up to 6 datasets); MOA (retry; MOA-R band, so possible colour terms); anything else public with overlapping coverage (to check, e.g. LCO ROME/REA). Treat each telescope-field as a dataset. Target ≥ 5 usable datasets for E1.
- **M1 Alignment.** For each dataset i, regress its flux on the OGLE flux using same-night pairs or nightly means, with an errors-in-variables fit (both axes have errors): F_i = a_i F_OGLE + b_i. Then map F_i back to OGLE's scale. The model is not used, so the alignment cannot inherit OGLE's fit.
- **M2 Validation.** (a) Compare a_i and b_i with the standard common-model alignment (cheap, a closed-form linear solve per dataset); they should agree. (b) Leave-one-dataset-out. (c) Per-dataset error rescaling from out-of-peak scatter. (d) Re-apply the Part A prospective quality cuts (X2) **before** looking at tE. (e) The alignment uncertainty is carried through an end-to-end bootstrap, so a_i and b_i errors reach the final intervals.
- **Runtime:** the model is evaluated once per grid cell for all points. The cost scales with the total number of points, not with the number of datasets.
- **G1 (Thu 10) go / no-go:** ≥ 4 datasets aligned with a_i and b_i consistent between methods, and merged-window χ²_red comparable to single datasets.
- **Lands as the main story if** the merged contours in B or C are ≥ 20% tighter in u0 or tE, or it settles the E1 tE / early-peak question. **Otherwise** it is a Methods subsection plus a Discussion paragraph. [P]
- **Known risks:** KMTC03's two-track systematic; KMTA covers one side of the peak only (cut by X2 in Part A, revisit); colour and seeing-dependent blending differences between instruments; correlated fields from one telescope (X3).

---

## 5. Part D: physical interpretation (all branches explored, criteria pre-set)

We keep all four, each timeboxed to about one day, with the rule: **lands = meets its criterion; otherwise it shrinks to an appendix item or one sentence.** [D, criteria P]

| Branch | What | Needs | Lands if | If not |
|---|---|---|---|---|
| **A. Lens mass-distance posterior** | Bayesian estimate from tE, using Part C posterior **samples** (not just a Gaussian). Toy Galactic model: source distance, disk + bulge lens density, velocities, mass function. The twist: since M ∝ tE², show how the E1 tE tension and the f_bl-tE degeneracy move the mass. | line of sight (l, b) from the OGLE pages; stated model assumptions | always (it is the spine); interesting part = quantified propagation | |
| **B. Is the blend the lens?** | Blend flux from Part C's f_bl and the baseline magnitude; a lens cannot be brighter than the blend. Use a mass-luminosity relation to exclude a region of the (D_L, M) plane. | extinction toward the field (to look up); mass-luminosity relation | it excludes ≥ 10% of branch A's posterior mass for at least one event | one paragraph |
| **C. Parallax / asymmetry test on E1** | Add annual parallax (2 parameters, 6D total, so MCMC, e.g. `emcee`). Motivation: the Part A cross-survey check found all datasets put the peak about 6 h early (2.6σ) and a flatter peak. | Earth ephemeris (`astropy`); B5 residual test | **C0 first:** an injection-recovery test shows a disk-lens-size parallax is recoverable at ≥ 3σ. Detection claim only if Δχ² ≥ 9 **and** the same sign in independent surveys (needs M). | an upper limit on the parallax amplitude, fed into branch A. This is still a legitimate result. |
| **D. Effective timescale u0·tE** | Show with the Part C corner plots which combination the data pin down, and propagate to physics | Part C | a clear banana in the E1 corner plot | figure only |

**Honest expectation for C:** for short events (tE ≲ 30 d) parallax is usually not measurable (e.g. OGLE-2017-BLG-1049 with tE ≈ 29 d). So C may end as an upper limit. The C0 test tells us within a day, before we invest more. **G2 (Sat 12)** decides which branches to run. **G3 (Tue 15)** commits.

---

## 6. Gates summary

| Gate | Date | Question | Rule |
|---|---|---|---|
| G1 | Thu 10 | Merged dataset: go / no-go | section 4 |
| G2 | Sat 12 | Which D branches run | C only after B5 and C0 |
| G3 | Tue 15 | What goes in the main text | each branch's "lands if" criterion |

---

## 7. Paper plan

**Format** [D on structure; P on details]: ApJ style (AASTeX; confirm the Overleaf template and version), `twocolumn`, one citation style throughout (natbib, `aasjournal` style), nothing mixed in. The guide's hard rules still apply: equal-contribution footnote, PI last and corresponding, affiliations, ≥ 10 unique academic citations in the Intro (peer-reviewed, textbooks, reviews, theses only), ≥ 1 citation per part in the Conclusion, all figures our own, public GitHub with README, repo URL in Data.

| Section | Content | Notes |
|---|---|---|
| Title / abstract | informative and specific; abstract ends at actual numbers for each part | written last |
| **1 Introduction** | 1.1 context and surveys; **1.2 point-lens model and blending equations** (all equations used later, symbols defined); 1.3 what is open, ending "In this paper we..." [D: theory lives here] | lensing weighted less than our own work (TA: main vs. filler) |
| **2 Data** | OGLE-IV technical description and every other tool; event selection (Part A screening in brief); cleaning and what was dropped; merged-set alignment if go; **abridged data table**; repo URL | the "assumptions ledger" starts here |
| **3 Methods and analysis** | 3.1 statistics (χ², Δχ², bootstrap, grid); 3.2 parabola (A); 3.3 grid B; 3.4 grid C; 3.5 merged; 3.6 physical interpretation (D); **flowchart**; packages, functions, versions, every assumed number | every sentence of the form "we assumed X, because Y, effect Z" |
| **4 Results** | A, B, C, merged, D; every figure and table referenced; numbers with uncertainties | D is woven in here and in 3.6, not appended |
| **5 Conclusions** | interpretation per part with citations; what D means for the event; limits; **a short reflection on validate-not-reproduce** | |
| Appendices | technical only: grid convergence, window/F_base sensitivity, Part A S1-S3, per-dataset alignment table | |

**Open [O]:** the guide wants Results without interpretation; the TA wants a continuous narrative with D woven in. My proposal: derive D in 3.6, give its numbers in Results, interpret in Conclusions. Confirm with the TA if unsure.

**Figures (draft):** F1 flowchart · F2 light curves with all surveys + model + residuals · F3 Part A histograms (2×3) · F4 Part B heat map with contours · F5 **Part C corner plot (hero candidate; full-width `figure*`)** · F6 merged vs single-survey contours · F7 D mass-distance plane · F8 parallax (only if it lands). Tables: abridged data; results vs OGLE with Nσ; tE ladder.

**Narrative arcs, chosen at G3** (not before): (1) *default*: how far an independent analysis confirms OGLE: peak-only → full curve → multi-survey; (2) if the merged set dominates: the alignment method becomes the main contribution; (3) if parallax or asymmetry lands: E1's peak asymmetry. The title follows the arc.

---

## 8. Decision log (new)

| ID | Decision | Status |
|---|---|---|
| P1 | Theory is a subsection of the Introduction; no separate Theory section | **[D]** 2026-12-06 (Nadav) |
| P2 | ApJ/AASTeX, two columns, with the guide's hard rules kept | [D] structure, [P] details |
| P3 | Parts B and C use our own tE; OGLE's tE is a parallel check (ladder); final section reflects on the method | **[D]** 2026-12-06 |
| P4 | Merged dataset via model-independent alignment, more than 2-3 surveys, go/no-go at G1 | **[D]** approach, [P] criteria |
| P5 | All Part D branches explored; criteria set in advance; commit at G3 | **[D]** 2026-12-06, criteria [P] |
| P6 | Full-curve window ±3 tE; F_base fixed (Part A); χ² rescaled by χ²_red | [P] |
| P7 | Grid strategy: coarse wide scan, nested refinement, stop at σ/20; f_bl range 0.05-1.3 | [P] |

## 9. Open questions

- **Q10:** Did the TA answer Q5 (E2's f_bl in Part A) and Q6 (E1 tE tension)? What exactly did the TA say about Part D?
- **Q11:** Confirm R1-R3 and X1-X4.
- **Q12:** When is the presentation, and how long is it?
- **Q13:** Who creates the public GitHub repo, and when?
- **Q14:** Anything else due between 6 and 19 Dec that squeezes the timeline?

## 10. Risks

4D grid runtime (mitigation: nested grids, profiling out linear parameters); MOA unreachable; alignment systematics; parallax null result (mitigation: C0 and the limit framing); scope creep (mitigation: gates and the cut order in section 2).
