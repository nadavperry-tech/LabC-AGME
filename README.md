# LabC-AGME: Analysis of Gravitational Microlensing Events

B.Sc. lab (Lab C), Tel Aviv University. Code and data for the paper
"A 2% Baseline Drift Changes a Microlensing Time Scale by a Factor of 1.7: Independent Fits of Two OGLE-IV Events"
(E. Elimeleh, N. Perry, S. P. Gandelman).

We fit two OGLE-IV 2019 microlensing events with χ² methods and compare the results with OGLE's own fits:
E1 = OGLE-2019-BLG-0397 (= KMT-2019-BLG-2433) and E2 = OGLE-2019-BLG-0888 (= KMT-2019-BLG-1167).

| Part | What it does |
|---|---|
| A | parabola fit to the peak, linear least squares, pairs bootstrap |
| B | 2D χ² grid in (t0, u0) for E1, with f_bl = 1 and tE fixed |
| C | 4D χ² grid in (t0, u0, tE, f_bl) for E1 and E2, baseline flux fitted with the curve |
| D | annual parallax and the lens mass and distance |
| joint | OGLE + KMTNet fits (independent check and merged data set) |

## Reproducing the paper

Python 3 with `pip install -r requirements.txt`, then

```
python run_all.py            # every step in order, about 45 min on a laptop
python run_all.py --paper    # only redraw the paper's figures and tables from the saved results
```

`run_all.py` runs the scripts below in order (each step reads the results of the steps before it) and stops at the
first step that fails. Every script can also be run on its own, from any folder; it switches to the repository root itself.

## Folder layout

| Path | Content |
|---|---|
| `run_all.py` | runs the whole analysis and redraws the paper figures and tables |
| `microlens/` | the library: model, fitting, grids, parallax, data loading |
| `scripts/<part>/` | one folder of runnable scripts per part (listed below) |
| `configs/` | one JSON per event: OGLE EWS parameters, Part A window, seed |
| `data/` | OGLE-IV EWS photometry (`OGLE2019_BLG*_phot.dat`) and KMTNet pySIS photometry (`KMT2019_BLG*_pysis_I_all.txt`) |
| `results/<part>/` | numbers: JSON, CSV, grids (`.npz`), posterior samples (`.npy`), LaTeX tables |
| `figures/<part>/` | every figure, as PDF and PNG; `figures/paper/` holds the versions used in the paper |
| `paper/` | the LaTeX source of the paper (AASTeX v7: `main.tex`, `sections/`, `tables/`, `figures/`, `references.bib`); `paper/drafts/` holds the earlier Markdown drafts |
| `docs/` | analysis plans and decision logs: every choice, the reason for it and its effect |
| `tests/` | unit tests of the model and fitting code (8 tests) |

## Scripts: input and output

| Script | Input | Output |
|---|---|---|
| `scripts/partA/run_sims.py s1 s2 s3` | `configs/`, `data/` (time stamps and errors) | `results/partA/S1_fitter_validation.json`, `S2_window_scan.json`, `S3_bootstrap_validation.json` |
| `scripts/partA/run_event.py <config> [--fbl 1]` | an event config, its photometry, S2 results | `results/partA/<event>.json`, `<event>_bootstrap.npz`, `figures/partA/<event>_*` |
| `scripts/partA/diagnostics_block.py` | Part A results | `results/partA/diagnostics_block_outlier.json` (night-block bootstrap, outlier influence) |
| `scripts/partA/make_summary.py` | Part A results | `results/partA/partA_summary.csv`, `partA_summary_table.tex`, histogram figure |
| `scripts/partA/cross_survey.py` | E1 OGLE and KMTNet photometry | `results/partA/E1_cross_survey.json` (Part A peak analysis on KMTNet) |
| `scripts/partB/run_partB.py --sims` | E1 photometry, Part A results | `results/partB/partB_E1.json`, `partB_E1_grid.npz`, `partB_E1_chi2_table.csv` (tE ladder), validation simulations, `figures/partB/` |
| `scripts/partC/run_partC.py` | photometry, Part A results | `results/partC/partC_<E>_<free/fixed>.json`, `_grid.npz`, `_profiles.npz`, `_samples.npy` (free = baseline fitted, fixed = all-season baseline) |
| `scripts/partC/make_partC_figs.py` | Part C grids | `figures/partC/` corner plots and light curves |
| `scripts/partC/e2_baseline_check.py` | E2 photometry | `results/partC/e2_baseline_check.json` (whole-2019-season fits with the baseline fitted or at the 2016-18 level) |
| `scripts/partD/run_partD_parallax.py` | 2019 photometry, Part C results | `results/partD/partD_parallax.json` (injection test, parallax fits), `partD_piE_grid_<E>.npz`, `figures/partD/` |
| `scripts/partD/run_partD_mass.py` | Part C samples, πE grids | `results/partD/partD_mass.json` (Galactic-model posteriors of mass, distance, θE, μrel, πE), `figures/partD/` |
| `scripts/joint/run_joint.py` | OGLE and KMTNet photometry | `results/joint/joint_<E>.json` (KMTNet-only and merged fits) |
| `scripts/paper/make_data_table.py` | `data/` | `results/paper/data_table_abridged.tex` (Table 1) |
| `scripts/paper/make_partD_table.py` | Part C and Part D results | `results/paper/partD_table.tex` (Table 6) |
| `scripts/paper/make_paper_figs.py` | saved results of all parts | `figures/paper/*.pdf` and `.png` (Figures 2-10; Figure 1 is TikZ, `paper/figures/flowchart.tex`) |

Unit tests: `python -m pytest -q tests`.

## Data sources
- OGLE-IV Early Warning System: https://ogle.astrouw.edu.pl/ogle4/ews/ews.html
- KMTNet: https://kmtnet.kasi.re.kr/~ulens/event/2019/view.php?event=KMT-2019-BLG-2433 and `...event=KMT-2019-BLG-1167`

## Adding an event
Copy a config, fill in the OGLE parameters from the event page, set `k` (run S2 for it first) and `fbl_mode`
(`fixed` or `gauss`), then run `scripts/partA/run_event.py`.
