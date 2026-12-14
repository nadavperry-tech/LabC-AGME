# LabC-AGME: Analysis of Gravitational Microlensing Events

B.Sc. lab (Lab C). We fit two OGLE-IV 2019 microlensing events with χ² methods and compare the results with OGLE's own fits:
E1 = OGLE-2019-BLG-0397 (= KMT-2019-BLG-2433) and E2 = OGLE-2019-BLG-0888 (= KMT-2019-BLG-1167).

| Part | What it does |
|---|---|
| A | parabola fit to the peak, linear least squares, pairs bootstrap |
| B | 2D χ² grid in (t0, u0) for E1, with f_bl = 1 and tE fixed |
| C | 4D χ² grid in (t0, u0, tE, f_bl) for E1 and E2 |
| D | annual parallax and the lens mass and distance |
| joint | OGLE + KMTNet fits (independent check and merged data set) |

## Folder layout

| Path | Content |
|---|---|
| `microlens/` | the library: model, fitting, grids, parallax, data loading |
| `scripts/partA` … `scripts/partD`, `scripts/joint`, `scripts/paper` | one folder of runnable scripts per part |
| `configs/` | one JSON per event (OGLE parameters, window, seed) |
| `data/` | OGLE-IV EWS photometry and KMTNet pySIS photometry |
| `results/<part>/` | numbers: JSON, CSV, grids (`.npz`), LaTeX tables |
| `figures/<part>/` | every figure, as PDF (for the paper) and PNG |
| `paper/` | the paper draft (`main.md`), the TikZ flowchart, the LaTeX tables it uses |
| `docs/` | analysis plans and decision logs: every choice, the reason for it and its effect |
| `tests/` | unit tests |

## Running

Python 3 with `pip install -r requirements.txt`. Every script can be run from any folder; it switches to the repository root itself.

```
python -m pytest -q tests                              # unit tests (8)

# Part A
python scripts/partA/run_sims.py s1 s2 s3              # simulations S1-S3 (~30 s); run before run_event.py
python scripts/partA/run_event.py configs/E1_OGLE-2019-BLG-0397.json
python scripts/partA/run_event.py configs/E2_OGLE-2019-BLG-0888.json
python scripts/partA/run_event.py configs/E2_OGLE-2019-BLG-0888.json --fbl 1   # blending-ignored comparison
python scripts/partA/diagnostics_block.py              # night-block bootstrap, outlier influence
python scripts/partA/make_summary.py                   # Part A table and histogram figure
python scripts/partA/cross_survey.py                   # extra credit: E1 peak vs KMTNet

# Parts B-D (in this order: each reads the results of the one before)
python scripts/partB/run_partB.py --sims               # 2D grid, tE ladder, validation simulations (~5 min)
python scripts/partC/run_partC.py                      # 4D grids, E1 and E2, F_base fitted and fixed (~30 min)
python scripts/partC/make_partC_figs.py                # redraw the corner plots from the saved grids
python scripts/partD/run_partD_parallax.py             # parallax injection test and pi_E grids (~1 min)
python scripts/partD/run_partD_mass.py                 # Galactic-model mass and distance, blend-light limit (~20 s)
python scripts/joint/run_joint.py                      # OGLE + KMTNet joint fits (~7 min)
python scripts/paper/make_data_table.py                # abridged data table for the paper
```

## Data sources
- OGLE-IV Early Warning System: https://ogle.astrouw.edu.pl/ogle4/ews/ews.html
- KMTNet: https://kmtnet.kasi.re.kr/~ulens/event/2019/view.php?event=KMT-2019-BLG-2433 and `...event=KMT-2019-BLG-1167`

## Adding an event
Copy a config, fill in the OGLE parameters from the event page, set `k` (run S2 for it first) and `fbl_mode` (`fixed` or `gauss`), then run `scripts/partA/run_event.py`.
