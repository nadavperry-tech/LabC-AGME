"""Reproduce every result, table and figure of the paper, in order.

    python run_all.py            # everything (about 45 min on a laptop)
    python run_all.py --paper    # only redraw the paper figures and tables from saved results

Each step reads the results of the steps before it, so the order matters.
The script stops at the first step that fails.
"""
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
E1 = "configs/E1_OGLE-2019-BLG-0397.json"
E2 = "configs/E2_OGLE-2019-BLG-0888.json"

ANALYSIS = [
    ("Unit tests", ["-m", "pytest", "-q", "tests"]),
    ("Part A: simulations S1-S3", ["scripts/partA/run_sims.py", "s1", "s2", "s3"]),
    ("Part A: E1", ["scripts/partA/run_event.py", E1]),
    ("Part A: E2", ["scripts/partA/run_event.py", E2]),
    ("Part A: E2 with f_bl = 1", ["scripts/partA/run_event.py", E2, "--fbl", "1"]),
    ("Part A: diagnostics", ["scripts/partA/diagnostics_block.py"]),
    ("Part A: summary", ["scripts/partA/make_summary.py"]),
    ("Part A: KMTNet peak check", ["scripts/partA/cross_survey.py"]),
    ("Part B: 2D grid and tE ladder", ["scripts/partB/run_partB.py", "--sims"]),
    ("Part C: 4D grids", ["scripts/partC/run_partC.py"]),
    ("Part C: corner plots", ["scripts/partC/make_partC_figs.py"]),
    ("Part C: E2 whole-season baseline check", ["scripts/partC/e2_baseline_check.py"]),
    ("Part D: parallax", ["scripts/partD/run_partD_parallax.py"]),
    ("Part D: mass and distance", ["scripts/partD/run_partD_mass.py"]),
    ("OGLE + KMTNet fits", ["scripts/joint/run_joint.py"]),
]
PAPER = [
    ("Paper: data table", ["scripts/paper/make_data_table.py"]),
    ("Paper: Part D table", ["scripts/paper/make_partD_table.py"]),
    ("Paper: figures", ["scripts/paper/make_paper_figs.py"]),
]


def main():
    steps = PAPER if "--paper" in sys.argv[1:] else ANALYSIS + PAPER
    t_all = time.perf_counter()
    for i, (name, args) in enumerate(steps, 1):
        print(f"\n[{i}/{len(steps)}] {name}", flush=True)
        t = time.perf_counter()
        r = subprocess.run([sys.executable, *args], cwd=ROOT)
        if r.returncode != 0:
            sys.exit(f"Step failed: {name} (exit code {r.returncode})")
        print(f"    done in {time.perf_counter() - t:.0f} s", flush=True)
    print(f"\nAll {len(steps)} steps done in {(time.perf_counter() - t_all) / 60:.1f} min.")


if __name__ == "__main__":
    main()
