"""Re-verify the Section 2.2 interchangeability numbers after the fix to the
upwind stability bound, which changes how often the solver sub-steps."""
import sys, shutil, tempfile
from pathlib import Path
import numpy as np
sys.path.insert(0, "/tmp/work/repo/src")
from pyotis.driver import run_simulation

EX = Path("/tmp/work/repo/examples")
CASES = {"Uvas Creek chloride (app1)": EX / "app1",
         "first-order decay (app3)": EX / "app3"}

for label, src in CASES.items():
    peaks = {}
    for solver in ("cn", "upwind"):
        w = Path(tempfile.mkdtemp(prefix="ic_"))
        shutil.copytree(src, w / "d", dirs_exist_ok=True)
        (w / "d" / "out").mkdir(exist_ok=True)
        try:
            r = run_simulation(str(w / "d" / "control.inp"), solver=solver,
                               output_dir=str(w / "d" / "out"))
            peaks[solver] = np.array([np.max(v) for _, v in
                                      sorted(r["conc"].items())])
        finally:
            shutil.rmtree(w, ignore_errors=True)
    d = 100 * np.abs(peaks["upwind"] - peaks["cn"]) / peaks["cn"]
    print(f"{label}: {len(d)} print locations, "
          f"peak differs by max {d.max():.2f} %, median {np.median(d):.2f} %")
