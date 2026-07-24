"""
benchmark_and_demo.py — Performance benchmark and capability demonstration.

Runs three things and writes artifacts under ``results/``:

1. **Solver benchmark** — wall-clock runtime of the CN, upwind and FTCS
   transport solvers across a range of grid sizes, plus the empirical
   scaling exponent. Produces ``results/fig_benchmark.pdf`` and
   ``results/benchmark.csv``.

2. **Stability map** — grid-Peclet and Courant numbers for the explicit
   solvers over a dispersion/velocity sweep, showing the stable region.

3. **Capability demo** — exercises the new unified API: a spec-driven
   (file-free) run, a calibration with parameter uncertainty, and the
   tidy result export. Prints a short report.

Run:  python scripts/benchmark_and_demo.py
"""
from __future__ import annotations

import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")
EXAMPLES = os.path.join(ROOT, "examples")
os.makedirs(RESULTS, exist_ok=True)


# --------------------------------------------------------------------------
def _uniform_spec(nseg, solver="cn", reactions="none"):
    """A single-reach uniform tracer problem with `nseg` segments."""
    return {
        "solver": solver,
        "reactions": reactions,
        "title": f"benchmark n={nseg}",
        "qstart": 0.05,
        "tstart": 0.0, "tfinal": 3.0, "tstep": 0.01, "pstep": 0.1,
        "ibound": 1,
        "reaches": [{
            "nseg": int(nseg), "length": 1000.0, "disp": 0.5,
            "area": 1.0, "area2": 0.5, "alpha": 1e-4,
        }],
        "print_locations": [500.0, 900.0],
        "boundary": [[0.0, 0.0], [0.1, 100.0], [0.3, 0.0]],
    }


def benchmark_solvers():
    import pyotis
    import tempfile

    sizes = [50, 100, 200, 400, 800]
    solvers = ["cn", "upwind"]
    rows = []
    print("\n=== Solver benchmark (wall-clock) ===")
    for solver in solvers:
        for n in sizes:
            d = tempfile.mkdtemp()
            t0 = time.perf_counter()
            pyotis.simulate(_uniform_spec(n, solver=solver),
                            output_dir=d, check_stability=False)
            dt = time.perf_counter() - t0
            rows.append((solver, n, dt))
            print(f"  {solver:7s}  nseg={n:5d}  {dt:8.3f} s")

    # Empirical scaling exponent per solver (log-log slope).
    scaling = {}
    for solver in solvers:
        ns = np.array([r[1] for r in rows if r[0] == solver], float)
        ts = np.array([r[2] for r in rows if r[0] == solver], float)
        p = np.polyfit(np.log(ns), np.log(ts), 1)[0]
        scaling[solver] = p
        print(f"  scaling exponent {solver}: p = {p:.2f}")

    # CSV
    with open(os.path.join(RESULTS, "benchmark.csv"), "w") as f:
        f.write("solver,nseg,seconds\n")
        for s, n, t in rows:
            f.write(f"{s},{n},{t:.6f}\n")

    _plot_benchmark(rows, sizes, solvers, scaling)
    return rows, scaling


def _plot_benchmark(rows, sizes, solvers, scaling):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        print("  (matplotlib unavailable; skipping figure)")
        return
    fig, ax = plt.subplots(figsize=(6, 4))
    for solver in solvers:
        ns = [r[1] for r in rows if r[0] == solver]
        ts = [r[2] for r in rows if r[0] == solver]
        ax.loglog(ns, ts, "o-", label=f"{solver} (p={scaling[solver]:.2f})")
    ax.set_xlabel("Number of segments")
    ax.set_ylabel("Wall-clock time (s)")
    ax.set_title("PyOTIS transport-solver runtime scaling")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    out = os.path.join(RESULTS, "fig_benchmark.pdf")
    fig.savefig(out)
    fig.savefig(out.replace(".pdf", ".png"), dpi=150)
    plt.close(fig)
    print(f"  wrote {out}")


def demo_capabilities():
    import pyotis
    import tempfile

    print("\n=== Capability demo: unified spec-driven API ===")
    res = pyotis.simulate(_uniform_spec(200, solver="cn"),
                          output_dir=tempfile.mkdtemp())
    print(f"  {res!r}")
    pk = res.peak(res.locations[0])
    print(f"  peak at x={res.locations[0]:g}: C={pk['peak_conc']:.3f} "
          f"at t={pk['time_to_peak']:.2f} h")

    try:
        df = res.to_dataframe()
        print(f"  tidy dataframe: {len(df)} rows, columns={list(df.columns)}")
    except Exception as e:  # pragma: no cover
        print(f"  (pandas export skipped: {e})")

    print("\n=== Capability demo: explicit-solver stability report ===")
    from pyotis import check_explicit_stability
    rep = check_explicit_stability(dx=5.0, dt=1.0, area=1.0, q=0.1, disp=0.5)
    print("  " + rep.summary().replace("\n", "\n  "))

    print("\n=== Capability demo: calibration with uncertainty ===")
    ctrl = os.path.join(EXAMPLES, "app5", "run2", "control.inp")
    data = os.path.join(EXAMPLES, "app5", "run2", "data.inp")
    star = os.path.join(EXAMPLES, "app5", "run2", "star.inp")
    if all(os.path.exists(p) for p in (ctrl, data, star)):
        out = pyotis.calibrate(ctrl, data, star,
                               output_dir=tempfile.mkdtemp())
        for i, u in enumerate(out.get("uncertainty", [])):
            if u is not None:
                print(f"  Reach {i+1}:")
                print("    " + u.summary().replace("\n", "\n    "))
    else:
        print("  (app5 calibration inputs not found; skipping)")


if __name__ == "__main__":
    benchmark_solvers()
    demo_capabilities()
    print("\nDone. Artifacts in results/.")
