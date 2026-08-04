"""Refit every Wood Brook sub-reach under the first-order upwind solver.

The deck is not touched. Only the solver name handed to the driver changes,
which is the point: the legacy Fortran executable has one discretisation
compiled into it, so the question this script asks -- does the parameter
estimate depend on the numerical scheme, or only on the measurements? --
cannot be asked of it at all.

The upwind fits run at a fixed 3.75 s transport step rather than at the
15 s logging interval the deck carries. Either works -- the solver
subdivides a step that violates its stability bound c + 2d <= 1, so the
unmodified deck runs under both schemes -- but the number of sub-steps
it chooses depends on the parameters, and a sub-step count that changes
from fit to fit changes the Courant number with it. Holding the step
fixed at a value every fit can take in one piece keeps the comparison
below a test of the discretisation and not of the sub-stepping rule.

First-order upwind differencing of advection carries a numerical
dispersion of u*dx*(1 - Courant)/2, the leading term of its modified
equation. If the calibration is absorbing that term, the dispersion
coefficient it fits should fall below the Crank-Nicolson estimate by
approximately that amount, while the channel area, which is set by the
travel time rather than by the spreading, should not move. Both
predictions are recorded here and tested in the analysis script.
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/tmp/work/case")
sys.path.insert(0, "/tmp/work/repo/src")
import otis_fit as F                                # noqa: E402
from otis_fit import thin, unit_mass, SEG_LENGTH    # noqa: E402
from prep import discharge, pair                    # noqa: E402
from pyotis.driver import run_simulation            # noqa: E402

CASE = Path("/tmp/work/case")
LO = np.log([1e-3, 1e-4, 1e-4, 1e-7])
HI = np.log([5.0, 50.0, 5.0, 1e-2])
DT_UPWIND = 3.75        # s, taken in one piece by every fit (see above)
SAFETY = 0.9            # the margin the solver applies to the stable step


def substeps(u, D, dx, dt):
    """Reproduce the solver's own sub-step count for c + 2d <= 1."""
    rate = abs(u) / dx + 2.0 * D / dx ** 2
    dt_safe = (1.0 / rate if rate > 0 else 1e30) * SAFETY
    return 1 if dt <= dt_safe else int(np.ceil(dt / dt_safe))


def build(length, q, theta, bc_t, bc_c, t_end, tstep):
    area, disp, area2, alpha = np.exp(theta)
    old = F.DT
    F.DT = tstep
    try:
        return F.deck(length, q, area, disp, area2, alpha, bc_t, bc_c, t_end)
    finally:
        F.DT = old


def simulate(name, length, q, theta, bc_t, bc_c, t_end, obs_t, tstep):
    w = build(length, q, theta, bc_t, bc_c, t_end, tstep)
    try:
        r = run_simulation(str(w / "control.inp"), solver=name,
                           output_dir=str(w / "out"))
        t = np.asarray(r["times"], float) * 3600.0
        c = np.asarray(r["conc"][max(r["conc"])], float)
        return np.interp(obs_t, t[:len(c)], c)
    finally:
        shutil.rmtree(w, ignore_errors=True)


def refit(name, rec, tstep):
    up, dn, cfg = pair(rec["reach"], rec["run"])
    q, L = discharge(rec["run"]), cfg["length"]
    bc_t, bc_c = thin(up.t, unit_mass(up.t, up.c))
    bc_t = np.concatenate([[0.0], bc_t, [dn.t[-1] + 600.0]])
    bc_c = np.concatenate([[0.0], bc_c, [0.0]])
    t_end = float(dn.t[-1] + 600.0)
    obs_t, obs_c = dn.t, unit_mass(dn.t, dn.c)

    def residual(theta):
        return simulate(name, L, q, theta, bc_t, bc_c, t_end, obs_t,
                        tstep) - obs_c

    # Start from the converged Crank-Nicolson estimate: the question is
    # whether that point is still the optimum under a different scheme.
    th = np.clip(np.log([rec["A"], rec["D"], rec["As"], rec["alpha"]]),
                 LO + 1e-6, HI - 1e-6)
    sol = least_squares(residual, th, bounds=(LO, HI), method="trf",
                        diff_step=1e-3, xtol=1e-11, ftol=1e-11, max_nfev=150)
    area, disp, area2, alpha = np.exp(sol.x)
    u = q / area
    n_sub = substeps(u, disp, SEG_LENGTH, tstep)
    sub_dt = tstep / n_sub
    courant = u * sub_dt / SEG_LENGTH
    return dict(run=rec["run"], reach=rec["reach"], solver=name, Q=q, length=L,
                tstep=tstep, n_substeps=n_sub, sub_dt=sub_dt,
                A=area, D=disp, As=area2, alpha=alpha,
                velocity=u, As_over_A=area2 / area, courant=courant,
                d_numerical=u * SEG_LENGTH * (1.0 - courant) / 2.0,
                rss=float(sol.fun @ sol.fun), nfev=int(sol.nfev),
                cn={k: rec[k] for k in ("A", "D", "As", "alpha", "As_over_A",
                                        "velocity", "rss")})


def main():
    R = json.loads((CASE / "results_gauged.json").read_text())
    out, t0 = [], time.time()
    for i, rec in enumerate(R, 1):
        try:
            r = refit("upwind", rec, DT_UPWIND)
        except Exception as e:
            print(f"[{i:2d}/{len(R)}] {rec['run']} {rec['reach']:<8s} "
                  f"FAILED {type(e).__name__}: {e}", flush=True)
            continue
        out.append(r)
        print(f"[{i:2d}/{len(R)}] {rec['run']} {rec['reach']:<8s} "
              f"A {rec['A']:.4f}->{r['A']:.4f}  "
              f"D {rec['D']:.4f}->{r['D']:.4f} (pred drop {r['d_numerical']:.4f})  "
              f"As/A {rec['As_over_A']:.3f}->{r['As_over_A']:.3f}  "
              f"({time.time() - t0:.0f}s)", flush=True)
        (CASE / "results_upwind.json").write_text(json.dumps(out, indent=1))
    print("wrote results_upwind.json  total", f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
