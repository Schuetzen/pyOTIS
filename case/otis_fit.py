"""Fit the OTIS transient-storage model to one Wood Brook sub-reach.

Each sub-reach is driven by the breakthrough curve measured at its upstream
end, entered as a time-varying upstream boundary condition, and the four
transport parameters are estimated from the curve measured at its
downstream end.

Because the three conductivity loggers do not share one concentration
calibration -- the integrated signal changes by up to a quarter between
neighbouring stations in a reach the site description says neither gains
nor loses water -- both curves are normalised to unit mass before fitting,
as in the study that published the data. The fitted parameters therefore
depend on the measured discharge and reach length, not on the absolute
calibration of the loggers.
"""
from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/tmp/work/case")
sys.path.insert(0, "/tmp/work/repo/src")
from prep import REACH, discharge, pair          # noqa: E402
from pyotis.otis import run_otis                 # noqa: E402

MAXBOUND = 190          # the deck format holds a limited boundary table
SEG_LENGTH = 1.0        # m
DT = 15.0               # s, the logging interval


def unit_mass(t, c):
    a = np.trapezoid(c, t)
    return c / a if a > 0 else c


def thin(t, c, n=MAXBOUND):
    """Reduce a curve to n points, keeping the peak and the end points."""
    if len(t) <= n:
        return t, c
    keep = {0, len(t) - 1, int(np.argmax(c))}
    keep |= set(np.linspace(0, len(t) - 1, n - len(keep)).astype(int))
    idx = np.array(sorted(keep))
    return t[idx], c[idx]


def deck(length, q, area, disp, area2, alpha, bc_t, bc_c, t_end):
    w = Path(tempfile.mkdtemp(prefix="wb_"))
    (w / "out").mkdir()
    nseg = max(20, int(round(length / SEG_LENGTH)))
    params = [
        "Wood Brook sub-reach", " 2",
        f"{DT / 3600:<13.6g}",           # PSTEP, hours
        f"{DT / 3600:<13.6g}",           # TSTEP, hours
        f"{0.0:<13.6g}",                 # TSTART
        f"{t_end / 3600:<13.6g}",        # TFINAL
        f"{0.0:<13.6g}", f"{0.0:<13.6g}", " 1",
        f"{nseg:<5d}{length:<13.6g}{disp:<13.6g}{area2:<13.6g}{alpha:.6e}",
        "1    0    0",
        "1    0", f"{length - SEG_LENGTH:.2f}",
        f"{len(bc_t)}    3",             # continuous, interpolated boundary
    ]
    params += [f"{tt / 3600:<13.6g}{cc:<15.8g}" for tt, cc in zip(bc_t, bc_c)]
    (w / "params.inp").write_text("\n".join(params) + "\n")
    (w / "q.inp").write_text(
        "\n".join([f"{0.0:<13.6g}", f"{q:<13.6g}",
                   f"{0.0:<13.6g}{0.0:<13.6g}{area:<13.6g}{0.0:<13.6g}"]) + "\n")
    (w / "control.inp").write_text("params.inp\nq.inp\nsolute.out\n")
    return w


def simulate(length, q, theta, bc_t, bc_c, t_end):
    area, disp, area2, alpha = np.exp(theta)
    w = deck(length, q, area, disp, area2, alpha, bc_t, bc_c, t_end)
    try:
        r = run_otis(str(w / "control.inp"), output_dir=str(w / "out"))
        t = np.asarray(r["times"], float) * 3600.0
        c = np.asarray(r["conc"][max(r["conc"])], float)
        return t[:len(c)], c
    finally:
        shutil.rmtree(w, ignore_errors=True)


def fit(reach: str, run: str, verbose: bool = False):
    p = pair(reach, run)
    if p is None:
        return None
    up, dn, cfg = p
    q = discharge(run)
    L = cfg["length"]

    bc_t, bc_c = thin(up.t, unit_mass(up.t, up.c))
    bc_t = np.concatenate([[0.0], bc_t, [dn.t[-1] + 600.0]])
    bc_c = np.concatenate([[0.0], bc_c, [0.0]])
    t_end = float(dn.t[-1] + 600.0)

    obs_t, obs_c = dn.t, unit_mass(dn.t, dn.c)

    def residual(theta):
        t, c = simulate(L, q, theta, bc_t, bc_c, t_end)
        return np.interp(obs_t, t, c) - obs_c

    # start from the advective area implied by the centroid travel time
    u0 = L / (dn.centroid - up.centroid)
    # Physical bounds. A parameter that finishes on its bound is reported as
    # unidentifiable from that breakthrough curve rather than as an estimate:
    # when the storage area collapses to zero the exchange coefficient it
    # multiplies has no effect, and the optimiser is free to send it anywhere.
    lo = np.log([1e-3, 1e-4, 1e-4, 1e-7])
    hi = np.log([5.0, 50.0, 5.0, 1e-2])
    # A single start can settle in a minimum where the storage area has
    # collapsed to zero, which fits worse than a solution with storage even
    # though the zero-storage model is nested inside it. Several starts,
    # spanning the plausible range of storage size and exchange rate, are
    # therefore run and the best kept.
    A0 = q / u0
    starts = [(A0, 0.5, r * A0, a)
              for r in (0.05, 0.2, 0.8) for a in (1e-5, 1e-4, 1e-3)]
    best = None
    for s0 in starts:
        th = np.clip(np.log(s0), lo + 1e-6, hi - 1e-6)
        try:
            cand = least_squares(residual, th, bounds=(lo, hi), method="trf",
                                 diff_step=1e-3, xtol=1e-12, ftol=1e-12,
                                 max_nfev=200, verbose=2 if verbose else 0)
        except Exception:
            continue
        if best is None or cand.cost < best.cost:
            best = cand
    sol = best
    at_bound = [bool(abs(sol.x[i] - lo[i]) < 1e-3 or abs(sol.x[i] - hi[i]) < 1e-3)
                for i in range(4)]
    area, disp, area2, alpha = np.exp(sol.x)

    J, r = sol.jac, sol.fun
    dof = max(len(r) - 4, 1)
    s2 = float(r @ r) / dof
    se = np.sqrt(np.clip(np.diag(s2 * np.linalg.pinv(J.T @ J)), 0, None))
    se = np.clip(se, 0.0, 20.0)          # keep an unbounded interval printable
    p_hat = np.exp(sol.x)
    ci = [(p_hat[i] * np.exp(-1.96 * se[i]), p_hat[i] * np.exp(1.96 * se[i]))
          for i in range(4)]

    t, c = simulate(L, q, sol.x, bc_t, bc_c, t_end)
    sim = np.interp(obs_t, t, c)
    nse = 1 - np.sum((obs_c - sim) ** 2) / np.sum((obs_c - obs_c.mean()) ** 2)

    return dict(run=run, reach=reach, Q=q, length=L,
                A=area, D=disp, As=area2, alpha=alpha,
                at_bound=dict(zip(["A", "D", "As", "alpha"], at_bound)),
                storage_identified=not (at_bound[2] or at_bound[3]),
                ci_A=ci[0], ci_D=ci[1], ci_As=ci[2], ci_alpha=ci[3],
                nse=float(nse), rss=float(r @ r), nfev=int(sol.nfev),
                velocity=q / area, As_over_A=area2 / area,
                obs_t=obs_t.tolist(), obs_c=obs_c.tolist(),
                sim_t=t.tolist(), sim_c=c.tolist(),
                bc_t=bc_t.tolist(), bc_c=bc_c.tolist())


if __name__ == "__main__":
    import json
    r = fit("control", "A", verbose=True)
    print(f"\ncontrol reach, injection A")
    for k in ("A", "D", "As", "alpha"):
        lo, hi = r[f"ci_{k}"]
        print(f"  {k:<6s} {r[k]:12.5g}   95% CI [{lo:.4g}, {hi:.4g}]")
    print(f"  velocity {r['velocity']:.4f} m/s   As/A {r['As_over_A']:.3f}   "
          f"NSE {r['nse']:.4f}   nfev {r['nfev']}")
