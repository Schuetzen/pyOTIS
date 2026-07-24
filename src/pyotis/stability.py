"""
stability.py — Explicit-scheme stability diagnostics.

Implicit Crank–Nicolson is unconditionally stable, but the explicit FTCS
and upwind solvers are constrained by the Courant (CFL), grid-Peclet and
diffusion-number conditions. This module computes those dimensionless
numbers from a grid/flow description and reports whether a requested time
step is stable, together with the largest stable step.

Per PLAN.md §2.6 the explicit solvers *self-limit* (sub-cycle) rather than
error out. This module provides the up-front diagnostic so a user can see
the constraint and understand any sub-cycling warning that follows.

Nothing here changes a simulation result; it only inspects parameters.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional
import warnings

import numpy as np


@dataclass
class StabilityReport:
    """Dimensionless stability numbers for an explicit transport step.

    All numbers use consistent SI-ish units: velocity in m s⁻¹, dispersion
    in m² s⁻¹, ``dx`` in m, ``dt`` in s.

    Attributes
    ----------
    courant : float
        Maximum Courant number  ``u dt / dx``  over the grid.
    diffusion_number : float
        Maximum diffusion number  ``D dt / dx²``  over the grid.
    grid_peclet : float
        Maximum grid Peclet number  ``u dx / D``  over the grid.
    dt_max_stable : float
        Largest time step (s) satisfying both the Courant (<=1) and the
        diffusion-number (<=1/2) conditions everywhere.
    dt_requested : float
        The time step (s) that was checked.
    stable : bool
        True if ``dt_requested <= dt_max_stable``.
    n_substeps : int
        Number of equal sub-steps an explicit solver would take to advance
        ``dt_requested`` stably (``ceil(dt_requested / dt_max_stable)``).
    """

    courant: float
    diffusion_number: float
    grid_peclet: float
    dt_max_stable: float
    dt_requested: float
    stable: bool
    n_substeps: int

    def summary(self) -> str:
        state = "STABLE" if self.stable else "UNSTABLE (will sub-cycle)"
        return (
            f"Stability: {state}\n"
            f"  Courant number      Cr = {self.courant:.3f}   (limit 1.0)\n"
            f"  Diffusion number    d  = {self.diffusion_number:.3f}   "
            f"(limit 0.5)\n"
            f"  Grid Peclet number  Pe = {self.grid_peclet:.3f}   "
            f"(oscillation-free < 2)\n"
            f"  dt requested = {self.dt_requested:.4g} s;  "
            f"dt_max stable = {self.dt_max_stable:.4g} s;  "
            f"sub-steps = {self.n_substeps}"
        )


def check_explicit_stability(
    dx, dt, area, q, disp, safety: float = 1.0, warn: bool = False
) -> StabilityReport:
    """Compute explicit-scheme stability numbers for a grid.

    Parameters
    ----------
    dx : float or array_like
        Segment length(s) in metres.
    dt : float
        Requested time step in seconds.
    area : float or array_like
        Cross-sectional area(s) in m² (used with ``q`` to get velocity).
    q : float or array_like
        Discharge(s) in m³ s⁻¹.
    disp : float or array_like
        Dispersion coefficient(s) in m² s⁻¹.
    safety : float, optional
        Multiplier (<=1) applied to the theoretical maximum step to add a
        margin. Default 1.0 (no margin).
    warn : bool, optional
        If True, emit a :class:`RuntimeWarning` when ``dt`` exceeds the
        stable step.

    Returns
    -------
    StabilityReport
    """
    dx = np.atleast_1d(np.asarray(dx, dtype=float))
    area = np.atleast_1d(np.asarray(area, dtype=float))
    q = np.atleast_1d(np.asarray(q, dtype=float))
    disp = np.atleast_1d(np.asarray(disp, dtype=float))

    # Broadcast to a common length
    n = max(dx.size, area.size, q.size, disp.size)

    def _b(a):
        return np.full(n, a[0]) if a.size == 1 else a

    dx, area, q, disp = _b(dx), _b(area), _b(q), _b(disp)

    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.where(area > 0, np.abs(q) / area, 0.0)  # velocity m/s
        courant = np.nanmax(u * dt / dx)
        diff_num = np.nanmax(disp * dt / dx**2)
        peclet = np.nanmax(np.where(disp > 0, u * dx / disp, np.inf))

        # Largest stable step: Cr<=1 and d<=1/2 everywhere
        dt_cfl = np.min(np.where(u > 0, dx / u, np.inf))
        dt_diff = np.min(np.where(disp > 0, 0.5 * dx**2 / disp, np.inf))
    dt_max = safety * float(min(dt_cfl, dt_diff))

    stable = dt <= dt_max if np.isfinite(dt_max) else True
    if stable or not np.isfinite(dt_max) or not np.isfinite(dt):
        n_sub = 1
    else:
        n_sub = int(np.ceil(dt / dt_max))

    report = StabilityReport(
        courant=float(courant),
        diffusion_number=float(diff_num),
        grid_peclet=float(peclet),
        dt_max_stable=dt_max,
        dt_requested=float(dt),
        stable=bool(stable),
        n_substeps=int(n_sub),
    )
    if warn and not report.stable:
        warnings.warn(
            f"Requested dt={dt:.4g}s exceeds the stable explicit step "
            f"{dt_max:.4g}s (Cr={courant:.2f}, d={diff_num:.2f}); an "
            f"explicit solver will sub-cycle into {n_sub} steps.",
            RuntimeWarning,
            stacklevel=2,
        )
    return report


def stable_timestep(dx, area, q, disp, safety: float = 1.0) -> float:
    """Return the largest stable explicit time step (s) for a grid."""
    return check_explicit_stability(
        dx, dt=np.inf, area=area, q=q, disp=disp, safety=safety
    ).dt_max_stable
