"""
ftcs.py — Explicit Forward-Time Centered-Space transport solver.

Used by E-OTIS for reactive transport where the nonlinear QUAL2E
reaction terms are evaluated explicitly. Conditionally stable:
requires CFL_adv < 1 and CFL_disp < 0.5.

This module provides two usage modes:
1. Standalone: setup() + transport_step() with (nx, nt) matrices
   (used by the legacy eotis.py interface)
2. Unified driver: preprocess() + dynamic_step() with OTIS-style
   StateData containers (used by driver.py)
"""

import warnings
import numpy as np
from .base import TransportSolver
from ..parameters import PreprocessedData


class FTCSSolver(TransportSolver):
    """Explicit FTCS transport solver.

    Computes advection-dispersion with centered spatial differences and
    forward Euler time stepping. Storage-zone exchange is also explicit.
    """

    def __init__(self):
        self._c_up = None
        self._c_mid = None
        self._c_dn = None
        self._dt_sec = None
        self._alpha = None
        self._A = None
        self._As = None
        self._u = None
        self._D = None
        self._dx = None

    # ==================================================================
    # Mode 1: Standalone (legacy eotis.py style)
    # ==================================================================

    def setup(self, dx, dt, A, As, D, alpha, Q, L=None):
        """Configure for a uniform-grid reach with direct parameters."""
        self._dx = dx
        self._dt_sec = dt
        self._A = A
        self._As = As
        self._D = D
        self._alpha = alpha
        self._u = Q / A
        self._compute_coefficients()

    def _compute_coefficients(self):
        dx, dt = self._dx, self._dt_sec
        u, D = self._u, self._D
        self._c_up = u * dt / (2 * dx) + D * dt / dx**2
        self._c_mid = 1.0 - 2.0 * D * dt / dx**2
        self._c_dn = -u * dt / (2 * dx) + D * dt / dx**2

    def check_stability(self, grid=None, sim=None):
        cfl_adv = self._u * self._dt_sec / self._dx
        cfl_disp = self._D * self._dt_sec / self._dx**2
        if cfl_adv > 1.0 or cfl_disp > 0.5:
            warnings.warn(
                f"FTCS stability violated: CFL_adv={cfl_adv:.3f} (must be <1), "
                f"CFL_disp={cfl_disp:.3f} (must be <0.5). "
                f"Reduce dt or increase dx."
            )

    def transport_step(self, mc, sz, j):
        """Advance (nx, nt) matrices by one time index. For standalone use.

        Matches the eotis.py loop order exactly:
        1. Downstream BC (zero gradient)
        2. Storage zone update (interior nodes only, uses old mc)
        3. Main channel FTCS (interior nodes, uses old sz)
        """
        alpha, A, As, dt = self._alpha, self._A, self._As, self._dt_sec

        # 1. Downstream boundary
        mc[-1, j + 1] = mc[-2, j]

        # 2. Storage zone (interior only, same formula as eotis.py)
        sz[1:-1, j + 1] = (
            (-alpha * A / As) * (sz[1:-1, j] - mc[1:-1, j]) * dt
            + sz[1:-1, j]
        )

        # 3. Main channel FTCS (uses old-time storage sz[:, j])
        mc[1:-1, j + 1] = (
            self._c_up * mc[:-2, j]
            + self._c_mid * mc[1:-1, j]
            + self._c_dn * mc[2:, j]
            + dt * alpha * (sz[1:-1, j] - mc[1:-1, j])
        )

    # ==================================================================
    # Mode 2: Unified driver interface (OTIS-style containers)
    # ==================================================================

    def preprocess(self, imax, nsolute, grid, chem, sim, flow, pp=None):
        """Extract parameters from GridData and set up FTCS coefficients.

        For FTCS, preprocessing is just reading geometry from the first
        segment (assuming uniform grid) and computing the stencil
        coefficients. No Thomas decomposition is needed.
        """
        from ..solver import settype

        chem_type = settype(sim.idecay, sim.isorb, sim.tstep)

        if chem_type == 'Steady-State':
            if pp is None:
                pp = PreprocessedData()
            pp.timeb = 0.0
            return pp, chem_type

        # Extract uniform-grid parameters from GridData
        self._dx = float(grid.deltax[0])
        self._dt_sec = sim.tstep * 3600.0  # hours -> seconds
        self._A = float(grid.area[0])
        self._As = float(grid.area2[0])
        self._D = float(grid.disp[0])
        self._alpha = float(grid.alpha[0])
        self._u = float(grid.q[0]) / self._A

        self._compute_coefficients()
        self.check_stability()

        if pp is None:
            pp = PreprocessedData()
        pp.timeb = 1.0 / (sim.tstep * 3600.0)
        return pp, chem_type

    def steady_state(self, imax, grid, chem, sim, pp, flow, usconc):
        """Initialize concentrations.

        FTCS does not solve a tridiagonal system for steady state.
        Instead, set uniform initial concentrations from the upstream
        boundary condition (same as E-OTIS does).
        """
        nsolute = sim.nsolute
        conc = np.zeros((imax, nsolute))
        conc2 = np.zeros((imax, nsolute))
        sorb = np.zeros((imax, nsolute))

        # Initialize to upstream boundary concentration
        for j in range(nsolute):
            conc[:, j] = usconc[0, j]
            conc2[:, j] = usconc[0, j]

        return conc, conc2, sorb

    def dynamic_step(self, imax, iprint, grid, sim, chem, pp, state, bc,
                     flow, time, tstep, qstep, chem_type, jbound, tstop,
                     stoptype, qstop, bcstop, echo_f=None):
        """Advance the solution by iprint time steps using FTCS.

        Updates state.conc and state.conc2 in place, matching the
        interface of CrankNicolsonSolver.dynamic_step().
        """
        dt = self._dt_sec
        alpha = self._alpha
        A, As = self._A, self._As

        for _ in range(iprint):
            time += tstep

            for j in range(sim.nsolute):
                old_conc = state.conc[:, j].copy()
                old_conc2 = state.conc2[:, j].copy()

                # Upstream boundary
                state.conc[0, j] = bc.usconc[jbound, j]

                # Downstream boundary: zero gradient
                state.conc[imax - 1, j] = old_conc[imax - 2]

                # Storage zone: explicit exchange (all interior nodes)
                state.conc2[1:imax-1, j] = (
                    old_conc2[1:imax-1]
                    + alpha * (A / As) * (old_conc[1:imax-1] - old_conc2[1:imax-1]) * dt
                )

                # Main channel: FTCS advection-dispersion + storage exchange
                state.conc[1:imax-1, j] = (
                    self._c_up * old_conc[0:imax-2]
                    + self._c_mid * old_conc[1:imax-1]
                    + self._c_dn * old_conc[2:imax]
                    + dt * alpha * (old_conc2[1:imax-1] - old_conc[1:imax-1])
                )

        return time, jbound, tstop, stoptype, qstop, bcstop

    def save_n_level(self, imax, nsolute, pp, grid, flow):
        pass  # FTCS is explicit — no n-level save needed
