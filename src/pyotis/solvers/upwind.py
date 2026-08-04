"""
upwind.py — Explicit upwind transport solver.

Uses first-order upwind differencing for advection and centered
differencing for dispersion. Forward Euler in time. This combination
avoids the spurious oscillations of FTCS for advection-dominated
transport, at the cost of added numerical diffusion.

Conditionally stable: the combined explicit operator requires
CFL_adv + 2*CFL_disp <= 1, which is stricter than either limit alone.
Includes automatic sub-stepping when the user-specified time step
exceeds the CFL limit.
"""

import warnings
import numpy as np
from .base import TransportSolver
from ..parameters import PreprocessedData


class UpwindSolver(TransportSolver):
    """Explicit upwind advection + centered dispersion solver.

    Advection: first-order upwind (backward difference for u > 0)
        dC/dx ≈ (C_i - C_{i-1}) / dx

    Dispersion: second-order centered
        d²C/dx² ≈ (C_{i+1} - 2C_i + C_{i-1}) / dx²

    Storage exchange: forward Euler
    """

    def __init__(self, auto_substep=True):
        """
        Parameters
        ----------
        auto_substep : bool
            If True, automatically subdivide time steps that violate
            CFL stability. If False, issue a warning but proceed.
        """
        self._auto_substep = auto_substep
        self._dx = None
        self._dt_sec = None
        self._A = None
        self._As = None
        self._D = None
        self._alpha = None
        self._u = None
        self._n_substeps = 1

    def setup(self, dx, dt, A, As, D, alpha, Q, L=None):
        """Configure for a uniform-grid reach."""
        self._dx = dx
        self._dt_sec = dt
        self._A = A
        self._As = As
        self._D = D
        self._alpha = alpha
        self._u = Q / A
        self._compute_substeps()

    def _compute_substeps(self):
        """Determine number of sub-steps needed for CFL stability.

        The Courant limit c = u dt / dx <= 1 and the diffusion limit
        d = D dt / dx^2 <= 1/2 are each necessary but neither is
        sufficient: the explicit update combines both operators, and the
        coefficient of C_i^n stays non-negative -- the condition for the
        scheme to remain monotone -- only while

            c + 2 d <= 1,    i.e.   dt <= dx / (u + 2 D / dx).

        Testing the two limits separately admits, for example,
        c = 0.66 with d = 0.45, which passes both and diverges. The
        combined bound is used here and reduces to each of them in the
        pure-advection and pure-dispersion limits.
        """
        dx, dt = self._dx, self._dt_sec
        u, D = abs(self._u), self._D

        rate = u / dx + 2.0 * D / dx**2          # c + 2d per unit time step
        dt_stable = (1.0 / rate if rate > 0 else 1e30) * 0.9  # 10% margin

        if dt <= dt_stable:
            self._n_substeps = 1
        elif self._auto_substep:
            self._n_substeps = int(np.ceil(dt / dt_stable))
        else:
            self._n_substeps = 1
            warnings.warn(
                f"Upwind CFL violated: dt={dt:.3f}s, max stable dt={dt_stable:.3f}s. "
                f"Enable auto_substep=True or reduce dt."
            )

    def _step_inplace(self, conc, conc2, imax, nsolute, dt_sub, usconc, jbound,
                      grid=None, chem=None, sorb=None):
        """Single upwind sub-step, updating conc/conc2/sorb in place.

        Vectorized with NumPy for performance. Uses per-segment arrays
        from grid when available (multi-reach support). Includes
        first-order decay and linear equilibrium sorption.
        """
        s = slice(1, imax - 1)  # interior nodes

        # Per-segment parameter arrays
        if grid is not None:
            dx = grid.deltax[s]
            D = grid.disp[s]
            A = grid.area[s]
            As = grid.area2[s]
            al = grid.alpha[s]
            u = np.where(A > 0, grid.q[s] / A, 0.0)
        else:
            dx = self._dx
            D = self._D
            A = self._A
            As = self._As
            al = self._alpha
            u = self._u

        for j in range(nsolute):
            old_c = conc[:, j].copy()
            old_cs = conc2[:, j].copy()

            # Upstream boundary
            conc[0, j] = usconc[jbound, j]

            # Vectorized interior update
            c_l = old_c[0:imax-2]   # left neighbour
            c_m = old_c[s]          # center
            c_r = old_c[2:imax]     # right neighbour
            cs_m = old_cs[s]        # storage at center

            # Advection (upwind: use backward diff for u>0, forward for u<0)
            adv = np.where(
                u >= 0,
                -u * (c_m - c_l) / dx,
                -u * (c_r - c_m) / dx,
            )

            # Dispersion (centered)
            disp = D * (c_r - 2*c_m + c_l) / dx**2

            # Storage exchange
            exch = al * (cs_m - c_m)

            # First-order decay in main channel
            decay_mc = np.zeros_like(c_m)
            if chem is not None and chem.lambda_mc.size > 0:
                decay_mc = -chem.lambda_mc[s, j] * c_m

            conc[s, j] = c_m + dt_sub * (adv + disp + exch + decay_mc)

            # Downstream boundary: zero gradient
            conc[imax-1, j] = conc[imax-2, j]

            # Storage zone update (vectorized)
            ratio = np.where(As > 0, A / As, 0.0)
            sz_exch = al * ratio * (old_c[s] - old_cs[s])

            decay_sz = np.zeros_like(old_cs[s])
            if chem is not None and chem.lambda2.size > 0:
                decay_sz = -chem.lambda2[s, j] * old_cs[s]

            conc2[s, j] = old_cs[s] + dt_sub * (sz_exch + decay_sz)

            # Sorbed concentration update (vectorized)
            if sorb is not None and chem is not None and chem.kd.size > 0:
                old_s = sorb[s, j].copy()
                lh = chem.lamhat[s, j] if chem.lamhat.size > 0 else np.zeros_like(old_s)
                kd = chem.kd[s, j]
                mask = lh > 0
                sorb[s, j] = np.where(
                    mask,
                    old_s + dt_sub * lh * (kd * old_c[s] - old_s),
                    old_s,
                )

    # ==================================================================
    # TransportSolver interface
    # ==================================================================

    def preprocess(self, imax, nsolute, grid, chem, sim, flow, pp=None):
        from ..solver import settype
        chem_type = settype(sim.idecay, sim.isorb, sim.tstep)

        if chem_type == 'Steady-State':
            if pp is None:
                pp = PreprocessedData()
            pp.timeb = 0.0
            return pp, chem_type

        self._dt_sec = sim.tstep * 3600.0
        self._grid = grid  # store for per-segment access

        # Worst-case admissible step across all segments. The bound is the
        # combined one, c_i + 2 d_i <= 1, not the Courant and diffusion
        # limits taken separately: a step satisfying both individually can
        # still drive the explicit update negative. See _compute_substeps.
        dt_stable_min = 1e30
        for i in range(imax):
            dx_i = float(grid.deltax[i])
            A_i = float(grid.area[i])
            D_i = float(grid.disp[i])
            u_i = float(grid.q[i]) / A_i if A_i > 0 else 0.0
            rate_i = abs(u_i) / dx_i + 2.0 * D_i / dx_i**2
            dt_stable_min = min(dt_stable_min,
                                1.0 / rate_i if rate_i > 0 else 1e30)

        # Use worst-case for substep calculation
        self._dx = float(grid.deltax[0])
        self._D = float(grid.disp[0])
        self._u = float(grid.q[0]) / float(grid.area[0])
        self._A = float(grid.area[0])
        self._As = float(grid.area2[0])
        self._alpha = float(grid.alpha[0])

        # Compute substeps from worst-case
        dt_safe = dt_stable_min * 0.9
        if self._dt_sec <= dt_safe:
            self._n_substeps = 1
        elif self._auto_substep:
            self._n_substeps = int(np.ceil(self._dt_sec / dt_safe))
        else:
            self._n_substeps = 1

        if self._n_substeps > 1:
            print(f'  Upwind: auto-substep {self._n_substeps}x '
                  f'(dt={self._dt_sec:.2f}s -> sub_dt='
                  f'{self._dt_sec/self._n_substeps:.3f}s)')

        if pp is None:
            pp = PreprocessedData()
        pp.timeb = 1.0 / (sim.tstep * 3600.0)
        return pp, chem_type

    def steady_state(self, imax, grid, chem, sim, pp, flow, usconc):
        nsolute = sim.nsolute
        conc = np.zeros((imax, nsolute))
        conc2 = np.zeros((imax, nsolute))
        sorb = np.zeros((imax, nsolute))
        for j in range(nsolute):
            conc[:, j] = usconc[0, j]
            conc2[:, j] = usconc[0, j]
        return conc, conc2, sorb

    def dynamic_step(self, imax, iprint, grid, sim, chem, pp, state, bc,
                     flow, time, tstep, qstep, chem_type, jbound, tstop,
                     stoptype, qstop, bcstop, echo_f=None):
        from ..solver import bcchange, qchange, setstop

        dt_full = self._dt_sec
        n_sub = self._n_substeps
        dt_sub = dt_full / n_sub

        for _ in range(iprint):
            time += tstep

            # Handle boundary condition / flow changes
            # Use bcchange/qchange directly instead of update(),
            # because update() calls preproc3 which requires CN arrays.
            while time > tstop + 1.0e-7:
                if stoptype in ('Both', 'BCondition'):
                    jbound, bcstop = bcchange(
                        sim.nsolute, jbound, sim.ibound, tstop,
                        bcstop, tstep, time, bc.ustime, bc.usconc, bc.usbc)
                if stoptype in ('Both', 'QChange'):
                    qstop = qchange(
                        imax, grid, flow, sim, jbound, qstop,
                        qstep, tstop, bc.usconc, bc.usbc)
                tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

            # Sub-step within each user time step
            # Pass chem only for reactive simulations;
            # conservative runs skip decay/sorption entirely
            step_chem = chem if chem_type != 'Conservative' else None
            step_sorb = state.sorb if chem_type != 'Conservative' else None
            for _ in range(n_sub):
                self._step_inplace(
                    state.conc, state.conc2, imax,
                    sim.nsolute, dt_sub, bc.usconc, jbound,
                    grid=grid, chem=step_chem, sorb=step_sorb)

        return time, jbound, tstop, stoptype, qstop, bcstop

    def save_n_level(self, imax, nsolute, pp, grid, flow):
        pass

    def check_stability(self, grid=None, sim=None):
        if self._n_substeps > 1 and self._auto_substep:
            return  # auto-substep handles it
        cfl_adv = abs(self._u) * self._dt_sec / self._dx
        cfl_disp = self._D * self._dt_sec / self._dx**2
        if cfl_adv + 2.0 * cfl_disp > 1.0:
            warnings.warn(
                f"Upwind stability violated: CFL_adv={cfl_adv:.3f} + "
                f"2*CFL_disp={2 * cfl_disp:.3f} = "
                f"{cfl_adv + 2 * cfl_disp:.3f} (must be <=1). "
                f"Reduce dt or increase dx."
            )
