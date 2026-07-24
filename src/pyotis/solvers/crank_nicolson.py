"""
crank_nicolson.py — Crank–Nicolson implicit transport solver.

Wraps the existing solver.py routines (preproc_all, steady, dynamic_step,
saven) behind the TransportSolver interface. No numerical code is
duplicated; all computation is delegated to solver.py.
"""

from .base import TransportSolver
from ..solver import (
    preproc_all as _preproc_all,
    steady as _steady,
    dynamic_step as _dynamic_step,
    saven as _saven,
    settype,
)


class CrankNicolsonSolver(TransportSolver):
    """Implicit Crank–Nicolson solver with Thomas algorithm.

    This is the original OTIS numerical scheme: second-order in both
    space and time, unconditionally stable, solved via a tridiagonal
    (Thomas) algorithm at each time step.
    """

    def preprocess(self, imax, nsolute, grid, chem, sim, flow, pp=None):
        return _preproc_all(imax, nsolute, grid, chem, sim, flow, pp)

    def steady_state(self, imax, grid, chem, sim, pp, flow, usconc):
        return _steady(imax, grid, chem, sim, pp, flow, usconc)

    def dynamic_step(self, imax, iprint, grid, sim, chem, pp, state, bc,
                     flow, time, tstep, qstep, chem_type, jbound, tstop,
                     stoptype, qstop, bcstop, echo_f=None):
        return _dynamic_step(
            imax, iprint, grid, sim, chem, pp, state, bc, flow,
            time, tstep, qstep, chem_type, jbound, tstop, stoptype,
            qstop, bcstop, echo_f=echo_f,
        )

    def save_n_level(self, imax, nsolute, pp, grid, flow):
        _saven(imax, nsolute, pp, grid, flow)
