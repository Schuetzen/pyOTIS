"""
first_order.py — First-order decay and sorption reactions.

For the Crank–Nicolson solver, these reactions are embedded in the
tridiagonal coefficient assembly (preproc2, preproc3, react) and
cannot be applied as a separate post-transport step. This module
exists for interface completeness and for potential use with explicit
solvers.

For the CN solver path, this module is a no-op marker: the driver
detects FirstOrderReaction and sets idecay/isorb flags so that
solver.py uses its built-in react() instead of conser().
"""
from .base import ReactionModule


class FirstOrderReaction(ReactionModule):
    """First-order decay and linear equilibrium sorption.

    When used with the CN solver, this is a marker that activates the
    built-in react() function in solver.py. The actual reaction terms
    (lambda, lambda_s, rho, kd) are read from params.inp and embedded
    in the tridiagonal coefficients during preprocessing.
    """

    @property
    def species(self):
        return []  # handled internally by CN solver

    def initialize(self, **kwargs):
        pass

    def compute_source_mc(self, conc_dict, dt_days):
        return {}

    def compute_source_sz(self, conc_dict, dt_days):
        return {}
