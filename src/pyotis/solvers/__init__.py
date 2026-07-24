"""
solvers — Pluggable transport-solver backends for PyOTIS.

Solvers are registered by name in ``SOLVER_REGISTRY``. The driver resolves
a solver name to a class through :func:`get_solver` and never branches on
the name itself, so a new transport scheme is added by writing one file
and registering it here (or with the :func:`register_solver` decorator) —
the driver is not edited.

Registered solvers:
    'cn'     — CrankNicolsonSolver : implicit CN + Thomas algorithm (OTIS)
    'ftcs'   — FTCSSolver          : explicit forward-time centred-space (E-OTIS)
    'upwind' — UpwindSolver        : explicit first-order upwind, auto sub-stepping
"""
from .base import TransportSolver
from .crank_nicolson import CrankNicolsonSolver
from .ftcs import FTCSSolver
from .upwind import UpwindSolver

# name -> TransportSolver subclass
SOLVER_REGISTRY = {}


def register_solver(name):
    """Class decorator that registers a solver under *name*."""
    def _wrap(cls):
        SOLVER_REGISTRY[name] = cls
        return cls
    return _wrap


def get_solver(name):
    """Return the solver class registered under *name*.

    Raises
    ------
    ValueError
        If *name* is not registered, listing the available names.
    """
    try:
        return SOLVER_REGISTRY[name]
    except KeyError:
        raise ValueError(
            f"Unknown solver {name!r}. Registered solvers: "
            f"{sorted(SOLVER_REGISTRY)}."
        )


# Register the built-in solvers.
SOLVER_REGISTRY.update({
    'cn': CrankNicolsonSolver,
    'ftcs': FTCSSolver,
    'upwind': UpwindSolver,
})

__all__ = [
    'TransportSolver',
    'CrankNicolsonSolver', 'FTCSSolver', 'UpwindSolver',
    'SOLVER_REGISTRY', 'register_solver', 'get_solver',
]
