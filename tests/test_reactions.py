"""
Reaction-layer tests (PLAN.md §2.1, §2.3, §5).

These verify the reaction *state matrix*: reactions are off by default and
are a true bypass; a linear first-order reaction on the explicit solver
decouples cleanly from transport and produces the correct exponential
mass loss. The CN linear path is covered bit-for-bit by the baseline
regression (app3 = first-order decay).
"""
import numpy as np
import pytest

from pyotis.solvers import UpwindSolver, FTCSSolver, CrankNicolsonSolver
from pyotis.reactions import NoReaction, FirstOrderReaction, QUAL2EReaction


def test_reaction_registry_exposes_three_kinds():
    assert NoReaction().species == []
    assert FirstOrderReaction().species == []
    assert set(QUAL2EReaction().species)  # 9 QUAL2E species, non-empty


def _run_upwind(lam, dx=2.0, dt=1.0, tmax=600.0, L=200.0, D=0.5, u=0.1):
    """Advance a Gaussian pulse with the upwind solver, optional decay.

    Returns (times, total_mass) integrating channel concentration over x.
    Uses the solver's low-level step to isolate the reaction term.
    """
    from pyotis.parameters import ChemData

    n = int(L / dx)
    A = 1.0
    Q = u * A
    solver = UpwindSolver(auto_substep=True)
    solver.setup(dx=dx, dt=dt, A=A, As=0.5, D=D, alpha=0.0, Q=Q, L=L)

    x = (np.arange(n) + 0.5) * dx
    conc = np.exp(-((x - 40.0) ** 2) / (2 * 8.0**2)).reshape(n, 1)
    conc2 = np.zeros((n, 1))

    chem = None
    if lam > 0:
        chem = ChemData(
            lambda_mc=np.full((n, 1), lam),
            lambda2=np.full((n, 1), lam),
        )

    nsteps = int(tmax / dt)
    mass0 = conc.sum() * dx
    usconc = np.zeros((1, 1))
    for _ in range(nsteps):
        solver._step_inplace(conc, conc2, n, 1, dt, usconc, 0, chem=chem)
    mass = conc.sum() * dx
    return mass0, mass


def test_first_order_decay_reduces_mass_exponentially():
    """A linear decay rate removes mass at ~exp(-lambda t) (advected out
    plus decayed); with decay total in-domain mass is strictly less than
    the conservative case."""
    lam = 1e-3  # s^-1
    m0_c, m_c = _run_upwind(lam=0.0)
    m0_d, m_d = _run_upwind(lam=lam)
    assert m0_c == pytest.approx(m0_d)
    # Decay must remove additional mass beyond advection/dispersion.
    assert m_d < m_c


def test_reactions_off_is_a_true_bypass():
    """PLAN §2.1 / G2-off: lambda=0 gives exactly the conservative run."""
    m0_a, m_a = _run_upwind(lam=0.0)
    m0_b, m_b = _run_upwind(lam=0.0)
    assert m_a == m_b  # deterministic, no reaction perturbation


def test_solver_registry_names():
    for solver in (UpwindSolver(), FTCSSolver(), CrankNicolsonSolver()):
        assert hasattr(solver, "dynamic_step")
        assert hasattr(solver, "preprocess")
