"""Unit tests for explicit-scheme stability diagnostics."""
import numpy as np
import pytest

from pyotis.stability import (
    check_explicit_stability, stable_timestep, StabilityReport,
)


def test_courant_and_diffusion_numbers():
    # u = q/A = 0.1/1.0 = 0.1 m/s; dx=1; dt=1 -> Cr=0.1
    r = check_explicit_stability(dx=1.0, dt=1.0, area=1.0, q=0.1, disp=0.05)
    assert isinstance(r, StabilityReport)
    assert r.courant == pytest.approx(0.1)
    assert r.diffusion_number == pytest.approx(0.05)  # 0.05*1/1^2
    assert r.grid_peclet == pytest.approx(2.0)        # 0.1*1/0.05
    assert r.stable


def test_unstable_step_triggers_substepping():
    # Large dt should be flagged unstable and produce >1 sub-steps.
    r = check_explicit_stability(dx=1.0, dt=100.0, area=1.0, q=1.0, disp=1.0)
    assert not r.stable
    assert r.n_substeps > 1
    # advancing n_substeps of dt_max_stable covers the requested dt
    assert r.n_substeps * r.dt_max_stable >= r.dt_requested


def test_stable_timestep_matches_min_constraint():
    dt_max = stable_timestep(dx=2.0, area=1.0, q=1.0, disp=0.5)
    # CFL: dx/u = 2/1 = 2 ; diffusion: 0.5*dx^2/D = 0.5*4/0.5 = 4 ; min=2
    assert dt_max == pytest.approx(2.0)


def test_warns_when_unstable():
    with pytest.warns(RuntimeWarning):
        check_explicit_stability(dx=1.0, dt=1e6, area=1.0, q=1.0,
                                 disp=1.0, warn=True)


def test_heterogeneous_grid_takes_worst_case():
    r = check_explicit_stability(
        dx=[1.0, 0.5], area=[1.0, 1.0], q=[1.0, 1.0], disp=[0.1, 0.1], dt=0.1
    )
    # Finer segment (dx=0.5) is the binding constraint.
    assert r.courant == pytest.approx(0.1 / 0.5)
