"""Shared pytest fixtures and path helpers for the PyOTIS test suite."""
import os
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLES = os.path.join(ROOT, "examples")
BASELINE = os.path.join(ROOT, "tests", "baseline")


@pytest.fixture(scope="session")
def examples_dir():
    return EXAMPLES


@pytest.fixture(scope="session")
def baseline_dir():
    return BASELINE


def app_control(app, run=None):
    """Return the control-file path for a canonical example."""
    if run:
        return os.path.join(EXAMPLES, app, run, "control.inp")
    return os.path.join(EXAMPLES, app, "control.inp")
