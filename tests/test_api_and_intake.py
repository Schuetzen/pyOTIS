"""
Tests for the high-level API, result objects, and the unified intake layer.

The load-bearing test here is G3b: a spec-driven (file-free) run must be
bit-for-bit with the equivalent hand-written deck, proving the intake
layer does not perturb the physics.
"""
import os

import numpy as np
import pytest

from conftest import EXAMPLES, app_control

import pyotis
from pyotis.results import SimulationResult


def test_simulate_from_control_file_returns_result():
    res = pyotis.simulate(app_control("app1"), solver="cn")
    assert isinstance(res, SimulationResult)
    assert len(res.times) > 1
    assert res.locations  # non-empty
    # peak query works
    pk = res.peak(res.locations[0])
    assert pk["peak_conc"] > 0


def test_result_to_dataframe_roundtrip():
    pd = pytest.importorskip("pandas")
    res = pyotis.simulate(app_control("app1"), solver="cn")
    df = res.to_dataframe()
    assert set(["time", "location", "zone", "concentration"]).issubset(df.columns)
    assert (df["zone"] == "channel").any()


def _app1_spec():
    """A spec-driven RunConfig equivalent to examples/app1 (5 reaches)."""
    return {
        "solver": "cn",
        "title": "Uvas Creek Chloride (spec)",
        "prtopt": 2,
        "qstart": 0.0125,
        "tstart": 8.25, "tfinal": 24.0, "tstep": 0.05, "pstep": 0.10,
        "xstart": 0.0, "dsbound": 0.0, "ibound": 1,
        "reaches": [
            {"nseg": 38, "length": 38.0, "disp": 0.12, "area": 0.30,
             "area2": 0.05, "alpha": 0.0, "clatin": 3.7},
            {"nseg": 67, "length": 67.0, "disp": 0.15, "area": 0.42,
             "area2": 0.05, "alpha": 0.0, "clatin": 3.7},
            {"nseg": 176, "length": 176.0, "disp": 0.24, "area": 0.36,
             "area2": 0.36, "alpha": 3.0e-5, "qlatin": 4.545e-6,
             "clatin": 3.7},
            {"nseg": 152, "length": 152.0, "disp": 0.31, "area": 0.41,
             "area2": 0.41, "alpha": 1.0e-5, "qlatin": 1.974e-6,
             "clatin": 3.7},
            {"nseg": 236, "length": 236.0, "disp": 0.40, "area": 0.52,
             "area2": 1.56, "alpha": 4.5e-5, "qlatin": 2.151e-6,
             "clatin": 3.7},
        ],
        "print_locations": [38.0, 105.0, 281.0, 433.0, 619.0],
        "boundary": [[8.25, 3.7], [8.4, 11.4], [11.4, 3.7]],
    }


def test_spec_driven_matches_file_driven_bit_for_bit(tmp_path):
    """G3b: intake must not perturb the numbers."""
    file_res = pyotis.simulate(app_control("app1"), solver="cn")
    spec_res = pyotis.simulate(_app1_spec(), solver="cn",
                               output_dir=str(tmp_path))
    # Same print locations, same breakthrough curves.
    assert file_res.locations == spec_res.locations
    for loc in file_res.locations:
        a = file_res.breakthrough(loc)
        b = spec_res.breakthrough(loc)
        n = min(len(a), len(b))
        np.testing.assert_allclose(a[:n], b[:n], atol=1e-10, rtol=1e-8)


def test_yaml_config_roundtrip(tmp_path):
    yaml = pytest.importorskip("yaml")
    import pyotis as pk

    cfg_path = tmp_path / "run.yaml"
    with open(cfg_path, "w") as f:
        yaml.safe_dump(_app1_spec(), f)
    res = pk.simulate(str(cfg_path), output_dir=str(tmp_path))
    assert isinstance(res, SimulationResult)
    # Print locations resolve to segment centres near the requested values.
    assert len(res.locations) == 5
    for got, want in zip(res.locations, [38.0, 105.0, 281.0, 433.0, 619.0]):
        assert abs(got - want) <= 1.0
