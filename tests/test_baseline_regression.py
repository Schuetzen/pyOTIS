"""
Golden-baseline regression tests (PLAN.md gates G0-G6).

Every legacy entry point is run on its canonical case and compared, array
by array, against the locked ``.npz`` reference captured from the verified
code. The standard is bit-for-bit (atol=1e-10, rtol=1e-8): a single moved
digit fails the gate. These tests are the anchor that lets the refactor
(package rename, new intake layer, result objects) be trusted.
"""
import os

import numpy as np
import pytest

from conftest import EXAMPLES, BASELINE, app_control

ATOL = 1e-10
RTOL = 1e-8


def _assert_matches_baseline(label, npz_name, current):
    path = os.path.join(BASELINE, npz_name)
    if not os.path.exists(path):
        pytest.skip(f"no baseline {npz_name}")
    base = np.load(path)
    for key in base.files:
        assert key in current, f"{label}: missing {key}"
        b, c = base[key], np.asarray(current[key])
        assert b.shape == c.shape, f"{label}/{key}: shape {b.shape} vs {c.shape}"
        assert np.allclose(b, c, atol=ATOL, rtol=RTOL), (
            f"{label}/{key}: max abs diff {np.max(np.abs(b - c)):.2e}"
        )


def _otis_current(control):
    import tempfile

    from pyotis.otis import run_otis

    # Write to scratch: some OTIS-P decks reuse input names as output names.
    res = run_otis(control, output_dir=tempfile.mkdtemp())
    out = {"times": res["times"]}
    for loc, series in res["conc"].items():
        out[f"conc_{loc:.2f}"] = np.asarray(series)
    for loc, series in res["conc2"].items():
        out[f"conc2_{loc:.2f}"] = np.asarray(series)
    return out


@pytest.mark.parametrize(
    "app,run",
    [("app1", None), ("app2", None), ("app3", None), ("app4", None),
     ("app5", "run3"), ("app6", "run3")],
)
def test_otis_forward_baseline(app, run):
    control = app_control(app, run)
    if not os.path.exists(control):
        pytest.skip(f"missing {control}")
    _assert_matches_baseline(app, f"{app}.npz", _otis_current(control))


def test_otis_via_unified_driver_matches_legacy():
    """G4: run_simulation(cn) == run_otis for a conservative case."""
    import tempfile

    from pyotis.otis import run_otis
    from pyotis.driver import run_simulation

    control = app_control("app1")
    a = run_otis(control, output_dir=tempfile.mkdtemp())
    b = run_simulation(control, solver="cn",
                       output_dir=tempfile.mkdtemp())
    for loc in a["conc"]:
        assert np.allclose(a["conc"][loc], b["conc"][loc], atol=ATOL, rtol=RTOL)


def test_eotis_conservative_baseline():
    """G3b: explicit E-OTIS conservative transport reproduces MATLAB ref."""
    from pyotis.eotis import run_eotis_conservative

    ref = os.path.join(BASELINE, "eotis_conservative.npz")
    if not os.path.exists(ref):
        pytest.skip("no e-otis baseline")
    res = run_eotis_conservative(
        dx=5.0, dt=1.0, T_total=900.0,
        injection_mass=10.0, injection_volume=1.0, injection_duration=60,
        A=0.4, As=0.2, D=0.5, alpha=1e-4,
    )
    loc = int(np.argmin(np.abs(res["x"] - 140.0)))
    current = {
        "x": res["x"], "t": res["t"],
        "mc_140m": res["mc"][loc, :], "sz_140m": res["sz"][loc, :],
    }
    _assert_matches_baseline("eotis_conservative", "eotis_conservative.npz",
                             current)


def test_eotis_reactive_baseline():
    """G3: explicit E-OTIS QUAL2E 9-species reproduces MATLAB ref."""
    from pyotis.eotis import run_eotis
    from pyotis.eotis_reactions import ReachParams, BackgroundConc, ReactionParams

    ref = os.path.join(BASELINE, "eotis_reactive.npz")
    if not os.path.exists(ref):
        pytest.skip("no e-otis reactive baseline")
    reach = ReachParams(reach_length=200.0, discharge=0.005, temperature=15.0)
    res = run_eotis(
        dx=5.0, dt=1.0, T_total=900.0,
        injection_mass=10.0, injection_volume=1.0, injection_duration=60,
        A=0.4, As=0.2, D=0.5, alpha=1e-4, injection_species="dissp",
        reach=reach, bg=BackgroundConc(), rp=ReactionParams(),
        print_locs=[140.0],
    )
    loc = int(np.argmin(np.abs(res["x"] - 140.0)))
    current = {"t": res["t"]}
    for sp in res["mc"]:
        current[f"mc_{sp}_140m"] = res["mc"][sp][loc, :]
        current[f"sz_{sp}_140m"] = res["sz"][sp][loc, :]
    _assert_matches_baseline("eotis_reactive", "eotis_reactive.npz", current)
