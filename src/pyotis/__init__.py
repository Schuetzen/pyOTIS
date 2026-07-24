"""
PyOTIS — One-dimensional Transport with Inflow and Storage, in Python
=====================================================================

PyOTIS is a modular, component-based re-implementation of the USGS OTIS /
OTIS-P Fortran-77 solute-transport model and the MATLAB E-OTIS reactive
extension, unified behind a single framework of four orthogonal layers:
intake, transport solvers, reaction modules, and a driver that owns the
time loop.

Three legacy models become three configurations of one framework:

======== ============================ ===============================
Model    Configuration                Entry point
======== ============================ ===============================
OTIS     ``cn`` + ``none``/``first``  ``run_otis`` / ``simulate``
OTIS-P   ``cn`` + calibration         ``run_otisp`` / ``calibrate``
E-OTIS   ``ftcs`` + ``qual2e``        ``run_eotis`` / ``simulate``
======== ============================ ===============================

Quick start
-----------
    import pyotis

    # File-driven (legacy decks)
    res = pyotis.simulate("examples/app1/control.inp")

    # Spec-driven (no .inp files)
    res = pyotis.simulate({
        "solver": "cn",
        "qstart": 0.0125, "tstart": 8.25, "tfinal": 24.0,
        "tstep": 0.05, "pstep": 0.1,
        "reaches": [{"nseg": 38, "length": 38.0, "disp": 0.12,
                     "area": 0.30, "area2": 0.05, "alpha": 0.0}],
        "print_locations": [38.0],
        "boundary": [[8.25, 3.7], [8.4, 11.4], [11.4, 3.7]],
    })
    df = res.to_dataframe()

Original reference
------------------
    Runkel, R.L., 1998. One-dimensional transport with inflow and storage
    (OTIS): A solute transport model for streams and rivers. U.S.
    Geological Survey Water-Resources Investigations Report 98-4018.
"""
from __future__ import annotations

__version__ = "2.0.0"

# High-level API (file-optional, rich results)
from .api import simulate, calibrate  # noqa: E402
from .config_schema import RunConfig, ReachSpec, load_config  # noqa: E402
from .results import SimulationResult  # noqa: E402
from .uncertainty import ParameterUncertainty, uncertainty_from_lsq  # noqa: E402
from .stability import (  # noqa: E402
    StabilityReport, check_explicit_stability, stable_timestep,
)

# Unified driver + registries
from .driver import run_simulation  # noqa: E402

# Legacy entry points (bit-for-bit with Fortran OTIS / MATLAB E-OTIS)
from .otis import run_otis  # noqa: E402
from .otisp import run_otisp  # noqa: E402
from .eotis import run_eotis  # noqa: E402

__all__ = [
    "__version__",
    # high-level
    "simulate",
    "calibrate",
    "RunConfig",
    "ReachSpec",
    "load_config",
    "SimulationResult",
    "ParameterUncertainty",
    "uncertainty_from_lsq",
    "StabilityReport",
    "check_explicit_stability",
    "stable_timestep",
    # unified driver
    "run_simulation",
    # legacy
    "run_otis",
    "run_otisp",
    "run_eotis",
]
