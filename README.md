# PyOTIS

<p align="center">
  <img src="docs/images/thumbnail_EFDL_logo_black.png" alt="Environmental Fluid Dynamics Lab logo" width="320">
</p>

**A modular Python framework for one-dimensional stream solute transport with transient storage.**

[![CI](https://github.com/Schuetzen/pyOTIS/actions/workflows/ci.yml/badge.svg)](https://github.com/Schuetzen/pyOTIS/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/)

PyOTIS re-implements the U.S. Geological Survey **OTIS** / **OTIS-P** solute
transport model (Runkel, 1998) and the MATLAB **E-OTIS** reactive extension
as a single, component-based Python framework. Three historically separate
codebases — forward transport, parameter estimation, and reactive
water-quality modelling — become **three configurations of one framework**
built from four orthogonal layers: intake, transport solvers, reaction
modules, and a driver that owns the time loop.

<p align="center">
  <img src="docs/images/architecture.png" alt="PyOTIS component framework" width="90%">
</p>

| Legacy model | Configuration | Numerical scheme | Reactions |
|---|---|---|---|
| **OTIS** | `cn` + `none`/`first_order` | Crank–Nicolson (implicit) | none or first-order decay/sorption |
| **OTIS-P** | `cn` + calibration | Crank–Nicolson (implicit) | same, fitted by least squares |
| **E-OTIS** | `ftcs` + `qual2e` | forward-time centred-space (explicit) | QUAL2E 9-species |

A first-order upwind solver with automatic sub-stepping is also included.

## Why this exists

The original models are numerically excellent but hard to reuse: fixed-column
Fortran input decks, no in-memory API, three incompatible entry styles, and no
formal uncertainty on calibrated parameters. PyOTIS keeps the **exact
numerics** — verified array-by-array against the Fortran and MATLAB references
(114 arrays, maximum difference `0.00e+00`) — while adding a modern, testable,
pip-installable interface.

<p align="center">
  <img src="docs/images/verification.png" alt="Verification against OTIS manual examples" width="92%">
</p>

<sub>PyOTIS (solid) reproduces the original Fortran OTIS output (dashed) for the
manual examples; open circles are field observations.</sub>

## Installation

```bash
pip install pyotis                 # from PyPI (core: numpy, scipy)
pip install "pyotis[all]"          # + pandas, matplotlib, PyYAML, Streamlit, SALib
```

From source:

```bash
git clone https://github.com/Schuetzen/pyOTIS
cd pyotis
pip install -e ".[test]"
pytest                             # runs the full baseline-regression + unit suite
```

## Quick start

### 1. Run a legacy input deck (backward compatible)

```python
import pyotis
res = pyotis.simulate("examples/app1/control.inp")   # Uvas Creek chloride
res.plot()                                            # breakthrough curves
df = res.to_dataframe()                               # tidy pandas frame
```

### 2. Run without input files (unified spec-driven intake)

```python
res = pyotis.simulate({
    "solver": "cn",
    "qstart": 0.0125, "tstart": 8.25, "tfinal": 24.0,
    "tstep": 0.05, "pstep": 0.1, "ibound": 1,
    "reaches": [
        {"nseg": 38,  "length": 38.0,  "disp": 0.12, "area": 0.30,
         "area2": 0.05, "alpha": 0.0},
        {"nseg": 176, "length": 176.0, "disp": 0.24, "area": 0.36,
         "area2": 0.36, "alpha": 3.0e-5, "qlatin": 4.545e-6, "clatin": 3.7},
    ],
    "print_locations": [38.0, 105.0],
    "boundary": [[8.25, 3.7], [8.4, 11.4], [11.4, 3.7]],
})
```

The spec-driven path emits a canonical OTIS deck internally and runs it
through the identical verified readers, so its result is **array-for-array**
identical to the equivalent hand-written deck — a file-free API that cannot
perturb the physics. A YAML manifest works identically:
`pyotis.simulate("run.yaml")`.

### 3. Calibrate with formal uncertainty

```python
out = pyotis.calibrate("examples/app5/run2/control.inp",
                       "examples/app5/run2/data.inp",
                       "examples/app5/run2/star.inp")
for reach in out["uncertainty"]:
    if reach is not None:
        print(reach.to_dataframe())   # estimate, std error, 95% CI, CV%
```

Parameter standard errors, confidence intervals and the correlation matrix are
derived from the least-squares Jacobian — information the original OTIS-P did
not expose.

### 4. Check explicit-solver stability

```python
from pyotis import check_explicit_stability
rep = check_explicit_stability(dx=5.0, dt=1.0, area=1.0, q=0.1, disp=0.5)
print(rep.summary())   # Courant, diffusion number, grid Peclet, stable dt
```

## Reactive & multi-solute transport

The E-OTIS configuration couples the transport core to the QUAL2E nine-species
reaction network (algae, dissolved oxygen, CBOD, the nitrogen cascade, and the
phosphorus pool), and any solute can be run conservatively or with first-order
uptake to isolate in-stream processing.

<p align="center">
  <img src="docs/images/green_creek.png" alt="Green Creek multi-solute nutrient transport" width="80%">
</p>

<sub>Green Creek, Antarctica (App. 7): chloride tracer plus nitrate and
phosphate simulated conservatively (dashed) and with first-order uptake
(solid); open circles are observations.</sub>

## Interactive browser interface

A Streamlit app exposes parameter entry, a forward run, and breakthrough-curve
plotting in the browser without writing Python:

```bash
streamlit run gui/pyotis_gui.py
```

<p align="center">
  <img src="docs/images/gui.png" alt="PyOTIS browser interface" width="85%">
</p>

## Performance

PyOTIS keeps the time-stepping loops in readable Python, so it is slower than
the compiled Fortran but scales predictably; peak memory stays roughly constant
across two orders of magnitude in problem size.

<p align="center">
  <img src="docs/images/benchmark.png" alt="Runtime and memory benchmark" width="85%">
</p>

## Package layout

```
src/pyotis/
├── api.py            # high-level simulate() / calibrate()
├── config_schema.py  # unified intake: YAML / dict / spec → run description
├── driver.py         # unified forward driver (registry-based selection)
├── calibrate.py      # calibration + uncertainty
├── results.py        # SimulationResult (tidy export, plotting)
├── uncertainty.py    # Jacobian → covariance / CI
├── stability.py      # CFL / Peclet / diffusion-number diagnostics
├── solvers/          # cn, ftcs, upwind  (pluggable, self-registering)
├── reactions/        # none, first_order, qual2e  (pluggable)
├── solver.py         # verified CN numerical core (Thomas algorithm)
├── eotis*.py         # verified E-OTIS explicit + QUAL2E core
└── otis.py, otisp.py # legacy entry points (bit-for-bit)
```

## Verification & testing

`pytest` runs a golden-baseline regression that reproduces every canonical
case (Applications 1–6, OTIS-P calibration, E-OTIS conservative and 9-species
reactive) to within floating-point round-off, plus unit tests for the intake
layer, stability diagnostics, uncertainty quantification, and reaction states.
CI runs on Linux/macOS/Windows and Python 3.9–3.12.

## Citation

If you use PyOTIS, please cite the software (`CITATION.cff`) and the
accompanying paper. The underlying model is Runkel (1998), *USGS WRIR
98-4018*.

## License

MIT (see `LICENSE`). The original USGS OTIS/OTIS-P code is in the public
domain as a work of the U.S. Government.
