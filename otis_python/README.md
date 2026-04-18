# OTIS Python - Solute Transport Model

Python conversion of the USGS OTIS (One-dimensional Transport with Inflow and Storage) Fortran-77 solute transport model.

## Reference

Runkel, R.L., 1998, One dimensional transport with inflow and storage (OTIS): A solute transport model for streams and rivers. U.S. Geological Survey Water-Resources Investigation Report 98-4018.

## Installation

```bash
pip install -r requirements.txt
```

Requirements: numpy, scipy, matplotlib

## Quick Start

### Run OTIS forward simulation

```python
from otis_python.otis import run_otis

results = run_otis('examples/app1/control.inp')
```

### Run OTIS-P parameter estimation

```python
from otis_python.otisp import run_otisp

results = run_otisp(
    'examples/app5/control.inp',
    'examples/app5/data.inp',
    'examples/app5/star.inp'
)
```

### Plot results

```python
from otis_python.postproc import plot_results

plot_results(results, save_path='output.png')
```

### Command line

```bash
# Forward simulation
python -m otis_python.otis examples/app1/control.inp

# Parameter estimation
python -m otis_python.otisp examples/app5/control.inp examples/app5/data.inp examples/app5/star.inp

# Run test
python otis_python/run_test.py
```

## Module Structure

| Module | Description | Fortran Origin |
|--------|-------------|----------------|
| `config.py` | Constants, control file parsing | `fmodules.inc`, `lda.inc` |
| `parameters.py` | Data classes replacing COMMON blocks | `otis.cmn`, `fmodules.inc` |
| `io_utils.py` | All input/output file handling | `INPUT1-7`, `INPUTQ`, `OUTPUT`, `OPENFILE` |
| `solver.py` | Numerical transport solver | `PREPROC1-3`, `CONSER`, `REACT`, `DECOMP`, `SUBSTIT`, `SSDIFF` |
| `otis.py` | Main OTIS simulation driver | `MAIN`, `MAININIT`, `MAINRUN` |
| `otisp.py` | OTIS-P parameter estimation | `REACHEST`, `OTISRUN`, `NLSWC` (via scipy) |
| `postproc.py` | Post-processor and plotting | `postproc.c` |

## Input File Formats

The Python code reads the **exact same input files** as the Fortran version:

- **control.inp** - Lists parameter, flow, and output file names
- **params.inp** - Physical and chemical parameters
- **q.inp** - Steady flow data
- **unsteadyq.inp** - Unsteady flow data
- **data.inp** - Observation data (OTIS-P)
- **star.inp** - Parameter estimation settings (OTIS-P)

## Numerical Method

The model solves the advection-dispersion equation with transient storage using a **Crank-Nicolson finite difference** scheme:

```
dC/dt = -Q/A * dC/dx + 1/A * d/dx(AD * dC/dx) + q/A * (Cl - C) + alpha*(Cs - C) - lambda*C
```

The tridiagonal system is solved using the **Thomas algorithm** (LU decomposition + forward/backward substitution).

## Key Differences from Fortran

1. **Array indexing**: Python uses 0-based indexing (Fortran uses 1-based). All index conversions are handled internally.
2. **Dynamic arrays**: Python uses numpy arrays sized to the actual problem, not fixed `MAXSEG=5000` arrays.
3. **COMMON blocks**: Replaced with Python dataclasses (`SimParams`, `GridData`, etc.).
4. **STARPAC**: The Fortran STARPAC nonlinear regression library is replaced by `scipy.optimize.least_squares`.
5. **File I/O**: Fortran logical unit numbers replaced with Python file handles.

## Conversion Assumptions

- All numerical logic faithfully preserves the original Fortran implementation
- Float64 precision matches Fortran DOUBLE PRECISION
- The Crank-Nicolson scheme is unconditionally stable (same as Fortran)
- Output file formats are preserved for compatibility with existing post-processors
