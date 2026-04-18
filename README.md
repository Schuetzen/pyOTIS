# PyOTIS

PyOTIS is a Python reimplementation of the USGS OTIS transient-storage
solute-transport model. The project keeps compatibility with the original
fixed-format OTIS input files while replacing the Fortran-77 global-state
workflow with explicit Python data structures, NumPy-based arrays, modern
calibration utilities, sensitivity analysis, E-OTIS/QUAL2E reaction support,
and reproducible validation scripts.

The repository also contains benchmark data and reproducibility scripts used
to support the accompanying paper:

**PyOTIS: A Python Reimplementation of the OTIS Solute Transport Model with
Calibration, Sensitivity, and Biogeochemical Extensions**

## Highlights

- Reproduces the seven original OTIS manual examples against the Fortran
  reference output.
- Reads existing OTIS `control.inp`, `params.inp`, `q.inp`, `data.inp`, and
  unsteady-flow files without converting the input format.
- Provides Python drivers for calibration, Sobol sensitivity analysis, GUI
  visualization, and E-OTIS/QUAL2E water-quality reactions.
- Includes end-to-end PyOTIS vs. Fortran runtime and memory benchmarks.
- Includes permanent validation outputs under `demo/`,
  `benchmarks/results/`, and `ems_revision/`.

## Repository Layout

```text
otis_python/                 Python implementation of OTIS/PyOTIS
examples/                    Original OTIS example input decks
demo/                        Reproducible demonstration outputs and figures
benchmarks/                  PyOTIS vs Fortran benchmark script and results
ems_revision/                Validation/calibration/E-OTIS analysis scripts
src/                         Fortran source tree used by benchmark scripts
source/                      Original upstream OTIS source tree
run_app1.py ... run_app8.py  Minimal application drivers
demo_gui.py                  Streamlit graphical interface prototype
environment.yml              Conda environment specification
```

## Installation

The paper benchmark was generated on Windows 11 with Python 3.13.5,
NumPy 2.1.3, SciPy 1.15.3, pandas 2.2.3, Matplotlib 3.10.0,
Streamlit 1.45.1, SALib 1.5.2, Plotly 5.24.1, and GNU Fortran 13.1.0.
The included Conda file provides a portable Python environment:

```bash
conda env create -f environment.yml
conda activate otis
```

For the Fortran benchmark, install `gfortran` and make sure it is available
on `PATH`.

## Minimal Examples

Run a small original OTIS example through PyOTIS:

```bash
python run_app3.py
```

Run the Clackamas River calibration example:

```bash
python run_app5.py
```

Run the E-OTIS validation scripts:

```bash
python ems_revision/g2_eotis/run_eotis_validation.py
```

Start the Streamlit interface:

```bash
streamlit run demo_gui.py
```

## Reproduce The Benchmark

The benchmark script compiles the Fortran OTIS executable from `src/`, runs
paired Fortran and PyOTIS cases in isolated working directories, records wall
time and peak resident memory, and writes the table/figure used by the paper.

```bash
python benchmarks/benchmark_pyotis_fortran.py
```

Permanent benchmark outputs are stored in:

```text
benchmarks/results/benchmark_pyotis_fortran.csv
benchmarks/results/benchmark_pyotis_fortran_table.tex
benchmarks/results/benchmark_pyotis_fortran.pdf
```

## Notes On Reproducibility

- PyOTIS uses the same fixed-format input decks as OTIS, so legacy examples
  can be re-run without format conversion.
- The Fortran comparison is code-to-code verification; the Python and Fortran
  curves are expected to match to machine precision for the core OTIS solver.
- E-OTIS validation uses observed conservative tracer and reactive PO4-P data
  from the published Kielstau River benchmark. Multi-species E-OTIS traces are
  included as diagnostics where matched observed time series are unavailable.
- Benchmark timings are hardware- and interpreter-dependent; use the included
  CSV and script to regenerate results on a new platform.

## License And Attribution

This work builds on the original USGS OTIS model and the upstream
`Schuetzen/pyOTIS` repository. See the repository license and original OTIS
documentation for applicable terms and attribution.
