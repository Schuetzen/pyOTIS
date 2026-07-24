# PyOTIS — Project Structure

A modular, `pip`-installable Python framework for one-dimensional stream
solute transport with transient storage (OTIS / OTIS-P / E-OTIS). This is
the packaged, publication-ready reorganization of the original `otis_python`
research code.

```
pyotis-ems/
├── pyproject.toml            # PEP 621 packaging metadata (PyPI-ready)
├── LICENSE                   # MIT
├── CITATION.cff              # software + paper citation
├── README.md                 # overview, install, quick start
├── PROJECT_STRUCTURE.md      # this file
├── .github/workflows/ci.yml  # CI: test (Linux/macOS/Win × Py3.9–3.12), build, lint
│
├── src/pyotis/               # ── the package ──
│   │   ── high-level, file-optional API ──
│   ├── api.py                # simulate(), calibrate()
│   ├── config_schema.py      # unified intake: YAML/dict/spec → run description
│   ├── results.py            # SimulationResult (tidy export, plotting)
│   ├── uncertainty.py        # least-squares Jacobian → covariance / CI
│   ├── stability.py          # CFL / Peclet / diffusion-number diagnostics
│   │   ── unified driver + registries ──
│   ├── driver.py             # run_simulation(solver, reactions) — one time loop
│   ├── calibrate.py          # run_calibration() + parameter uncertainty
│   ├── solvers/              # pluggable transport schemes
│   │   ├── base.py           #   TransportSolver interface
│   │   ├── crank_nicolson.py #   implicit CN (delegates to solver.py)
│   │   ├── ftcs.py           #   explicit forward-time centred-space
│   │   └── upwind.py         #   explicit upwind, auto sub-stepping
│   ├── reactions/            # pluggable reaction modules
│   │   ├── base.py           #   ReactionModule interface
│   │   ├── none.py           #   conservative (off = true bypass)
│   │   ├── first_order.py    #   decay + sorption (linear)
│   │   └── qual2e.py         #   QUAL2E 9-species (non-linear)
│   │   ── verified numerical core (unchanged from Fortran/MATLAB) ──
│   ├── solver.py             #   CN preprocessing, Thomas algorithm, react()
│   ├── config.py             #   control-file parser, constants
│   ├── io_utils.py           #   .inp readers, output writers
│   ├── parameters.py         #   dataclasses (replace Fortran COMMON blocks)
│   ├── otis.py               #   run_otis()   — legacy forward driver
│   ├── otisp.py              #   run_otisp()  — legacy calibration
│   ├── eotis.py              #   run_eotis()  — legacy E-OTIS explicit
│   ├── eotis_reactions.py    #   QUAL2E kinetics
│   └── postproc.py           #   output conversion, plotting
│
├── tests/                    # ── pytest suite ──
│   ├── conftest.py
│   ├── test_baseline_regression.py   # G0–G6: bit-for-bit vs Fortran/MATLAB
│   ├── test_api_and_intake.py        # G3b: spec-driven == file-driven
│   ├── test_stability.py             # CFL/Peclet diagnostics
│   ├── test_uncertainty.py           # covariance vs closed-form OLS
│   ├── test_reactions.py             # reaction state matrix (§2.1/§2.3)
│   ├── verify_against_baseline.py    # standalone regression runner
│   └── baseline/                     # locked .npz golden references
│
├── examples/                 # canonical OTIS applications (apps 1–6)
│   ├── app1 … app6/          #   .inp decks + observed data
│   └── yaml/                  #   spec-driven YAML manifests
│
├── scripts/
│   └── benchmark_and_demo.py # runtime scaling + capability demonstration
│
├── docs/                     # Sphinx documentation
│   ├── source/{conf.py,index.rst,quickstart.rst,unified_framework.rst,
│   │           api.rst,installation.rst,migration.rst}
│   └── requirements.txt
│
├── results/                  # generated benchmark artifacts
└── paper/                    # EM&S manuscript (LaTeX) + figures + bib
    ├── manuscript.tex, OTIS.bib, elsarticle-harv.bst
    ├── figures/              #   incl. fig_framework.pdf (unified architecture)
    └── manuscript.pdf        #   compiled (33 pp)
```

## Design invariants (from `PLAN.md`)

1. **The numerical core is never modified** — `solver.py`, `eotis*.py`,
   `otis.py`, `otisp.py`, `eotis_reactions.py` are byte-for-byte the verified
   originals. New capability lives in *additive* modules that delegate to
   them, so every golden-baseline check stays at max diff `0.00e+00`.
2. **Three models = three configurations of one framework.** OTIS = `cn` +
   `none`/`first_order`; OTIS-P = `cn` + calibration; E-OTIS = `ftcs` +
   `qual2e`.
3. **Reactions off by default and a true bypass** — a conservative run is
   guaranteed identical to legacy.
4. **Adding a solver or reaction is a new file, never a driver edit**
   (registry-based run-time selection).

## Reproduce everything

```bash
pip install -e ".[test]"
pytest                                   # full baseline + unit suite
python scripts/benchmark_and_demo.py     # benchmark + capability demo
cd paper && latexmk -pdf manuscript.tex  # build the manuscript
```
