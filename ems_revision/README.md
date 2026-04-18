# EMS Revision — Experiments G1, G2, G3

Self-contained, non-intrusive validation and verification experiments
for the PyOTIS submission to *Environmental Modelling & Software*.
Nothing under this folder modifies files in `otis_python/`, `paper/`,
`examples/`, or the manuscript; every output is written into
`ems_revision/<gX>/results/`.

## Results at a glance

| Gap | Experiment | Headline result |
|---|---|---|
| G1 | Fit quality vs. field observations (Apps 1, 2, 4) | median NSE = +0.98, median KGE = +0.95 across 11 sites |
| G2 | Worked example of α decomposition (Uvas Creek) | Lévêque closure with a single $D_n$ predicts reach-to-reach α to within a factor of ~1.8 (log10 RMSE = 0.26 dex) |
| G3 | Spatial/temporal convergence order | observed p = 2.23 (ideal 2.0) over three successive refinements |

## How to run

From the repository root, using any Python with the pyOTIS dependencies
plus `pandas` and `scipy`:

```bash
python ems_revision/g1_gof/run_gof.py
python ems_revision/g2_alpha/run_alpha.py
python ems_revision/g3_convergence/run_convergence.py
```

Each driver prints a short progress log and writes a CSV table, a
LaTeX booktabs table, and PDF figures into its adjacent `results/`
subfolder.

## What is in each folder

### `g1_gof/`
- `metrics.py` — NSE, KGE, R², RMSE, MAE, PBIAS, peak & time-of-peak errors
- `run_gof.py` — driver that runs Apps 1/2/4 and writes
  `results/gof_summary.csv`, `results/gof_summary.tex`,
  `results/fig_gof_scatter.pdf`, `results/fig_gof_timeseries.pdf`

### `g2_alpha/`
- `run_alpha.py` — reads per-reach parameters from
  `examples/app1/{params,q}.inp`, builds geometric/hydraulic closures,
  back-calculates `K_eff_calib = α A / P_I`, fits one sub-grid
  diffusivity `D_n` on the anchor reach (R3), and predicts α on the
  remaining reaches via the Lévêque scaling.  Writes
  `results/alpha_table.csv`, `results/alpha_table.tex`,
  `results/fig_alpha.pdf`.

### `g3_convergence/`
- `analytical.py` — vectorised Ogata–Banks (1961) step solution,
  numerically stable via `erfcx`.
- `make_inputs.py` — writes isolated `control.inp`, `params.inp`,
  `q.inp` decks for each refinement level.
- `run_convergence.py` — runs 5 refinement levels (NSEG = 100, 200,
  400, 800, 1600; Δt scaled proportionally), reports both
  `E_ref` (vs Ogata–Banks, has a ramp-vs-step BC modelling floor)
  and `E_self` (vs finest-grid PyOTIS, Richardson self-convergence).
  Writes `results/convergence.csv`, `results/convergence.tex`,
  `results/fig_convergence.pdf`.

### `latex_fragments/`
- `insertions.tex` — ready-to-paste LaTeX blocks for
  `paper/manuscript.tex`.  Each block is labelled with its intended
  insertion point.  Bibliography additions needed for the fragments
  are listed at the bottom.

## Insertion map

| Fragment | Where in `paper/manuscript.tex` |
|---|---|
| G1 (new subsection `\subsection{Comparison against field observations}`) | end of Section 4.2 (`sec:verif-forward`) |
| G2 (new paragraph `\paragraph{Worked example: Uvas Creek sub-reach decomposition}`) | replaces the current "beyond the scope" paragraph at the end of Section 5.3 (`sec:alpha-res`) |
| G3 (new subsection `\subsection{Spatial and temporal convergence order}`) | new Section 4.1b, inserted before Section 4.2 (`sec:verif-forward`) |

## Artefacts to copy into `paper/figs/`

If you adopt the fragments as-is, copy these PDFs into the same `figs/`
directory used by the existing supplementary figures:

```
cp ems_revision/g1_gof/results/fig_gof_scatter.pdf        paper/figs/
cp ems_revision/g2_alpha/results/fig_alpha.pdf            paper/figs/
cp ems_revision/g3_convergence/results/fig_convergence.pdf paper/figs/
```

The LaTeX fragments refer to these files relative to `paper/`.
