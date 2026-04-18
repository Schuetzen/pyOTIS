"""G1: Goodness-of-fit of PyOTIS simulations against field observations.

Covers all OTIS manual applications that ship with observation data:

    App 1 (Uvas Creek, Cl-, 5 locations)
    App 2 (Uvas Creek, Sr, 5 locations)
    App 4 (Huey Creek, Li, 1 location)
    App 5 (Clackamas R., Rhodamine WT, calibrated - skipped if no obs .dat)

For each (application, monitoring location) pair we run the PyOTIS forward
solver, interpolate the simulation onto the observation times, and compute
NSE, KGE', R^2, RMSE, MAE, PBIAS, peak-concentration error, and
time-of-peak error.

Outputs (in ems_revision/g1_gof/results/):
    gof_summary.csv          - long-format per-location metrics
    gof_summary.tex          - LaTeX-ready booktabs table
    fig_gof_scatter.pdf      - sim vs obs scatter with 1:1 line
    fig_gof_timeseries.pdf   - per-site breakthrough overlays
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Publication-quality font sizes (>= 22 pt) applied to every figure below
# ---------------------------------------------------------------------------
mpl.rcParams.update({
    'font.size':        22,
    'axes.titlesize':   22,
    'axes.labelsize':   22,
    'xtick.labelsize':  22,
    'ytick.labelsize':  22,
    'legend.fontsize':  22,
    'figure.titlesize': 22,
})

# Make the otis_python package importable when this script is invoked
# either from the repo root or from within ems_revision/g1_gof/.
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(REPO_ROOT))

from otis_python.otis import run_otis
from otis_python.io_utils import read_observed_xgr

from metrics import all_metrics


# ---------------------------------------------------------------------------
# Application registry
# ---------------------------------------------------------------------------
# Each entry maps a print location (m) to the corresponding observation file.
APPS = {
    'App1 — Uvas Cr. Cl': {
        'control': REPO_ROOT / 'examples' / 'app1' / 'control.inp',
        'example_dir': REPO_ROOT / 'examples' / 'app1',
        'locations': {
            38.0:  'obs38.dat',
            105.0: 'obs105.dat',
            281.0: 'obs281.dat',
            433.0: 'obs433.dat',
            619.0: 'obs619.dat',
        },
        'solute_label': 'Cl$^-$ (mg L$^{-1}$)',
    },
    'App2 — Uvas Cr. Sr': {
        'control': REPO_ROOT / 'examples' / 'app2' / 'control.inp',
        'example_dir': REPO_ROOT / 'examples' / 'app2',
        'locations': {
            38.0:  'obs38.dat',
            105.0: 'obs105.dat',
            281.0: 'obs281.dat',
            433.0: 'obs433.dat',
            619.0: 'obs619.dat',
        },
        'solute_label': 'Sr (mg L$^{-1}$)',
    },
    'App4 — Huey Cr. Li': {
        'control': REPO_ROOT / 'examples' / 'app4' / 'control.inp',
        'example_dir': REPO_ROOT / 'examples' / 'app4',
        'locations': {
            457.0: 'obs457.dat',
        },
        'solute_label': 'Li (mg L$^{-1}$)',
    },
}


# ---------------------------------------------------------------------------
# Worker: run one application, collect metrics at every location
# ---------------------------------------------------------------------------
def _run_one_app(app_name: str, cfg: dict) -> pd.DataFrame:
    print(f"\n[G1] {app_name}")
    print(f"     control = {cfg['control'].relative_to(REPO_ROOT)}")

    results = run_otis(str(cfg['control']))
    sim_t = results['times']
    sim_locs = sorted(results['conc'].keys())
    print(f"     simulation produced {len(sim_t)} time steps at "
          f"{len(sim_locs)} print locations: "
          f"{', '.join(f'{x:.0f}' for x in sim_locs)} m")

    rows = []
    for loc_m, obs_file in cfg['locations'].items():
        # find nearest print location in the simulation
        nearest = min(sim_locs, key=lambda x: abs(x - loc_m))
        if abs(nearest - loc_m) > 1.0:
            print(f"     WARN: no print location near {loc_m:.0f} m "
                  f"(closest is {nearest:.1f} m); skipping.")
            continue

        obs_path = cfg['example_dir'] / obs_file
        if not obs_path.is_file():
            print(f"     WARN: observation file missing: {obs_path}")
            continue

        obs_t, obs_c = read_observed_xgr(str(obs_path))
        sim_c = np.asarray(results['conc'][nearest], dtype=float)

        m = all_metrics(sim_t, sim_c, obs_t, obs_c)
        m['application'] = app_name
        m['location_m'] = loc_m
        m['obs_file']   = obs_file
        rows.append(m)

        print(f"     x={loc_m:>5.0f} m  n={m['n_obs']:>3d}  "
              f"NSE={m['nse']:+.3f}  KGE={m['kge']:+.3f}  "
              f"RMSE={m['rmse']:.3g}  peak%={m['peak_err_pct']:+.1f}")

    return pd.DataFrame(rows)


def run_all() -> pd.DataFrame:
    all_rows = []
    for name, cfg in APPS.items():
        df = _run_one_app(name, cfg)
        all_rows.append(df)
    return pd.concat(all_rows, ignore_index=True)


# ---------------------------------------------------------------------------
# LaTeX table writer (booktabs, elsevier-friendly)
# ---------------------------------------------------------------------------
def write_latex_table(df: pd.DataFrame, tex_path: Path):
    header = (
        r"\begin{table}[htbp]" "\n"
        r"\centering" "\n"
        r"\caption{Goodness-of-fit of PyOTIS against field tracer "
        r"observations.  Metrics are computed at the observation times "
        r"after linear interpolation of the simulation.  \emph{NSE}: "
        r"Nash--Sutcliffe efficiency; \emph{KGE}: Kling--Gupta efficiency; "
        r"\emph{RMSE}: root mean squared error in the solute units of "
        r"each case; \emph{PBIAS}: percent bias; \emph{$\Delta C_\mathrm{peak}$}: "
        r"peak-concentration error (\%); "
        r"\emph{$\Delta t_\mathrm{peak}$}: time-of-peak error (h).}" "\n"
        r"\label{tab:gof}" "\n"
        r"\small" "\n"
        r"\begin{tabular}{@{}llrrrrrrrr@{}}" "\n"
        r"\toprule" "\n"
        r"Application & $x$ (m) & $n$ & NSE & KGE & $R^{2}$ & RMSE & "
        r"PBIAS (\%) & $\Delta C_\mathrm{peak}$ (\%) & "
        r"$\Delta t_\mathrm{peak}$ (h) \\" "\n"
        r"\midrule" "\n"
    )
    body_lines = []
    for app, sub in df.groupby('application', sort=False):
        for _, r in sub.iterrows():
            body_lines.append(
                f"{app} & {r['location_m']:.0f} & {r['n_obs']:d} "
                f"& {r['nse']:+.3f} & {r['kge']:+.3f} & {r['r2']:.3f} "
                f"& {r['rmse']:.3g} & {r['pbias']:+.1f} "
                f"& {r['peak_err_pct']:+.1f} & {r['peak_time_err_hr']:+.2f} \\\\"
            )
    body = '\n'.join(body_lines) + '\n'
    footer = r"\bottomrule" "\n" r"\end{tabular}" "\n" r"\end{table}" "\n"
    tex_path.write_text(header + body + footer, encoding='utf-8')
    print(f"  Wrote LaTeX table: {tex_path.relative_to(REPO_ROOT)}")


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def fig_scatter(df_rows: list[dict], results_cache: dict, out_pdf: Path):
    """Pooled sim-vs-obs scatter across all (app, location) pairs."""
    fig, ax = plt.subplots(figsize=(10, 10))
    markers = {'App1 — Uvas Cr. Cl': 'o', 'App2 — Uvas Cr. Sr': 's',
               'App4 — Huey Cr. Li': '^'}
    colors  = {'App1 — Uvas Cr. Cl': '#1f77b4',
               'App2 — Uvas Cr. Sr': '#d62728',
               'App4 — Huey Cr. Li': '#2ca02c'}

    all_s, all_o = [], []
    # one legend entry per application, not per (app, location)
    seen_apps = set()
    for key, payload in results_cache.items():
        app_name, loc = key
        sim_t = payload['sim_t']
        sim_c = payload['sim_c']
        obs_t = payload['obs_t']
        obs_c = payload['obs_c']
        in_win = (obs_t >= sim_t.min()) & (obs_t <= sim_t.max())
        s = np.interp(obs_t[in_win], sim_t, sim_c)
        o = obs_c[in_win]
        label = app_name if app_name not in seen_apps else None
        seen_apps.add(app_name)
        ax.scatter(o, s, marker=markers.get(app_name, 'o'),
                   edgecolors=colors.get(app_name, 'k'),
                   facecolors='none', alpha=0.6, s=90, linewidths=1.5,
                   label=label)
        all_s.append(s); all_o.append(o)

    all_s = np.concatenate(all_s); all_o = np.concatenate(all_o)
    lo = min(all_s.min(), all_o.min()); hi = max(all_s.max(), all_o.max())
    pad = 0.05 * (hi - lo)
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], 'k-', lw=1.0)
    ax.set_xlim(lo - pad, hi + pad); ax.set_ylim(lo - pad, hi + pad)
    ax.set_xlabel('Observed concentration')
    ax.set_ylabel('Simulated concentration')
    ax.grid(alpha=0.3); ax.legend(loc='upper left')
    ax.set_aspect('equal', 'box')
    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches='tight')
    plt.close(fig)
    print(f"  Wrote figure: {out_pdf.relative_to(REPO_ROOT)}")


def fig_timeseries(results_cache: dict, out_pdf: Path):
    """Grid of breakthrough-curve overlays: sim (line) + obs (markers)."""
    # one panel per (app, location)
    items = list(results_cache.items())
    n = len(items)
    ncols = 4
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(7.0 * ncols, 5.5 * nrows),
                             squeeze=False)
    # shorten app names for compact panel labels
    short_name = {'App1 — Uvas Cr. Cl': 'Uvas Cl',
                  'App2 — Uvas Cr. Sr': 'Uvas Sr',
                  'App4 — Huey Cr. Li': 'Huey Li'}
    panel_letters = 'abcdefghijklmnopqrstuvwxyz'
    for idx, (ax, ((app_name, loc), payload)) in enumerate(
            zip(axes.ravel(), items)):
        sim_t = payload['sim_t']; sim_c = payload['sim_c']
        obs_t = payload['obs_t']; obs_c = payload['obs_c']
        ax.plot(sim_t, sim_c, '-', lw=2.5, color='#1f77b4', label='PyOTIS')
        ax.plot(obs_t, obs_c, 'o', ms=7, mfc='none', mew=1.5,
                mec='#d62728', label='observed')
        # Panel label with white background so it never hides data
        lbl = f'({panel_letters[idx]}) {short_name.get(app_name, app_name)}, $x$={loc:.0f} m'
        ax.text(0.03, 0.97, lbl, transform=ax.transAxes,
                ha='left', va='top',
                bbox=dict(facecolor='white', edgecolor='none',
                          alpha=0.85, pad=2))
        ax.set_xlabel('Time (h)')
        ax.set_ylabel('Concentration (mg L$^{-1}$)')
        ax.grid(alpha=0.3)
    # hide empty axes
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    axes.ravel()[0].legend(loc='upper right')
    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches='tight')
    plt.close(fig)
    print(f"  Wrote figure: {out_pdf.relative_to(REPO_ROOT)}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    results_dir = HERE / 'results'
    results_dir.mkdir(parents=True, exist_ok=True)

    # cache per-site simulation & observation so we can re-use in figures
    # without re-running the model
    results_cache = {}
    all_rows = []
    for app_name, cfg in APPS.items():
        print(f"\n[G1] {app_name}")
        print(f"     control = {cfg['control'].relative_to(REPO_ROOT)}")
        sim = run_otis(str(cfg['control']))
        sim_t = np.asarray(sim['times'], dtype=float)
        sim_locs = sorted(sim['conc'].keys())
        print(f"     {len(sim_t)} time steps at {len(sim_locs)} locations")

        for loc_m, obs_file in cfg['locations'].items():
            nearest = min(sim_locs, key=lambda x: abs(x - loc_m))
            obs_path = cfg['example_dir'] / obs_file
            if not obs_path.is_file():
                print(f"     WARN: missing {obs_path}")
                continue
            obs_t, obs_c = read_observed_xgr(str(obs_path))
            sim_c = np.asarray(sim['conc'][nearest], dtype=float)

            m = all_metrics(sim_t, sim_c, obs_t, obs_c)
            m['application'] = app_name
            m['location_m']  = loc_m
            all_rows.append(m)
            results_cache[(app_name, loc_m)] = {
                'sim_t': sim_t, 'sim_c': sim_c,
                'obs_t': obs_t, 'obs_c': obs_c,
            }
            print(f"     x={loc_m:>5.0f} m  n={m['n_obs']:>3d}  "
                  f"NSE={m['nse']:+.3f}  KGE={m['kge']:+.3f}  "
                  f"RMSE={m['rmse']:.3g}  peak%={m['peak_err_pct']:+.1f}")

    df = pd.DataFrame(all_rows)
    csv = results_dir / 'gof_summary.csv'
    df.to_csv(csv, index=False)
    print(f"\n  Wrote CSV: {csv.relative_to(REPO_ROOT)}")

    write_latex_table(df, results_dir / 'gof_summary.tex')
    fig_scatter(all_rows, results_cache, results_dir / 'fig_gof_scatter.pdf')
    fig_timeseries(results_cache, results_dir / 'fig_gof_timeseries.pdf')

    # short console summary
    print("\n  === Summary (median across sites, per application) ===")
    for app, sub in df.groupby('application', sort=False):
        print(f"  {app:<28s}  median NSE = {sub['nse'].median():+.3f}  "
              f"median KGE = {sub['kge'].median():+.3f}  "
              f"n sites = {len(sub)}")

    print("\n[G1] done.")


if __name__ == '__main__':
    main()
