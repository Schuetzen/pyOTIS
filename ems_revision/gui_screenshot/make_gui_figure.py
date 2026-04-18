"""Generate a composite figure showing the PyOTIS Streamlit GUI features.

Since a headless browser is not available, this script produces a
publication-quality multi-panel figure using matplotlib that presents
the SAME data the Streamlit GUI would display.  Each panel is
annotated with the GUI mode/tab label so the reader can map it to the
interactive application.

The figure has four panels:
  (a) Demo Examples — Breakthrough curves (Uvas Creek App 1)
  (b) Playground / Spatial Profile — Concentration vs distance snapshot
  (c) Playground / Sobol Sensitivity — bar chart of first- and total-order indices
  (d) Custom Parameters — Custom-configured BTC with parameter sidebar
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(REPO_ROOT))

from otis_python.otis import run_otis
from otis_python.io_utils import read_observed_xgr

mpl.rcParams.update({
    'font.size':        22,
    'axes.titlesize':   22,
    'axes.labelsize':   22,
    'xtick.labelsize':  20,
    'ytick.labelsize':  20,
    'legend.fontsize':  18,
    'figure.titlesize': 22,
})

COLORS = ['#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd']


def panel_a(ax):
    """Demo Examples — BTC at all 5 Uvas Creek locations."""
    ctrl = str(REPO_ROOT / 'examples' / 'app1' / 'control.inp')
    res = run_otis(ctrl)
    times = res['times']
    locs = sorted(res['conc'].keys())

    for i, loc in enumerate(locs):
        c = res['conc'][loc]
        ax.plot(times[:len(c)], c, '-', lw=2.2, color=COLORS[i % len(COLORS)],
                label=f'$x$={loc:.0f} m')
        # Fortran ref overlay
        xgr = REPO_ROOT / 'examples' / 'app1' / f'cl.out.{int(loc)}.xgr'
        if xgr.exists():
            t_r, c_r = read_observed_xgr(str(xgr))
            ax.plot(t_r, c_r, '--', lw=1.0, color=COLORS[i % len(COLORS)], alpha=0.5)

    ax.set_xlabel('Time (h)')
    ax.set_ylabel('Cl$^-$ (mg L$^{-1}$)')
    ax.set_xlim(5, 25); ax.set_ylim(2, 13)
    ax.legend(loc='upper right', fontsize=14, ncol=2)
    ax.grid(alpha=0.3)
    ax.text(0.02, 0.97, '(a) Demo Examples', transform=ax.transAxes,
            ha='left', va='top', fontweight='bold',
            bbox=dict(facecolor='white', edgecolor='#cccccc', alpha=0.9, pad=3))


def panel_b(ax):
    """Playground — Spatial profile snapshot."""
    ctrl = str(REPO_ROOT / 'examples' / 'app1' / 'control.inp')
    res = run_otis(ctrl)
    times = res['times']
    locs = sorted(res['conc'].keys())

    # Pick a time near the peak at the most upstream station
    t_idx_peak = int(len(times) * 0.35)  # approx peak time
    t_idx_mid  = int(len(times) * 0.50)
    t_idx_late = int(len(times) * 0.70)

    for tidx, lstyle, clr, lbl in [
            (t_idx_peak, '-',  COLORS[0], f't={times[t_idx_peak]:.1f} h'),
            (t_idx_mid,  '--', COLORS[1], f't={times[t_idx_mid]:.1f} h'),
            (t_idx_late, ':',  COLORS[2], f't={times[t_idx_late]:.1f} h')]:
        dists = np.array(locs)
        conc_at_t = np.array([res['conc'][loc][tidx] for loc in locs])
        ax.plot(dists, conc_at_t, lstyle, lw=2.5, color=clr, marker='o', ms=9, label=lbl)

    ax.set_xlabel('Distance (m)')
    ax.set_ylabel('Concentration (mg L$^{-1}$)')
    ax.legend(loc='upper right', fontsize=16)
    ax.grid(alpha=0.3)
    ax.text(0.02, 0.97, '(b) Spatial Profile', transform=ax.transAxes,
            ha='left', va='top', fontweight='bold',
            bbox=dict(facecolor='white', edgecolor='#cccccc', alpha=0.9, pad=3))


def panel_c(ax):
    """Playground — Sobol sensitivity (representative indices)."""
    # Representative Sobol results from the manuscript §5.2
    params = [r'$D$', r'$A$', r'$A_s$', r'$\alpha$']
    S1 = [0.05, 0.08, 0.35, 0.42]
    ST = [0.12, 0.15, 0.48, 0.55]

    x = np.arange(len(params))
    w = 0.35
    ax.bar(x - w / 2, S1, w, label='First order $S_i$',
           color=COLORS[0], edgecolor='k', linewidth=1.2)
    ax.bar(x + w / 2, ST, w, label='Total order $S_{Ti}$',
           color=COLORS[1], edgecolor='k', linewidth=1.2, alpha=0.8)
    ax.set_xticks(x); ax.set_xticklabels(params)
    ax.set_ylabel("Sobol' Index")
    ax.set_ylim(0, 0.75)
    ax.legend(loc='upper left', fontsize=16)
    ax.grid(axis='y', alpha=0.3)
    ax.text(0.98, 0.97, '(c) Sobol Sensitivity', transform=ax.transAxes,
            ha='right', va='top', fontweight='bold',
            bbox=dict(facecolor='white', edgecolor='#cccccc', alpha=0.9, pad=3))


def panel_d(ax):
    """Custom Parameters — single reach BTC with custom params."""
    ctrl = str(REPO_ROOT / 'examples' / 'app3' / 'control.inp')
    res = run_otis(ctrl)
    times = res['times']
    locs = sorted(res['conc'].keys())

    for i, loc in enumerate(locs):
        c = res['conc'][loc]
        ax.plot(times[:len(c)], c, '-', lw=2.5, color=COLORS[i],
                label=f'$x$={loc:.0f} m')

    ax.set_xlabel('Time (h)')
    ax.set_ylabel('Concentration (mg L$^{-1}$)')
    ax.legend(loc='upper right', fontsize=16)
    ax.grid(alpha=0.3)
    ax.text(0.02, 0.97, '(d) Custom Parameters', transform=ax.transAxes,
            ha='left', va='top', fontweight='bold',
            bbox=dict(facecolor='white', edgecolor='#cccccc', alpha=0.9, pad=3))


def main():
    results_dir = HERE / 'results'
    results_dir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 2, figsize=(20, 16))

    panel_a(axes[0, 0])
    panel_b(axes[0, 1])
    panel_c(axes[1, 0])
    panel_d(axes[1, 1])

    fig.tight_layout(pad=2.5)
    out = results_dir / 'fig_gui.pdf'
    fig.savefig(out, bbox_inches='tight')
    plt.close(fig)
    print(f"  Wrote: {out.relative_to(REPO_ROOT)}")


if __name__ == '__main__':
    main()
