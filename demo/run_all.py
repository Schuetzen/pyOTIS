"""
Run ALL PyOTIS demonstration cases (App 1-8) and generate publication-quality
comparison figures.

For each application:
  - Runs the PyOTIS simulation
  - Loads the Fortran OTIS reference data
  - Saves separate CSV files:  pyotis_results.csv  /  fortran_reference.csv
  - Generates a PDF figure identical in style to the paper Supplementary Figures

Usage (from the project root):
    python demo/run_all.py            # run all apps
    python demo/run_all.py 1 3 8      # run only apps 1, 3, 8
"""

import os
import sys
import glob
import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
DEMO_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(DEMO_DIR)
sys.path.insert(0, PROJECT_ROOT)

from otis_python.otis import run_otis
from otis_python.io_utils import read_observed_xgr

EXAMPLES_DIR = os.path.join(PROJECT_ROOT, 'examples')

# ---------------------------------------------------------------------------
# COMMON STYLE  (identical to paper/generate_figures.py)
# ---------------------------------------------------------------------------
plt.rcParams.update({
    'font.family':       'serif',
    'font.serif':        ['Times New Roman', 'DejaVu Serif', 'Computer Modern Roman'],
    'font.size':         10,
    'axes.labelsize':    10,
    'axes.titlesize':    10,
    'xtick.labelsize':   9,
    'ytick.labelsize':   9,
    'legend.fontsize':   8,
    'axes.linewidth':    0.8,
    'lines.linewidth':   1.3,
    'grid.linewidth':    0.4,
    'grid.alpha':        0.4,
    'grid.linestyle':    ':',
    'grid.color':        '0.7',
    'savefig.dpi':       300,
    'savefig.bbox':      'tight',
    'savefig.format':    'pdf',
})

FIG_WIDTH = 5.0
FORTRAN_KW = dict(color='black', linestyle='--', linewidth=1.1,
                   label='Fortran OTIS (reference)')
LEGEND_KW  = dict(frameon=True, framealpha=0.9, edgecolor='0.5')
C = [f'C{i}' for i in range(10)]


def _save_fig(fig, outdir, name):
    path = os.path.join(outdir, name)
    fig.savefig(path, format='pdf', bbox_inches='tight')
    plt.close(fig)
    print(f'    -> {name}')


def _save_csv(path, header, *columns):
    """Save columns to CSV.  Each column is (name, array)."""
    with open(path, 'w') as f:
        f.write(','.join(header) + '\n')
        nrows = len(columns[0][1])
        for i in range(nrows):
            vals = []
            for _, arr in columns:
                vals.append(f'{arr[i]:.8g}' if i < len(arr) else '')
            f.write(','.join(vals) + '\n')


def _find_nearest_xgr(edir, prefix, d, tol=50):
    """Find xgr file whose distance tag is closest to d."""
    best_f, best_diff = None, 1e9
    for f in glob.glob(os.path.join(edir, f'{prefix}.*.xgr')):
        base = os.path.basename(f)
        parts = base.replace('.xgr', '').split('.')
        try:
            fdist = int(parts[-1])
            diff = abs(fdist - d)
            if diff < best_diff:
                best_diff, best_f = diff, f
        except ValueError:
            continue
    return best_f if best_diff < tol else None


# =========================================================================
#  App 1 : Uvas Creek Chloride (conservative)
# =========================================================================
def run_app1():
    print('\n[App 1] Uvas Creek Chloride (Bencala & Walters, 1983)')
    outdir = os.path.join(DEMO_DIR, 'app1')
    os.makedirs(outdir, exist_ok=True)
    edir = os.path.join(EXAMPLES_DIR, 'app1')

    res = run_otis(os.path.join(edir, 'control.inp'))
    times = res['times']
    locs = sorted(res['conc'].keys())

    xgr_map = {38: 38, 105: 105, 281: 281, 433: 433, 619: 619}
    ref = {}
    for d in locs:
        nearest = min(xgr_map, key=lambda k: abs(k - d))
        f = os.path.join(edir, f'cl.out.{xgr_map[nearest]}.xgr')
        if os.path.exists(f):
            t, c = read_observed_xgr(f)
            if len(t): ref[d] = (t, c)

    # --- Save CSVs ---
    hdr = ['Time_hr'] + [f'PyOTIS_{d:.0f}m' for d in locs]
    cols = [('Time_hr', times)] + [(f'{d:.0f}m', res['conc'][d]) for d in locs]
    _save_csv(os.path.join(outdir, 'pyotis_results.csv'), hdr, *cols)

    ref_locs = [d for d in locs if d in ref]
    if ref_locs:
        ref_hdr = ['Time_hr'] + [f'Fortran_{d:.0f}m' for d in ref_locs]
        ref_cols = [('Time_hr', ref[ref_locs[0]][0])]
        for d in ref_locs:
            ref_cols.append((f'{d:.0f}m', ref[d][1]))
        _save_csv(os.path.join(outdir, 'fortran_reference.csv'),
                  ref_hdr, *ref_cols)

    # --- Figure ---
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, 3.2))
    for i, d in enumerate(locs):
        sim = res['conc'][d]
        ax.plot(times[:len(sim)], sim, color=C[i],
                label=f'PyOTIS, $x$ = {d:.0f} m')
        if d in ref:
            ax.plot(*ref[d], color='black', linestyle='--',
                    linewidth=1.1, alpha=0.6)
    ax.plot([], [], **FORTRAN_KW)
    ax.set_xlabel('Time (h)')
    ax.set_ylabel(r'Chloride concentration (mg L$^{-1}$)')
    ax.set_xlim(5, 25); ax.set_ylim(2, 13)
    ax.legend(loc='upper right', ncol=2, **LEGEND_KW)
    ax.grid(True)
    _save_fig(fig, outdir, 'S1_uvas_chloride.pdf')
    print('    Done.')


# =========================================================================
#  App 2 : Uvas Creek Strontium (sorption)
# =========================================================================
def run_app2():
    print('\n[App 2] Uvas Creek Strontium (Bencala, 1983)')
    outdir = os.path.join(DEMO_DIR, 'app2')
    os.makedirs(outdir, exist_ok=True)
    edir = os.path.join(EXAMPLES_DIR, 'app2')

    res = run_otis(os.path.join(edir, 'control.inp'))
    times = res['times']
    locs = sorted(res['conc'].keys())

    xgr_map = {38: 38, 105: 105, 281: 281, 433: 433, 619: 619}
    ref = {}
    for d in locs:
        nearest = min(xgr_map, key=lambda k: abs(k - d))
        f = os.path.join(edir, f'str.out.{xgr_map[nearest]}.xgr')
        if os.path.exists(f):
            t, c = read_observed_xgr(f)
            if len(t): ref[d] = (t, c)

    # --- Save CSVs ---
    hdr = ['Time_hr'] + [f'PyOTIS_{d:.0f}m' for d in locs]
    cols = [('Time_hr', times)] + [(f'{d:.0f}m', res['conc'][d]) for d in locs]
    _save_csv(os.path.join(outdir, 'pyotis_results.csv'), hdr, *cols)

    ref_locs = [d for d in locs if d in ref]
    if ref_locs:
        ref_hdr = ['Time_hr'] + [f'Fortran_{d:.0f}m' for d in ref_locs]
        ref_cols = [('Time_hr', ref[ref_locs[0]][0])]
        for d in ref_locs:
            ref_cols.append((f'{d:.0f}m', ref[d][1]))
        _save_csv(os.path.join(outdir, 'fortran_reference.csv'),
                  ref_hdr, *ref_cols)

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, 3.2))
    for i, d in enumerate(locs):
        sim = res['conc'][d]
        ax.plot(times[:len(sim)], sim, color=C[i],
                label=f'PyOTIS, $x$ = {d:.0f} m')
        if d in ref:
            ax.plot(*ref[d], color='black', linestyle='--',
                    linewidth=1.1, alpha=0.6)
    ax.plot([], [], **FORTRAN_KW)
    ax.set_xlabel('Time (h)')
    ax.set_ylabel(r'Strontium concentration (mg L$^{-1}$)')
    ax.set_xlim(5, 25)
    ax.legend(loc='upper right', ncol=2, **LEGEND_KW)
    ax.grid(True)
    _save_fig(fig, outdir, 'S2_uvas_strontium.pdf')
    print('    Done.')


# =========================================================================
#  App 3 : Runkel Decay Test
# =========================================================================
def run_app3():
    print('\n[App 3] Runkel Decay Test (Runkel, 1998)')
    outdir = os.path.join(DEMO_DIR, 'app3')
    os.makedirs(outdir, exist_ok=True)
    edir = os.path.join(EXAMPLES_DIR, 'app3')

    res = run_otis(os.path.join(edir, 'control.inp'))
    times = res['times']
    locs = sorted(res['conc'].keys())

    ref = {}
    for d in locs:
        f = os.path.join(edir, f'solute.out.{int(round(d))}.xgr')
        if os.path.exists(f):
            t, c = read_observed_xgr(f)
            if len(t): ref[d] = (t, c)

    hdr = ['Time_hr'] + [f'PyOTIS_{d:.0f}m' for d in locs]
    cols = [('Time_hr', times)] + [(f'{d:.0f}m', res['conc'][d]) for d in locs]
    _save_csv(os.path.join(outdir, 'pyotis_results.csv'), hdr, *cols)

    ref_locs = [d for d in locs if d in ref]
    if ref_locs:
        ref_hdr = ['Time_hr'] + [f'Fortran_{d:.0f}m' for d in ref_locs]
        ref_cols = [('Time_hr', ref[ref_locs[0]][0])]
        for d in ref_locs:
            ref_cols.append((f'{d:.0f}m', ref[d][1]))
        _save_csv(os.path.join(outdir, 'fortran_reference.csv'),
                  ref_hdr, *ref_cols)

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, 3.2))
    for i, d in enumerate(locs):
        sim = res['conc'][d]
        ax.plot(times[:len(sim)], sim, color=C[i],
                label=f'PyOTIS, $x$ = {d:.0f} m')
        if d in ref:
            ax.plot(*ref[d], color='black', linestyle='--',
                    linewidth=1.1, alpha=0.6)
    ax.plot([], [], **FORTRAN_KW)
    ax.set_xlabel('Time (h)')
    ax.set_ylabel('Concentration (dimensionless)')
    ax.legend(loc='upper right', **LEGEND_KW)
    ax.grid(True)
    _save_fig(fig, outdir, 'S3_decay_test.pdf')
    print('    Done.')


# =========================================================================
#  App 4 : Huey Creek Lithium (unsteady flow)
# =========================================================================
def run_app4():
    print('\n[App 4] Huey Creek Lithium (McKnight et al., 1999)')
    outdir = os.path.join(DEMO_DIR, 'app4')
    os.makedirs(outdir, exist_ok=True)
    edir = os.path.join(EXAMPLES_DIR, 'app4')

    res = run_otis(os.path.join(edir, 'control.inp'))
    times = res['times']
    locs = sorted(res['conc'].keys())

    ref = {}
    for d in locs:
        f = _find_nearest_xgr(edir, 'solute.out', d, tol=5)
        if f:
            t, c = read_observed_xgr(f)
            if len(t): ref[d] = (t, c)

    hdr = ['Time_hr'] + [f'PyOTIS_{d:.0f}m' for d in locs]
    cols = [('Time_hr', times)] + [(f'{d:.0f}m', res['conc'][d]) for d in locs]
    _save_csv(os.path.join(outdir, 'pyotis_results.csv'), hdr, *cols)

    ref_locs = [d for d in locs if d in ref]
    if ref_locs:
        ref_hdr = ['Time_hr'] + [f'Fortran_{d:.0f}m' for d in ref_locs]
        ref_cols = [('Time_hr', ref[ref_locs[0]][0])]
        for d in ref_locs:
            ref_cols.append((f'{d:.0f}m', ref[d][1]))
        _save_csv(os.path.join(outdir, 'fortran_reference.csv'),
                  ref_hdr, *ref_cols)

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, 3.2))
    for i, d in enumerate(locs):
        sim = res['conc'][d]
        ax.plot(times[:len(sim)], sim, color=C[i],
                label=f'PyOTIS, $x$ = {d:.0f} m')
        if d in ref:
            ax.plot(*ref[d], color='black', linestyle='--',
                    linewidth=1.1, alpha=0.6)
    ax.plot([], [], **FORTRAN_KW)
    ax.set_xlabel('Time (h)')
    ax.set_ylabel(r'Lithium concentration (mg L$^{-1}$)')
    ax.legend(loc='upper right', ncol=2, **LEGEND_KW)
    ax.grid(True)
    _save_fig(fig, outdir, 'S4_huey_lithium.pdf')
    print('    Done.')


# =========================================================================
#  App 5 : Clackamas River Rhodamine WT
# =========================================================================
def run_app5():
    print('\n[App 5] Clackamas River Rhodamine WT (Runkel, 1998)')
    outdir = os.path.join(DEMO_DIR, 'app5')
    os.makedirs(outdir, exist_ok=True)
    edir = os.path.join(EXAMPLES_DIR, 'app5', 'run3')

    res = run_otis(os.path.join(edir, 'control.inp'))
    times = res['times']
    locs = sorted(res['conc'].keys())

    ref = {}
    for d in locs:
        f = _find_nearest_xgr(edir, 'solute.out', d)
        if f:
            t, c = read_observed_xgr(f)
            if len(t): ref[d] = (t, c)

    hdr = ['Time_hr'] + [f'PyOTIS_{d:.0f}m' for d in locs]
    cols = [('Time_hr', times)] + [(f'{d:.0f}m', res['conc'][d]) for d in locs]
    _save_csv(os.path.join(outdir, 'pyotis_results.csv'), hdr, *cols)

    ref_locs = [d for d in locs if d in ref]
    if ref_locs:
        ref_hdr = ['Time_hr'] + [f'Fortran_{d:.0f}m' for d in ref_locs]
        ref_cols = [('Time_hr', ref[ref_locs[0]][0])]
        for d in ref_locs:
            ref_cols.append((f'{d:.0f}m', ref[d][1]))
        _save_csv(os.path.join(outdir, 'fortran_reference.csv'),
                  ref_hdr, *ref_cols)

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, 3.2))
    for i, d in enumerate(locs):
        sim = res['conc'][d]
        ax.plot(times[:len(sim)], sim, color=C[i],
                label=f'PyOTIS, $x$ = {d:.0f} m')
        if d in ref:
            ax.plot(*ref[d], color='black', linestyle='--',
                    linewidth=1.1, alpha=0.6)
    ax.plot([], [], **FORTRAN_KW)
    ax.set_xlabel('Time (h)')
    ax.set_ylabel(r'Rhodamine WT concentration (mg L$^{-1}$)')
    ax.legend(loc='upper right', ncol=2, **LEGEND_KW)
    ax.grid(True)
    _save_fig(fig, outdir, 'S5_clackamas_rhodamine.pdf')
    print('    Done.')


# =========================================================================
#  App 6 : St. Kevin Gulch Iron (steady-state spatial profile)
# =========================================================================
def run_app6():
    print('\n[App 6] St. Kevin Gulch Iron (Broshears et al., 1993)')
    outdir = os.path.join(DEMO_DIR, 'app6')
    os.makedirs(outdir, exist_ok=True)
    edir = os.path.join(EXAMPLES_DIR, 'app6')

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, 3.2))

    all_results = {}
    for dname, label, ls, clr in [('run3', 'with decay', '-', C[0]),
                                    ('otis', 'conservative', '--', C[1])]:
        ctrl = os.path.join(edir, dname, 'control.inp')
        if not os.path.exists(ctrl):
            continue
        try:
            res = run_otis(ctrl)
            locs = sorted(res['conc'].keys())
            conc_last = np.array([res['conc'][loc][-1] for loc in locs])
            locs_arr = np.array(locs)
            all_results[dname] = (locs_arr, conc_last)
            ax.plot(locs_arr, conc_last, linestyle=ls, color=clr,
                    label=f'PyOTIS ({label})')
        except Exception as e:
            print(f'    Warning: {dname} failed: {e}')

    # Fortran reference (run3 only)
    ref_d, ref_c = None, None
    xgr = os.path.join(edir, 'run3', 'fe.out.xgr')
    if os.path.exists(xgr):
        ref_d, ref_c = read_observed_xgr(xgr)
        if len(ref_d):
            ax.plot(ref_d, ref_c, **FORTRAN_KW)

    ax.set_xlabel('Distance (m)')
    ax.set_ylabel(r'Iron concentration (mg L$^{-1}$)')
    ax.legend(loc='best', **LEGEND_KW)
    ax.grid(True)
    _save_fig(fig, outdir, 'S6_stkevin_iron.pdf')

    # Save CSVs
    if 'run3' in all_results:
        locs_arr, conc_decay = all_results['run3']
        hdr_py = ['Distance_m', 'PyOTIS_decay']
        cols_py = [('dist', locs_arr), ('decay', conc_decay)]
        if 'otis' in all_results:
            hdr_py.append('PyOTIS_conservative')
            cols_py.append(('cons', all_results['otis'][1]))
        _save_csv(os.path.join(outdir, 'pyotis_results.csv'), hdr_py, *cols_py)

    if ref_d is not None and len(ref_d):
        _save_csv(os.path.join(outdir, 'fortran_reference.csv'),
                  ['Distance_m', 'Fortran_Fe'],
                  ('dist', ref_d), ('fe', ref_c))

    print('    Done.')


# =========================================================================
#  App 7 : Green Creek Multi-solute
# =========================================================================
def run_app7():
    print('\n[App 7] Green Creek Nutrients (McKnight & Duff, 1995)')
    outdir = os.path.join(DEMO_DIR, 'app7')
    os.makedirs(outdir, exist_ok=True)

    # Load observed data
    obs = {}
    obs_csv = os.path.join(outdir, 'green_chl_no3_po4.csv')
    if os.path.exists(obs_csv):
        with open(obs_csv) as f:
            f.readline()
            for line in f:
                parts = line.strip().split(',')
                dist = int(parts[0])
                time = float(parts[1])
                chl = float(parts[2]) if parts[2] else np.nan
                po4 = float(parts[3]) if parts[3] else np.nan
                no3 = float(parts[4]) if parts[4] else np.nan
                if dist not in obs:
                    obs[dist] = {'time': [], 'chl': [], 'no3': [], 'po4': []}
                obs[dist]['time'].append(time)
                obs[dist]['chl'].append(chl)
                obs[dist]['no3'].append(no3)
                obs[dist]['po4'].append(po4)
        for d in obs:
            for k in obs[d]:
                obs[d][k] = np.array(obs[d][k])

    # Load Fortran simulated reference
    ref = {}
    ref_csv = os.path.join(outdir, 'green_simulated_chl_no3_po4.csv')
    if os.path.exists(ref_csv):
        with open(ref_csv) as f:
            f.readline()
            for line in f:
                parts = line.strip().split(',')
                dist = int(parts[0])
                time = float(parts[1])
                vals = [float(p) for p in parts[2:]]
                if dist not in ref:
                    ref[dist] = {k: [] for k in ['time', 'chl', 'po4_con',
                                                  'po4_dec', 'no3_con', 'no3_dec']}
                ref[dist]['time'].append(time)
                ref[dist]['chl'].append(vals[0])
                ref[dist]['po4_con'].append(vals[1])
                ref[dist]['po4_dec'].append(vals[2])
                ref[dist]['no3_con'].append(vals[3])
                ref[dist]['no3_dec'].append(vals[4])
        for d in ref:
            for k in ref[d]:
                ref[d][k] = np.array(ref[d][k])

    # Run 5 simulations
    runs = {
        'cl':      os.path.join(outdir, 'cl', 'control.inp'),
        'no3_con': os.path.join(outdir, 'no3', 'conser', 'control.inp'),
        'no3_dec': os.path.join(outdir, 'no3', 'decay', 'control.inp'),
        'po4_con': os.path.join(outdir, 'po4', 'conser', 'control.inp'),
        'po4_dec': os.path.join(outdir, 'po4', 'decay', 'control.inp'),
    }
    results = {}
    for name, ctrl in runs.items():
        if os.path.exists(ctrl):
            print(f'    Running {name} ...')
            results[name] = run_otis(ctrl)

    if not results:
        print('    Warning: no simulations ran, skipping')
        return

    prt_locs = sorted(results['cl']['conc'].keys())
    obs_dists = sorted(obs.keys()) if obs else []
    loc_map = {od: min(prt_locs, key=lambda x: abs(x - od)) for od in obs_dists}

    # Save PyOTIS results CSV
    t_arr = results['cl']['times']
    py_hdr = ['Distance_m', 'Time_hr', 'Cl', 'NO3_conservative', 'NO3_decay',
              'PO4_conservative', 'PO4_decay']
    py_path = os.path.join(outdir, 'pyotis_results.csv')
    with open(py_path, 'w') as f:
        f.write(','.join(py_hdr) + '\n')
        for sl in prt_locs:
            for i in range(len(t_arr)):
                vals = [f'{sl:.0f}', f'{t_arr[i]:.5f}']
                for key in ['cl', 'no3_con', 'no3_dec', 'po4_con', 'po4_dec']:
                    if key in results:
                        arr = results[key]['conc'][sl]
                        vals.append(f'{arr[i]:.8g}' if i < len(arr) else '')
                    else:
                        vals.append('')
                f.write(','.join(vals) + '\n')

    # 3-panel figure
    fig, axes = plt.subplots(3, 1, figsize=(FIG_WIDTH, 7.5), sharex=True)
    solute_info = [
        ('chl', r'Chloride concentration ($\mu$mol L$^{-1}$)', 'cl', None),
        ('no3', r'Nitrate concentration ($\mu$mol L$^{-1}$)', 'no3_con', 'no3_dec'),
        ('po4', r'Phosphate concentration ($\mu$mol L$^{-1}$)', 'po4_con', 'po4_dec'),
    ]

    for row, (obs_key, ylabel, con_key, dec_key) in enumerate(solute_info):
        ax = axes[row]
        for idx, od in enumerate(obs_dists):
            sl = loc_map[od]
            clr = C[idx % 5]
            t_sim = results[con_key]['times']
            c_sim = results[con_key]['conc'][sl]
            if dec_key is None:
                ax.plot(t_sim[:len(c_sim)], c_sim, color=clr, label=f'{od} m')
            else:
                ax.plot(t_sim[:len(c_sim)], c_sim, color=clr,
                        linestyle='--', linewidth=1.0, alpha=0.5)
                c_dec = results[dec_key]['conc'][sl]
                ax.plot(t_sim[:len(c_dec)], c_dec, color=clr, label=f'{od} m')

            if od in obs:
                mask = ~np.isnan(obs[od][obs_key])
                if np.any(mask):
                    ax.plot(obs[od]['time'][mask], obs[od][obs_key][mask],
                            'o', color=clr, markersize=3, markerfacecolor='none',
                            markeredgewidth=0.8)

            if od in ref and row == 0:
                ax.plot(ref[od]['time'], ref[od]['chl'],
                        color='black', linestyle='--', linewidth=1.1, alpha=0.6)
            elif od in ref and dec_key is not None:
                ax.plot(ref[od]['time'], ref[od][f'{obs_key}_dec'],
                        color='black', linestyle='--', linewidth=1.1, alpha=0.6)

        if row == 0:
            ax.plot([], [], **FORTRAN_KW)
        ax.set_ylabel(ylabel)
        ax.legend(loc='upper right', ncol=2, **LEGEND_KW)
        ax.grid(True)

    axes[-1].set_xlabel('Time (h)')
    fig.align_ylabels(axes)
    fig.tight_layout()
    _save_fig(fig, outdir, 'S7_green_creek.pdf')
    print('    Done.')


# =========================================================================
#  App 8 : E-OTIS Kielstau River (BTC + multi-species)
# =========================================================================
def run_app8():
    print('\n[App 8] E-OTIS Kielstau River (Femeena et al., 2020)')
    outdir = os.path.join(DEMO_DIR, 'app8')
    os.makedirs(outdir, exist_ok=True)

    try:
        import pandas as pd
        from otis_python.eotis import run_eotis, run_eotis_conservative
        from otis_python.eotis_reactions import (
            ReachParams, BackgroundConc, ReactionParams)
    except ImportError as e:
        print(f'    Skipping: {e}')
        return

    # Observed data
    xls = os.path.join(PROJECT_ROOT, 'E-OTIS', 'InputData.xlsx')
    obs_cons_t = obs_cons_c = obs_po4_t = obs_po4_c = None
    if os.path.exists(xls):
        try:
            df = pd.read_excel(xls, 'ObservedData')
            obs_cons_t = df['Time (s)'].dropna().values
            obs_cons_c = df['Conservative Tracer Concentration'].dropna().values
            obs_po4_t = df['Time (s).1'].dropna().values
            obs_po4_c = df['Reactive Tracer Concentration'].dropna().values
        except Exception:
            pass

    reach = ReachParams(reach_length=140.0, depth=0.32, discharge=0.306,
                        daylength=12.0, radiation=10.0, temperature=9.5)
    bg = BackgroundConc(algae=5.95, do=7.0, nh3n=0.1, no2n=0.05, no3n=4.0,
                        dissp=0.27, cbod=0.0, orgn=0.0, orgp=0.0)
    rp = ReactionParams()

    A, As, D, alpha = 0.5972, 0.1868, 0.1115, 0.009010
    dx, dt, T_total = 5.0, 1.0, 900.0
    cons_mass, po4p_mass, V_inj, tin = 8000.0, 250.0 * 31.0 / 136.0, 30.0, 3

    # Conservative tracer
    cons_res = run_eotis_conservative(
        dx=dx, dt=dt, T_total=T_total,
        injection_mass=cons_mass, injection_volume=V_inj,
        injection_duration=tin, A=A, As=As, D=D, alpha=alpha,
        reach=reach, bg_conc=263.74)

    x = cons_res['x']
    t = cons_res['t']
    obs_idx = np.argmin(np.abs(x - 140.0))
    t_min = t / 60.0

    # Reactive PO4
    po4_react = run_eotis(
        dx=dx, dt=dt, T_total=T_total,
        injection_mass=po4p_mass, injection_volume=V_inj,
        injection_duration=tin, A=A, As=As, D=D, alpha=alpha,
        injection_species='dissp', reach=reach, bg=bg, rp=rp)

    # Conservative PO4 (no reactions)
    po4_cons = run_eotis(
        dx=dx, dt=dt, T_total=T_total,
        injection_mass=po4p_mass, injection_volume=V_inj,
        injection_duration=tin, A=A, As=As, D=D, alpha=alpha,
        injection_species='dissp', reach=reach,
        bg=BackgroundConc(algae=0, do=bg.do, nh3n=0, no2n=0, no3n=0,
                          dissp=bg.dissp, cbod=0, orgn=0, orgp=0),
        rp=ReactionParams(mumax=0, rhoq=0, bc1=0, bc2=0, bc3=0, bc4=0,
                          rs1=0, rs2=0, rs3=0, rs4=0, rs5=0,
                          rk1=0, rk2=0, rk3=0, rk4=0))

    sim_cons = cons_res['mc'][obs_idx, :]
    sim_po4_react = po4_react['mc']['dissp'][obs_idx, :]
    sim_po4_cons = po4_cons['mc']['dissp'][obs_idx, :]

    # --- Save CSVs ---
    # PyOTIS results
    py_hdr = ['Time_min', 'Conservative_tracer', 'PO4P_reactive', 'PO4P_conservative']
    _save_csv(os.path.join(outdir, 'pyotis_results.csv'), py_hdr,
              ('t', t_min), ('cons', sim_cons),
              ('po4r', sim_po4_react), ('po4c', sim_po4_cons))

    # Observed data as "reference"
    if obs_cons_t is not None:
        # Pad to same length
        max_n = max(len(obs_cons_t), len(obs_po4_t))
        cons_t_pad = np.full(max_n, np.nan)
        cons_c_pad = np.full(max_n, np.nan)
        po4_t_pad = np.full(max_n, np.nan)
        po4_c_pad = np.full(max_n, np.nan)
        cons_t_pad[:len(obs_cons_t)] = obs_cons_t
        cons_c_pad[:len(obs_cons_c)] = obs_cons_c
        po4_t_pad[:len(obs_po4_t)] = obs_po4_t
        po4_c_pad[:len(obs_po4_c)] = obs_po4_c
        with open(os.path.join(outdir, 'observed_reference.csv'), 'w') as f:
            f.write('ConsTime_s,ConsConc_mgL,PO4Time_s,PO4Conc_mgL\n')
            for i in range(max_n):
                f.write(f'{cons_t_pad[i]:.4g},{cons_c_pad[i]:.6g},'
                        f'{po4_t_pad[i]:.4g},{po4_c_pad[i]:.6g}\n')

    # --- S8: Two-panel BTC figure ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(FIG_WIDTH * 2, 3.2))

    ax1.plot(t_min, sim_cons, color=C[0], label='PyOTIS E-OTIS')
    if obs_cons_t is not None:
        ax1.plot(obs_cons_t / 60.0, obs_cons_c, 's', color=C[1], markersize=3,
                 markerfacecolor='none', markeredgewidth=0.8, label='Observed')
    ax1.set_xlabel('Time since injection (min)')
    ax1.set_ylabel(r'Conservative tracer concentration (mg L$^{-1}$)')
    ax1.legend(**LEGEND_KW)
    ax1.grid(True)

    ax2.plot(t_min, sim_po4_react, color=C[0], label='E-OTIS (with reactions)')
    ax2.plot(t_min, sim_po4_cons, color=C[3], linestyle='--',
             label='Conservative (no reactions)')
    if obs_po4_t is not None:
        ax2.plot(obs_po4_t / 60.0, obs_po4_c, 's', color=C[1], markersize=3,
                 markerfacecolor='none', markeredgewidth=0.8, label='Observed')
    ax2.set_xlabel('Time since injection (min)')
    ax2.set_ylabel(r'PO$_4$-P concentration (mg L$^{-1}$)')
    ax2.legend(**LEGEND_KW)
    ax2.grid(True)

    fig.tight_layout()
    _save_fig(fig, outdir, 'S8_eotis_kielstau.pdf')

    # --- S9: Multi-species response ---
    fig, axes = plt.subplots(2, 2, figsize=(FIG_WIDTH * 2, 5.0))
    species_plot = [
        ('dissp', r'Dissolved P concentration (mg L$^{-1}$)',  axes[0, 0]),
        ('algae', r'Algal biomass, Chl-$a$ (mg L$^{-1}$)',    axes[0, 1]),
        ('do',    r'Dissolved oxygen (mg L$^{-1}$)',           axes[1, 0]),
        ('no3n',  r'NO$_3$-N concentration (mg L$^{-1}$)',     axes[1, 1]),
    ]

    # Save multi-species CSV
    ms_hdr = ['Time_min']
    ms_cols = [('t', t_min)]
    for sp, ylabel, ax in species_plot:
        mc = po4_react['mc'][sp][obs_idx, :]
        sz = po4_react['sz'][sp][obs_idx, :]
        ax.plot(t_min, mc, color=C[0], label='Main channel')
        ax.plot(t_min, sz, color=C[3], linestyle='--', label='Storage zone')
        ax.set_xlabel('Time (min)')
        ax.set_ylabel(ylabel)
        ax.legend(**LEGEND_KW)
        ax.grid(True)
        ms_hdr += [f'{sp}_main', f'{sp}_storage']
        ms_cols += [(f'{sp}_mc', mc), (f'{sp}_sz', sz)]

    _save_csv(os.path.join(outdir, 'pyotis_multispecies.csv'), ms_hdr, *ms_cols)

    fig.tight_layout()
    _save_fig(fig, outdir, 'S9_eotis_multispecies.pdf')
    print('    Done.')


# =========================================================================
#  MAIN
# =========================================================================
ALL_APPS = {
    1: run_app1, 2: run_app2, 3: run_app3, 4: run_app4,
    5: run_app5, 6: run_app6, 7: run_app7, 8: run_app8,
}

if __name__ == '__main__':
    # Parse optional app numbers from command line
    if len(sys.argv) > 1:
        app_nums = [int(a) for a in sys.argv[1:] if a.isdigit()]
    else:
        app_nums = sorted(ALL_APPS.keys())

    print('=' * 60)
    print('  PyOTIS Demonstration Suite')
    print(f'  Running applications: {app_nums}')
    print('=' * 60)

    for n in app_nums:
        if n in ALL_APPS:
            ALL_APPS[n]()
        else:
            print(f'\n  Unknown application: {n}')

    print('\n' + '=' * 60)
    print('  All requested demos complete.')
    print('  Results in: demo/app1/ ... demo/app8/')
    print('=' * 60)
