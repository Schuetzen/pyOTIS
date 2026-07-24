"""
Sobol sensitivity analysis for App1 (Uvas Creek Cl).

Parameters varied: D (dispersion), A_s (storage-zone area), alpha (exchange coeff.)
                   all for reach 3, +/-30% around calibrated values.
Output metric:     peak concentration at x = 619 m (print location 618.5).
"""

import os, sys, shutil, tempfile
import numpy as np
import pandas as pd

# ── project root on sys.path ------------------------------------------------
PROJECT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir, os.pardir, os.pardir))
sys.path.insert(0, PROJECT)

from SALib.sample import sobol as sobol_sample
from SALib.analyze import sobol as sobol_analyze
from pyotis.otis import run_otis

# ── calibrated values (reach 3) ---------------------------------------------
D_cal    = 0.24
As_cal   = 0.36
alpha_cal = 3.0e-5

# ── Sobol problem definition -------------------------------------------------
problem = {
    'num_vars': 3,
    'names': [r'$D$', r'$A_s$', r'$\alpha$'],
    'bounds': [
        [D_cal * 0.70,     D_cal * 1.30],
        [As_cal * 0.70,    As_cal * 1.30],
        [alpha_cal * 0.70, alpha_cal * 1.30],
    ],
}

N = 64  # base sample size  →  N*(2p+2) = 512 model evaluations

# ── helper: rewrite params.inp with new reach-3 values ----------------------
APP1_DIR = os.path.join(PROJECT, 'examples', 'app1')

def _modify_params(dst_dir, D, As, alpha):
    """Copy App1 inputs to *dst_dir* and patch reach 3 in params.inp."""
    # copy everything
    for fn in os.listdir(APP1_DIR):
        src = os.path.join(APP1_DIR, fn)
        if os.path.isfile(src):
            shutil.copy2(src, dst_dir)

    params_path = os.path.join(dst_dir, 'params.inp')
    with open(params_path, 'r') as f:
        lines = f.readlines()

    # Reach physical-param lines are lines 29-33 (1-indexed) = indices 28-32
    # Reach 3 is the third data line = index 30 (line 31)
    # Format: NSEG  RCHLEN  DISP  AREA2  ALPHA
    lines[30] = f'176  176.0        {D:<13.6g}{As:<13.6g}{alpha:.6e}\n'

    with open(params_path, 'w') as f:
        f.writelines(lines)


def _run_single(params_vec):
    """Run OTIS with a parameter vector [D, As, alpha] and return peak conc at ~619 m."""
    D, As, alpha = params_vec
    tmp = tempfile.mkdtemp(prefix='sobol_')
    try:
        _modify_params(tmp, D, As, alpha)
        ctrl = os.path.join(tmp, 'control.inp')
        res = run_otis(ctrl, output_dir=tmp)
        # use the last print location (closest to 619 m)
        last_loc = max(res['conc'].keys())
        conc = res['conc'][last_loc]
        return float(np.max(conc))
    except Exception:
        return np.nan
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ── main ---------------------------------------------------------------------
def main():
    print(f'Generating Saltelli samples  (N={N}, p={problem["num_vars"]}) ...')
    X = sobol_sample.sample(problem, N, calc_second_order=False)
    n_runs = X.shape[0]
    print(f'Total model evaluations: {n_runs}')

    Y = np.empty(n_runs)
    for i in range(n_runs):
        Y[i] = _run_single(X[i])
        if (i + 1) % 100 == 0 or i == n_runs - 1:
            print(f'  completed {i + 1}/{n_runs}')

    print('\nRunning Sobol analysis ...')
    Si = sobol_analyze.analyze(problem, Y, calc_second_order=False,
                              num_resamples=1000, conf_level=0.95)

    # ── build results table ---------------------------------------------------
    names_plain = ['$D$', '$A_s$', '$\\alpha$']
    df = pd.DataFrame({
        'Parameter': names_plain,
        'S1':       Si['S1'],
        'S1_lo':    Si['S1_conf'][:, 0] if Si['S1_conf'].ndim == 2 else Si['S1'] - Si['S1_conf'],
        'S1_hi':    Si['S1_conf'][:, 1] if Si['S1_conf'].ndim == 2 else Si['S1'] + Si['S1_conf'],
        'ST':       Si['ST'],
        'ST_lo':    Si['ST_conf'][:, 0] if Si['ST_conf'].ndim == 2 else Si['ST'] - Si['ST_conf'],
        'ST_hi':    Si['ST_conf'][:, 1] if Si['ST_conf'].ndim == 2 else Si['ST'] + Si['ST_conf'],
    })

    # ── print to console ------------------------------------------------------
    print('\n=== Sobol Sensitivity Indices (peak conc @ 619 m) ===')
    print(df.to_string(index=False))

    # ── write CSV -------------------------------------------------------------
    out_dir = os.path.join(os.path.dirname(__file__), 'results')
    os.makedirs(out_dir, exist_ok=True)

    csv_path = os.path.join(out_dir, 'sobol_table.csv')
    df.to_csv(csv_path, index=False)
    print(f'\nCSV  written to {csv_path}')

    # ── write LaTeX (booktabs) ------------------------------------------------
    tex_path = os.path.join(out_dir, 'sobol_table.tex')

    # Format helper
    def _fmt(v):
        return f'{v:.4f}'

    with open(tex_path, 'w') as f:
        f.write('\\begin{table}[htbp]\n')
        f.write('\\centering\n')
        f.write('\\caption{Sobol\\' + "'" + ' sensitivity indices for peak concentration at $x=619$\\,m '
                '(Uvas Creek Cl, App~1).  $S_1$: first-order; $S_T$: total-order.  '
                '95\\% bootstrap confidence intervals in brackets.}\n')
        f.write('\\label{tab:sobol}\n')
        f.write('\\begin{tabular}{lcc}\n')
        f.write('\\toprule\n')
        f.write('Parameter & $S_1$ & $S_T$ \\\\\n')
        f.write('\\midrule\n')
        for _, row in df.iterrows():
            par = row['Parameter']
            s1  = _fmt(row['S1'])
            s1ci = f"[{_fmt(row['S1_lo'])}, {_fmt(row['S1_hi'])}]"
            st  = _fmt(row['ST'])
            stci = f"[{_fmt(row['ST_lo'])}, {_fmt(row['ST_hi'])}]"
            f.write(f'{par} & {s1} {s1ci} & {st} {stci} \\\\\n')
        f.write('\\bottomrule\n')
        f.write('\\end{tabular}\n')
        f.write('\\end{table}\n')

    print(f'TeX  written to {tex_path}')


if __name__ == '__main__':
    main()
