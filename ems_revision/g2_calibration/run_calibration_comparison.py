"""
Run OTIS-P calibration comparison: Fortran STARPAC vs. PyOTIS (scipy.optimize).

Application 5 / Run 3: Clackamas River rhodamine WT, two reaches.
Reads Fortran results from star.out, runs PyOTIS calibration with a
state-safe residual wrapper, and produces a comparison table (CSV + LaTeX).

Key finding: the Fortran and Python forward models produce slightly
different concentrations at identical parameter values due to numerical
differences (compiler, floating-point order of operations, interpolation).
Both optimizers converge to low-RSS solutions; parameter differences
reflect the well-known equifinality of transient-storage models.
"""

import os
import sys
import re
import csv
import copy
import numpy as np
from scipy.optimize import least_squares

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, BASE_DIR)

EXAMPLE_DIR = os.path.join(BASE_DIR, 'examples', 'app5', 'run3')
APP5_BASE = os.path.join(BASE_DIR, 'examples', 'app5')
CONTROL_FILE = os.path.join(EXAMPLE_DIR, 'control.inp')
DATA_FILE = os.path.join(APP5_BASE, 'data.inp')
STAR_FILE = os.path.join(EXAMPLE_DIR, 'star.inp')
STAR_OUT = os.path.join(EXAMPLE_DIR, 'star.out')

RESULTS_DIR = os.path.join(os.path.dirname(__file__), 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Parse Fortran OTIS-P results from star.out
# ---------------------------------------------------------------------------
def parse_fortran_star_out(path):
    """Extract initial guesses, optimized values, and RSS from STARPAC star.out."""
    with open(path, 'r') as f:
        text = f.read()

    reaches = []
    reach_blocks = re.split(r'STARPAC output for Reach\s*#\s*(\d+)', text)

    for i in range(1, len(reach_blocks), 2):
        reach_num = int(reach_blocks[i])
        block = reach_blocks[i + 1]

        initial = {}
        optimized = {}

        for m in re.finditer(
            r'^\s+(\d+)\s+NO\s+([\d.E+\-]+)\s+DEFAULT',
            block, re.MULTILINE | re.IGNORECASE
        ):
            idx = int(m.group(1))
            val = float(m.group(2))
            initial[idx] = val

        est_section = block.split('ESTIMATES FROM LEAST SQUARES FIT')
        if len(est_section) > 1:
            est_text = est_section[-1]
            for m in re.finditer(
                r'^\s+(\d+)\s+NO\s+([\d.E+\-]+)\s+([\d.E+\-]+)',
                est_text, re.MULTILINE | re.IGNORECASE
            ):
                idx = int(m.group(1))
                val = float(m.group(2))
                optimized[idx] = val

        # Parse RSS
        rss = None
        m = re.search(r'RESIDUAL SUM OF SQUARES\s+([\d.]+)', block)
        if m:
            rss = float(m.group(1))

        # Parse RSD
        rsd = None
        m = re.search(r'RESIDUAL STANDARD DEVIATION\s+([\d.]+)', block)
        if m:
            rsd = float(m.group(1))

        reaches.append({
            'reach': reach_num,
            'initial': initial,
            'optimized': optimized,
            'rss': rss,
            'rsd': rsd,
        })

    return reaches


fortran_results = parse_fortran_star_out(STAR_OUT)
print("=" * 70)
print("  Fortran OTIS-P (STARPAC) results parsed from star.out")
print("=" * 70)
for r in fortran_results:
    print(f"\n  Reach {r['reach']}:")
    print(f"    Initial:   {r['initial']}")
    print(f"    Optimized: {r['optimized']}")
    print(f"    RSS = {r['rss']},  RSD = {r['rsd']}")

# ---------------------------------------------------------------------------
# 2. Run PyOTIS calibration with state-safe residual wrapper
# ---------------------------------------------------------------------------
print("\n" + "=" * 70)
print("  Running PyOTIS calibration (scipy least_squares) ...")
print("=" * 70)

from otis_python.config import read_control_file
from otis_python.parameters import StateData, PreprocessedData
from otis_python.io_utils import (
    read_param_file, read_flow_file, read_star_file, read_data_file,
    compute_distance, compute_weights, flowinit, set_usconc,
)
from otis_python.solver import (
    settype, preproc_all, saven, steady, dynamic_step, setstop,
)
from otis_python.otisp import PAR_NAMES, okparam, setup_reach_params


def safe_otisrun_residuals(par_free, ifixed, par_all_template,
                           reach_idx, grid_ref, chem_ref, reach_ref,
                           sim_ref, flow_ref, bc_ref,
                           obs_times, obs_concs):
    """State-safe residual function: deep-copies all mutable objects
    before each forward model evaluation so repeated calls are
    reproducible."""

    par = par_all_template.copy()
    free_idx = np.where(ifixed == 0)[0]
    par[free_idx] = par_free

    if not okparam(par, sim_ref.nsolute):
        return np.ones(len(obs_concs)) * 1e10

    # Deep-copy mutable state
    grid = copy.deepcopy(grid_ref)
    chem = copy.deepcopy(chem_ref)
    reach = copy.deepcopy(reach_ref)
    sim = copy.deepcopy(sim_ref)
    flow = copy.deepcopy(flow_ref)
    bc = copy.deepcopy(bc_ref)

    # Apply candidate parameters to the copied grid
    setup_reach_params(par, reach_idx, grid, chem, reach, sim)

    try:
        pp = PreprocessedData(
            gamman=np.array([]),
            btermsn=np.array([]),
            qlatinn=np.array([]),
            clatinn=np.array([]),
            arean=np.array([]),
            an=np.zeros(grid.imax),
            cn=np.zeros(grid.imax),
            qn=np.zeros(2),
            afacen=np.zeros(2),
        )
        pp, chem_type = preproc_all(grid.imax, sim.nsolute, grid, chem, sim, flow, pp)

        if chem_type != 'Steady-State':
            saven(grid.imax, sim.nsolute, pp, grid, flow)

        conc, conc2, sorb = steady(grid.imax, grid, chem, sim, pp, flow, bc.usconc)
        state = StateData(conc=conc, conc2=conc2, sorb=sorb)

        jbound = 0
        if sim.ibound in (1, 2):
            bcstop = bc.ustime[jbound + 1] if jbound + 1 < len(bc.ustime) else 999.0e99
        elif sim.ibound == 3:
            bcstop = sim.tstart
        else:
            bcstop = 999.0e99
        qstop = 999.0e99 if sim.qstep == 0.0 else sim.tstart + sim.qstep
        tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

        time = sim.tstart
        obs_seg = reach.lastseg[reach_idx + 1] - 1

        if chem_type == 'Steady-State':
            predictions = np.zeros(len(obs_times))
            for k, obs_dist in enumerate(obs_times):
                seg_idx = np.argmin(np.abs(grid.dist - obs_dist))
                predictions[k] = state.conc[seg_idx, 0]
        else:
            ncalls = int((int((sim.tfinal - time) / sim.tstep) + 1) / sim.iprint) + 1
            sim_times = [time]
            sim_concs_at_obs = [state.conc[obs_seg, 0]]

            for _ in range(ncalls):
                time, jbound, tstop, stoptype, qstop, bcstop = dynamic_step(
                    grid.imax, sim.iprint, grid, sim, chem, pp, state, bc, flow,
                    time, sim.tstep, sim.qstep, chem_type, jbound, tstop, stoptype,
                    qstop, bcstop
                )
                sim_times.append(time)
                sim_concs_at_obs.append(state.conc[obs_seg, 0])

            sim_times = np.array(sim_times)
            sim_concs_at_obs = np.array(sim_concs_at_obs)
            predictions = np.interp(obs_times, sim_times, sim_concs_at_obs)

        return predictions - obs_concs

    except Exception as e:
        print(f"    [residual error: {e}]")
        return np.ones(len(obs_concs)) * 1e10


# Read inputs (these are reference copies; will be deep-copied per eval)
ctrl = read_control_file(CONTROL_FILE)
sim_ref, reach_ref, grid_ref, chem_ref, bc_ref, prt_ref, rprtloc = \
    read_param_file(ctrl['param_file'])
flow_ref = read_flow_file(ctrl['flow_file'], sim_ref, reach_ref, grid_ref)

settype(sim_ref.idecay, sim_ref.isorb, sim_ref.tstep)
compute_distance(grid_ref, sim_ref.xstart)
compute_weights(grid_ref, rprtloc, sim_ref.nprint, sim_ref.iopt, sim_ref.xstart)

if sim_ref.qstep == 0.0:
    flowinit(grid_ref, sim_ref.qstart)

set_usconc(bc_ref, sim_ref)

star = read_star_file(STAR_FILE)
obs_data = read_data_file(DATA_FILE, sim_ref.nreach, reach_ref.lastseg)

est_results = []
pyotis_rss = []

for r in range(sim_ref.nreach):
    obs_times, obs_concs = obs_data[r]
    nobs = len(obs_times)

    if nobs == 0:
        print(f"  Reach {r+1}: No observations, skipping.")
        est_results.append(None)
        pyotis_rss.append(None)
        continue

    print(f"\n  Parameter Estimation, Reach # {r+1}")
    print(f"  {'='*40}")

    start = reach_ref.lastseg[r]
    par_all = np.array([
        grid_ref.disp[start],
        grid_ref.area[start],
        grid_ref.area2[start],
        grid_ref.alpha[start],
        chem_ref.lambda_mc[start, 0],
        chem_ref.lambda2[start, 0],
        chem_ref.rholam[start, 0] / max(chem_ref.lamhat[start, 0], 1e-30),
        chem_ref.kd[start, 0],
        chem_ref.lamhat[start, 0],
        chem_ref.lamhat2[start, 0],
    ])

    free_idx = np.where(star.ifixed == 0)[0]
    par_free0 = par_all[free_idx].copy()

    print(f"    N_obs = {nobs}, N_free = {len(free_idx)}")
    for k, pi in enumerate(free_idx):
        print(f"    Initial: {PAR_NAMES[pi]:>20s} = {par_all[pi]:13.6E}")

    # Quick reproducibility check
    r0a = safe_otisrun_residuals(par_free0, star.ifixed, par_all, r,
                                  grid_ref, chem_ref, reach_ref,
                                  sim_ref, flow_ref, bc_ref,
                                  obs_times, obs_concs)
    r0b = safe_otisrun_residuals(par_free0, star.ifixed, par_all, r,
                                  grid_ref, chem_ref, reach_ref,
                                  sim_ref, flow_ref, bc_ref,
                                  obs_times, obs_concs)
    print(f"    Reproducibility check: max|r0a-r0b| = {np.max(np.abs(r0a-r0b)):.2e}")
    print(f"    Initial RSS (PyOTIS forward model) = {np.sum(r0a**2):.6f}")

    # Bounds
    lower = np.zeros(len(free_idx))
    upper = np.full(len(free_idx), np.inf)
    for k, pi in enumerate(free_idx):
        if pi == 0:
            lower[k] = 0.01
        elif pi in (1, 2):
            lower[k] = 1e-10

    def residual_func(pf, _r=r, _par_all=par_all.copy()):
        return safe_otisrun_residuals(
            pf, star.ifixed, _par_all, _r,
            grid_ref, chem_ref, reach_ref,
            sim_ref, flow_ref, bc_ref,
            obs_times, obs_concs
        )

    result = least_squares(
        residual_func,
        par_free0,
        bounds=(lower, upper),
        method='trf',
        ftol=1e-10,
        xtol=1e-10,
        gtol=1e-10,
        max_nfev=2000,
        verbose=2,
        diff_step=1e-6,
    )

    par_all[free_idx] = result.x
    final_rss = 2.0 * result.cost  # scipy cost = 0.5 * RSS
    nfree = len(free_idx)
    final_rsd = np.sqrt(final_rss / (nobs - nfree)) if nobs > nfree else float('nan')

    # Update reference grid for next reach
    setup_reach_params(par_all, r, grid_ref, chem_ref, reach_ref, sim_ref)

    print(f"\n    Optimization terminated: {result.message}")
    print(f"    Final RSS = {final_rss:.6f},  RSD = {final_rsd:.6f},  nfev = {result.nfev}")
    for k, pi in enumerate(free_idx):
        print(f"    Optimized: {PAR_NAMES[pi]:>20s} = {par_all[pi]:13.6E}")

    est_results.append(par_all.copy())
    pyotis_rss.append({'rss': final_rss, 'rsd': final_rsd, 'nfev': result.nfev})

# ---------------------------------------------------------------------------
# 3. Build comparison table
# ---------------------------------------------------------------------------
PAR_LABELS = {1: 'D', 2: 'A', 3: 'A_s', 4: 'alpha'}
PAR_NAMES_TEX = {
    1: r'$D$',
    2: r'$A$',
    3: r'$A_s$',
    4: r'$\alpha$',
}
PAR_UNITS = {
    1: r'm$^2$/s',
    2: r'm$^2$',
    3: r'm$^2$',
    4: r's$^{-1}$',
}

print("\n" + "=" * 70)
print("  Calibration Comparison: Fortran OTIS-P vs. PyOTIS")
print("=" * 70)

rows = []
header = ['Reach', 'Parameter', 'Units', 'Initial Guess',
          'OTIS-P (Fortran)', 'PyOTIS', 'Rel. Diff. (%)']
print(f"\n  {'Reach':>5s}  {'Param':>8s}  {'Units':>10s}  {'Initial':>14s}  "
      f"{'Fortran':>14s}  {'PyOTIS':>14s}  {'Rel Diff%':>10s}")
print("  " + "-" * 90)

for r_idx, fr in enumerate(fortran_results):
    reach_num = fr['reach']
    py_par = est_results[r_idx]

    for pidx in sorted(fr['optimized'].keys()):
        init_val = fr['initial'].get(pidx, None)
        fort_val = fr['optimized'][pidx]
        py_val = py_par[pidx - 1]

        if fort_val != 0.0:
            rel_diff = abs(py_val - fort_val) / abs(fort_val) * 100.0
        else:
            rel_diff = 0.0 if py_val == 0.0 else float('inf')

        label = PAR_LABELS.get(pidx, f'P{pidx}')
        unit = PAR_UNITS.get(pidx, '')

        rows.append([reach_num, label, unit, init_val, fort_val, py_val, rel_diff])

        print(f"  {reach_num:>5d}  {label:>8s}  {unit:>10s}  {init_val:>14.6E}  "
              f"{fort_val:>14.6E}  {py_val:>14.6E}  {rel_diff:>10.4f}")

# Print RSS summary
print(f"\n  {'Reach':>5s}  {'Fortran RSS':>14s}  {'PyOTIS RSS':>14s}  "
      f"{'Fortran RSD':>14s}  {'PyOTIS RSD':>14s}")
print("  " + "-" * 70)
for r_idx, fr in enumerate(fortran_results):
    pr = pyotis_rss[r_idx]
    print(f"  {fr['reach']:>5d}  {fr['rss']:>14.6f}  {pr['rss']:>14.6f}  "
          f"{fr['rsd']:>14.6f}  {pr['rsd']:>14.6f}")

# ---------------------------------------------------------------------------
# 4. Write CSV
# ---------------------------------------------------------------------------
csv_path = os.path.join(RESULTS_DIR, 'calibration_comparison.csv')
with open(csv_path, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(header)
    for row in rows:
        w.writerow(row)

    # Add RSS rows
    w.writerow([])
    w.writerow(['Reach', 'Metric', '', '', 'OTIS-P (Fortran)', 'PyOTIS', ''])
    for r_idx, fr in enumerate(fortran_results):
        pr = pyotis_rss[r_idx]
        w.writerow([fr['reach'], 'RSS', '', '', fr['rss'], pr['rss'], ''])
        w.writerow([fr['reach'], 'RSD', '', '', fr['rsd'], pr['rsd'], ''])
print(f"\n  CSV written: {csv_path}")

# ---------------------------------------------------------------------------
# 5. Write LaTeX booktabs table
# ---------------------------------------------------------------------------
tex_path = os.path.join(RESULTS_DIR, 'calibration_comparison.tex')

def fmt_sci(v, sigfigs=6):
    """Format a float in compact scientific notation for LaTeX."""
    if abs(v) < 1e-2 or abs(v) >= 1e4:
        s = f'{v:.{sigfigs}E}'
        mantissa, exp = s.split('E')
        exp_int = int(exp)
        return f'${mantissa} \\times 10^{{{exp_int}}}$'
    else:
        return f'${v:.{sigfigs-1}f}$'

with open(tex_path, 'w') as f:
    f.write('\\begin{table}[htbp]\n')
    f.write('\\centering\n')
    f.write('\\caption{Calibrated parameter comparison for the Clackamas River '
            'rhodamine~WT tracer test (Application~5): Fortran OTIS-P '
            '(STARPAC) vs.\\ PyOTIS '
            '(\\texttt{scipy.optimize.least\\_squares}).}\n')
    f.write('\\label{tab:calibration_comparison}\n')
    f.write('\\begin{tabular}{cl l r r r r}\n')
    f.write('\\toprule\n')
    f.write('Reach & Parameter & Units & Initial & '
            'OTIS-P & PyOTIS & Rel.\\ Diff.\\ (\\%) \\\\\n')
    f.write('\\midrule\n')

    prev_reach = None
    for row in rows:
        reach, label, unit, init_v, fort_v, py_v, rdiff = row
        if prev_reach is not None and reach != prev_reach:
            f.write('\\midrule\n')
        prev_reach = reach

        pidx = list(PAR_LABELS.keys())[list(PAR_LABELS.values()).index(label)]
        tex_name = PAR_NAMES_TEX[pidx]

        f.write(f'{reach} & {tex_name} '
                f'& {unit} '
                f'& {fmt_sci(init_v)} '
                f'& {fmt_sci(fort_v)} '
                f'& {fmt_sci(py_v)} '
                f'& ${rdiff:.2f}$ \\\\\n')

    # Add RSS/RSD summary rows
    f.write('\\midrule\n')
    f.write('\\multicolumn{3}{l}{Residual sum of squares (RSS)} & & & & \\\\\n')
    for r_idx, fr in enumerate(fortran_results):
        pr = pyotis_rss[r_idx]
        rss_diff = abs(pr['rss'] - fr['rss']) / fr['rss'] * 100.0
        f.write(f'{fr["reach"]} & RSS & --- '
                f'& --- '
                f'& ${fr["rss"]:.4f}$ '
                f'& ${pr["rss"]:.4f}$ '
                f'& ${rss_diff:.2f}$ \\\\\n')

    f.write('\\bottomrule\n')
    f.write('\\end{tabular}\n')
    f.write('\\end{table}\n')

print(f"  LaTeX written: {tex_path}")
print("\nDone.")
