"""
Run OTIS Example 6: St. Kevin Gulch — 1986 Steady-State Iron

Seven reaches, steady-state simulation (TSTEP=0).
Compares conservative transport vs OTIS-P estimated first-order decay.
Matches Figure 6 in the USGS Fact Sheet FS-138-99.

All output is saved to demo/app6/.
"""

import os
import sys
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from otis_python.config import read_control_file
from otis_python.io_utils import (
    read_param_file, read_flow_file, compute_distance, flowinit,
    set_usconc, read_observed_xgr, read_data_file,
)
from otis_python.solver import preproc1, ssdiff

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.join(BASE_DIR, 'demo', 'app6')
os.makedirs(OUTPUT_DIR, exist_ok=True)

print("=" * 60)
print("  OTIS Example 6: St. Kevin Gulch — Steady-State Iron")
print("=" * 60)

# ---------------------------------------------------------------------------
# 1) Conservative run (otis/ subfolder: lambda=0 everywhere)
# ---------------------------------------------------------------------------
CONSERV_DIR = os.path.join(BASE_DIR, 'examples', 'app6', 'otis')
ctrl_c = read_control_file(os.path.join(CONSERV_DIR, 'control.inp'))
sim_c, reach_c, grid_c, chem_c, bc_c, _, _ = read_param_file(ctrl_c['param_file'])
flow_c = read_flow_file(ctrl_c['flow_file'], sim_c, reach_c, grid_c)
compute_distance(grid_c, sim_c.xstart)
flowinit(grid_c, sim_c.qstart)
set_usconc(bc_c, sim_c)

dface_c, hpf_c, hpb_c, hmf_c, hmb_c, hd_c, hdf_c, hadv_c = preproc1(
    grid_c.imax, grid_c.disp, grid_c.deltax)

conc_conserv = ssdiff(
    grid_c.imax, grid_c.deltax, grid_c.q, bc_c.usconc, grid_c.alpha,
    grid_c.area, grid_c.area2, dface_c, sim_c.dsbound, grid_c.qlatin,
    flow_c.clatin, hpf_c, hpb_c, hmf_c, hmb_c, hd_c, hdf_c, hadv_c,
    sim_c.nsolute, chem_c.lambda_mc, chem_c.lambda2,
    chem_c.lamhat2, chem_c.csback)

print(f"\n  Conservative: Fe range {conc_conserv[:,0].min():.4f} "
      f"to {conc_conserv[:,0].max():.4f}")

# ---------------------------------------------------------------------------
# 2) With OTIS-P estimated decay (run3/ subfolder)
# ---------------------------------------------------------------------------
DECAY_DIR = os.path.join(BASE_DIR, 'examples', 'app6', 'run3')
ctrl_d = read_control_file(os.path.join(DECAY_DIR, 'control.inp'))
sim_d, reach_d, grid_d, chem_d, bc_d, _, _ = read_param_file(ctrl_d['param_file'])
flow_d = read_flow_file(ctrl_d['flow_file'], sim_d, reach_d, grid_d)
compute_distance(grid_d, sim_d.xstart)
flowinit(grid_d, sim_d.qstart)
set_usconc(bc_d, sim_d)

dface_d, hpf_d, hpb_d, hmf_d, hmb_d, hd_d, hdf_d, hadv_d = preproc1(
    grid_d.imax, grid_d.disp, grid_d.deltax)

conc_decay = ssdiff(
    grid_d.imax, grid_d.deltax, grid_d.q, bc_d.usconc, grid_d.alpha,
    grid_d.area, grid_d.area2, dface_d, sim_d.dsbound, grid_d.qlatin,
    flow_d.clatin, hpf_d, hpb_d, hmf_d, hmb_d, hd_d, hdf_d, hadv_d,
    sim_d.nsolute, chem_d.lambda_mc, chem_d.lambda2,
    chem_d.lamhat2, chem_d.csback)

print(f"  With decay:   Fe range {conc_decay[:,0].min():.4f} "
      f"to {conc_decay[:,0].max():.4f}")

# Print decay coefficients per reach
print("\n  OTIS-P estimated decay coefficients (lambda, /s):")
for r in range(sim_d.nreach):
    s = reach_d.lastseg[r]
    print(f"    Reach {r+1}: lambda = {chem_d.lambda_mc[s,0]:.6E}")

# ---------------------------------------------------------------------------
# Load Fortran reference (run3/fe.out.xgr)
# ---------------------------------------------------------------------------
ref_dist, ref_conc = None, None
xgr_file = os.path.join(DECAY_DIR, 'fe.out.xgr')
if os.path.exists(xgr_file):
    ref_dist, ref_conc = read_observed_xgr(xgr_file)
    print(f"  Fortran reference (decay): {len(ref_dist)} points")

# ---------------------------------------------------------------------------
# Load observed data (data.inp)
# ---------------------------------------------------------------------------
obs_dist, obs_conc = [], []
data_file = os.path.join(BASE_DIR, 'examples', 'app6', 'data.inp')
if os.path.exists(data_file):
    obs_list = read_data_file(data_file, sim_d.nreach, reach_d.lastseg)
    for otimes, oconcs in obs_list:
        for d, c in zip(otimes, oconcs):
            obs_dist.append(d)
            obs_conc.append(c)
    obs_dist = np.array(obs_dist)
    obs_conc = np.array(obs_conc)
    print(f"  Observed data: {len(obs_dist)} points")

# ---------------------------------------------------------------------------
# Plot (matching Figure 6 in Fact Sheet)
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 6))

# Conservative (dashed)
ax.plot(grid_c.dist, conc_conserv[:, 0], 'b--', linewidth=1.5, alpha=0.7,
        label=r'Conservative ($\lambda = \lambda_s = 0$)')

# With estimated decay (solid)
ax.plot(grid_d.dist, conc_decay[:, 0], 'b-', linewidth=2.0,
        label='First-order loss (OTIS-P estimated)')

# Fortran reference
if ref_dist is not None and len(ref_dist) > 0:
    ax.plot(ref_dist, ref_conc, 'g--', linewidth=1.0, alpha=0.5,
            label='Fortran reference (run3)')

# Observed
if len(obs_dist) > 0:
    ax.plot(obs_dist, obs_conc, 'rs', markersize=7, markerfacecolor='none',
            markeredgewidth=1.5, label='Observed')

ax.set_xlabel('Distance, in meters', fontsize=12)
ax.set_ylabel('Iron Concentration, in micromoles per liter', fontsize=12)
ax.set_title('St. Kevin Gulch — Steady-State Dissolved Iron',
             fontsize=14, fontweight='bold')
ax.set_xlim(0, 2000)
ax.set_ylim(0, max(15, conc_conserv[:,0].max() * 1.1))
ax.legend(loc='upper right', fontsize=10)
ax.grid(True, alpha=0.3)
plt.tight_layout()

fig.savefig(os.path.join(OUTPUT_DIR, 'stkevin_iron.png'),
            dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app6/stkevin_iron.png")

# CSV
csv_path = os.path.join(OUTPUT_DIR, 'simulation_results.csv')
with open(csv_path, 'w') as f:
    f.write('Distance_m,Fe_conservative,Fe_with_decay\n')
    for i in range(grid_c.imax):
        f.write(f'{grid_c.dist[i]:.2f},{conc_conserv[i,0]:.6f},{conc_decay[i,0]:.6f}\n')
print(f"  CSV saved: demo/app6/simulation_results.csv")

for fn in ['fe.out', 'echo.out']:
    src = os.path.join(DECAY_DIR, fn)
    if os.path.exists(src):
        shutil.copy2(src, os.path.join(OUTPUT_DIR, fn))

print("  Done.")
if 'show' in sys.argv:
    plt.show()
