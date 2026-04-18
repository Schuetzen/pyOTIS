"""
Run OTIS Example 5: Clackamas River — 1992 Rhodamine WT

Two reaches, first-order decay, steady flow.
Uses the final parameter estimates from run3 (OTIS-P result).
Demonstrates tracer transport with calibrated parameters.

All output is saved to demo/app5/.
"""

import os
import sys
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from otis_python.otis import run_otis
from otis_python.io_utils import read_observed_xgr, read_param_file

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
# Use run3 which has the final calibrated parameters
CONTROL_FILE = os.path.join(BASE_DIR, 'examples', 'app5', 'run3', 'control.inp')
EXAMPLE_DIR = os.path.join(BASE_DIR, 'examples', 'app5', 'run3')
OUTPUT_DIR = os.path.join(BASE_DIR, 'demo', 'app5')
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
print("=" * 60)
print("  OTIS Example 5: Clackamas River — Rhodamine WT (run3)")
print("=" * 60)

results = run_otis(CONTROL_FILE)
times = results['times']
prt_locs = sorted(results['conc'].keys())

print(f"\n  {len(times)} output times")
print(f"  Print locations: {', '.join(f'{d:.1f} m' for d in prt_locs)}")

# ---------------------------------------------------------------------------
# Load Fortran reference
# ---------------------------------------------------------------------------
xgr_map = {2414: 2414, 4828: 4828}
ref_data = {}
for prt_d in prt_locs:
    nearest = min(xgr_map.keys(), key=lambda x: abs(x - prt_d))
    xgr_file = os.path.join(EXAMPLE_DIR, f'solute.out.{xgr_map[nearest]}.xgr')
    if os.path.exists(xgr_file):
        t, c = read_observed_xgr(xgr_file)
        if len(t) > 0:
            ref_data[prt_d] = (t, c)

# Load observed data from data.inp
obs_data = {}
data_file = os.path.join(EXAMPLE_DIR, 'data.inp')
if os.path.exists(data_file):
    try:
        from otis_python.io_utils import read_data_file
        sim_tmp, reach_tmp, _, _, _, _, _ = read_param_file(
            os.path.join(EXAMPLE_DIR, 'params.inp'))
        obs_list = read_data_file(data_file, sim_tmp.nreach, reach_tmp.lastseg)
        reach_ends = [2414.0, 4828.0]
        for r_idx, (otimes, oconcs) in enumerate(obs_list):
            if len(otimes) > 0 and r_idx < len(reach_ends):
                near_loc = min(prt_locs, key=lambda x: abs(x - reach_ends[r_idx]))
                obs_data[near_loc] = (otimes, oconcs)
    except Exception as e:
        print(f"  Note: Could not load observed data: {e}")

# Summary
print("\n  Concentration summary:")
for loc in prt_locs:
    arr = results['conc'][loc]
    ref_max = f"{np.max(ref_data[loc][1]):.4f}" if loc in ref_data else "N/A"
    print(f"    {loc:8.1f} m: sim_max={np.max(arr):.4f}  ref_max={ref_max}")

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
colors = ['#1f77b4', '#d62728']
markers = ['o', 's']
fig, ax = plt.subplots(figsize=(10, 6))

for idx, loc in enumerate(prt_locs):
    clr = colors[idx % len(colors)]
    sim = results['conc'][loc]

    # Simulated (solid)
    ax.plot(times[:len(sim)], sim, '-', color=clr, linewidth=1.8,
            label=f'Simulated, x = {loc:.0f} m')

    # Fortran reference (dashed)
    if loc in ref_data:
        rt, rc = ref_data[loc]
        ax.plot(rt, rc, '--', color=clr, linewidth=0.9, alpha=0.5,
                label=f'Fortran ref, x = {loc:.0f} m')

    # Observed data (symbols)
    if loc in obs_data:
        ot, oc = obs_data[loc]
        ax.plot(ot, oc, markers[idx % len(markers)], color=clr,
                markersize=5, markerfacecolor='none', markeredgewidth=1.2,
                label=f'Observed, x = {loc:.0f} m')

ax.set_xlabel('Time, in hours', fontsize=12)
ax.set_ylabel('Rhodamine WT Concentration [mg/L]', fontsize=12)
ax.set_title('Clackamas River — Rhodamine WT Transport',
             fontsize=14, fontweight='bold')
ax.legend(loc='upper right', fontsize=9)
ax.grid(True, alpha=0.3)
plt.tight_layout()

fig.savefig(os.path.join(OUTPUT_DIR, 'clackamas_rhodamine.png'),
            dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app5/clackamas_rhodamine.png")

# CSV
csv_path = os.path.join(OUTPUT_DIR, 'simulation_results.csv')
with open(csv_path, 'w') as f:
    f.write('Time_hr,' + ','.join(f'Conc_{loc:.0f}m' for loc in prt_locs) + '\n')
    for i in range(len(times)):
        f.write(f'{times[i]:.4f}')
        for loc in prt_locs:
            arr = results['conc'][loc]
            f.write(f',{arr[i]:.8f}' if i < len(arr) else ',')
        f.write('\n')
print(f"  CSV saved: demo/app5/simulation_results.csv")

for fn in ['solute.out', 'echo.out', 'params.out', 'star.out']:
    src = os.path.join(EXAMPLE_DIR, fn)
    if os.path.exists(src):
        shutil.copy2(src, os.path.join(OUTPUT_DIR, fn))

print("  Done.")
if 'show' in sys.argv:
    plt.show()
