"""
Run OTIS Example 4: Huey Creek, Antarctica — Lithium Injection (1992)

Four reaches, conservative lithium transport, UNSTEADY flow.
Demonstrates transport under time-varying flow conditions.

All output is saved to demo/app4/.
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
from otis_python.io_utils import read_observed_xgr

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CONTROL_FILE = os.path.join(BASE_DIR, 'examples', 'app4', 'control.inp')
EXAMPLE_DIR = os.path.join(BASE_DIR, 'examples', 'app4')
OUTPUT_DIR = os.path.join(BASE_DIR, 'demo', 'app4')
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
print("=" * 60)
print("  OTIS Example 4: Huey Creek — Unsteady Lithium Transport")
print("=" * 60)

results = run_otis(CONTROL_FILE)
times = results['times']
prt_locs = sorted(results['conc'].keys())

print(f"\n  {len(times)} output times")
print(f"  Print locations: {', '.join(f'{d:.1f} m' for d in prt_locs)}")

# ---------------------------------------------------------------------------
# Load Fortran reference
# ---------------------------------------------------------------------------
xgr_map = {9: 9, 213: 213, 457: 457, 610: 610}
ref_data = {}
for prt_d in prt_locs:
    nearest = min(xgr_map.keys(), key=lambda x: abs(x - prt_d))
    xgr_file = os.path.join(EXAMPLE_DIR, f'solute.out.{xgr_map[nearest]}.xgr')
    if os.path.exists(xgr_file):
        t, c = read_observed_xgr(xgr_file)
        if len(t) > 0:
            ref_data[prt_d] = (t, c)

# Summary
print("\n  Concentration summary:")
for loc in prt_locs:
    arr = results['conc'][loc]
    ref_max = f"{np.max(ref_data[loc][1]):.6f}" if loc in ref_data else "N/A"
    print(f"    {loc:8.1f} m: sim_max={np.max(arr):.6f}  ref_max={ref_max}")

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
colors = ['#1f77b4', '#d62728', '#2ca02c', '#ff7f0e']
fig, ax = plt.subplots(figsize=(10, 6))

for idx, loc in enumerate(prt_locs):
    clr = colors[idx % len(colors)]
    sim = results['conc'][loc]
    ax.plot(times[:len(sim)], sim, '-', color=clr, linewidth=1.8,
            label=f'x = {loc:.0f} m')
    if loc in ref_data:
        rt, rc = ref_data[loc]
        ax.plot(rt, rc, '--', color=clr, linewidth=0.9, alpha=0.5)

ax.set_xlabel('Time, in hours', fontsize=12)
ax.set_ylabel('Lithium Concentration', fontsize=12)
ax.set_title('Huey Creek, Antarctica — Conservative Lithium (Unsteady Flow)',
             fontsize=14, fontweight='bold')
ax.legend(loc='upper right', fontsize=10, title='Print Locations')
ax.grid(True, alpha=0.3)
plt.tight_layout()

fig.savefig(os.path.join(OUTPUT_DIR, 'huey_creek_lithium.png'),
            dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app4/huey_creek_lithium.png")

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
print(f"  CSV saved: demo/app4/simulation_results.csv")

for fn in ['solute.out', 'echo.out']:
    src = os.path.join(EXAMPLE_DIR, fn)
    if os.path.exists(src):
        shutil.copy2(src, os.path.join(OUTPUT_DIR, fn))

print("  Done.")
if 'show' in sys.argv:
    plt.show()
