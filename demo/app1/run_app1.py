"""
Run OTIS Example 1: Uvas Creek Chloride (Bencala & Walters, 1983)

Conservative transport of chloride in a pool-and-riffle stream.
Produces a single figure showing simulated concentrations at ALL print
locations (38, 105, 281, 433, 619 m), with Fortran reference overlay.

All output is saved to demo/app1/.
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt

# Navigate to project root (two levels up from demo/app1/)
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, PROJECT_ROOT)

from otis_python.otis import run_otis
from otis_python.io_utils import read_observed_xgr

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = PROJECT_ROOT
CONTROL_FILE = os.path.join(BASE_DIR, 'examples', 'app1', 'control.inp')
EXAMPLE_DIR = os.path.join(BASE_DIR, 'examples', 'app1')
OUTPUT_DIR = os.path.join(BASE_DIR, 'demo', 'app1')

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Run simulation
# ---------------------------------------------------------------------------
print("=" * 60)
print("  OTIS Example 1: Uvas Creek Chloride")
print("  Bencala & Walters, 1983")
print("=" * 60)

results = run_otis(CONTROL_FILE)

times = results['times']
prt_locs = sorted(results['conc'].keys())
n_locs = len(prt_locs)

print(f"\n  Simulation complete: {len(times)} output times")
print(f"  Print locations: {', '.join(f'{d:.1f} m' for d in prt_locs)}")

# ---------------------------------------------------------------------------
# Load Fortran reference data from original .xgr files
# ---------------------------------------------------------------------------
# Map approximate print locations to xgr file distances
xgr_map = {38: 38, 105: 105, 281: 281, 433: 433, 619: 619}

ref_data = {}
for prt_d in prt_locs:
    nearest = min(xgr_map.keys(), key=lambda x: abs(x - prt_d))
    xgr_file = os.path.join(EXAMPLE_DIR, f'cl.out.{xgr_map[nearest]}.xgr')
    if os.path.exists(xgr_file):
        t, c = read_observed_xgr(xgr_file)
        if len(t) > 0:
            ref_data[prt_d] = (t, c)

# ---------------------------------------------------------------------------
# Print summary
# ---------------------------------------------------------------------------
print("\n  Concentration summary:")
print(f"  {'Location':>10s}  {'Min':>10s}  {'Max':>10s}  {'Ref Max':>10s}")
print(f"  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}")
for loc in prt_locs:
    arr = results['conc'][loc]
    ref_max = f"{np.max(ref_data[loc][1]):.4f}" if loc in ref_data else "N/A"
    print(f"  {loc:>8.1f} m  {np.min(arr):>10.4f}  {np.max(arr):>10.4f}  {ref_max:>10s}")

# ---------------------------------------------------------------------------
# Single figure: all locations
# ---------------------------------------------------------------------------
colors = ['#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd']
fig, ax = plt.subplots(figsize=(10, 6))

for idx, loc in enumerate(prt_locs):
    clr = colors[idx % len(colors)]
    sim = results['conc'][loc]

    # Simulated (solid)
    ax.plot(times[:len(sim)], sim, '-', color=clr, linewidth=1.8,
            label=f'x = {loc:.0f} m')

    # Fortran reference (dashed, thin)
    if loc in ref_data:
        rt, rc = ref_data[loc]
        ax.plot(rt, rc, '--', color=clr, linewidth=0.9, alpha=0.5)

ax.set_xlabel('Time, in hours', fontsize=22)
ax.set_ylabel('Chloride Concentration, in milligrams per liter', fontsize=22)
ax.set_title('Uvas Creek — All Monitoring Locations', fontsize=20,
             fontweight='bold')
ax.set_xlim(5, 25)
ax.set_ylim(2, 13)
ax.legend(loc='upper right', fontsize=24, title='Print Locations')
ax.grid(True, alpha=0.3)

plt.tight_layout()
fig.savefig(os.path.join(OUTPUT_DIR, 'uvas_creek_all_locations.png'),
            dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app1/uvas_creek_all_locations.png")

# ---------------------------------------------------------------------------
# Save CSV with all locations
# ---------------------------------------------------------------------------
csv_path = os.path.join(OUTPUT_DIR, 'simulation_results.csv')
with open(csv_path, 'w') as f:
    f.write('Time_hr')
    for loc in prt_locs:
        f.write(f',Conc_{loc:.0f}m_mgL')
    f.write('\n')
    for i in range(len(times)):
        f.write(f'{times[i]:.4f}')
        for loc in prt_locs:
            arr = results['conc'][loc]
            f.write(f',{arr[i]:.6f}' if i < len(arr) else ',')
        f.write('\n')
print(f"  CSV saved:    demo/app1/simulation_results.csv")

# ---------------------------------------------------------------------------
# Save solute output (cl.out format)
# ---------------------------------------------------------------------------
import shutil
src_cl = os.path.join(EXAMPLE_DIR, 'cl.out')
if os.path.exists(src_cl):
    shutil.copy2(src_cl, os.path.join(OUTPUT_DIR, 'cl.out'))
    print(f"  Output copy: demo/app1/cl.out")

src_echo = os.path.join(EXAMPLE_DIR, 'echo.out')
if os.path.exists(src_echo):
    shutil.copy2(src_echo, os.path.join(OUTPUT_DIR, 'echo.out'))
    print(f"  Echo copy:   demo/app1/echo.out")

print("\n  Done.")
plt.show()
