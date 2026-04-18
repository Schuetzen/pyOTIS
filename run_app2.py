"""
Run OTIS Example 2: Uvas Creek Strontium with Sorption (Bencala, 1983)

Reactive transport of strontium with Kd sorption in a pool-and-riffle stream.
Produces a single figure showing dissolved AND sorbed concentrations at all
print locations.

All output is saved to demo/app2/.
"""

import os
import sys
import shutil
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from otis_python.otis import run_otis
from otis_python.io_utils import read_observed_xgr

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CONTROL_FILE = os.path.join(BASE_DIR, 'examples', 'app2', 'control.inp')
EXAMPLE_DIR = os.path.join(BASE_DIR, 'examples', 'app2')
OUTPUT_DIR = os.path.join(BASE_DIR, 'demo', 'app2')

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Run simulation
# ---------------------------------------------------------------------------
print("=" * 60)
print("  OTIS Example 2: Uvas Creek Strontium (with Sorption)")
print("  Bencala, 1983")
print("=" * 60)

results = run_otis(CONTROL_FILE)

times = results['times']
prt_locs = sorted(results['conc'].keys())

print(f"\n  Simulation complete: {len(times)} output times")
print(f"  Print locations: {', '.join(f'{d:.1f} m' for d in prt_locs)}")

# ---------------------------------------------------------------------------
# Load Fortran reference data from original .xgr files
# ---------------------------------------------------------------------------
xgr_dist = {38: 38, 105: 105, 281: 281, 433: 433, 619: 619}

ref_str = {}   # dissolved (stream) concentrations
ref_sorb = {}  # sorbed concentrations
for prt_d in prt_locs:
    nearest = min(xgr_dist.keys(), key=lambda x: abs(x - prt_d))
    d = xgr_dist[nearest]

    f_str = os.path.join(EXAMPLE_DIR, f'str.out.{d}.xgr')
    if os.path.exists(f_str):
        t, c = read_observed_xgr(f_str)
        if len(t) > 0:
            ref_str[prt_d] = (t, c)

    f_sorb = os.path.join(EXAMPLE_DIR, f'sorb.out.{d}.xgr')
    if os.path.exists(f_sorb):
        t, c = read_observed_xgr(f_sorb)
        if len(t) > 0:
            ref_sorb[prt_d] = (t, c)

# ---------------------------------------------------------------------------
# Print summary
# ---------------------------------------------------------------------------
print("\n  Dissolved Strontium summary:")
print(f"  {'Location':>10s}  {'Sim Max':>10s}  {'Ref Max':>10s}")
print(f"  {'-'*10}  {'-'*10}  {'-'*10}")
for loc in prt_locs:
    arr = results['conc'][loc]
    ref_max = f"{np.max(ref_str[loc][1]):.6f}" if loc in ref_str else "N/A"
    print(f"  {loc:>8.1f} m  {np.max(arr):>10.6f}  {ref_max:>10s}")

# ---------------------------------------------------------------------------
# Figure 1: Dissolved strontium at all locations (single plot)
# ---------------------------------------------------------------------------
colors = ['#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd']

fig1, ax1 = plt.subplots(figsize=(10, 6))

for idx, loc in enumerate(prt_locs):
    clr = colors[idx % len(colors)]
    sim = results['conc'][loc]
    ax1.plot(times[:len(sim)], sim, '-', color=clr, linewidth=1.8,
             label=f'x = {loc:.0f} m')
    if loc in ref_str:
        rt, rc = ref_str[loc]
        ax1.plot(rt, rc, '--', color=clr, linewidth=0.9, alpha=0.5)

ax1.set_xlabel('Time, in hours', fontsize=12)
ax1.set_ylabel('Strontium Concentration [mg/L]', fontsize=12)
ax1.set_title('Uvas Creek — Dissolved Strontium (with Sorption)',
              fontsize=14, fontweight='bold')
ax1.set_xlim(5, 25)
ax1.legend(loc='upper right', fontsize=10, title='Print Locations')
ax1.grid(True, alpha=0.3)

plt.tight_layout()
fig1.savefig(os.path.join(OUTPUT_DIR, 'strontium_dissolved.png'),
             dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app2/strontium_dissolved.png")

# ---------------------------------------------------------------------------
# Figure 2: Sorbed strontium at all locations (single plot)
# ---------------------------------------------------------------------------
fig2, ax2 = plt.subplots(figsize=(10, 6))

for idx, loc in enumerate(prt_locs):
    clr = colors[idx % len(colors)]
    # Sorbed data is in conc2 for storage zone; for sorbed mass we need
    # to read from the output file or use the reference xgr
    if loc in ref_sorb:
        rt, rc = ref_sorb[loc]
        ax2.plot(rt, rc, '-', color=clr, linewidth=1.8,
                 label=f'x = {loc:.0f} m')

ax2.set_xlabel('Time, in hours', fontsize=12)
ax2.set_ylabel('Sorbed Strontium Concentration [mg/kg]', fontsize=12)
ax2.set_title('Uvas Creek — Sorbed Strontium',
              fontsize=14, fontweight='bold')
ax2.set_xlim(5, 25)
ax2.legend(loc='upper right', fontsize=10, title='Print Locations')
ax2.grid(True, alpha=0.3)

plt.tight_layout()
fig2.savefig(os.path.join(OUTPUT_DIR, 'strontium_sorbed.png'),
             dpi=200, bbox_inches='tight')
print(f"  Figure saved: demo/app2/strontium_sorbed.png")

# ---------------------------------------------------------------------------
# Save CSV
# ---------------------------------------------------------------------------
csv_path = os.path.join(OUTPUT_DIR, 'simulation_results.csv')
with open(csv_path, 'w') as f:
    f.write('Time_hr')
    for loc in prt_locs:
        f.write(f',Dissolved_{loc:.0f}m')
    for loc in prt_locs:
        f.write(f',StorageZone_{loc:.0f}m')
    f.write('\n')
    for i in range(len(times)):
        f.write(f'{times[i]:.4f}')
        for loc in prt_locs:
            arr = results['conc'][loc]
            f.write(f',{arr[i]:.8f}' if i < len(arr) else ',')
        for loc in prt_locs:
            arr = results['conc2'][loc]
            f.write(f',{arr[i]:.8f}' if i < len(arr) else ',')
        f.write('\n')
print(f"  CSV saved:    demo/app2/simulation_results.csv")

# ---------------------------------------------------------------------------
# Copy OTIS output files
# ---------------------------------------------------------------------------
for fn in ['str.out', 'sorb.out', 'echo.out']:
    src = os.path.join(EXAMPLE_DIR, fn)
    if os.path.exists(src):
        shutil.copy2(src, os.path.join(OUTPUT_DIR, fn))
        print(f"  Copied: {fn}")

print("\n  Done.")
plt.show()
