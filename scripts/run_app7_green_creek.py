"""
Run OTIS Example 7: Green Creek, Antarctica — Chloride, Nitrate, Phosphate
(McKnight and Duff, 1995)

Four reaches, unsteady flow, nutrient uptake study.
Corresponds to Figure 5 in the USGS Fact Sheet FS-138-99.

Runs 5 simulations:
  - Chloride (conservative tracer to define hydrology)
  - Nitrate conservative & with first-order decay
  - Phosphate conservative & with first-order decay

Compares against Fortran simulated results and observed field data.

All output is saved to demo/app7/.
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from pyotis.otis import run_otis

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
APP_DIR = os.path.join(BASE_DIR, '..', 'examples', 'app7')
OUTPUT_DIR = APP_DIR  # output into same folder

print("=" * 60)
print("  OTIS Example 7: Green Creek, Antarctica")
print("  Chloride, Nitrate & Phosphate (McKnight & Duff, 1995)")
print("=" * 60)

# ---------------------------------------------------------------------------
# Load observed data
# ---------------------------------------------------------------------------
obs = {}  # obs[distance] = {time, chl, no3, po4}
obs_csv = os.path.join(APP_DIR, 'green_chl_no3_po4.csv')
with open(obs_csv, 'r') as f:
    header = f.readline()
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

obs_dists = sorted(obs.keys())
print(f"\n  Observed data at distances: {obs_dists}")

# ---------------------------------------------------------------------------
# Load Fortran simulated reference
# ---------------------------------------------------------------------------
ref = {}  # ref[distance] = {time, chl, po4_con, po4_dec, no3_con, no3_dec}
ref_csv = os.path.join(APP_DIR, 'green_simulated_chl_no3_po4.csv')
with open(ref_csv, 'r') as f:
    header = f.readline()
    for line in f:
        parts = line.strip().split(',')
        dist = int(parts[0])
        time = float(parts[1])
        chl = float(parts[2])
        po4_con = float(parts[3])
        po4_dec = float(parts[4])
        no3_con = float(parts[5])
        no3_dec = float(parts[6])
        if dist not in ref:
            ref[dist] = {'time': [], 'chl': [], 'po4_con': [], 'po4_dec': [],
                         'no3_con': [], 'no3_dec': []}
        ref[dist]['time'].append(time)
        ref[dist]['chl'].append(chl)
        ref[dist]['po4_con'].append(po4_con)
        ref[dist]['po4_dec'].append(po4_dec)
        ref[dist]['no3_con'].append(no3_con)
        ref[dist]['no3_dec'].append(no3_dec)

for d in ref:
    for k in ref[d]:
        ref[d][k] = np.array(ref[d][k])

# ---------------------------------------------------------------------------
# Run simulations
# ---------------------------------------------------------------------------
runs = {
    'cl':        os.path.join(APP_DIR, 'cl', 'control.inp'),
    'no3_con':   os.path.join(APP_DIR, 'no3', 'conser', 'control.inp'),
    'no3_dec':   os.path.join(APP_DIR, 'no3', 'decay', 'control.inp'),
    'po4_con':   os.path.join(APP_DIR, 'po4', 'conser', 'control.inp'),
    'po4_dec':   os.path.join(APP_DIR, 'po4', 'decay', 'control.inp'),
}

results = {}
for name, ctrl in runs.items():
    print(f"\n  Running {name} ...")
    results[name] = run_otis(ctrl)
    prt = sorted(results[name]['conc'].keys())
    nt = len(results[name]['times'])
    print(f"    {nt} time steps, locations: {[f'{d:.0f}m' for d in prt]}")

# Map print locations to observation distances
prt_locs = sorted(results['cl']['conc'].keys())
loc_map = {}  # obs_dist -> sim_loc
for od in obs_dists:
    loc_map[od] = min(prt_locs, key=lambda x: abs(x - od))

# ---------------------------------------------------------------------------
# Figure: Nitrate at 226m (Figure 5 in paper)
# ---------------------------------------------------------------------------
target_dist = 226
sim_loc = loc_map[target_dist]

fig5, ax5 = plt.subplots(figsize=(10, 6))

# Simulated NO3 conservative
t_sim = results['no3_con']['times']
c_con = results['no3_con']['conc'][sim_loc]
ax5.plot(t_sim[:len(c_con)], c_con, 'b--', linewidth=1.5,
         label=r'Conservative ($\lambda = \lambda_s = 0$)')

# Simulated NO3 with decay
c_dec = results['no3_dec']['conc'][sim_loc]
ax5.plot(t_sim[:len(c_dec)], c_dec, 'b-', linewidth=2.0,
         label=r'First-order loss ($\lambda, \lambda_s > 0$)')

# Fortran reference
if target_dist in ref:
    ax5.plot(ref[target_dist]['time'], ref[target_dist]['no3_con'],
             'c--', linewidth=0.8, alpha=0.5, label='Fortran ref (conservative)')
    ax5.plot(ref[target_dist]['time'], ref[target_dist]['no3_dec'],
             'g--', linewidth=0.8, alpha=0.5, label='Fortran ref (decay)')

# Observed
if target_dist in obs:
    mask = ~np.isnan(obs[target_dist]['no3'])
    ax5.plot(obs[target_dist]['time'][mask], obs[target_dist]['no3'][mask],
             'ro', markersize=5, markerfacecolor='none', markeredgewidth=1.2,
             label='Observed')

ax5.set_xlabel('Time, in hours', fontsize=12)
ax5.set_ylabel('Nitrate Concentration, in micromoles per liter', fontsize=12)
ax5.set_title('Green Creek — Nitrate at 226 m (Figure 5)',
              fontsize=14, fontweight='bold')
ax5.set_xlim(21, 29)
ax5.legend(loc='upper right', fontsize=9)
ax5.grid(True, alpha=0.3)
plt.tight_layout()

fig5.savefig(os.path.join(OUTPUT_DIR, 'green_creek_no3_226m.png'),
             dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app7/green_creek_no3_226m.png")

# ---------------------------------------------------------------------------
# Figure: All solutes at all locations
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(3, 1, figsize=(12, 14), sharex=True)

solute_info = [
    ('chl', 'Chloride', r'$\mu$mol/L', 'cl', None),
    ('no3', 'Nitrate', r'$\mu$mol/L', 'no3_con', 'no3_dec'),
    ('po4', 'Phosphate', r'$\mu$mol/L', 'po4_con', 'po4_dec'),
]

colors = ['#1f77b4', '#d62728', '#2ca02c', '#ff7f0e']

for row, (obs_key, title, ylabel, con_key, dec_key) in enumerate(solute_info):
    ax = axes[row]

    for idx, od in enumerate(obs_dists):
        sl = loc_map[od]
        clr = colors[idx % len(colors)]

        # Conservative
        t_sim = results[con_key]['times']
        c_sim = results[con_key]['conc'][sl]
        if dec_key is None:
            # Chloride: only conservative
            ax.plot(t_sim[:len(c_sim)], c_sim, '-', color=clr, linewidth=1.5,
                    label=f'{od} m')
        else:
            ax.plot(t_sim[:len(c_sim)], c_sim, '--', color=clr, linewidth=1.0,
                    alpha=0.5)
            # With decay
            c_dec = results[dec_key]['conc'][sl]
            ax.plot(t_sim[:len(c_dec)], c_dec, '-', color=clr, linewidth=1.5,
                    label=f'{od} m')

        # Observed
        if od in obs:
            mask = ~np.isnan(obs[od][obs_key])
            if mask.any():
                ax.plot(obs[od]['time'][mask], obs[od][obs_key][mask],
                        'o', color=clr, markersize=3, markerfacecolor='none',
                        markeredgewidth=0.8)

    ax.set_ylabel(f'{title} [{ylabel}]', fontsize=11)
    ax.set_title(f'{title}' + (' (solid=decay, dashed=conservative)' if dec_key else ''),
                 fontsize=12)
    ax.legend(loc='upper right', fontsize=9, title='Distance')
    ax.grid(True, alpha=0.3)

axes[-1].set_xlabel('Time, in hours', fontsize=12)
axes[-1].set_xlim(21, 29)
fig.suptitle('Green Creek, Antarctica — Nutrient Transport',
             fontsize=15, fontweight='bold', y=0.98)
plt.tight_layout(rect=[0, 0, 1, 0.97])

fig.savefig(os.path.join(OUTPUT_DIR, 'green_creek_all_solutes.png'),
            dpi=200, bbox_inches='tight')
print(f"  Figure saved: demo/app7/green_creek_all_solutes.png")

# ---------------------------------------------------------------------------
# CSV: combined simulation results
# ---------------------------------------------------------------------------
csv_path = os.path.join(OUTPUT_DIR, 'python_simulation_results.csv')
with open(csv_path, 'w') as f:
    f.write('Distance_m,Time_hr,CHL_sim,NO3_conservative,NO3_decay,'
            'PO4_conservative,PO4_decay\n')
    for sl in prt_locs:
        t_arr = results['cl']['times']
        for i in range(len(t_arr)):
            cl_v = results['cl']['conc'][sl][i] if i < len(results['cl']['conc'][sl]) else ''
            n_c = results['no3_con']['conc'][sl][i] if i < len(results['no3_con']['conc'][sl]) else ''
            n_d = results['no3_dec']['conc'][sl][i] if i < len(results['no3_dec']['conc'][sl]) else ''
            p_c = results['po4_con']['conc'][sl][i] if i < len(results['po4_con']['conc'][sl]) else ''
            p_d = results['po4_dec']['conc'][sl][i] if i < len(results['po4_dec']['conc'][sl]) else ''
            f.write(f'{sl:.0f},{t_arr[i]:.5f},{cl_v},{n_c},{n_d},{p_c},{p_d}\n')
print(f"  CSV saved: demo/app7/python_simulation_results.csv")

print("\n  Done.")
if 'show' in sys.argv:
    plt.show()
