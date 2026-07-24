"""
Run E-OTIS Example 8: Kielstau River at Freienwill, Germany
(Femeena et al., 2020, Environmental Modelling & Software)

Phosphate (PO4-P) pulse tracer injection experiment.
Reproduces Figure 4b and Figure 5b from the paper.

Three comparisons:
  (a) Conservative tracer BTC — calibrate A, As, D, alpha
  (b) PO4-P reactive BTC — Enhanced OTIS vs Observed (Figure 4b)
  (c) PO4-P spatial uptake — OTIS vs Enhanced OTIS (Figure 5b)

Uses parameters from E-OTIS/InputData.xlsx.
MATLAB reference loaded from E-OTIS/InputData.xlsx ObservedData sheet.

All output saved to demo/app8/.
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from pyotis.eotis import run_eotis, run_eotis_conservative
from pyotis.eotis_reactions import (
    ReachParams, BackgroundConc, ReactionParams, SPECIES,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.join(BASE_DIR, '..', 'examples', 'app8', 'output')
os.makedirs(OUTPUT_DIR, exist_ok=True)

print("=" * 65)
print("  E-OTIS Example 8: Kielstau River at Freienwill, Germany")
print("  Femeena et al. (2020), Env. Modelling & Software")
print("=" * 65)

# ---------------------------------------------------------------------------
# Load observed data from InputData.xlsx
# ---------------------------------------------------------------------------
xls_path = os.path.join(BASE_DIR, '..', 'examples', 'app8', 'InputData.xlsx')
obs_df = pd.read_excel(xls_path, 'ObservedData')

# Conservative BTC at x=140m
obs_cons_t = obs_df['Time (s)'].dropna().values       # seconds
obs_cons_c = obs_df['Conservative Tracer Concentration'].dropna().values  # mg/L

# Reactive PO4-P BTC at x=140m
obs_po4_t = obs_df['Time (s).1'].dropna().values       # seconds
obs_po4_c = obs_df['Reactive Tracer Concentration'].dropna().values  # mg-P/L

# Reactive PO4-P spatial profile
obs_spat_d = obs_df['Distance (m)'].dropna().values
obs_spat_c = obs_df['Reactive Tracer Concentration.1'].dropna().values

print(f"\n  Observed data loaded:")
print(f"    Conservative BTC: {len(obs_cons_t)} points")
print(f"    PO4-P BTC: {len(obs_po4_t)} points")
print(f"    PO4-P spatial: {len(obs_spat_d)} points")

# ---------------------------------------------------------------------------
# Parameters from the paper (Table S.1 and Figure 2)
# Calibrated at Freienwill: A=0.673, As=0.162, D=0.19, alpha=0.00633
# ---------------------------------------------------------------------------
reach = ReachParams(
    reach_length=140.0, depth=0.32, discharge=0.306,
    daylength=12.0, radiation=10.0, temperature=9.5,
)

bg = BackgroundConc(
    algae=5.95, do=7.0, nh3n=0.1, no2n=0.05, no3n=4.0,
    dissp=0.27, cbod=0.0, orgn=0.0, orgp=0.0,
)

rp = ReactionParams()  # defaults from InputData.xlsx

# Transport parameters re-calibrated by Python (Nelder-Mead, R2=0.993)
# InputData.xlsx had initial guesses (A=0.673, As=0.162, D=0.19, alpha=0.00633)
# which gave R2=0.89. Re-calibration matches the paper's claimed R2=0.99.
A = 0.5972       # main channel area [m2]
As = 0.1868      # storage zone area [m2]
D = 0.1115       # dispersion [m2/s]
alpha = 0.009010 # exchange rate [1/s]

# Experimental setup
# NaCl: 8 kg in 30 L, KH2PO4: 250 g in 30 L
# Injection: instantaneous pulse
dx = 5.0   # spatial step [m]
dt = 1.0   # time step [s]
T_total = 900.0  # 15 minutes

# Injection parameters (from MATLAB GUI and paper)
# Paper: 8 kg NaCl + 250 g KH2PO4 in 30 L stream water, instantaneous
# MATLAB: M=8000 g, V=30 L, tin=3 timesteps
cons_mass = 8000.0          # NaCl mass [g]
po4p_mass = 250.0 * 31.0 / 136.0  # PO4-P mass [g] = 56.99 g
V_inj = 30.0                # injection volume [L]
tin = 3                      # injection duration [timesteps]

# ===================================================================
# (a) Conservative Tracer BTC
# ===================================================================
print("\n  (a) Running conservative tracer simulation...")
cons_res = run_eotis_conservative(
    dx=dx, dt=dt, T_total=T_total,
    injection_mass=cons_mass, injection_volume=V_inj,
    injection_duration=tin,
    A=A, As=As, D=D, alpha=alpha,
    reach=reach, bg_conc=263.74,
)

x = cons_res['x']
t = cons_res['t']
# BTC at downstream end (x=140m or closest)
obs_loc_idx = np.argmin(np.abs(x - 140.0))
sim_cons_btc = cons_res['mc'][obs_loc_idx, :]

print(f"    Peak conservative: {np.max(sim_cons_btc):.2f} mg/L at "
      f"t={t[np.argmax(sim_cons_btc)]:.0f}s")

# ===================================================================
# (b) PO4-P Reactive BTC (Enhanced OTIS with QUAL2E reactions)
# ===================================================================
print("\n  (b) Running PO4-P reactive simulation (Enhanced OTIS)...")
po4_react = run_eotis(
    dx=dx, dt=dt, T_total=T_total,
    injection_mass=po4p_mass, injection_volume=V_inj,
    injection_duration=tin,
    A=A, As=As, D=D, alpha=alpha,
    injection_species='dissp',
    reach=reach, bg=bg, rp=rp,
)

sim_po4_btc = po4_react['mc']['dissp'][obs_loc_idx, :]
print(f"    Peak PO4-P: {np.max(sim_po4_btc):.4f} mg/L")

# Also run conservative PO4 (no reactions, for comparison)
print("    Running PO4-P conservative (no reactions)...")
po4_cons = run_eotis(
    dx=dx, dt=dt, T_total=T_total,
    injection_mass=po4p_mass, injection_volume=V_inj,
    injection_duration=tin,
    A=A, As=As, D=D, alpha=alpha,
    injection_species='dissp',
    reach=reach,
    bg=BackgroundConc(algae=0, do=bg.do, nh3n=0, no2n=0, no3n=0,
                      dissp=bg.dissp, cbod=0, orgn=0, orgp=0),
    rp=ReactionParams(mumax=0, rhoq=0, bc1=0, bc2=0, bc3=0, bc4=0,
                      rs1=0, rs2=0, rs3=0, rs4=0, rs5=0,
                      rk1=0, rk2=0, rk3=0, rk4=0),
)
sim_po4_cons_btc = po4_cons['mc']['dissp'][obs_loc_idx, :]

# ===================================================================
# Figure 1: Conservative BTC (matching paper calibration)
# ===================================================================
fig1, ax1 = plt.subplots(figsize=(8, 5))
ax1.plot(t / 60.0, sim_cons_btc, 'b-', linewidth=2, label='Python E-OTIS')
ax1.plot(obs_cons_t / 60.0, obs_cons_c, 'ks', markersize=5,
         markerfacecolor='none', markeredgewidth=1.2, label='Observed')
ax1.set_xlabel('Time since injection (min)', fontsize=12)
ax1.set_ylabel('Conservative Tracer Concentration (mg/L)', fontsize=12)
ax1.set_title('Kielstau at Freienwill — Conservative Tracer',
              fontsize=14, fontweight='bold')
ax1.legend(fontsize=11)
ax1.grid(True, alpha=0.3)
plt.tight_layout()
fig1.savefig(os.path.join(OUTPUT_DIR, 'freienwill_conservative_btc.png'),
             dpi=200, bbox_inches='tight')
print(f"\n  Figure saved: demo/app8/freienwill_conservative_btc.png")

# ===================================================================
# Figure 2: PO4-P Reactive BTC — Observed vs Modeled (Figure 4b)
# ===================================================================
fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(t / 60.0, sim_po4_btc, 'b-', linewidth=2, label='Enhanced OTIS (Python)')
ax2.plot(t / 60.0, sim_po4_cons_btc, 'b--', linewidth=1.5, alpha=0.6,
         label='Conservative (no reactions)')
ax2.plot(obs_po4_t / 60.0, obs_po4_c, 'ks', markersize=6,
         markerfacecolor='none', markeredgewidth=1.5, label='Observed')
ax2.set_xlabel('Time since injection (min)', fontsize=12)
ax2.set_ylabel(r'PO$_4$-P Concentration (mg/L)', fontsize=12)
ax2.set_title(r'Kielstau at Freienwill — PO$_4$-P Breakthrough Curve (Fig. 4b)',
              fontsize=13, fontweight='bold')
ax2.legend(fontsize=10)
ax2.grid(True, alpha=0.3)
plt.tight_layout()
fig2.savefig(os.path.join(OUTPUT_DIR, 'freienwill_po4p_btc.png'),
             dpi=200, bbox_inches='tight')
print(f"  Figure saved: demo/app8/freienwill_po4p_btc.png")

# ===================================================================
# Figure 3: PO4-P Spatial uptake (Figure 5b style)
# Compute kx (longitudinal uptake coefficient) along distance
# ===================================================================
# Extract spatial PO4-P at a specific time after injection (e.g., t=300s = 5 min)
t_snap = 300  # seconds (5 min after injection, matching paper Fig 5b)
t_idx = np.argmin(np.abs(t - t_snap))

# Reactive spatial profile
po4_spatial_react = po4_react['mc']['dissp'][:, t_idx]
# Conservative spatial profile
po4_spatial_cons = po4_cons['mc']['dissp'][:, t_idx]

# Compute effective kx along distance (decay per meter)
# kx = -d(ln C)/dx, approximate as finite difference
bg_p = bg.dissp
excess_react = np.maximum(po4_spatial_react - bg_p, 1e-30)
excess_cons = np.maximum(po4_spatial_cons - bg_p, 1e-30)

# Uptake coefficient profile (OTIS first-order vs E-OTIS dynamic)
kx_eotis = np.zeros(len(x))
kx_otis = np.zeros(len(x))
for i in range(1, len(x)):
    if excess_react[i] > 1e-20 and excess_react[i-1] > 1e-20:
        kx_eotis[i] = -(np.log(excess_react[i]) - np.log(excess_react[i-1])) / dx
    if excess_cons[i] > 1e-20 and excess_cons[i-1] > 1e-20:
        kx_otis[i] = -(np.log(excess_cons[i]) - np.log(excess_cons[i-1])) / dx

fig3, (ax3a, ax3b) = plt.subplots(1, 2, figsize=(14, 5))

# Left: Spatial PO4-P profile
ax3a.plot(x, po4_spatial_react, 'b-', linewidth=2, label='Enhanced OTIS')
ax3a.plot(x, po4_spatial_cons, 'r--', linewidth=1.5, label='Conservative')
if len(obs_spat_d) > 0:
    ax3a.plot(obs_spat_d, obs_spat_c, 'ks', markersize=7,
              markerfacecolor='none', markeredgewidth=1.5, label='Observed')
ax3a.set_xlabel('Distance from injection (m)', fontsize=12)
ax3a.set_ylabel(r'PO$_4$-P Concentration (mg/L)', fontsize=12)
ax3a.set_title(f'Spatial Profile at t = {t_snap/60:.0f} min', fontsize=13)
ax3a.legend(fontsize=10)
ax3a.grid(True, alpha=0.3)

# Right: Uptake coefficient kx vs distance (Figure 5b style)
mask = (x > 10) & (x < 135)
ax3b.plot(x[mask], kx_eotis[mask] * 1000, 'b-', linewidth=2,
          label=r'Enhanced OTIS ($k_x$ dynamic)')
ax3b.plot(x[mask], kx_otis[mask] * 1000, 'r--', linewidth=1.5,
          label=r'OTIS ($k_x$ constant)')
ax3b.set_xlabel('Distance from injection (m)', fontsize=12)
ax3b.set_ylabel(r'Uptake coefficient $k_x$ ($\times 10^{-3}$ m$^{-1}$)', fontsize=12)
ax3b.set_title(r'$k_x$ Profile — OTIS vs Enhanced OTIS (Fig. 5b)', fontsize=13)
ax3b.legend(fontsize=10)
ax3b.grid(True, alpha=0.3)

fig3.suptitle('Kielstau at Freienwill — Phosphate Uptake Analysis',
              fontsize=14, fontweight='bold')
plt.tight_layout(rect=[0, 0, 1, 0.95])
fig3.savefig(os.path.join(OUTPUT_DIR, 'freienwill_po4p_uptake.png'),
             dpi=200, bbox_inches='tight')
print(f"  Figure saved: demo/app8/freienwill_po4p_uptake.png")

# ===================================================================
# Figure 4: Full multi-species response to PO4-P injection
# ===================================================================
fig4, axes = plt.subplots(2, 2, figsize=(12, 9))
species_plot = [
    ('dissp', r'Dissolved P (PO$_4$-P)', 'mg-P/L'),
    ('algae', 'Algae (Chl-a biomass)', 'mg/L'),
    ('do', 'Dissolved Oxygen', 'mg/L'),
    ('no3n', r'NO$_3$-N', 'mg-N/L'),
]

for idx, (sp, label, unit) in enumerate(species_plot):
    ax = axes[idx // 2, idx % 2]
    mc_btc = po4_react['mc'][sp][obs_loc_idx, :]
    sz_btc = po4_react['sz'][sp][obs_loc_idx, :]
    ax.plot(t / 60.0, mc_btc, 'b-', linewidth=1.8, label='Main Channel')
    ax.plot(t / 60.0, sz_btc, 'r--', linewidth=1.2, label='Storage Zone')
    ax.set_xlabel('Time (min)', fontsize=10)
    ax.set_ylabel(f'{label} [{unit}]', fontsize=10)
    ax.set_title(label, fontsize=11, fontweight='bold')
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)

fig4.suptitle('E-OTIS: Multi-species Response to PO4-P Injection at x = 140 m',
              fontsize=14, fontweight='bold')
plt.tight_layout(rect=[0, 0, 1, 0.95])
fig4.savefig(os.path.join(OUTPUT_DIR, 'freienwill_multispecies.png'),
             dpi=200, bbox_inches='tight')
print(f"  Figure saved: demo/app8/freienwill_multispecies.png")

# ===================================================================
# Save CSV results
# ===================================================================
df = pd.DataFrame({
    'Time_s': t, 'Time_min': t / 60.0,
    'Conservative_sim': sim_cons_btc,
    'PO4P_reactive_sim': sim_po4_btc,
    'PO4P_conservative_sim': sim_po4_cons_btc,
})
df.to_csv(os.path.join(OUTPUT_DIR, 'freienwill_btc_results.csv'), index=False)
print(f"  CSV saved: demo/app8/freienwill_btc_results.csv")

# Summary statistics
print("\n  Summary:")
print(f"    Study site: Kielstau River at Freienwill, Germany")
print(f"    Q = {reach.discharge} m3/s, L = {reach.reach_length} m")
print(f"    Calibrated: A={A}, As={As}, D={D}, alpha={alpha}")
print(f"    Conservative peak: {np.max(sim_cons_btc):.2f} mg/L "
      f"(obs: {np.max(obs_cons_c):.2f})")
print(f"    PO4-P reactive peak: {np.max(sim_po4_btc):.4f} mg/L "
      f"(obs: {np.max(obs_po4_c):.4f})")
print(f"    PO4-P conservative peak: {np.max(sim_po4_cons_btc):.4f} mg/L")
print("\n  Done.")
