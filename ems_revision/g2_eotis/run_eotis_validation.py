"""
Quantitative validation of PyOTIS E-OTIS module against Kielstau River
observed data (Femeena et al., 2020).

Computes NSE, KGE, RMSE, PBIAS for:
  - Conservative tracer BTC at x = 140 m
  - PO4-P reactive BTC at x = 140 m

Writes results to:
  results/eotis_validation.csv
  results/eotis_validation.tex
"""

import os
import sys
import numpy as np
import pandas as pd

# ---- path setup ----
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, os.pardir, os.pardir))
RESULTS_DIR = os.path.join(SCRIPT_DIR, "results")
os.makedirs(RESULTS_DIR, exist_ok=True)

sys.path.insert(0, REPO_DIR)
sys.path.insert(0, os.path.join(REPO_DIR, "ems_revision"))

# ---- imports ----
from otis_python.eotis import run_eotis, run_eotis_conservative
from otis_python.eotis_reactions import (
    ReachParams, BackgroundConc, ReactionParams,
)
from g1_gof.metrics import nse, kge, rmse, pbias, r2, all_metrics

# =====================================================================
# 1. Load observed data
# =====================================================================
xls_path = os.path.join(REPO_DIR, "E-OTIS", "InputData.xlsx")
obs_df = pd.read_excel(xls_path, "ObservedData")

obs_cons_t = obs_df["Time (s)"].dropna().values
obs_cons_c = obs_df["Conservative Tracer Concentration"].dropna().values

obs_po4_t = obs_df["Time (s).1"].dropna().values
obs_po4_c = obs_df["Reactive Tracer Concentration"].dropna().values

print(f"Observed data loaded: {len(obs_cons_t)} conservative pts, "
      f"{len(obs_po4_t)} PO4-P pts")

# =====================================================================
# 2. Set up parameters (same as run_app8.py)
# =====================================================================
reach = ReachParams(
    reach_length=140.0, depth=0.32, discharge=0.306,
    daylength=12.0, radiation=10.0, temperature=9.5,
)
bg = BackgroundConc(
    algae=5.95, do=7.0, nh3n=0.1, no2n=0.05, no3n=4.0,
    dissp=0.27, cbod=0.0, orgn=0.0, orgp=0.0,
)
rp = ReactionParams()

A = 0.5972
As = 0.1868
D = 0.1115
alpha = 0.009010

dx = 5.0
dt = 1.0
T_total = 900.0

cons_mass = 8000.0
po4p_mass = 250.0 * 31.0 / 136.0
V_inj = 30.0
tin = 3

# =====================================================================
# 3. Run simulations
# =====================================================================
print("Running conservative tracer simulation...")
cons_res = run_eotis_conservative(
    dx=dx, dt=dt, T_total=T_total,
    injection_mass=cons_mass, injection_volume=V_inj,
    injection_duration=tin,
    A=A, As=As, D=D, alpha=alpha,
    reach=reach, bg_conc=263.74,
)

x = cons_res["x"]
t = cons_res["t"]
obs_loc_idx = np.argmin(np.abs(x - 140.0))
sim_cons_btc = cons_res["mc"][obs_loc_idx, :]

print("Running PO4-P reactive simulation (Enhanced OTIS)...")
po4_react = run_eotis(
    dx=dx, dt=dt, T_total=T_total,
    injection_mass=po4p_mass, injection_volume=V_inj,
    injection_duration=tin,
    A=A, As=As, D=D, alpha=alpha,
    injection_species="dissp",
    reach=reach, bg=bg, rp=rp,
)
sim_po4_btc = po4_react["mc"]["dissp"][obs_loc_idx, :]

# =====================================================================
# 4. Compute GOF metrics
# =====================================================================
cons_metrics = all_metrics(t, sim_cons_btc, obs_cons_t, obs_cons_c)
po4_metrics  = all_metrics(t, sim_po4_btc,  obs_po4_t,  obs_po4_c)

rows = []
for label, m in [("Conservative tracer", cons_metrics),
                 ("PO4-P (reactive)", po4_metrics)]:
    rows.append({
        "Variable": label,
        "n": m["n_obs"],
        "NSE": m["nse"],
        "KGE": m["kge"],
        "R2": m["r2"],
        "RMSE": m["rmse"],
        "PBIAS (%)": m["pbias"],
    })

df_out = pd.DataFrame(rows)

# =====================================================================
# 5. Print, save CSV, save LaTeX
# =====================================================================
print("\n" + "=" * 70)
print("  E-OTIS Validation: Kielstau River at x = 140 m")
print("=" * 70)
print(df_out.to_string(index=False))
print()

csv_path = os.path.join(RESULTS_DIR, "eotis_validation.csv")
df_out.to_csv(csv_path, index=False)
print(f"CSV  saved: {csv_path}")

# --- LaTeX booktabs table ---
tex_path = os.path.join(RESULTS_DIR, "eotis_validation.tex")

lines = []
lines.append(r"\begin{table}[htbp]")
lines.append(r"  \centering")
lines.append(r"  \caption{Goodness-of-fit metrics for the PyOTIS E-OTIS module "
             r"validated against observed data at the Kielstau River (Freienwill), "
             r"$x = 140$\,m.}")
lines.append(r"  \label{tab:eotis_validation}")
lines.append(r"  \begin{tabular}{lcccccc}")
lines.append(r"    \toprule")
lines.append(r"    Variable & $n$ & NSE & KGE & $R^2$ & RMSE & PBIAS (\%) \\")
lines.append(r"    \midrule")
for _, row in df_out.iterrows():
    lines.append(
        f"    {row['Variable']} & {int(row['n'])} & "
        f"{row['NSE']:.3f} & {row['KGE']:.3f} & "
        f"{row['R2']:.3f} & {row['RMSE']:.4f} & "
        f"{row['PBIAS (%)']:.1f} \\\\"
    )
lines.append(r"    \bottomrule")
lines.append(r"  \end{tabular}")
lines.append(r"\end{table}")

tex_content = "\n".join(lines) + "\n"
with open(tex_path, "w") as f:
    f.write(tex_content)
print(f"TeX  saved: {tex_path}")
print("\nDone.")
