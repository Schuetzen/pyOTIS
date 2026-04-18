"""G3: spatial and temporal convergence of the PyOTIS Crank--Nicolson solver.

The solver is exercised on a single-reach, conservative, pure
advection--dispersion problem (alpha = 0, lambda = 0, no sorption).  The
grid is refined uniformly in space and time by successive factors of 2;
the expected rate is p = 2 for the Crank--Nicolson + centred-difference
scheme.

Two complementary error metrics are reported:

  (i)  E_REF: L_2 / L_inf norm vs Ogata & Banks (1961) step solution.
       The PyOTIS input deck is driven with a ramp upstream BC because
       OTIS does not support an instantaneous step.  E_REF therefore has
       an irreducible *modelling* floor equal to the response to the
       ramp minus the response to a true step.  As refinements shrink
       below that floor, E_REF plateaus.

  (ii) E_SELF: L_2 / L_inf norm vs the *finest* PyOTIS solution at each
       refinement (Richardson self-convergence).  This isolates the pure
       discretisation error and is the quantity that must decay as
       h -> 0 if the scheme is converging.  The observed order of
       accuracy is the slope of log(E_SELF) against log(h).

Outputs in ems_revision/g3_convergence/results/:
    convergence.csv         -- per-level grid spacings, E_REF, E_SELF, p
    convergence.tex         -- booktabs table
    fig_convergence.pdf     -- log-log plot with reference slope-2 line
"""
from __future__ import annotations

import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Publication-quality font sizes (>= 22 pt)
# ---------------------------------------------------------------------------
mpl.rcParams.update({
    'font.size':        22,
    'axes.titlesize':   22,
    'axes.labelsize':   22,
    'xtick.labelsize':  22,
    'ytick.labelsize':  22,
    'legend.fontsize':  22,
    'figure.titlesize': 22,
})

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(REPO_ROOT))

from otis_python.otis import run_otis

from make_inputs import (
    write_deck, L_TOTAL, D_DISP, Q_FLOW, A_MC, T_FINAL, PROBES, C0_INJ,
)
from analytical import ogata_banks


# ---------------------------------------------------------------------------
# Refinement schedule
# ---------------------------------------------------------------------------
# base:  NSEG=100 -> Delta x = 20 m;  TSTEP = 0.04 h = 144 s
# next:  double NSEG, halve TSTEP (spatial AND temporal refinement, so the
# observed order probes the *joint* convergence of the scheme.)
LEVELS = [
    # (nseg, tstep_hr)
    (100,  0.04),
    (200,  0.02),
    (400,  0.01),
    (800,  0.005),
    (1600, 0.0025),
]


# ---------------------------------------------------------------------------
# Per-level driver
# ---------------------------------------------------------------------------
def _run_level(nseg: int, tstep_hr: float) -> dict:
    """Run PyOTIS at one refinement and return sim output at the probes."""
    with tempfile.TemporaryDirectory(prefix=f'g3_n{nseg}_') as tmp:
        tmp = Path(tmp)
        write_deck(tmp, nseg=nseg, tstep_hr=tstep_hr)

        t0 = time.perf_counter()
        res = run_otis(str(tmp / 'control.inp'), output_dir=str(tmp))
        wall = time.perf_counter() - t0

        sim_t = np.asarray(res['times'], dtype=float)
        sim_c = {float(loc): np.asarray(res['conc'][loc], dtype=float)
                 for loc in res['conc']}
    return {'sim_t': sim_t, 'sim_c': sim_c, 'wall': wall}


def _evaluation_grid(sim_t_finest: np.ndarray) -> np.ndarray:
    """Common output-time grid used for all error comparisons.

    We use the finest sim_t (a subset of every coarser-level sim_t because
    the refinement schedule halves TSTEP at each level and all levels share
    the same PSTEP=TSTEP).  Coarser solutions are linearly interpolated
    onto this grid before differencing.
    """
    return sim_t_finest


def _pool_on_grid(out: dict, eval_t: np.ndarray) -> np.ndarray:
    """Stack concentrations at every probe, interpolated onto eval_t."""
    pooled = []
    sim_t = out['sim_t']
    for loc in PROBES:
        pooled.append(np.interp(eval_t, sim_t, out['sim_c'][loc]))
    return np.concatenate(pooled)


def _compare_to_analytical(pooled_sim: np.ndarray, eval_t: np.ndarray,
                           u: float) -> tuple[float, float]:
    """L_2 and L_inf error vs Ogata--Banks (1961) step solution.

    Contains an irreducible floor due to the ramp-vs-step BC mismatch.
    """
    tramp_hr = 0.10
    t_sec = (eval_t - tramp_hr / 2.0) * 3600.0
    ref = []
    for loc in PROBES:
        r = np.zeros_like(t_sec)
        pos = t_sec > 0
        r[pos] = ogata_banks(loc, t_sec[pos], u=u, D=D_DISP, C0=C0_INJ)
        ref.append(r)
    ref = np.concatenate(ref)
    err = pooled_sim - ref
    return float(np.sqrt(np.mean(err ** 2))), float(np.max(np.abs(err)))


def _compare_self(pooled_sim: np.ndarray,
                  pooled_finest: np.ndarray) -> tuple[float, float]:
    """L_2 and L_inf error of the current level vs the finest level."""
    err = pooled_sim - pooled_finest
    return float(np.sqrt(np.mean(err ** 2))), float(np.max(np.abs(err)))


def _observed_order(dx, err):
    """Per-level observed order of accuracy (log slope between consecutive levels)."""
    dx = np.asarray(dx, dtype=float)
    err = np.asarray(err, dtype=float)
    p = np.full_like(dx, np.nan)
    for i in range(1, len(dx)):
        if err[i] > 0 and err[i - 1] > 0:
            p[i] = (np.log(err[i - 1]) - np.log(err[i])) / \
                   (np.log(dx[i - 1]) - np.log(dx[i]))
    return p


# ---------------------------------------------------------------------------
# LaTeX + figure
# ---------------------------------------------------------------------------
def write_latex_table(df: pd.DataFrame, path: Path):
    hdr = (
        r"\begin{table}[htbp]" "\n"
        r"\centering" "\n"
        r"\caption{Spatial/temporal convergence of the PyOTIS "
        r"Crank--Nicolson solver on a pure advection--dispersion problem "
        r"($u=0.1$~m\,s$^{-1}$, $D=2.0$~m$^{2}$\,s$^{-1}$).  The grid is "
        r"refined by a constant factor of~2 in both space and time.  "
        r"$E_{\mathrm{ref}}$: $L_{2}$ error against the \citet{OgataBanks1961} "
        r"step solution (contains a ramp-vs-step BC modelling floor); "
        r"$E_{\mathrm{self}}$: $L_{2}$ error against the finest-grid "
        r"PyOTIS solution (Richardson self-convergence).  The observed "
        r"order $p$ is the log-log slope of $E_{\mathrm{self}}$ between "
        r"successive levels; the ideal value is $p=2$.}" "\n"
        r"\label{tab:convergence}" "\n"
        r"\small" "\n"
        r"\begin{tabular}{@{}rrrrrrr@{}}" "\n"
        r"\toprule" "\n"
        r"NSEG & $\Delta x$ (m) & $\Delta t$ (s) "
        r"& $E_{\mathrm{ref}}^{L_{2}}$ & $E_{\mathrm{ref}}^{L_{\infty}}$ "
        r"& $E_{\mathrm{self}}^{L_{2}}$ & obs. $p$ \\" "\n"
        r"\midrule" "\n"
    )
    body = []
    for _, r in df.iterrows():
        p_str = '---' if np.isnan(r['p_obs']) else f"{r['p_obs']:.2f}"
        eself = '---' if np.isnan(r['e_self_L2']) else f"{r['e_self_L2']:.3e}"
        body.append(
            f"{int(r['nseg'])} & {r['dx']:.3f} & {r['dt_s']:.3f} "
            f"& {r['e_ref_L2']:.3e} & {r['e_ref_Linf']:.3e} "
            f"& {eself} & {p_str} \\\\"
        )
    ftr = r"\bottomrule" "\n" r"\end{tabular}" "\n" r"\end{table}" "\n"
    path.write_text(hdr + '\n'.join(body) + '\n' + ftr, encoding='utf-8')
    print(f"  Wrote LaTeX: {path.relative_to(REPO_ROOT)}")


def plot_convergence(df: pd.DataFrame, out_pdf: Path):
    fig, ax = plt.subplots(figsize=(11, 8))
    dx = df['dx'].values
    e_ref_L2  = df['e_ref_L2'].values
    e_self_L2 = df['e_self_L2'].values

    # vs analytical
    ax.loglog(dx, e_ref_L2, 'o-', c='#888888', ms=14, lw=2.2,
              label=r'$E_{\mathrm{ref}}^{L_2}$ (Ogata--Banks)')
    # self convergence
    m = np.isfinite(e_self_L2) & (e_self_L2 > 0)
    ax.loglog(dx[m], e_self_L2[m], 's-', c='#1f77b4', ms=15, lw=2.6,
              label=r'$E_{\mathrm{self}}^{L_2}$ (finest grid)')

    # Reference slope-2 anchored at the coarsest *self* point
    if m.any():
        dx0 = dx[m][0]; e0 = e_self_L2[m][0]
        ref = e0 * (dx / dx0) ** 2
        ax.loglog(dx, ref, 'k:', lw=2.0, label=r'slope $=2$ (ideal)')

    ax.set_xlabel(r'$\Delta x$ (m)')
    ax.set_ylabel(r'Error ($L_2$)')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(loc='lower left')
    ax.invert_xaxis()  # coarsest on the right
    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches='tight')
    plt.close(fig)
    print(f"  Wrote figure: {out_pdf.relative_to(REPO_ROOT)}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    results_dir = HERE / 'results'
    results_dir.mkdir(parents=True, exist_ok=True)

    u = Q_FLOW / A_MC
    print(f"[G3] Configuration: L={L_TOTAL} m, Q={Q_FLOW} m^3/s, "
          f"A={A_MC} m^2, u={u} m/s, D={D_DISP} m^2/s, T={T_FINAL} h")

    # First pass: run every level and stash the raw output
    raw = {}
    rows = []
    for nseg, tstep in LEVELS:
        print(f"\n[G3] Refinement: NSEG={nseg}, TSTEP={tstep} h")
        out = _run_level(nseg, tstep)
        raw[nseg] = out
        dx = L_TOTAL / nseg
        dt_s = tstep * 3600.0
        print(f"     dx={dx:.3f} m, dt={dt_s:.3f} s, wall={out['wall']:.2f}s, "
              f"n_out_times={len(out['sim_t'])}")
        rows.append({'nseg': nseg, 'dx': dx, 'dt_s': dt_s,
                     'wall_s': out['wall']})

    # Common evaluation grid = the finest sim_t.  Coarser solutions are
    # linearly interpolated onto it before differencing.
    finest_nseg = LEVELS[-1][0]
    eval_t = _evaluation_grid(raw[finest_nseg]['sim_t'])
    pooled = {n: _pool_on_grid(raw[n], eval_t) for n in raw}

    # E_ref : vs Ogata-Banks analytical
    # E_self: vs the finest PyOTIS solution (Richardson self-convergence)
    for row in rows:
        n = row['nseg']
        e_ref_L2, e_ref_Linf = _compare_to_analytical(pooled[n], eval_t, u=u)
        row['e_ref_L2']   = e_ref_L2
        row['e_ref_Linf'] = e_ref_Linf
        if n == finest_nseg:
            row['e_self_L2']   = float('nan')
            row['e_self_Linf'] = float('nan')
        else:
            e_s_L2, e_s_Linf = _compare_self(pooled[n], pooled[finest_nseg])
            row['e_self_L2']   = e_s_L2
            row['e_self_Linf'] = e_s_Linf

    df = pd.DataFrame(rows)
    df['p_obs'] = _observed_order(df['dx'].values, df['e_self_L2'].values)

    print("\n[G3] Summary:")
    cols = ['nseg', 'dx', 'dt_s', 'e_ref_L2', 'e_ref_Linf',
            'e_self_L2', 'e_self_Linf', 'p_obs', 'wall_s']
    print(df[cols].to_string(index=False, float_format='%.3e'))

    csv = results_dir / 'convergence.csv'
    df[cols].to_csv(csv, index=False, float_format='%.6e')
    print(f"\n  Wrote CSV: {csv.relative_to(REPO_ROOT)}")

    write_latex_table(df, results_dir / 'convergence.tex')
    plot_convergence(df, results_dir / 'fig_convergence.pdf')

    # Verdict on observed order (average over the coarser levels that
    # have not yet saturated in the self-convergence sense).
    p_valid = df['p_obs'].dropna()
    if len(p_valid) >= 2:
        p_mid = float(p_valid.iloc[:min(3, len(p_valid))].mean())
        print(f"\n[G3] Mean observed order over the coarsest {min(3, len(p_valid))} "
              f"self-convergence levels: p = {p_mid:.2f}  (ideal = 2.00)")

    print("\n[G3] done.")


if __name__ == '__main__':
    main()
