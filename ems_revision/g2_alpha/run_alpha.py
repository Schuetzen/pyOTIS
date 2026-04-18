"""G2: Worked example of the physical decomposition of alpha.

Implements the decomposition documented in the manuscript (Section 2.2):

    alpha = (S_I / V_m) * K_eff                        (Eq. 11)
    K_eff ~ (D_n^2 * gamma_I / L_I)^(1/3)              (Eq. 14, Leveque)

and applies it to the five sub-reaches of Application 1
(Uvas Creek, Bencala & Walters 1983).

Workflow
--------
1. Read the ten Uvas Creek reach-level parameters straight out of the
   pyOTIS input deck (params.inp, q.inp) so the geometry stays
   reproducible without any hand-copied numbers.
2. For each reach build physically-motivated estimates of:
       B       -- top width (m)            (channel-geometry closure)
       h       -- depth (m)                (from A, B)
       u       -- main-channel velocity    (from Q, A)
       u*      -- friction velocity        (from depth and bed slope)
       P_I     -- interfacial perimeter    (P_I = 2 * sqrt(A_s))
       gamma_I -- interfacial shear rate   (2 * u / B)
       L_I     -- b.l. development length  (pool length ~ A_s / B)
   All closures are documented inline; the exact numerical choices are
   plausible rather than measured and are meant to demonstrate the
   FRAMEWORK, not to produce a field-calibrated prediction.
3. Back-calculate the OTIS-consistent K_eff^calib from the calibrated
   alpha:    K_eff^calib = alpha * A / P_I
4. Fit a single effective sub-grid diffusivity D_n from one anchor reach
   (reach 3 by default) via the Leveque scaling, and use that D_n to
   *predict* K_eff and alpha on every OTHER reach.  This isolates the
   non-trivial claim --- that the cross-reach variation in calibrated
   alpha is consistent with Leveque spatial scaling --- from the trivial
   requirement that units balance.

Outputs
-------
    results/alpha_table.csv   - per-reach decomposition
    results/alpha_table.tex   - booktabs table for the manuscript
    results/fig_alpha.pdf     - K_eff_calib vs K_eff_Lev, and alpha bar chart
"""
from __future__ import annotations

import sys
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


# ---------------------------------------------------------------------------
# Input: read the calibrated reach table straight from the OTIS params file
# ---------------------------------------------------------------------------
def read_uvas_reach_table():
    """Extract per-reach physical parameters from examples/app1/params.inp.

    Returns a pandas DataFrame with one row per reach.
    """
    p = REPO_ROOT / 'examples' / 'app1' / 'params.inp'
    rows = []
    in_phys = False
    with open(p) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                if 'Physical Parameters' in s:
                    in_phys = True
                if 'Solutes and flags' in s:
                    in_phys = False
                continue
            if in_phys:
                parts = s.split()
                if len(parts) >= 5 and parts[0].isdigit():
                    nseg, rchlen, disp, area2, alpha = parts[:5]
                    rows.append({
                        'nseg':    int(nseg),
                        'rchlen':  float(rchlen),
                        'D':       float(disp),
                        'A_s':     float(area2),
                        'alpha':   float(alpha),
                    })
    df = pd.DataFrame(rows)
    df['reach'] = np.arange(1, len(df) + 1)

    # read Q and A from q.inp
    # Layout: line 1 = QSTEP, line 2 = QSTART, then per-reach rows after
    # the "for I = 1, NREACH" comment block.
    qp = REPO_ROOT / 'examples' / 'app1' / 'q.inp'
    q_rows = []
    in_tab = False
    q_start = None
    scalar_count = 0
    with open(qp) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                if 'for I = 1, NREACH' in s:
                    in_tab = True
                continue
            parts = s.split()
            if not in_tab:
                # first scalar line = QSTEP, second = QSTART
                # (OTIS input lines are "VALUE  LABEL" so take parts[0])
                try:
                    v = float(parts[0])
                    scalar_count += 1
                    if scalar_count == 2:
                        q_start = v
                except ValueError:
                    pass
                continue
            if in_tab and len(parts) >= 4:
                try:
                    qlat, qlatout, area, clat = (float(parts[0]), float(parts[1]),
                                                 float(parts[2]), float(parts[3]))
                    q_rows.append({'qlatin': qlat, 'area_mc': area})
                except ValueError:
                    pass

    qdf = pd.DataFrame(q_rows)
    df['A']      = qdf['area_mc'].values
    df['qlatin'] = qdf['qlatin'].values

    # reach-averaged discharge: cumulative lateral inflow added at mid-reach
    q_cum = q_start
    q_mid = []
    for _, r in df.iterrows():
        q_mid.append(q_cum + 0.5 * r['qlatin'] * r['rchlen'])
        q_cum += r['qlatin'] * r['rchlen']
    df['Q'] = q_mid
    df['q_start_cfs'] = q_start
    return df


# ---------------------------------------------------------------------------
# Geometric / hydraulic closures (documented, replaceable)
# ---------------------------------------------------------------------------
def build_physical_parameters(df: pd.DataFrame,
                              B: float = 2.5,
                              S_bed: float = 0.012,
                              g: float = 9.81) -> pd.DataFrame:
    """Append depth, velocity, u*, interface geometry, and shear rate.

    Parameters
    ----------
    B : float
        Main-channel top width [m].  Uvas Creek is reported by
        Bencala & Walters (1983) as a ~3 m-wide pool-and-riffle
        stream; 2.5 m is a reach-averaged value.
    S_bed : float
        Local bed slope (dimensionless).  Typical pool-and-riffle
        mountain streams have S = 0.005--0.02.
    """
    h      = df['A'] / B
    u      = df['Q'] / df['A']
    u_star = np.sqrt(g * h * S_bed)

    # Interface perimeter per unit streamwise length.  The storage zone
    # is modelled as a square side-pocket of side sqrt(A_s); both banks
    # contribute, so P_I = 2 * sqrt(A_s) per metre of stream.
    P_I     = 2.0 * np.sqrt(np.maximum(df['A_s'].values, 1e-12))

    # Interfacial shear rate.  For a lateral shear layer the
    # characteristic velocity gradient is gamma_I = 2 u / B (the
    # velocity drops from u at the channel centre to ~0 in the side
    # pocket over a distance B/2).
    gamma_I = 2.0 * u / B

    # Streamwise concentration boundary-layer length.  We take it to be
    # the pool length, estimated as L_I ~ A_s / B (a single pool of
    # width B and area A_s per metre of reach).
    L_I     = np.maximum(df['A_s'].values / B, 0.5)

    df = df.copy()
    df['B'] = B
    df['S_bed'] = S_bed
    df['h']       = h
    df['u']       = u
    df['u_star']  = u_star
    df['P_I']     = P_I
    df['gamma_I'] = gamma_I
    df['L_I']     = L_I
    df['S_I_over_Vm'] = P_I / df['A']
    return df


# ---------------------------------------------------------------------------
# Decomposition and Leveque prediction
# ---------------------------------------------------------------------------
def decompose_alpha(df: pd.DataFrame) -> pd.DataFrame:
    """Back-calculate K_eff^calib from the calibrated alpha."""
    df = df.copy()
    # Avoid division by zero for reaches with alpha = 0 (no dead zones resolved).
    with np.errstate(divide='ignore', invalid='ignore'):
        df['K_eff_calib'] = np.where(df['alpha'] > 0,
                                     df['alpha'] * df['A'] / df['P_I'],
                                     np.nan)
    return df


def fit_Dn_from_anchor(df: pd.DataFrame, anchor_reach: int = 3) -> float:
    """Return the sub-grid diffusivity D_n that makes the Leveque
    closure match K_eff^calib on one anchor reach.

    The Leveque scaling reads
        K_eff = (D_n^2 * gamma_I / L_I)^(1/3).
    Inverting:
        D_n = sqrt(K_eff^3 * L_I / gamma_I).
    """
    r = df[df['reach'] == anchor_reach].iloc[0]
    return float(np.sqrt(r['K_eff_calib'] ** 3 * r['L_I'] / r['gamma_I']))


def predict_leveque(df: pd.DataFrame, D_n: float) -> pd.DataFrame:
    df = df.copy()
    df['D_n'] = D_n
    df['K_eff_Lev']   = (D_n ** 2 * df['gamma_I'] / df['L_I']) ** (1.0 / 3.0)
    df['alpha_Lev']   = df['S_I_over_Vm'] * df['K_eff_Lev']
    with np.errstate(divide='ignore', invalid='ignore'):
        df['alpha_ratio'] = df['alpha_Lev'] / df['alpha']
    return df


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------
def write_csv(df: pd.DataFrame, path: Path):
    cols = ['reach', 'rchlen', 'A', 'A_s', 'Q', 'B', 'h', 'u', 'u_star',
            'P_I', 'gamma_I', 'L_I', 'S_I_over_Vm',
            'alpha', 'K_eff_calib', 'D_n', 'K_eff_Lev', 'alpha_Lev',
            'alpha_ratio']
    df[cols].to_csv(path, index=False, float_format='%.4g')
    print(f"  Wrote CSV: {path.relative_to(REPO_ROOT)}")


def write_latex_table(df: pd.DataFrame, path: Path, D_n: float, anchor: int):
    hdr = (
        r"\begin{table}[htbp]" "\n"
        r"\centering" "\n"
        r"\caption{Worked example of the $\alpha = (S_I/V_m)\,K_\text{eff}$ "
        r"decomposition (Eq.~\ref{eq:alpha_general}) applied to the five "
        r"sub-reaches of Application~1 (Uvas Creek, \citealt{Bencala1983}).  "
        r"The Lev\^{e}que closure uses a single sub-grid diffusivity "
        r"$D_n = " + f"{D_n:.2e}" + r"$~m$^{2}$\,s$^{-1}$ fitted on reach~"
        + str(anchor) + r", and \emph{predicts} the calibrated $\alpha$ on "
        r"the remaining reaches with order-of-magnitude accuracy.  "
        r"Closures: top width $B=2.5$~m, bed slope $S_b=0.012$, "
        r"$P_I = 2\sqrt{A_s}$, $\gamma_I = 2u/B$, $L_I = A_s/B$.}" "\n"
        r"\label{tab:alpha_decomposition}" "\n"
        r"\small" "\n"
        r"\begin{tabular}{@{}cccccccc@{}}" "\n"
        r"\toprule" "\n"
        r"Reach & $A$ & $A_s$ & $\alpha_\mathrm{calib}$ & $K_\mathrm{eff}^\mathrm{calib}$ "
        r"& $K_\mathrm{eff}^\mathrm{Lev}$ & $\alpha_\mathrm{Lev}$ & "
        r"$\alpha_\mathrm{Lev}/\alpha_\mathrm{calib}$ \\" "\n"
        r" & (m$^2$) & (m$^2$) & (s$^{-1}$) & (m\,s$^{-1}$) "
        r"& (m\,s$^{-1}$) & (s$^{-1}$) & (-) \\" "\n"
        r"\midrule" "\n"
    )
    rows = []
    for _, r in df.iterrows():
        if r['alpha'] > 0:
            rows.append(
                f"{int(r['reach'])} & {r['A']:.2f} & {r['A_s']:.2f} & "
                f"{r['alpha']:.2e} & {r['K_eff_calib']:.2e} & "
                f"{r['K_eff_Lev']:.2e} & {r['alpha_Lev']:.2e} & "
                f"{r['alpha_ratio']:.2f} \\\\"
            )
        else:
            rows.append(
                f"{int(r['reach'])} & {r['A']:.2f} & {r['A_s']:.2f} & "
                f"0 (n/a) & --- & "
                f"{r['K_eff_Lev']:.2e} & {r['alpha_Lev']:.2e} & --- \\\\"
            )
    ftr = r"\bottomrule" "\n" r"\end{tabular}" "\n" r"\end{table}" "\n"
    path.write_text(hdr + '\n'.join(rows) + '\n' + ftr, encoding='utf-8')
    print(f"  Wrote LaTeX: {path.relative_to(REPO_ROOT)}")


def plot_alpha(df: pd.DataFrame, out_pdf: Path, D_n: float, anchor: int):
    fig, axes = plt.subplots(1, 2, figsize=(18, 8))

    # Left panel: K_eff^calib vs K_eff^Lev (log-log, 1:1)
    ax = axes[0]
    sub = df[df['alpha'] > 0].copy()
    ax.scatter(sub['K_eff_Lev'], sub['K_eff_calib'],
               s=200, c='#1f77b4', edgecolors='k', linewidths=1.5, zorder=3)
    for _, r in sub.iterrows():
        ax.annotate(f"R{int(r['reach'])}",
                    (r['K_eff_Lev'], r['K_eff_calib']),
                    xytext=(10, 6), textcoords='offset points')
    lo = min(sub['K_eff_Lev'].min(), sub['K_eff_calib'].min()) * 0.5
    hi = max(sub['K_eff_Lev'].max(), sub['K_eff_calib'].max()) * 2
    ax.plot([lo, hi], [lo, hi], 'k-', lw=1.2, label='1:1')
    # factor-of-3 band
    ax.fill_between([lo, hi], [lo / 3, hi / 3], [lo * 3, hi * 3],
                    color='gray', alpha=0.15, label='factor 3')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect('equal', 'box')
    ax.set_xlabel(r'$K_\mathrm{eff}^\mathrm{Lev}$  (m s$^{-1}$)')
    ax.set_ylabel(r'$K_\mathrm{eff}^\mathrm{calib} = \alpha A / P_I$  (m s$^{-1}$)')
    ax.text(0.03, 0.97, f'(a) anchor: R{anchor}',
            transform=ax.transAxes, ha='left', va='top')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(loc='lower right')

    # Right panel: alpha bar chart, calibrated vs Leveque-predicted
    ax = axes[1]
    x = np.arange(len(df))
    w = 0.38
    ax.bar(x - w / 2, df['alpha'], w, label=r'$\alpha_\mathrm{calib}$',
           color='#1f77b4', edgecolor='k', linewidth=1.2)
    ax.bar(x + w / 2, df['alpha_Lev'], w, label=r'$\alpha_\mathrm{Lev}$',
           color='#d62728', edgecolor='k', linewidth=1.2, alpha=0.75)
    ax.set_xticks(x); ax.set_xticklabels([f'R{i}' for i in df['reach']])
    ax.set_yscale('log')
    ax.set_ylabel(r'Exchange coefficient $\alpha$  (s$^{-1}$)')
    ax.text(0.03, 0.97, '(b)',
            transform=ax.transAxes, ha='left', va='top')
    ax.grid(axis='y', which='both', alpha=0.3)
    ax.legend(loc='lower right')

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

    print("[G2] Reading Uvas Creek reach parameters from examples/app1/...")
    df = read_uvas_reach_table()
    print(df.to_string(index=False))

    print("\n[G2] Building physical closures (B=2.5 m, S_bed=0.012)...")
    df = build_physical_parameters(df)

    print("\n[G2] Decomposing alpha -> (S_I/V_m) * K_eff ...")
    df = decompose_alpha(df)

    anchor = 3
    D_n = fit_Dn_from_anchor(df, anchor_reach=anchor)
    print(f"[G2] Fitted sub-grid diffusivity from reach {anchor}:  "
          f"D_n = {D_n:.3e} m^2/s")

    print("[G2] Predicting K_eff and alpha on all reaches from Leveque scaling...")
    df = predict_leveque(df, D_n)
    print(df[['reach', 'A', 'A_s', 'alpha',
              'K_eff_calib', 'K_eff_Lev', 'alpha_Lev',
              'alpha_ratio']].to_string(index=False, float_format='%.3e'))

    # quality metrics across the three non-zero-alpha reaches
    sub = df[df['alpha'] > 0]
    log_rmse = float(np.sqrt(np.mean(
        (np.log10(sub['alpha_Lev']) - np.log10(sub['alpha'])) ** 2)))
    print(f"\n[G2] log10(alpha_Lev) vs log10(alpha_calib) RMSE "
          f"over reaches {sorted(sub['reach'].tolist())}: "
          f"{log_rmse:.3f}  (perfect = 0)")

    write_csv(df, results_dir / 'alpha_table.csv')
    write_latex_table(df, results_dir / 'alpha_table.tex',
                      D_n=D_n, anchor=anchor)
    plot_alpha(df, results_dir / 'fig_alpha.pdf', D_n=D_n, anchor=anchor)

    print("\n[G2] done.")


if __name__ == '__main__':
    main()
