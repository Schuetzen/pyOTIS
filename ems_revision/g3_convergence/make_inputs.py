"""Generate isolated OTIS input decks for the convergence study.

A single call to ``write_deck`` produces three files in a fresh directory:
    control.inp   - tells OTIS where to find the other files
    params.inp    - reach geometry, time step, print locations, BCs
    q.inp         - steady flow file

All physical parameters are hard-coded below and chosen so that the
problem reduces to pure advection--dispersion (alpha = 0, lambda = 0),
for which the Ogata--Banks (1961) closed form is an exact reference.
"""
from __future__ import annotations

from pathlib import Path

# ---------------------------------------------------------------------------
# Physical problem parameters (identical for every refinement level)
# ---------------------------------------------------------------------------
L_TOTAL = 2000.0     # total reach length, m
D_DISP  = 2.0        # longitudinal dispersion, m^2/s
Q_FLOW  = 0.2        # discharge, m^3/s
A_MC    = 2.0        # main-channel area, m^2  -> u = Q/A = 0.1 m/s
A_SZ    = 1.0e6      # storage area; with alpha = 0 this is inert
ALPHA   = 0.0
C0_INJ  = 1.0        # step amplitude at upstream inlet
T_START = 0.0
T_FINAL = 3.0        # hours; front reaches x = u*T = 1080 m
# Probe locations (common to every grid level).  Must sit on segment
# centres at every refinement level; choose multiples of the coarsest
# Delta x = 20 m.
PROBES  = (200.0, 500.0, 800.0, 1100.0, 1400.0, 1700.0)


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------
def write_deck(out_dir: Path, nseg: int, tstep_hr: float):
    """Write control.inp / params.inp / q.inp to out_dir.

    Parameters
    ----------
    nseg     : int    -- number of computational segments (>= 100)
    tstep_hr : float  -- time step in hours

    The upstream BC is a smoothed step, implemented via IBOUND = 3
    (interpolated) with three knots:
        (t=0, C=0), (t=tramp, C=C0), (t=T_final, C=C0).
    A small tramp is necessary because a true discontinuity introduces an
    O(1) initial-condition error that pollutes any order-of-convergence
    study.  tramp is held constant across all refinements, so the same
    smoothed BC is sampled by every grid and the convergence order is
    unaffected.
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    tramp_hr = 0.10   # 6 minutes ~ 360 s  (slow enough to resolve)
    rchlen = L_TOTAL

    control = (
        "params.inp\n"
        "q.inp\n"
        "solute.out\n"
    )
    (out_dir / 'control.inp').write_text(control)

    probe_lines = '\n'.join(f'{p:.1f}' for p in PROBES)

    params = f"""##########################################################################
# G3 convergence deck.  Pure advection-dispersion, alpha = 0, lambda = 0.
# Reference: Ogata & Banks (1961) step-inlet analytical solution.
##########################################################################
G3 MMS test (NSEG = {nseg}, TSTEP = {tstep_hr:.6f} h) | TITLE
 1            |      PRTOPT
 {tstep_hr:.6f}   |      PSTEP  [hour]
 {tstep_hr:.6f}   |      TSTEP  [hour]
 {T_START:.3f}        |      TSTART [hour]
 {T_FINAL:.3f}        |      TFINAL [hour]
 0.0          |      XSTART [L]
 0.0          |      DSBOUND
  1           |      NREACH
###########################################################
#NSEG RCHLEN       DISP         AREA2        ALPHA
###########################################################
{nseg:<4d} {rchlen:<12.3f} {D_DISP:<12.6f} {A_SZ:<12.3f} {ALPHA:<12.6e}
###########################################################
# NSOLUTE IDECAY ISORB
###########################################################
1    0    0
###########################################################
#  Decay Coefficients  (IDECAY=1 only)
###########################################################
###########################################################
#  Sorption Parameters  (ISORB=1 only)
###########################################################
###########################################################
#  Print Information
###########################################################
{len(PROBES):<5d} 1             NPRINT  IOPT
{probe_lines}
###########################################################
#  Boundary Conditions  (IBOUND=3 = linear interpolation in time)
###########################################################
3    3            NBOUND  IBOUND
# USTIME       USBC
 0.000000     0.000000
 {tramp_hr:<12.6f} {C0_INJ:<12.6f}
 {T_FINAL:<12.6f} {C0_INJ:<12.6f}
"""
    (out_dir / 'params.inp').write_text(params)

    q_file = f"""##########################################################################
# G3 convergence steady flow file
##########################################################################
0.00                 QSTEP [hour]
{Q_FLOW:<12.6f}         QSTART [L^3/second]
############################################################
# QLATIN  QLATOUT  AREA   CLATIN
############################################################
0.00         0.00         {A_MC:.6f}    0.0
"""
    (out_dir / 'q.inp').write_text(q_file)
