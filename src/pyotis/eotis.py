"""
eotis.py - E-OTIS Simulation Driver

Extended OTIS: couples the OTIS transient-storage advection-dispersion
solver with QUAL2E-style multi-species water quality reactions.

The MATLAB E-OTIS uses an EXPLICIT (FTCS) finite-difference scheme for
advection-dispersion, with reaction source terms added at each time step.
This Python version faithfully replicates that approach.

Governing equations for each species S in the main channel:
    dS/dt = u*dS/dx_adv + D*d2S/dx2_disp + alpha*(Ss - S) + R_mc(S)

Storage zone:
    dSs/dt = -alpha*A/As*(Ss - S) + R_sz(Ss)

where R_mc and R_sz are the QUAL2E reaction source/sink terms.

Usage:
    from otis_python.eotis import run_eotis
    results = run_eotis(params)
"""

import numpy as np
from .eotis_reactions import (
    ReachParams, BackgroundConc, ReactionParams,
    compute_temperature_adjusted, compute_reactions_mc, compute_reactions_sz,
    SPECIES,
)


def run_eotis(dx=5.0, dt=1.0, T_total=900.0,
              injection_mass=0.0, injection_volume=1.0, injection_duration=60,
              A=0.4, As=0.2, D=0.5, alpha=1e-4,
              injection_species='no3n',
              reach=None, bg=None, rp=None,
              print_locs=None):
    """Run an E-OTIS simulation.

    Parameters
    ----------
    dx : float - spatial step [m]
    dt : float - time step [s]
    T_total : float - total simulation time [s]
    injection_mass : float - injected mass [grams]
    injection_volume : float - injection volume [liters]
    injection_duration : int - injection duration [time steps]
    A : float - main channel cross-sectional area [m2]
    As : float - storage zone cross-sectional area [m2]
    D : float - dispersion coefficient [m2/s]
    alpha : float - storage zone exchange coefficient [1/s]
    injection_species : str - which species to inject ('no3n','nh3n','dissp', or None)
    reach : ReachParams or None
    bg : BackgroundConc or None
    rp : ReactionParams or None
    print_locs : list of distances [m] to record results (None = all)

    Returns
    -------
    results : dict with keys:
        'x' : ndarray (nx,) - spatial coordinates
        't' : ndarray (nt,) - time coordinates [s]
        'mc' : dict of species -> ndarray (nx, nt) - main channel concentrations
        'sz' : dict of species -> ndarray (nx, nt) - storage zone concentrations
        'params' : dict of simulation parameters
    """
    if reach is None:
        reach = ReachParams()
    if bg is None:
        bg = BackgroundConc()
    if rp is None:
        rp = ReactionParams()

    L = reach.reach_length
    q = reach.discharge
    u = q / A  # average velocity [m/s]

    x = np.arange(0, L + dx, dx)
    t = np.arange(0, T_total + dt, dt)
    nx = len(x)
    nt = len(t)

    # Check CFL stability
    cfl_adv = u * dt / dx
    cfl_disp = D * dt / dx**2
    if cfl_adv > 1.0 or cfl_disp > 0.5:
        import warnings
        warnings.warn(
            f"Stability warning: CFL_adv={cfl_adv:.3f} (should be <1), "
            f"CFL_disp={cfl_disp:.3f} (should be <0.5). "
            f"Consider reducing dt or increasing dx."
        )

    # Initialize concentration matrices (nx, nt) for each species
    mc = {}  # main channel
    sz = {}  # storage zone

    bg_vals = {
        'algae': bg.algae, 'do': bg.do, 'cbod': bg.cbod,
        'orgn': bg.orgn, 'nh3n': bg.nh3n, 'no2n': bg.no2n,
        'no3n': bg.no3n, 'orgp': bg.orgp, 'dissp': bg.dissp,
    }

    for sp in SPECIES:
        mc[sp] = np.full((nx, nt), bg_vals[sp])
        sz[sp] = np.full((nx, nt), bg_vals[sp])

    # Apply injection boundary condition at x=0 for the specified species
    # MATLAB formula: consin = M*1000/V  (M in grams, V in liters -> mg/L)
    # BC(1,1:tin) = (consin*(V/tin) + bg*q*1000) / (q*1000 + V/tin)
    # where V/tin is injection rate in L/s, q*1000 is stream flow in L/s
    if injection_mass > 0 and injection_species in SPECIES:
        M = injection_mass   # grams
        V = injection_volume  # liters
        tin = min(injection_duration, nt)
        inj_conc = M * 1000.0 / V  # mg/L (concentration of injection solution)
        bg_conc = bg_vals[injection_species]
        q_Ls = q * 1000.0  # stream flow in L/s
        V_rate = V / tin     # injection rate in L/s
        inj_bc = (inj_conc * V_rate + bg_conc * q_Ls) / (q_Ls + V_rate)
        mc[injection_species][0, :tin] = inj_bc

    # Pre-compute temperature-adjusted rates
    adj = compute_temperature_adjusted(rp, reach.temperature)

    # FTCS coefficients (matching MATLAB E-OTIS exactly)
    c_up = u * dt / (2 * dx) + D * dt / dx**2      # upstream coefficient
    c_mid = 1.0 - 2.0 * D * dt / dx**2             # central coefficient
    c_dn = -u * dt / (2 * dx) + D * dt / dx**2     # downstream coefficient

    dt_day = dt / (24.0 * 3600.0)  # time step in days (for reaction rates in /day)

    # Time stepping
    for j in range(nt - 1):
        # --- 1) Compute reaction source terms for interior nodes ---
        # Main channel reactions
        mc_interior = {sp: mc[sp][1:-1, j] for sp in SPECIES}
        dCdt_mc = compute_reactions_mc(mc_interior, rp, reach, adj)

        # Storage zone reactions
        sz_interior = {sp: sz[sp][1:-1, j] for sp in SPECIES}
        dCdt_sz = compute_reactions_sz(sz_interior, rp, reach, adj)

        # --- 2) Downstream boundary (zero-gradient) ---
        for sp in SPECIES:
            mc[sp][-1, j + 1] = mc[sp][-2, j]

        # --- 3) Storage zone update (Euler forward) ---
        # Storage zone has no spatial derivative, so exchange applies at ALL
        # nodes (including boundaries), not just interior [1:-1].
        # Reaction source terms are only computed for interior nodes, so pad
        # with zeros for the two boundary nodes.
        for sp in SPECIES:
            dCdt_sz_full = np.zeros(nx)
            dCdt_sz_full[1:-1] = dCdt_sz[sp]
            sz[sp][:, j + 1] = (
                sz[sp][:, j]
                + alpha * (A / As) * (mc[sp][:, j] - sz[sp][:, j]) * dt
                + dCdt_sz_full * dt_day
            )

        # --- 4) Main channel: FTCS advection-dispersion + reactions + storage exchange ---
        for sp in SPECIES:
            mc[sp][1:-1, j + 1] = (
                c_up * mc[sp][:-2, j]
                + c_mid * mc[sp][1:-1, j]
                + c_dn * mc[sp][2:, j]
                + dCdt_mc[sp] * dt_day
                + dt * alpha * (sz[sp][1:-1, j] - mc[sp][1:-1, j])
            )

    results = {
        'x': x,
        't': t,
        'mc': mc,
        'sz': sz,
        'params': {
            'dx': dx, 'dt': dt, 'A': A, 'As': As, 'D': D,
            'alpha': alpha, 'u': u, 'reach': reach, 'bg': bg, 'rp': rp,
        },
    }

    return results


def run_eotis_conservative(dx=5.0, dt=1.0, T_total=900.0,
                           injection_mass=10.0, injection_volume=1.0,
                           injection_duration=60,
                           A=0.4, As=0.2, D=0.5, alpha=1e-4,
                           reach=None, bg_conc=263.74):
    """Run E-OTIS for conservative tracer only (no reactions).

    This matches the TSM_runmodel.m function from the MATLAB code.

    Parameters
    ----------
    injection_mass : float - mass in grams
    injection_volume : float - volume in liters
    injection_duration : int - time steps
    """
    if reach is None:
        reach = ReachParams()

    L = reach.reach_length
    q = reach.discharge
    u = q / A

    x = np.arange(0, L + dx, dx)
    t = np.arange(0, T_total + dt, dt)
    nx = len(x)
    nt = len(t)

    # Initialize
    consmat = np.full((nx, nt), bg_conc)
    cscons = np.full((nx, nt), bg_conc)

    # Injection BC (MATLAB formula exactly)
    # consin = M*1000/V [mg/L], M in grams, V in liters
    # BC = (consin*(V/tin) + bg*q*1000) / (q*1000 + V/tin)
    M = injection_mass    # grams
    V = injection_volume  # liters
    tin = min(injection_duration, nt)
    inj_conc = M * 1000.0 / V  # mg/L
    q_Ls = q * 1000.0  # L/s
    V_rate = V / tin     # L/s
    consmat[0, :tin] = (inj_conc * V_rate + bg_conc * q_Ls) / (q_Ls + V_rate)

    c_up = u * dt / (2 * dx) + D * dt / dx**2
    c_mid = 1.0 - 2.0 * D * dt / dx**2
    c_dn = -u * dt / (2 * dx) + D * dt / dx**2

    for j in range(nt - 1):
        consmat[-1, j + 1] = consmat[-2, j]
        cscons[1:-1, j + 1] = (
            (-alpha * A / As) * (cscons[1:-1, j] - consmat[1:-1, j]) * dt
            + cscons[1:-1, j]
        )
        consmat[1:-1, j + 1] = (
            c_up * consmat[:-2, j]
            + c_mid * consmat[1:-1, j]
            + c_dn * consmat[2:, j]
            + dt * alpha * (cscons[1:-1, j] - consmat[1:-1, j])
        )

    return {'x': x, 't': t, 'mc': consmat, 'sz': cscons}
