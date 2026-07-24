"""
otisp.py - OTIS-P parameter estimation driver.

Converts the Fortran OTIS-P main program which couples OTIS with STARPAC
nonlinear regression. Uses scipy.optimize.least_squares as a replacement
for the Fortran NLSWC (STARPAC) nonlinear least squares routine.

Fortran subroutines converted:
    OTIS-P MAIN, REACHEST, OTISRUN, DYNAMIC2, SETUP, SETUP2, SETUP3,
    SETPV, DATACHK, OKPARAM

Usage:
    from otis_python.otisp import run_otisp
    results = run_otisp('examples/app5/control.inp', 'examples/app5/data.inp',
                        'examples/app5/star.inp')
"""

import os
import numpy as np
from scipy.optimize import least_squares

from .config import read_control_file
from .parameters import StateData, PreprocessedData
from .io_utils import (
    read_param_file, read_flow_file, read_star_file, read_data_file,
    compute_distance, compute_weights, flowinit, qweights, qainit,
    set_usconc, write_output, write_echo,
)
from .solver import (
    settype, preproc_all, saven, steady, dynamic_step, setstop,
    preproc1, preproc2, preproc3,
)


# Parameter names for the 10 OTIS-P parameters
PAR_NAMES = [
    'Dispersion', 'X-sect. Area', 'Storage Zone Area', 'Storage Rate',
    'Lambda (MC)', 'Lambda (SZ)', 'Rho', 'Kd', 'Lamhat (MC)', 'Lamhat (SZ)'
]


def okparam(par, nsolute):
    """Validate proposed parameter values.

    Fortran subroutine OKPARAM (okparam.f).
    Returns True if all parameters are physically valid.
    """
    # Dispersion must be >= 0.01 for stability
    if par[0] < 0.01:
        return False
    # All parameters must be non-negative
    for i in range(10):
        if par[i] < 0.0:
            return False
    # Area and storage area must be positive
    if par[1] <= 0.0 or par[2] <= 0.0:
        return False
    return True


def setup_reach_params(par, reach_idx, grid, chem, reach, sim):
    """Apply estimated parameters to the segment-level arrays for one reach.

    Fortran subroutines SETUP/SETUP2/SETUP3 combined.

    Parameters
    ----------
    par : ndarray (10,) - current parameter estimates
        [DISP, AREA, AREA2, ALPHA, LAMBDA, LAMBDA2, RHO, KD, LAMHAT, LAMHAT2]
    reach_idx : int - 0-based reach index
    """
    start = reach.lastseg[reach_idx]
    end = reach.lastseg[reach_idx + 1]

    grid.disp[start:end] = par[0]
    grid.area[start:end] = par[1]
    grid.area2[start:end] = par[2]
    grid.alpha[start:end] = par[3]

    for j in range(sim.nsolute):
        chem.lambda_mc[start:end, j] = par[4]
        chem.lambda2[start:end, j] = par[5]
        chem.rholam[start:end, j] = par[6] * par[8]  # RHO * LAMHAT
        chem.kd[start:end, j] = par[7]
        chem.lamhat[start:end, j] = par[8]
        chem.lamhat2[start:end, j] = par[9]


def otisrun_residuals(par_free, ifixed, par_all, reach_idx, grid, chem, reach,
                      sim, flow, bc, prt, obs_times, obs_concs, pp_template):
    """Compute residuals between model predictions and observations.

    This replaces the Fortran OTISRUN subroutine that was called by STARPAC.

    Parameters
    ----------
    par_free : ndarray - free (estimated) parameters only
    ifixed : ndarray (10,) - 1=fixed, 0=free
    par_all : ndarray (10,) - all parameters (free slots updated)
    reach_idx : int - reach being estimated
    obs_times, obs_concs : ndarray - observation data
    """
    # Insert free parameters into the full parameter vector
    par = par_all.copy()
    free_idx = np.where(ifixed == 0)[0]
    par[free_idx] = par_free

    # Validate parameters
    if not okparam(par, sim.nsolute):
        return np.ones(len(obs_concs)) * 1e10

    # Apply parameters to grid
    setup_reach_params(par, reach_idx, grid, chem, reach, sim)

    # Re-initialize and run forward model
    try:
        pp = PreprocessedData(
            gamman=np.array([]),
            btermsn=np.array([]),
            qlatinn=np.array([]),
            clatinn=np.array([]),
            arean=np.array([]),
            an=np.zeros(grid.imax),
            cn=np.zeros(grid.imax),
            qn=np.zeros(2),
            afacen=np.zeros(2),
        )
        pp, chem_type = preproc_all(grid.imax, sim.nsolute, grid, chem, sim, flow, pp)

        if chem_type != 'Steady-State':
            saven(grid.imax, sim.nsolute, pp, grid, flow)

        conc, conc2, sorb = steady(grid.imax, grid, chem, sim, pp, flow, bc.usconc)
        state = StateData(conc=conc, conc2=conc2, sorb=sorb)

        # Initialize BC / stopping variables
        jbound = 0
        if sim.ibound == 1 or sim.ibound == 2:
            bcstop = bc.ustime[jbound + 1] if jbound + 1 < len(bc.ustime) else 999.0e99
        elif sim.ibound == 3:
            bcstop = sim.tstart
        qstop = 999.0e99 if sim.qstep == 0.0 else sim.tstart + sim.qstep
        tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

        # Time-step to get predictions at observation times
        time = sim.tstart
        predictions = np.zeros(len(obs_times))

        # Determine the print index for this reach's observation location
        # Use the last segment of the reach as the observation point
        obs_seg = reach.lastseg[reach_idx + 1] - 1

        if chem_type == 'Steady-State':
            # For steady state, observations are spatial
            for k, obs_dist in enumerate(obs_times):
                # Find segment closest to obs_dist
                seg_idx = np.argmin(np.abs(grid.dist - obs_dist))
                predictions[k] = state.conc[seg_idx, 0]
        else:
            # Dynamic simulation - step through time
            ncalls = int((int((sim.tfinal - time) / sim.tstep) + 1) / sim.iprint) + 1
            sim_times = [time]
            sim_concs_at_obs = [state.conc[obs_seg, 0]]

            for _ in range(ncalls):
                time, jbound, tstop, stoptype, qstop, bcstop = dynamic_step(
                    grid.imax, sim.iprint, grid, sim, chem, pp, state, bc, flow,
                    time, sim.tstep, sim.qstep, chem_type, jbound, tstop, stoptype,
                    qstop, bcstop
                )
                sim_times.append(time)
                sim_concs_at_obs.append(state.conc[obs_seg, 0])

            # Interpolate to observation times
            sim_times = np.array(sim_times)
            sim_concs_at_obs = np.array(sim_concs_at_obs)
            predictions = np.interp(obs_times, sim_times, sim_concs_at_obs)

        residuals = predictions - obs_concs
        return residuals

    except Exception:
        return np.ones(len(obs_concs)) * 1e10


def run_otisp(control_file, data_file, star_file, output_dir=None):
    """Run OTIS-P parameter estimation.

    Converts the Fortran OTIS-P MAIN + REACHEST flow.

    Parameters
    ----------
    control_file : str - path to control.inp
    data_file : str - path to data.inp
    star_file : str - path to star.inp
    output_dir : str, optional

    Returns
    -------
    results : dict with estimated parameters per reach
    """
    if output_dir is None:
        output_dir = os.path.dirname(control_file)

    # Read inputs
    ctrl = read_control_file(control_file)
    sim, reach, grid, chem, bc, prt, rprtloc = read_param_file(ctrl['param_file'])
    flow = read_flow_file(ctrl['flow_file'], sim, reach, grid)

    chem_type = settype(sim.idecay, sim.isorb, sim.tstep)
    compute_distance(grid, sim.xstart)
    prt = compute_weights(grid, rprtloc, sim.nprint, sim.iopt, sim.xstart)

    if sim.qstep == 0.0:
        flowinit(grid, sim.qstart)
    else:
        qweights(grid, flow, sim.xstart)
        qainit(grid, flow, sim)

    set_usconc(bc, sim)

    # Read observation data and STARPAC parameters
    star = read_star_file(star_file)
    obs_data = read_data_file(data_file, sim.nreach, reach.lastseg)

    # Open output files
    params_out = os.path.join(output_dir, 'params.out')
    star_out = os.path.join(output_dir, 'star.out')

    est_results = []
    # Additive: per-reach optimizer diagnostics for uncertainty analysis.
    # Collecting these does not alter any estimated parameter value.
    opt_diagnostics = []

    with open(params_out, 'w') as f_params, open(star_out, 'w') as f_star:
        f_star.write('  OTIS-P Parameter Estimation (Python)\n')
        f_star.write('  =====================================\n\n')

        # REACHEST - estimate parameters for each reach
        for r in range(sim.nreach):
            obs_times, obs_concs = obs_data[r]
            nobs = len(obs_times)

            if nobs == 0:
                print(f"  Reach {r+1}: No observations, skipping.")
                est_results.append(None)
                opt_diagnostics.append(None)
                continue

            print(f"  Parameter Estimation, Reach # {r+1}")
            print(f"  {'='*40}")

            # Build initial parameter vector from reach values
            start = reach.lastseg[r]
            par_all = np.array([
                grid.disp[start],
                grid.area[start],
                grid.area2[start],
                grid.alpha[start],
                chem.lambda_mc[start, 0],
                chem.lambda2[start, 0],
                chem.rholam[start, 0] / max(chem.lamhat[start, 0], 1e-30),  # RHO
                chem.kd[start, 0],
                chem.lamhat[start, 0],
                chem.lamhat2[start, 0],
            ])

            # Extract free parameters
            free_idx = np.where(star.ifixed == 0)[0]
            par_free0 = par_all[free_idx]

            if len(free_idx) == 0:
                print("  All parameters fixed, no estimation needed.")
                est_results.append(par_all.copy())
                opt_diagnostics.append(None)
                continue

            # Print initial values
            f_params.write(f'\n  Parameter Estimation, Reach # {r+1:2d}\n')
            f_params.write(f'  {"-"*32}\n\n')
            header = '   '.join(f'{PAR_NAMES[i]:>13s}' for i in free_idx)
            f_params.write(f'  {header}\n\n')
            vals_str = '   '.join(f'{par_all[i]:13.5E}' for i in free_idx)
            f_params.write(f'  {vals_str}\n')

            # Set up bounds
            lower = np.zeros(len(free_idx))
            upper = np.full(len(free_idx), np.inf)
            for k, pi in enumerate(free_idx):
                if pi == 0:  # Dispersion
                    lower[k] = 0.01
                elif pi in (1, 2):  # Areas
                    lower[k] = 1e-10

            # Run least_squares optimization (replaces STARPAC NLSWC)
            def residual_func(pf):
                return otisrun_residuals(
                    pf, star.ifixed, par_all, r, grid, chem, reach,
                    sim, flow, bc, prt, obs_times, obs_concs, None
                )

            result = least_squares(
                residual_func,
                par_free0,
                bounds=(lower, upper),
                method='trf',
                ftol=star.stopss,
                xtol=star.stopp,
                max_nfev=star.mit * len(free_idx),
                verbose=1,
            )

            # Update par_all with optimized values
            par_all[free_idx] = result.x

            # Additive: stash optimizer diagnostics for uncertainty analysis.
            opt_diagnostics.append({
                'free_idx': free_idx.copy(),
                'names': [PAR_NAMES[i] for i in free_idx],
                'values': result.x.copy(),
                'jac': getattr(result, 'jac', None),
                'residuals': getattr(result, 'fun', None),
                'cost': float(result.cost),
                'nobs': int(nobs),
            })

            # Apply optimized parameters
            setup_reach_params(par_all, r, grid, chem, reach, sim)

            # Print results
            print(f"\n  Estimated Parameters, Reach # {r+1}")
            print(f"  {'-'*32}")
            for k, pi in enumerate(free_idx):
                print(f"    {PAR_NAMES[pi]:>20s} = {par_all[pi]:13.5E}")

            # Write to params.out
            f_params.write(f'\n  Estimated Parameters, Reach # {r+1:2d}\n')
            f_params.write(f'  {"-"*32}\n\n')
            f_params.write(f'  {header}\n\n')
            vals_str = '   '.join(f'{par_all[i]:13.5E}' for i in free_idx)
            f_params.write(f'  {vals_str}\n')

            # Write STARPAC-style output
            f_star.write(f'\n     OTIS-P output for Reach # {r+1:2d}\n')
            f_star.write(f'     {"="*40}\n')
            f_star.write(f'     Number of observations: {nobs}\n')
            f_star.write(f'     Number of free parameters: {len(free_idx)}\n')
            f_star.write(f'     Cost function: {result.cost:.6E}\n')
            f_star.write(f'     Number of function evaluations: {result.nfev}\n')
            f_star.write(f'     Optimality (gradient norm): {result.optimality:.6E}\n')
            f_star.write(f'     Status: {result.message}\n\n')

            for k, pi in enumerate(free_idx):
                f_star.write(f'     {PAR_NAMES[pi]:>20s} = {par_all[pi]:13.5E}\n')

            est_results.append(par_all.copy())

    # Now run final forward simulation with optimal parameters
    print("\n  Running final forward simulation with estimated parameters...")
    from .otis import run_otis as _run_otis_internal

    # The grid/chem are already updated with optimal parameters
    # Re-run using the same control file (parameters already applied in memory)
    # For simplicity, we do a final forward run
    final_results = _run_otis_internal(control_file, output_dir)
    final_results['estimated_params'] = est_results
    final_results['opt_diagnostics'] = opt_diagnostics

    return final_results


def main():
    """Command-line entry point for OTIS-P."""
    import sys
    if len(sys.argv) < 4:
        print("Usage: python -m otis_python.otisp <control_file> <data_file> <star_file>")
        sys.exit(1)
    results = run_otisp(sys.argv[1], sys.argv[2], sys.argv[3])
    print(f"\nOTIS-P complete. Estimated parameters for {len(results['estimated_params'])} reaches.")


if __name__ == '__main__':
    main()
