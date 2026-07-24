"""
otis.py - Main OTIS simulation driver.

Converts the Fortran MAIN program, MAININIT, and MAINRUN subroutines.
This is the primary entry point for running an OTIS forward simulation.

Usage:
    from otis_python.otis import run_otis
    results = run_otis('examples/app1/control.inp')
"""

import os
import numpy as np

from .config import read_control_file
from .parameters import StateData, PreprocessedData
from .io_utils import (
    read_param_file, read_flow_file, compute_distance, compute_weights,
    flowinit, qweights, qainit, set_usconc, write_output, write_echo,
)
from .solver import (
    settype, preproc_all, saven, steady, dynamic_step, setstop,
)


def run_otis(control_file, output_dir=None):
    """Run an OTIS forward simulation.

    Converts the Fortran MAIN program flow:
        MAININIT -> MAINRUN -> CLOSEF

    Parameters
    ----------
    control_file : str
        Path to the control.inp file.
    output_dir : str, optional
        Directory for output files. Defaults to same directory as control_file.

    Returns
    -------
    results : dict
        Dictionary containing simulation results:
        - 'times': list of output times
        - 'conc': dict mapping print location distances to concentration arrays
        - 'conc2': dict mapping print location distances to storage zone conc arrays
        - 'sorb': dict mapping print location distances to sorbed conc arrays (if applicable)
        - 'sim', 'grid', 'state': simulation objects for further inspection
    """
    if output_dir is None:
        output_dir = os.path.dirname(control_file)

    # -----------------------------------------------------------------------
    # MAININIT phase
    # -----------------------------------------------------------------------

    # Read control file
    ctrl = read_control_file(control_file)

    # Read parameter file (INPUT1-INPUT7)
    sim, reach, grid, chem, bc, prt, rprtloc = read_param_file(ctrl['param_file'])

    # Read flow file (INPUTQ)
    flow = read_flow_file(ctrl['flow_file'], sim, reach, grid)

    # Determine simulation type (SETTYPE)
    chem_type = settype(sim.idecay, sim.isorb, sim.tstep)

    # Compute segment distances (DISTANCE)
    compute_distance(grid, sim.xstart)

    # Compute print locations (WEIGHTS)
    prt = compute_weights(grid, rprtloc, sim.nprint, sim.iopt, sim.xstart)

    # Initialize flows (FLOWINIT or QWEIGHTS+QAINIT)
    if sim.qstep == 0.0:
        flowinit(grid, sim.qstart)
    else:
        qweights(grid, flow, sim.xstart)
        qainit(grid, flow, sim)

    # Set upstream boundary concentrations (INPUT7 final section)
    set_usconc(bc, sim)

    # Initialize preprocessed data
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

    # Pre-process parameter groups (PREPROC)
    pp, chem_type = preproc_all(grid.imax, sim.nsolute, grid, chem, sim, flow, pp)

    # Save initial N-level variables (SAVEN)
    if chem_type != 'Steady-State':
        saven(grid.imax, sim.nsolute, pp, grid, flow)

    # Initialize concentrations (STEADY)
    conc, conc2, sorb = steady(grid.imax, grid, chem, sim, pp, flow, bc.usconc)

    state = StateData(conc=conc, conc2=conc2, sorb=sorb)

    # Write echo file
    echo_file = os.path.join(output_dir, 'echo.out')
    write_echo(echo_file, sim, reach, grid, chem, bc, prt, flow)

    # Initialize boundary condition and stopping variables (from PREPROC)
    bc.ustime[sim.nbound] = 999.0e99
    jbound = 0

    if sim.ibound == 1 or sim.ibound == 2:
        bcstop = bc.ustime[jbound + 1] if jbound + 1 < len(bc.ustime) else 999.0e99
    elif sim.ibound == 3:
        bcstop = sim.tstart

    if sim.qstep == 0.0:
        qstop = 999.0e99
    else:
        qstop = sim.tstart + sim.qstep

    tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

    # -----------------------------------------------------------------------
    # Output initial conditions (OUTINIT)
    # -----------------------------------------------------------------------

    # Determine output file paths
    solute_files = []
    sorb_files = []
    n_out = len(ctrl['output_files'])
    for js in range(sim.nsolute):
        if js < n_out:
            solute_files.append(ctrl['output_files'][js])
        else:
            solute_files.append(os.path.join(output_dir, f'solute{js+1}.out'))

    if sim.isorb == 1:
        for js in range(sim.nsolute):
            idx = sim.nsolute + js
            if idx < n_out:
                sorb_files.append(ctrl['output_files'][idx])
            else:
                sorb_files.append(os.path.join(output_dir, f'sorb{js+1}.out'))

    # Collect results
    results = {
        'times': [sim.tstart],
        'conc': {prt.prtloc[ip]: [] for ip in range(sim.nprint)},
        'conc2': {prt.prtloc[ip]: [] for ip in range(sim.nprint)},
        'sorb': {prt.prtloc[ip]: [] for ip in range(sim.nprint)},
        'sim': sim,
        'grid': grid,
        'state': state,
        'prt': prt,
    }

    # Record initial concentrations
    for ip in range(sim.nprint):
        i = prt.pindex[ip]
        w = prt.wt[ip]
        for js in range(sim.nsolute):
            c_val = state.conc[i, js]
            if i + 1 < grid.imax:
                c_val += w * (state.conc[i + 1, js] - state.conc[i, js])
            results['conc'][prt.prtloc[ip]].append(c_val)

            c2_val = state.conc2[i, js]
            if i + 1 < grid.imax:
                c2_val += w * (state.conc2[i + 1, js] - state.conc2[i, js])
            results['conc2'][prt.prtloc[ip]].append(c2_val)

    # Open output files and write initial conditions
    sol_handles = []
    sorb_handles = []
    for js in range(sim.nsolute):
        fh = open(solute_files[js], 'w')
        sol_handles.append(fh)
        write_output(fh, sim.tstart, sim.nprint, prt.pindex, prt.wt,
                     state.conc, state.conc2, sim.prtopt, js,
                     sim.isorb, state.sorb)
    if sim.isorb == 1:
        for js in range(sim.nsolute):
            fh = open(sorb_files[js], 'w')
            sorb_handles.append(fh)

    # -----------------------------------------------------------------------
    # Steady-state: just write OUTPUTSS and return
    # -----------------------------------------------------------------------
    if chem_type == 'Steady-State':
        # Write steady-state output (distance-based)
        for js in range(sim.nsolute):
            for i in range(grid.imax):
                vals = [grid.dist[i], state.conc[i, js], state.conc2[i, js]]
                sol_handles[js].write(' '.join(f'{v:14.6E}' for v in vals) + '\n')

        for fh in sol_handles:
            fh.close()
        for fh in sorb_handles:
            fh.close()

        return results

    # -----------------------------------------------------------------------
    # MAINRUN phase - dynamic simulation
    # -----------------------------------------------------------------------

    time = sim.tstart
    ncalls = int((int((sim.tfinal - time) / sim.tstep) + 1) / sim.iprint) + 1

    echo_fh = open(echo_file, 'a')

    for _ in range(ncalls):
        time, jbound, tstop, stoptype, qstop, bcstop = dynamic_step(
            grid.imax, sim.iprint, grid, sim, chem, pp, state, bc, flow,
            time, sim.tstep, sim.qstep, chem_type, jbound, tstop, stoptype,
            qstop, bcstop, echo_f=echo_fh
        )

        # Output results
        results['times'].append(time)
        for js in range(sim.nsolute):
            write_output(
                sol_handles[js], time, sim.nprint, prt.pindex, prt.wt,
                state.conc, state.conc2, sim.prtopt, js,
                sim.isorb, state.sorb,
                sorb_handles[js] if sorb_handles else None
            )

        # Record for results dict
        for ip in range(sim.nprint):
            i = prt.pindex[ip]
            w = prt.wt[ip]
            for js in range(sim.nsolute):
                c_val = state.conc[i, js]
                if i + 1 < grid.imax:
                    c_val += w * (state.conc[i + 1, js] - state.conc[i, js])
                results['conc'][prt.prtloc[ip]].append(c_val)

                c2_val = state.conc2[i, js]
                if i + 1 < grid.imax:
                    c2_val += w * (state.conc2[i + 1, js] - state.conc2[i, js])
                results['conc2'][prt.prtloc[ip]].append(c2_val)

    # -----------------------------------------------------------------------
    # CLOSEF - close files
    # -----------------------------------------------------------------------
    echo_fh.close()
    for fh in sol_handles:
        fh.close()
    for fh in sorb_handles:
        fh.close()

    # Convert lists to arrays
    results['times'] = np.array(results['times'])
    for key in results['conc']:
        results['conc'][key] = np.array(results['conc'][key])
        results['conc2'][key] = np.array(results['conc2'][key])

    return results


def main():
    """Command-line entry point."""
    import sys
    if len(sys.argv) < 2:
        print("Usage: python -m otis_python.otis <control_file>")
        sys.exit(1)
    results = run_otis(sys.argv[1])
    print(f"Simulation complete. {len(results['times'])} time steps written.")
    print(f"Print locations: {list(results['conc'].keys())}")


if __name__ == '__main__':
    main()
