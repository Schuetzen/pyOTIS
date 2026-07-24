"""
driver.py — Unified simulation driver for PyOTIS.

Provides a single entry point for all simulation modes with selectable
transport solver and reaction module:

    from otis_python.driver import run_simulation

    # CN implicit, auto-detect reactions from input file
    run_simulation('control.inp')

    # CN implicit, force conservative (ignore decay flags)
    run_simulation('control.inp', solver='cn', reactions='none')

    # Upwind explicit, first-order decay
    run_simulation('control.inp', solver='upwind', reactions='first_order')

    # FTCS explicit, QUAL2E 9-species reactions
    run_simulation('control.inp', solver='ftcs', reactions='qual2e',
                   reaction_params={'reach': reach, 'rp': rp, 'bg': bg})
"""

import os
import numpy as np

from .config import read_control_file
from .parameters import StateData, PreprocessedData
from .io_utils import (
    read_param_file, read_flow_file, compute_distance, compute_weights,
    flowinit, qweights, qainit, set_usconc, write_output, write_echo,
)
from .solver import settype, setstop, saven
from .solvers import get_solver, TransportSolver
from .reactions import get_reaction, QUAL2EReaction


# ── Reaction availability checks ──

def _check_has_decay(sim, chem):
    """Check if input file contains non-zero decay/sorption parameters."""
    has_decay = sim.idecay != 0
    has_sorb = sim.isorb != 0
    has_lambda = (chem.lambda_mc.size > 0 and
                  np.any(np.abs(chem.lambda_mc) > 1e-30))
    return has_decay or has_sorb or has_lambda


def _validate_reactions(reactions, sim, chem):
    """Validate that the requested reaction module is compatible with
    the input data and solver.

    Returns
    -------
    reaction_module : ReactionModule instance
    chem_type_override : str or None
        If not None, overrides the auto-detected chem_type.
    """
    from .reactions import NoReaction, FirstOrderReaction

    if reactions is None or reactions == 'auto':
        # Auto-detect from input file flags (original OTIS behaviour)
        return None, None

    # Construct the reaction module through the registry (no name branching).
    if isinstance(reactions, str):
        module = get_reaction(reactions)()
    else:
        module = reactions  # already a ReactionModule instance

    # Input-compatibility checks are a property of the reaction kind.
    if isinstance(module, NoReaction):
        if _check_has_decay(sim, chem):
            import warnings
            warnings.warn(
                "reactions='none' requested but input file contains "
                "non-zero decay/sorption parameters. These will be ignored."
            )
        return module, 'Conservative'

    if isinstance(module, FirstOrderReaction):
        if not _check_has_decay(sim, chem):
            raise ValueError(
                "reactions='first_order' requested but input file has "
                "idecay=0 and isorb=0 with all decay coefficients zero. "
                "Set lambda, lambda_s, kd, or rho in params.inp."
            )
        return module, 'Reactive'

    return module, None


def run_simulation(control_file, solver='cn', reactions=None,
                   output_dir=None, reaction_params=None):
    """Run a PyOTIS forward simulation.

    Parameters
    ----------
    control_file : str
        Path to the OTIS control.inp file.
    solver : str or TransportSolver
        'cn'     — Crank–Nicolson implicit (default)
        'ftcs'   — Forward-Time Centered-Space explicit
        'upwind' — First-order upwind explicit
    reactions : str or ReactionModule, optional
        'auto'        — detect from input file flags (default)
        'none'        — conservative transport, ignore decay flags
        'first_order' — first-order decay and sorption
        'qual2e'      — QUAL2E 9-species reactions
        Or pass a ReactionModule instance directly.
    output_dir : str, optional
        Output directory. Defaults to the control file directory.
    reaction_params : dict, optional
        Additional parameters for the reaction module (e.g. for QUAL2E:
        {'reach': ReachParams(...), 'rp': ReactionParams(...),
         'bg': BackgroundConc(...)}).

    Returns
    -------
    results : dict
        'times', 'conc', 'conc2', 'sorb', 'sim', 'grid', 'state', 'prt'.

    Raises
    ------
    ValueError
        If the requested reaction module requires parameters not present
        in the input file.
    """
    if output_dir is None:
        output_dir = os.path.dirname(control_file)
    if reaction_params is None:
        reaction_params = {}

    # ── Select solver through the registry (no name branching) ──
    if isinstance(solver, str):
        transport = get_solver(solver)()
    else:
        transport = solver  # already a TransportSolver instance

    # ── Parse inputs ──
    ctrl = read_control_file(control_file)
    sim, reach, grid, chem, bc, prt, rprtloc = read_param_file(
        ctrl['param_file'])
    flow = read_flow_file(ctrl['flow_file'], sim, reach, grid)
    compute_distance(grid, sim.xstart)
    prt = compute_weights(grid, rprtloc, sim.nprint, sim.iopt, sim.xstart)

    if sim.qstep == 0.0:
        flowinit(grid, sim.qstart)
    else:
        qweights(grid, flow, sim.xstart)
        qainit(grid, flow, sim)

    set_usconc(bc, sim)

    # ── Validate and select reactions ──
    rxn_module, chem_type_override = _validate_reactions(
        reactions, sim, chem)

    # Auto-detect chem_type from input flags
    chem_type = settype(sim.idecay, sim.isorb, sim.tstep)

    # Override if user explicitly selected a reaction mode
    if chem_type_override is not None:
        chem_type = chem_type_override

    # Initialize QUAL2E if selected
    if isinstance(rxn_module, QUAL2EReaction):
        rxn_module.initialize(**reaction_params)

    # ── Preprocessing ──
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
    pp, chem_type = transport.preprocess(
        grid.imax, sim.nsolute, grid, chem, sim, flow, pp)

    # Re-apply override after preprocess (preprocess may reset chem_type)
    if chem_type_override is not None:
        chem_type = chem_type_override

    if chem_type != 'Steady-State':
        transport.save_n_level(grid.imax, sim.nsolute, pp, grid, flow)

    # ── Steady-state initialization ──
    conc, conc2, sorb = transport.steady_state(
        grid.imax, grid, chem, sim, pp, flow, bc.usconc)
    state = StateData(conc=conc, conc2=conc2, sorb=sorb)

    # ── Echo file ──
    echo_file = os.path.join(output_dir, 'echo.out')
    write_echo(echo_file, sim, reach, grid, chem, bc, prt, flow)

    # ── BC / stopping initialization ──
    bc.ustime[sim.nbound] = 999.0e99
    jbound = 0
    if sim.ibound in (1, 2):
        bcstop = (bc.ustime[jbound + 1]
                  if jbound + 1 < len(bc.ustime) else 999.0e99)
    elif sim.ibound == 3:
        bcstop = sim.tstart
    qstop = 999.0e99 if sim.qstep == 0.0 else sim.tstart + sim.qstep
    tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

    # ── Results container ──
    results = {
        'times': [sim.tstart],
        'conc': {prt.prtloc[ip]: [] for ip in range(sim.nprint)},
        'conc2': {prt.prtloc[ip]: [] for ip in range(sim.nprint)},
        'sorb': {prt.prtloc[ip]: [] for ip in range(sim.nprint)},
        'sim': sim, 'grid': grid, 'state': state, 'prt': prt,
    }

    def _record():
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

    _record()

    # ── Output files ──
    solute_files = []
    n_out = len(ctrl['output_files'])
    for js in range(sim.nsolute):
        if js < n_out:
            solute_files.append(ctrl['output_files'][js])
        else:
            solute_files.append(
                os.path.join(output_dir, f'solute{js+1}.out'))
    sorb_files = []
    if sim.isorb == 1:
        for js in range(sim.nsolute):
            idx = sim.nsolute + js
            if idx < n_out:
                sorb_files.append(ctrl['output_files'][idx])
            else:
                sorb_files.append(
                    os.path.join(output_dir, f'sorb{js+1}.out'))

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

    # ── Steady-state: write and return ──
    if chem_type == 'Steady-State':
        for js in range(sim.nsolute):
            for i in range(grid.imax):
                vals = [grid.dist[i], state.conc[i, js], state.conc2[i, js]]
                sol_handles[js].write(
                    ' '.join(f'{v:14.6E}' for v in vals) + '\n')
        for fh in sol_handles:
            fh.close()
        for fh in sorb_handles:
            fh.close()
        return results

    # ── Dynamic loop ──
    time = sim.tstart
    ncalls = int(
        (int((sim.tfinal - time) / sim.tstep) + 1) / sim.iprint) + 1
    echo_fh = open(echo_file, 'a')

    for _ in range(ncalls):
        time, jbound, tstop, stoptype, qstop, bcstop = \
            transport.dynamic_step(
                grid.imax, sim.iprint, grid, sim, chem, pp, state, bc,
                flow, time, sim.tstep, sim.qstep, chem_type, jbound,
                tstop, stoptype, qstop, bcstop, echo_f=echo_fh)

        results['times'].append(time)
        for js in range(sim.nsolute):
            write_output(
                sol_handles[js], time, sim.nprint, prt.pindex, prt.wt,
                state.conc, state.conc2, sim.prtopt, js,
                sim.isorb, state.sorb,
                sorb_handles[js] if sorb_handles else None)
        _record()

    # ── Cleanup ──
    echo_fh.close()
    for fh in sol_handles:
        fh.close()
    for fh in sorb_handles:
        fh.close()

    results['times'] = np.array(results['times'])
    for key in results['conc']:
        results['conc'][key] = np.array(results['conc'][key])
        results['conc2'][key] = np.array(results['conc2'][key])

    return results
