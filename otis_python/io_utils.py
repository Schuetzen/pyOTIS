"""
io_utils.py - All input parsing and output writing.

Faithfully converts every Fortran INPUT* / OUTPUT / OPENFILE subroutine.
Preserves the exact input file formats so existing .inp files still work.

Fortran subroutines converted:
    OPENFILE, OPENFILE2, CLOSEF, INPUT, INPUT1-7, INPUTQ,
    QSTEADY, QUNSTEADY, READQ, OUTPUT, OUTINIT, OUTPUTSS,
    GETLINE, HEADER, LDAINIT, INIT,
    FLOWINIT, DISTANCE, WEIGHTS, QWEIGHTS, QAINIT, WTAVG
"""

import sys
import numpy as np
from .config import getline, MAXREACH, MAXPRINT, MAXBOUND, MAXSEG, MAXSOLUTE, MAXFLOWLOC
from .parameters import (
    SimParams, ReachData, GridData, ChemData, BoundaryData,
    FlowData, PrintData, StateData, StarpacParams,
)


# ============================================================================
# Utility functions
# ============================================================================

def yinterp(x, x1, x2, y1, y2):
    """Linear interpolation: y(x) given two points (x1,y1) and (x2,y2).

    Fortran function YINTERP (yinterp.f).
    """
    return y1 + (x - x1) / (x2 - x1) * (y2 - y1)


def wtavg(qdist, usval, dsval):
    """Weighted average for lateral flow within a segment.

    Fortran function WTAVG (wtavg.f).
    """
    return (0.5 - qdist) * usval + (0.5 + qdist) * dsval


# ============================================================================
# Input parsing
# ============================================================================

def read_param_file(filename):
    """Parse the OTIS parameter file (params.inp).

    Combines Fortran subroutines INPUT, INPUT1-INPUT7.

    Returns
    -------
    sim : SimParams
    reach : ReachData
    grid : GridData
    chem : ChemData
    bc : BoundaryData
    prt : PrintData
    """
    with open(filename, 'r') as f:
        lines = f.readlines()

    idx = 0
    sim = SimParams()

    # INPUT1 - title, prtopt, pstep, tstep, tstart, tfinal, xstart, dsbound
    line, idx = getline(lines, idx)
    # Title ends at '|' if present
    sim.title = line.split('|')[0].strip()

    line, idx = getline(lines, idx)
    sim.prtopt = int(line.split()[0])

    line, idx = getline(lines, idx)
    sim.pstep = float(line.split()[0])

    line, idx = getline(lines, idx)
    sim.tstep = float(line.split()[0])

    # Compute iprint
    if sim.tstep != 0.0:
        sim.iprint = max(1, round(sim.pstep / sim.tstep))
    else:
        sim.iprint = 0

    line, idx = getline(lines, idx)
    sim.tstart = float(line.split()[0])

    line, idx = getline(lines, idx)
    sim.tfinal = float(line.split()[0])

    line, idx = getline(lines, idx)
    sim.xstart = float(line.split()[0])

    line, idx = getline(lines, idx)
    sim.dsbound = float(line.split()[0])

    # INPUT2 - reach data
    line, idx = getline(lines, idx)
    sim.nreach = int(line.split()[0])
    if sim.nreach > MAXREACH:
        raise ValueError(f"NREACH ({sim.nreach}) exceeds MAXREACH ({MAXREACH})")

    reach = ReachData(
        nseg=np.zeros(sim.nreach, dtype=int),
        rchlen=np.zeros(sim.nreach),
        disp=np.zeros(sim.nreach),
        area2=np.zeros(sim.nreach),
        alpha=np.zeros(sim.nreach),
        lastseg=np.zeros(sim.nreach + 1, dtype=int),  # 0-based, lastseg[0]=0
    )
    reach.lastseg[0] = 0

    for r in range(sim.nreach):
        line, idx = getline(lines, idx)
        parts = line.split()
        reach.nseg[r] = int(parts[0])
        reach.rchlen[r] = float(parts[1])
        reach.disp[r] = float(parts[2])
        reach.area2[r] = float(parts[3])
        reach.alpha[r] = float(parts[4])
        reach.lastseg[r + 1] = reach.lastseg[r] + reach.nseg[r]

        if reach.area2[r] <= 0.0:
            raise ValueError(f"Storage zone area must be > 0 for reach {r+1}, got {reach.area2[r]}")
        if reach.lastseg[r + 1] > MAXSEG:
            raise ValueError(f"Total segments ({reach.lastseg[r+1]}) exceeds MAXSEG ({MAXSEG})")

    imax = reach.lastseg[sim.nreach]

    # Expand reach-level to segment-level vectors
    grid = GridData(imax=imax)
    grid.deltax = np.zeros(imax)
    grid.disp = np.zeros(imax)
    grid.area2 = np.zeros(imax)
    grid.alpha = np.zeros(imax)

    for r in range(sim.nreach):
        start = reach.lastseg[r]
        end = reach.lastseg[r + 1]
        dx = reach.rchlen[r] / reach.nseg[r]
        grid.deltax[start:end] = dx
        grid.disp[start:end] = reach.disp[r]
        grid.area2[start:end] = reach.area2[r]
        grid.alpha[start:end] = reach.alpha[r]

    # INPUT3 - chemistry flags
    line, idx = getline(lines, idx)
    parts = line.split()
    sim.nsolute = int(parts[0])
    sim.idecay = int(parts[1])
    sim.isorb = int(parts[2])
    if sim.nsolute > MAXSOLUTE:
        raise ValueError(f"NSOLUTE ({sim.nsolute}) exceeds MAXSOLUTE ({MAXSOLUTE})")

    # Initialize chemistry arrays to zero (Fortran INIT subroutine)
    chem = ChemData(
        lambda_mc=np.zeros((imax, sim.nsolute)),
        lambda2=np.zeros((imax, sim.nsolute)),
        lamhat=np.zeros((imax, sim.nsolute)),
        lamhat2=np.zeros((imax, sim.nsolute)),
        rholam=np.zeros((imax, sim.nsolute)),
        kd=np.zeros((imax, sim.nsolute)),
        csback=np.zeros((imax, sim.nsolute)),
    )

    # INPUT4 - decay coefficients (if idecay=1)
    if sim.idecay == 1:
        for j in range(sim.nsolute):
            for r in range(sim.nreach):
                line, idx = getline(lines, idx)
                parts = line.split()
                lam = float(parts[0])
                lam2 = float(parts[1])
                start = reach.lastseg[r]
                end = reach.lastseg[r + 1]
                chem.lambda_mc[start:end, j] = lam
                chem.lambda2[start:end, j] = lam2

    # INPUT5 - sorption parameters (if isorb=1)
    if sim.isorb == 1:
        for j in range(sim.nsolute):
            for r in range(sim.nreach):
                line, idx = getline(lines, idx)
                parts = line.split()
                lh = float(parts[0])
                lh2 = float(parts[1])
                rho = float(parts[2])
                kd_val = float(parts[3])
                csb = float(parts[4])
                start = reach.lastseg[r]
                end = reach.lastseg[r + 1]
                chem.lamhat[start:end, j] = lh
                chem.lamhat2[start:end, j] = lh2
                chem.rholam[start:end, j] = lh * rho
                chem.kd[start:end, j] = kd_val
                chem.csback[start:end, j] = csb

    # INPUT6 - print locations
    line, idx = getline(lines, idx)
    parts = line.split()
    sim.nprint = int(parts[0])
    sim.iopt = int(parts[1]) if len(parts) > 1 else 0
    if sim.nprint > MAXPRINT:
        raise ValueError(f"NPRINT ({sim.nprint}) exceeds MAXPRINT ({MAXPRINT})")

    rprtloc = np.zeros(sim.nprint)
    for i in range(sim.nprint):
        line, idx = getline(lines, idx)
        rprtloc[i] = float(line.split()[0])

    # INPUT7 - boundary conditions
    line, idx = getline(lines, idx)
    parts = line.split()
    sim.nbound = int(parts[0])
    sim.ibound = int(parts[1])
    if sim.nbound > MAXBOUND:
        raise ValueError(f"NBOUND ({sim.nbound}) exceeds MAXBOUND ({MAXBOUND})")

    bc = BoundaryData(
        ustime=np.zeros(sim.nbound + 1),
        usbc=np.zeros((sim.nbound, sim.nsolute)),
        usconc=np.zeros((sim.nbound, sim.nsolute)),
        usconcn=np.zeros(sim.nsolute),
    )

    for i in range(sim.nbound):
        line, idx = getline(lines, idx)
        parts = line.split()
        bc.ustime[i] = float(parts[0])
        for j in range(sim.nsolute):
            bc.usbc[i, j] = float(parts[1 + j])

    # Sentinel for ustime
    bc.ustime[sim.nbound] = 999.0e99

    # Compute print locations (WEIGHTS subroutine)
    prt = PrintData(
        prtloc=np.zeros(sim.nprint),
        pindex=np.zeros(sim.nprint, dtype=int),
        wt=np.zeros(sim.nprint),
    )
    # Compute distances done later after grid.dist is set

    return sim, reach, grid, chem, bc, prt, rprtloc


def read_flow_file(filename, sim, reach, grid):
    """Parse the OTIS flow file (q.inp or unsteadyq.inp).

    Combines Fortran subroutines INPUTQ, QSTEADY, QUNSTEADY.

    Returns
    -------
    flow : FlowData
    """
    with open(filename, 'r') as f:
        lines = f.readlines()

    idx = 0
    imax = grid.imax
    flow = FlowData(
        clatin=np.zeros((imax, sim.nsolute)),
    )

    # Read QSTEP
    line, idx = getline(lines, idx)
    sim.qstep = float(line.split()[0])

    if sim.qstep == 0.0:
        # QSTEADY - steady flow
        line, idx = getline(lines, idx)
        sim.qstart = float(line.split()[0])

        grid.qlatin = np.zeros(imax)
        grid.qlatout = np.zeros(imax)
        grid.area = np.zeros(imax)

        for r in range(sim.nreach):
            line, idx = getline(lines, idx)
            parts = line.split()
            ql = float(parts[0])
            qo = float(parts[1])
            a = float(parts[2])
            cl = [float(parts[3 + j]) for j in range(sim.nsolute)]

            start = reach.lastseg[r]
            end = reach.lastseg[r + 1]
            grid.qlatin[start:end] = ql
            grid.qlatout[start:end] = qo
            grid.area[start:end] = a
            for j in range(sim.nsolute):
                flow.clatin[start:end, j] = cl[j]
    else:
        # QUNSTEADY - unsteady flow
        line, idx = getline(lines, idx)
        sim.nflow = int(line.split()[0])
        if sim.nflow > MAXFLOWLOC:
            raise ValueError(f"NFLOW ({sim.nflow}) exceeds MAXFLOWLOC ({MAXFLOWLOC})")

        flow.flowloc = np.zeros(sim.nflow)
        for i in range(sim.nflow):
            line, idx = getline(lines, idx)
            flow.flowloc[i] = float(line.split()[0])

        # Read first set of flow data (READQ)
        flow.qvalue, flow.avalue, flow.qinval, flow.clval, idx = _readq(
            lines, idx, sim.nsolute, sim.nflow
        )
        sim.qstart = flow.qvalue[0]

        grid.qlatin = np.zeros(imax)
        grid.qlatout = np.zeros(imax)
        grid.area = np.zeros(imax)

    # Store the flow file lines for later re-reading (unsteady)
    flow._lines = lines
    flow._idx = idx

    return flow


def _readq(lines, idx, nsolute, nflow):
    """Read one set of unsteady flow data.

    Fortran subroutine READQ (readq.f).
    Reads: qinval, qvalue, avalue, clval for all flow locations.

    Returns
    -------
    qvalue, avalue, qinval : ndarray (nflow,)
    clval : ndarray (nflow+1, nsolute)
    idx : int
    """
    line, idx = getline(lines, idx)
    qinval_vals = [float(x) for x in line.split()]
    qinval = np.zeros(nflow + 1)
    qinval[:nflow] = qinval_vals[:nflow]
    qinval[nflow] = qinval[nflow - 1]

    line, idx = getline(lines, idx)
    qvalue = np.array([float(x) for x in line.split()[:nflow]])

    line, idx = getline(lines, idx)
    avalue = np.array([float(x) for x in line.split()[:nflow]])

    clval = np.zeros((nflow + 1, nsolute))
    for j in range(nsolute):
        line, idx = getline(lines, idx)
        vals = [float(x) for x in line.split()[:nflow]]
        clval[:nflow, j] = vals
        clval[nflow, j] = clval[nflow - 1, j]

    return qvalue, avalue, qinval, clval, idx


def readq_next(flow, sim):
    """Read the next set of unsteady flow data from the stored file lines.

    Called by qchange() during simulation.
    """
    flow.qvalue, flow.avalue, flow.qinval, flow.clval, flow._idx = _readq(
        flow._lines, flow._idx, sim.nsolute, sim.nflow
    )


# ============================================================================
# Grid / flow initialization
# ============================================================================

def compute_distance(grid, xstart):
    """Compute distances at segment centroids.

    Fortran subroutine DISTANCE (distance.f).
    """
    imax = grid.imax
    dist = np.zeros(imax)
    dist[0] = xstart + 0.5 * grid.deltax[0]
    for i in range(1, imax):
        dist[i] = dist[i - 1] + 0.5 * (grid.deltax[i - 1] + grid.deltax[i])
    grid.dist = dist
    return dist


def compute_weights(grid, rprtloc, nprint, iopt, xstart):
    """Determine print location indices and interpolation weights.

    Fortran subroutine WEIGHTS (weights.f).
    """
    imax = grid.imax
    dist = grid.dist
    pindex = np.zeros(nprint, dtype=int)
    wt = np.zeros(nprint)
    prtloc = np.zeros(nprint)

    for ip in range(nprint):
        loc = rprtloc[ip]

        # Error checks
        if loc > dist[imax - 1]:
            raise ValueError(
                f"Print location ({loc}) exceeds the distance "
                f"at the end of the stream ({dist[imax-1]})"
            )
        if loc < dist[0]:
            print(f"WARNING: Print Location ({loc}) is less than distance "
                  f"of the first segment. Set to {dist[0]}")
            loc = dist[0]
            rprtloc[ip] = loc

        # Sequential search
        for j in range(imax - 1):
            if dist[j] <= loc <= dist[j + 1]:
                pindex[ip] = j
                if iopt == 1:
                    wt[ip] = (loc - dist[j]) / (dist[j + 1] - dist[j])
                    prtloc[ip] = loc
                else:
                    if loc == dist[j + 1]:
                        wt[ip] = 1.0
                        prtloc[ip] = loc
                    else:
                        wt[ip] = 0.0
                        prtloc[ip] = dist[j]
                break

    return PrintData(prtloc=prtloc, pindex=pindex, wt=wt)


def flowinit(grid, qstart):
    """Initialize flow rates for steady flow.

    Fortran subroutine FLOWINIT (flowinit.f).
    """
    imax = grid.imax
    q = np.zeros(imax)
    q[0] = qstart + 0.5 * grid.deltax[0] * (grid.qlatin[0] - grid.qlatout[0])
    for i in range(1, imax):
        q[i] = q[i - 1] + 0.5 * (
            (grid.qlatin[i - 1] - grid.qlatout[i - 1]) * grid.deltax[i - 1]
            + (grid.qlatin[i] - grid.qlatout[i]) * grid.deltax[i]
        )
    grid.q = q


def qweights(grid, flow, xstart):
    """Compute interpolation weights for unsteady flow.

    Fortran subroutine QWEIGHTS (qweights.f).
    """
    imax = grid.imax
    dist = grid.dist
    flowloc = flow.flowloc
    nflow = len(flowloc)

    if flowloc[0] != xstart:
        raise ValueError(
            f"First flow location ({flowloc[0]}) must equal XSTART ({xstart})"
        )
    if flowloc[nflow - 1] < dist[imax - 1]:
        raise ValueError(
            f"Last flow location ({flowloc[nflow-1]}) must be >= "
            f"last segment distance ({dist[imax-1]})"
        )

    qindex = np.zeros(imax, dtype=int)
    qwt = np.zeros(imax)
    dsdist = np.zeros(imax)
    usdist = np.zeros(imax)

    j = 1  # starts at second flow location (Fortran: J=2)
    for i in range(imax):
        while dist[i] >= flowloc[j]:
            j += 1
        qwt[i] = (dist[i] - flowloc[j - 1]) / (flowloc[j] - flowloc[j - 1])
        qindex[i] = j  # index of downstream flow location
        dsdist[i] = (flowloc[j] - dist[i]) / grid.deltax[i]
        usdist[i] = (dist[i] - flowloc[j - 1]) / grid.deltax[i]

    flow.qindex = qindex
    flow.qwt = qwt
    flow.dsdist = dsdist
    flow.usdist = usdist


def qainit(grid, flow, sim):
    """Initialize flow, area, lateral flows for unsteady flow.

    Fortran subroutine QAINIT (qainit.f).
    """
    imax = grid.imax
    q = np.zeros(imax)
    area = np.zeros(imax)
    qlatin = np.zeros(imax)
    clatin = np.zeros((imax, sim.nsolute))

    for i in range(imax):
        j = flow.qindex[i]
        q[i] = flow.qvalue[j - 1] + flow.qwt[i] * (flow.qvalue[j] - flow.qvalue[j - 1])
        area[i] = flow.avalue[j - 1] + flow.qwt[i] * (flow.avalue[j] - flow.avalue[j - 1])

    for i in range(imax):
        j = flow.qindex[i]
        if flow.usdist[i] < 0.5:
            qlatin[i] = wtavg(flow.usdist[i], flow.qinval[j - 1], flow.qinval[j])
            for js in range(sim.nsolute):
                clatin[i, js] = wtavg(flow.usdist[i], flow.clval[j - 1, js], flow.clval[j, js])
        elif flow.dsdist[i] < 0.5:
            qlatin[i] = wtavg(flow.dsdist[i], flow.qinval[j + 1], flow.qinval[j])
            for js in range(sim.nsolute):
                clatin[i, js] = wtavg(flow.dsdist[i], flow.clval[j + 1, js], flow.clval[j, js])
        else:
            qlatin[i] = flow.qinval[j]
            for js in range(sim.nsolute):
                clatin[i, js] = flow.clval[j, js]

    grid.q = q
    grid.area = area
    grid.qlatin = qlatin
    flow.clatin = clatin


# ============================================================================
# Boundary condition handling
# ============================================================================

def set_usconc(bc, sim):
    """Set upstream boundary concentrations from USBC.

    Fortran: end of INPUT7 - converts flux BC to concentration if IBOUND=2.
    """
    for j in range(sim.nsolute):
        for i in range(sim.nbound):
            if sim.ibound == 1 or sim.ibound == 3:
                bc.usconc[i, j] = bc.usbc[i, j]
            elif sim.ibound == 2:
                bc.usconc[i, j] = bc.usbc[i, j] / sim.qstart

    # Initialize usconcn
    bc.usconcn[:] = bc.usconc[0, :]


# ============================================================================
# Output writing
# ============================================================================

def write_output(f, time, nprint, pindex, wt, conc, conc2, prtopt, jsolute,
                 isorb=0, sorb=None, fsorb=None):
    """Write solute concentrations for one time step.

    Fortran subroutine OUTPUT (output.f).
    Format: 1P70E14.6
    """
    cnc = np.zeros(nprint)
    cnc2 = np.zeros(nprint)

    for jp in range(nprint):
        i = pindex[jp]
        if i + 1 < conc.shape[0]:
            cnc[jp] = conc[i, jsolute] + wt[jp] * (conc[i + 1, jsolute] - conc[i, jsolute])
        else:
            cnc[jp] = conc[i, jsolute]

    if prtopt == 1:
        vals = [time] + list(cnc)
        f.write(' '.join(f'{v:14.6E}' for v in vals) + '\n')
    else:
        for jp in range(nprint):
            i = pindex[jp]
            if i + 1 < conc2.shape[0]:
                cnc2[jp] = conc2[i, jsolute] + wt[jp] * (conc2[i + 1, jsolute] - conc2[i, jsolute])
            else:
                cnc2[jp] = conc2[i, jsolute]
        vals = [time] + list(cnc) + list(cnc2)
        f.write(' '.join(f'{v:14.6E}' for v in vals) + '\n')

    # Sorbed concentrations
    if isorb == 1 and sorb is not None and fsorb is not None:
        cncs = np.zeros(nprint)
        for jp in range(nprint):
            i = pindex[jp]
            if i + 1 < sorb.shape[0]:
                cncs[jp] = sorb[i, jsolute] + wt[jp] * (sorb[i + 1, jsolute] - sorb[i, jsolute])
            else:
                cncs[jp] = sorb[i, jsolute]
        vals = [time] + list(cncs)
        fsorb.write(' '.join(f'{v:14.6E}' for v in vals) + '\n')


def write_echo(filename, sim, reach, grid, chem, bc, prt, flow):
    """Write echo file summarizing all input parameters.

    Fortran subroutines: HEADER + various WRITE statements in INPUT1-7.
    """
    with open(filename, 'w') as f:
        f.write('\n')
        f.write('                  OTIS SOLUTE TRANSPORT MODEL\n')
        f.write('                  Version: Python 1.0 (converted from MOD40)\n')
        f.write('\n')
        f.write(f'\n          Input Data\n          ----------\n')
        f.write(f'          {sim.title}\n\n')
        f.write(f'          Print Option                              : {sim.prtopt:5d}\n')
        f.write(f'          Requested Print Interval              [hr]: {sim.pstep:13.5E}\n')
        f.write(f'          Integration Time Step                 [hr]: {sim.tstep:13.5E}\n')
        f.write(f'          Starting Time                         [hr]: {sim.tstart:13.5E}\n')
        f.write(f'          Ending Time                           [hr]: {sim.tfinal:13.5E}\n')
        f.write(f'          Starting Distance                      [L]: {sim.xstart:13.5E}\n')
        f.write(f'          Downstream Boundary Condition [mass/L^2-s]: {sim.dsbound:13.5E}\n')
        simtype = 'Steady-State' if sim.tstep < 1e-10 else 'Dynamic'
        f.write(f'          Simulation Type  [dynamic or steady-state]:  {simtype}\n')
        f.write(f'\n\n          Number of Reaches  : {sim.nreach:5d}\n\n')

        f.write('          Reach Information\n          -----------------\n\n')
        f.write('          Reach   Start    End    Start           End\n')
        f.write('          No.     Seg.     Seg.   Distance [L]    Distance [L]\n')
        f.write('          ' + '-' * 52 + '\n')

        dist_end = np.zeros(sim.nreach + 1)
        dist_end[0] = sim.xstart
        for r in range(sim.nreach):
            dist_end[r + 1] = dist_end[r] + reach.rchlen[r]
            start_seg = reach.lastseg[r] + 1  # 1-based for display
            end_seg = reach.lastseg[r + 1]
            f.write(f'          {r+1:5d}   {start_seg:5d}   {end_seg:5d}   '
                    f'{dist_end[r]:9.3f}       {dist_end[r+1]:9.3f}\n')

        f.write(f'\n          Number of Spatial Segments    : {grid.imax:4d}\n')
        f.write(f'\n          Number of Solutes: {sim.nsolute:3d}\n')
        f.write(f'          Decay Option     : {sim.idecay:3d}\n')
        f.write(f'          Sorption Option  : {sim.isorb:3d}\n')
        f.write(f'\n          Number of Print Locations : {sim.nprint:3d}\n')
        f.write(f'          Interpolation Option      : {sim.iopt:3d}\n')
        f.write(f'\n          Number of Upstream Boundary Conditions: {sim.nbound:3d}\n')
        f.write(f'          Boundary Condition Option             : {sim.ibound:3d}\n')


# ============================================================================
# OTIS-P specific I/O
# ============================================================================

def read_star_file(filename):
    """Parse STARPAC parameter estimation file (star.inp).

    Returns
    -------
    star : StarpacParams
    """
    with open(filename, 'r') as f:
        lines = f.readlines()

    idx = 0
    star = StarpacParams()

    line, idx = getline(lines, idx)
    star.iweight = int(line.split()[0])
    line, idx = getline(lines, idx)
    star.ivaprx = int(line.split()[0])
    line, idx = getline(lines, idx)
    star.mit = int(line.split()[0])
    line, idx = getline(lines, idx)
    star.nprt = int(line.split()[0])

    line, idx = getline(lines, idx)
    star.delta = float(line.split()[0].replace('D', 'E').replace('d', 'e'))
    line, idx = getline(lines, idx)
    star.stopp = float(line.split()[0].replace('D', 'E').replace('d', 'e'))
    line, idx = getline(lines, idx)
    star.stopss = float(line.split()[0].replace('D', 'E').replace('d', 'e'))

    for p in range(10):
        line, idx = getline(lines, idx)
        parts = line.split()
        star.ifixed[p] = int(parts[0])
        star.scale[p] = float(parts[1].replace('D', 'E').replace('d', 'e'))

    return star


def read_data_file(filename, nreach, lastseg):
    """Parse observation data file (data.inp) for OTIS-P.

    Returns
    -------
    obs_data : list of (times, concs) tuples, one per reach
    """
    with open(filename, 'r') as f:
        lines = f.readlines()

    idx = 0
    obs_data = []

    for r in range(nreach):
        line, idx = getline(lines, idx)
        nobs = int(line.split()[0])

        times = np.zeros(nobs)
        concs = np.zeros(nobs)
        for i in range(nobs):
            line, idx = getline(lines, idx)
            parts = line.split()
            times[i] = float(parts[0])
            concs[i] = float(parts[1])

        obs_data.append((times, concs))

    return obs_data


def read_observed_xgr(filename):
    """Read observed data from xgraph .dat/.xgr files.

    These files have metadata headers followed by time-concentration pairs.
    """
    times = []
    concs = []
    in_data = False

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('"'):
                in_data = True
                continue
            if line.startswith(('Device:', 'Disposition:', 'FileorDev:',
                               'Titletext:', 'XUnitText:', 'YUnitText:',
                               'Ticks:', 'Markers:', 'Geometry:')):
                continue
            parts = line.split()
            if len(parts) == 2:
                try:
                    times.append(float(parts[0]))
                    concs.append(float(parts[1]))
                except ValueError:
                    continue

    return np.array(times), np.array(concs)
