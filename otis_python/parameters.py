"""
parameters.py - Data classes replacing Fortran COMMON blocks and include files.

Replaces: otis.cmn, fmodules.inc, fmodules2.inc COMMON blocks OTIS1/OTIS2.
All state that was shared via COMMON blocks is now held in dataclass instances.
"""

from dataclasses import dataclass, field
import numpy as np


@dataclass
class SimParams:
    """Core simulation parameters read from params.inp (INPUT1).

    Corresponds to the scalar variables read by INPUT1-INPUT7.
    """
    title: str = ''
    prtopt: int = 1          # print option (1=channel only, 2=channel+storage)
    pstep: float = 0.0       # print interval [hr]
    tstep: float = 0.0       # integration time step [hr]
    tstart: float = 0.0      # starting time [hr]
    tfinal: float = 0.0      # ending time [hr]
    xstart: float = 0.0      # starting distance [L]
    dsbound: float = 0.0     # downstream boundary condition [mass/L^2-s]
    nreach: int = 0
    nsolute: int = 1
    idecay: int = 0
    isorb: int = 0
    nprint: int = 0
    iopt: int = 0            # interpolation option for print locations
    nbound: int = 0
    ibound: int = 1          # BC option (1=step, 2=flux, 3=continuous)
    iprint: int = 1          # time steps between prints

    # Flow
    qstep: float = 0.0       # flow data interval [hr] (0=steady)
    qstart: float = 0.0      # upstream flow [L^3/s]
    nflow: int = 0            # number of unsteady flow locations


@dataclass
class ReachData:
    """Per-reach parameters (from INPUT2).

    Stored as one value per reach; expanded to per-segment vectors in GridData.
    """
    nseg: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    rchlen: np.ndarray = field(default_factory=lambda: np.array([]))
    disp: np.ndarray = field(default_factory=lambda: np.array([]))
    area2: np.ndarray = field(default_factory=lambda: np.array([]))
    alpha: np.ndarray = field(default_factory=lambda: np.array([]))
    lastseg: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))


@dataclass
class GridData:
    """Per-segment vectors expanded from ReachData.

    Replaces the large Fortran arrays dimensioned (MAXSEG).
    """
    imax: int = 0
    deltax: np.ndarray = field(default_factory=lambda: np.array([]))
    disp: np.ndarray = field(default_factory=lambda: np.array([]))
    area2: np.ndarray = field(default_factory=lambda: np.array([]))
    alpha: np.ndarray = field(default_factory=lambda: np.array([]))
    area: np.ndarray = field(default_factory=lambda: np.array([]))
    q: np.ndarray = field(default_factory=lambda: np.array([]))
    qlatin: np.ndarray = field(default_factory=lambda: np.array([]))
    qlatout: np.ndarray = field(default_factory=lambda: np.array([]))
    dist: np.ndarray = field(default_factory=lambda: np.array([]))


@dataclass
class ChemData:
    """Chemistry arrays: decay, sorption (from INPUT4/INPUT5).

    2-D arrays dimensioned (imax, nsolute).
    """
    lambda_mc: np.ndarray = field(default_factory=lambda: np.array([]))   # main channel decay [/s]
    lambda2: np.ndarray = field(default_factory=lambda: np.array([]))     # storage zone decay [/s]
    lamhat: np.ndarray = field(default_factory=lambda: np.array([]))      # MC sorption rate [/s]
    lamhat2: np.ndarray = field(default_factory=lambda: np.array([]))     # SZ sorption rate [/s]
    rholam: np.ndarray = field(default_factory=lambda: np.array([]))      # rho * lamhat
    kd: np.ndarray = field(default_factory=lambda: np.array([]))          # distribution coeff [L^3/mass]
    csback: np.ndarray = field(default_factory=lambda: np.array([]))      # background SZ conc


@dataclass
class BoundaryData:
    """Upstream boundary condition data (from INPUT7)."""
    ustime: np.ndarray = field(default_factory=lambda: np.array([]))       # times [hr]
    usbc: np.ndarray = field(default_factory=lambda: np.array([]))         # BC values (nbound, nsolute)
    usconc: np.ndarray = field(default_factory=lambda: np.array([]))       # concentration (nbound, nsolute)
    usconcn: np.ndarray = field(default_factory=lambda: np.array([]))      # BC at time N (nsolute,)


@dataclass
class FlowData:
    """Lateral inflow concentrations and unsteady-flow data."""
    clatin: np.ndarray = field(default_factory=lambda: np.array([]))       # (imax, nsolute)
    # Unsteady flow
    flowloc: np.ndarray = field(default_factory=lambda: np.array([]))
    qvalue: np.ndarray = field(default_factory=lambda: np.array([]))
    avalue: np.ndarray = field(default_factory=lambda: np.array([]))
    qinval: np.ndarray = field(default_factory=lambda: np.array([]))
    clval: np.ndarray = field(default_factory=lambda: np.array([]))
    qindex: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    qwt: np.ndarray = field(default_factory=lambda: np.array([]))
    dsdist: np.ndarray = field(default_factory=lambda: np.array([]))
    usdist: np.ndarray = field(default_factory=lambda: np.array([]))


@dataclass
class PrintData:
    """Print location information (from INPUT6)."""
    prtloc: np.ndarray = field(default_factory=lambda: np.array([]))
    pindex: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    wt: np.ndarray = field(default_factory=lambda: np.array([]))


@dataclass
class PreprocessedData:
    """Pre-computed parameter groups from PREPROC1/2/3.

    These replace the large working arrays in Fortran that were passed
    between subroutines.
    """
    # H-groups (PREPROC1) - 1-D arrays (imax)
    dface: np.ndarray = field(default_factory=lambda: np.array([]))
    hplusf: np.ndarray = field(default_factory=lambda: np.array([]))
    hplusb: np.ndarray = field(default_factory=lambda: np.array([]))
    hmultf: np.ndarray = field(default_factory=lambda: np.array([]))
    hmultb: np.ndarray = field(default_factory=lambda: np.array([]))
    hdiv: np.ndarray = field(default_factory=lambda: np.array([]))
    hdivf: np.ndarray = field(default_factory=lambda: np.array([]))
    hadv: np.ndarray = field(default_factory=lambda: np.array([]))

    # Chemistry groups (PREPROC2) - 2-D arrays (imax, nsolute)
    lam2dt: np.ndarray = field(default_factory=lambda: np.array([]))
    lhatdt: np.ndarray = field(default_factory=lambda: np.array([]))
    lhat2dt: np.ndarray = field(default_factory=lambda: np.array([]))
    sgroup: np.ndarray = field(default_factory=lambda: np.array([]))
    sgroup2: np.ndarray = field(default_factory=lambda: np.array([]))

    # Matrix groups (PREPROC3)
    gamma: np.ndarray = field(default_factory=lambda: np.array([]))
    aface: np.ndarray = field(default_factory=lambda: np.array([]))
    avec: np.ndarray = field(default_factory=lambda: np.array([]))       # upper diagonal
    cvec: np.ndarray = field(default_factory=lambda: np.array([]))       # lower diagonal
    awork: np.ndarray = field(default_factory=lambda: np.array([]))
    bwork: np.ndarray = field(default_factory=lambda: np.array([]))
    twoplus: np.ndarray = field(default_factory=lambda: np.array([]))
    bn: np.ndarray = field(default_factory=lambda: np.array([]))
    tgroup: np.ndarray = field(default_factory=lambda: np.array([]))
    igroup: np.ndarray = field(default_factory=lambda: np.array([]))
    bterms: np.ndarray = field(default_factory=lambda: np.array([]))

    # Time-level N variables
    an: np.ndarray = field(default_factory=lambda: np.array([]))
    cn: np.ndarray = field(default_factory=lambda: np.array([]))
    qn: np.ndarray = field(default_factory=lambda: np.array([]))
    arean: np.ndarray = field(default_factory=lambda: np.array([]))
    afacen: np.ndarray = field(default_factory=lambda: np.array([]))
    gamman: np.ndarray = field(default_factory=lambda: np.array([]))
    qlatinn: np.ndarray = field(default_factory=lambda: np.array([]))
    clatinn: np.ndarray = field(default_factory=lambda: np.array([]))
    btermsn: np.ndarray = field(default_factory=lambda: np.array([]))

    # Scalars
    timeb: float = 0.0


@dataclass
class StateData:
    """Concentration state variables."""
    conc: np.ndarray = field(default_factory=lambda: np.array([]))    # (imax, nsolute)
    conc2: np.ndarray = field(default_factory=lambda: np.array([]))   # (imax, nsolute) storage zone
    sorb: np.ndarray = field(default_factory=lambda: np.array([]))    # (imax, nsolute) sorbed


@dataclass
class StarpacParams:
    """OTIS-P STARPAC parameter estimation settings (from star.inp)."""
    iweight: int = 0
    ivaprx: int = 1
    mit: int = 100
    nprt: int = 22222
    delta: float = 1.0
    stopp: float = 1.0e-5
    stopss: float = 1.0e-5
    ifixed: np.ndarray = field(default_factory=lambda: np.zeros(10, dtype=int))
    scale: np.ndarray = field(default_factory=lambda: np.zeros(10))
