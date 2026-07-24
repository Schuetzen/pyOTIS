"""
solver.py - Numerical transport solver.

Faithfully converts the Crank-Nicolson finite-difference scheme and
Thomas algorithm tridiagonal solver from the Fortran OTIS code.

Fortran subroutines converted:
    PREPROC, PREPROC1, PREPROC2, PREPROC3,
    DECOMP, SUBSTIT, MATRIX,
    CONSER, REACT, SSDIFF, SSCONC, STEADY,
    DYNAMIC, UPDATE, SAVEN,
    BCCHANGE, QCHANGE, SETSTOP, SETTYPE
"""

import numpy as np
from .parameters import PreprocessedData


# ============================================================================
# Chemistry type determination
# ============================================================================

def settype(idecay, isorb, tstep):
    """Determine simulation type.

    Fortran subroutine SETTYPE (settype.f).

    Returns
    -------
    chem : str
        'Steady-State', 'Conservative', or 'Reactive'
    """
    if tstep < 1.0e-10:
        return 'Steady-State'
    elif idecay == 0 and isorb == 0:
        return 'Conservative'
    else:
        return 'Reactive'


# ============================================================================
# Thomas Algorithm (Tridiagonal solver)
# ============================================================================

def decomp(imax, a, b, c, j, nsolute=1):
    """LU decomposition of tridiagonal matrix (decomposition phase).

    Fortran subroutine DECOMP (decomp.f).
    Uses work vectors AWORK, BWORK to preserve original A, B.

    Parameters
    ----------
    imax : int
    a : ndarray (imax,) - upper diagonal
    b : ndarray (imax, nsolute) - main diagonal
    c : ndarray (imax,) - lower diagonal
    j : int - solute index

    Returns
    -------
    awork : ndarray (imax,)
    bwork : ndarray (imax,)
    """
    awork = np.zeros(imax)
    bwork = np.zeros(imax)
    bwork[0] = b[0, j]

    for i in range(1, imax):
        awork[i] = a[i] / bwork[i - 1]
        bwork[i] = b[i, j] - awork[i] * c[i - 1]

    return awork, bwork


def substit(imax, awork, bwork, c, d):
    """Forward and backward substitution (Thomas algorithm).

    Fortran subroutine SUBSTIT (substit.f).

    Parameters
    ----------
    imax : int
    awork, bwork : ndarray (imax,) - from DECOMP
    c : ndarray (imax,) - lower diagonal
    d : ndarray (imax,) - right-hand side (modified in place)

    Returns
    -------
    x : ndarray (imax,) - solution vector
    """
    # Forward substitution
    for i in range(1, imax):
        d[i] = d[i] - awork[i] * d[i - 1]

    # Backward substitution
    x = np.zeros(imax)
    x[imax - 1] = d[imax - 1] / bwork[imax - 1]
    for i in range(imax - 2, -1, -1):
        x[i] = (d[i] - c[i] * x[i + 1]) / bwork[i]

    return x


def matrix_solve(imax, a, b, c, d):
    """Full Thomas algorithm (decomp + substit combined).

    Fortran subroutine MATRIX (matrix.f).
    Used by SSDIFF for steady-state.
    NOTE: This modifies b and d in place (like Fortran).
    """
    # Make copies to avoid side effects
    b = b.copy()
    d = d.copy()

    for i in range(1, imax):
        aw = a[i] / b[i - 1]
        b[i] = b[i] - aw * c[i - 1]
        d[i] = d[i] - aw * d[i - 1]

    x = np.zeros(imax)
    x[imax - 1] = d[imax - 1] / b[imax - 1]
    for i in range(imax - 2, -1, -1):
        x[i] = (d[i] - c[i] * x[i + 1]) / b[i]

    return x


# ============================================================================
# Preprocessing
# ============================================================================

def preproc1(imax, disp, deltax):
    """Compute time-invariant H-groups and interfacial dispersion.

    Fortran subroutine PREPROC1 (preproc1.f).
    """
    dface = np.zeros(imax)
    hplusf = np.zeros(imax)
    hplusb = np.zeros(imax)
    hmultf = np.zeros(imax)
    hmultb = np.zeros(imax)
    hdiv = np.zeros(imax)
    hdivf = np.zeros(imax)
    hadv = np.zeros(imax)

    # Interfacial dispersion coefficient (weighted harmonic mean)
    for i in range(imax - 1):
        dface[i] = (deltax[i] / (deltax[i + 1] + deltax[i]) * disp[i + 1]
                     + deltax[i + 1] / (deltax[i + 1] + deltax[i]) * disp[i])
    dface[imax - 1] = disp[imax - 1]

    # H-groups for segment 0 (Fortran segment 1)
    hplusf[0] = deltax[0] + deltax[1]
    hmultf[0] = deltax[0] * hplusf[0]
    hdiv[0] = deltax[0] / hplusf[0]
    hdivf[0] = deltax[1] / hplusf[0]

    # Interior segments
    for i in range(1, imax - 1):
        hplusf[i] = deltax[i] + deltax[i + 1]
        hplusb[i] = deltax[i] + deltax[i - 1]
        hmultf[i] = deltax[i] * hplusf[i]
        hmultb[i] = deltax[i] * hplusb[i]
        hdiv[i] = deltax[i] / hplusf[i]
        hdivf[i] = deltax[i + 1] / hplusf[i]
        hadv[i] = 0.5 * (hdivf[i] - deltax[i - 1] / hplusb[i]) / deltax[i]

    # Last segment
    i = imax - 1
    hplusb[i] = deltax[i] + deltax[i - 1]
    hmultb[i] = deltax[i] * hplusb[i]

    return dface, hplusf, hplusb, hmultf, hmultb, hdiv, hdivf, hadv


def preproc2(imax, nsolute, timeb, lambda2, lamhat2, lamhat, rholam, csback):
    """Compute time-invariant chemistry parameter groups.

    Fortran subroutine PREPROC2 (preproc2.f).
    """
    lam2dt = np.zeros((imax, nsolute))
    lhatdt = np.zeros((imax, nsolute))
    lhat2dt = np.zeros((imax, nsolute))
    sgroup = np.zeros((imax, nsolute))
    sgroup2 = np.zeros((imax, nsolute))

    for i in range(imax):
        for j in range(nsolute):
            lam2dt[i, j] = lambda2[i, j] / timeb
            lhatdt[i, j] = lamhat[i, j] / timeb
            lhat2dt[i, j] = lamhat2[i, j] / timeb
            sgroup[i, j] = rholam[i, j] / (2.0 + lhatdt[i, j])
            sgroup2[i, j] = lhat2dt[i, j] * csback[i, j]

    return lam2dt, lhatdt, lhat2dt, sgroup, sgroup2


def preproc3(imax, deltax, q, area, dface, qlatin, hplusf, hplusb,
             hmultf, hmultb, hdiv, hdivf, hadv, timeb, nsolute,
             lam2dt, lhat2dt, kd, area2, alpha, lambda_mc, sgroup,
             btermsn, gamman, qlatinn, clatinn, arean, clatin):
    """Compute matrix coefficients and decompose tridiagonal system.

    Fortran subroutine PREPROC3 (preproc3.f).
    This is the most complex preprocessing routine.

    Returns all matrix-related arrays needed by CONSER/REACT.
    """
    gamma = np.zeros(imax)
    aface = np.zeros(imax)
    avec = np.zeros(imax)    # A vector (upper diagonal)
    cvec = np.zeros(imax)    # C vector (lower diagonal)
    twoplus = np.zeros((imax, nsolute))
    bn = np.zeros((imax, nsolute))
    tgroup = np.zeros((imax, nsolute))
    igroup = np.zeros((imax, nsolute))
    bterms = np.zeros((imax, nsolute))

    ad = np.zeros(imax + 1)  # AD(0:MAXSEG) in Fortran
    transb = np.zeros(imax)
    b = np.zeros((imax, nsolute))

    # --- Segment 0 (Fortran segment 1) ---
    aface[0] = hdiv[0] * area[1] + hdivf[0] * area[0]
    avec[0] = 0.0

    # Advection
    advb = 0.5 * q[0] * hdivf[0] / (area[0] * deltax[0])
    advc = 0.5 * q[0] / (area[0] * hplusf[0])

    # Dispersion
    ad[1] = aface[0] * dface[0]  # AD(1) in Fortran
    ad[0] = ad[1]                 # AD(0) = AD(1) in Fortran
    dispb = (ad[1] / hplusf[0] + ad[0] / deltax[0]) / (area[0] * deltax[0])
    dispc = -ad[1] / (area[0] * hmultf[0])

    # Lateral inflow
    latb = qlatin[0] / (area[0] + area[0])

    # Transient storage
    gamma[0] = area[0] * alpha[0] / (timeb * area2[0])
    transb[0] = advb + dispb + latb

    cvec[0] = advc + dispc

    # --- Interior segments (Fortran segments 2 to IMAX-1) ---
    for i in range(1, imax - 1):
        aface[i] = hdiv[i] * area[i + 1] + hdivf[i] * area[i]

        # Advection
        adva = -0.5 * q[i] / (area[i] * hplusb[i])
        advb = hadv[i] * q[i] / area[i]
        advc = 0.5 * q[i] / (area[i] * hplusf[i])

        # Dispersion
        ad[i + 1] = aface[i] * dface[i]
        dispa = -ad[i] / (area[i] * hmultb[i])
        dispb = (ad[i + 1] / hplusf[i] + ad[i] / hplusb[i]) / (area[i] * deltax[i])
        dispc = -ad[i + 1] / (area[i] * hmultf[i])

        # Lateral inflow
        latb = qlatin[i] / (area[i] + area[i])

        # Storage and transport
        gamma[i] = area[i] * alpha[i] / (timeb * area2[i])
        transb[i] = advb + dispb + latb

        avec[i] = adva + dispa
        cvec[i] = advc + dispc

    # --- Last segment (Fortran segment IMAX) ---
    i = imax - 1
    cvec[i] = 0.0
    aface[i] = area[i]

    adva = -0.5 * q[i] / (area[i] * hplusb[i])
    advb = -adva

    dispa = -ad[i] / (area[i] * hmultb[i])
    dispb = -dispa

    latb = qlatin[i] / (area[i] + area[i])

    gamma[i] = area[i] * alpha[i] / (timeb * area2[i])
    transb[i] = advb + dispb + latb

    avec[i] = adva + dispa

    # --- Solute-specific B vector and decomposition ---
    awork = np.zeros((imax, nsolute))
    bwork = np.zeros((imax, nsolute))

    for j in range(nsolute):
        for i in range(imax):
            twoplus[i, j] = 2.0 + gamma[i] + lam2dt[i, j] + lhat2dt[i, j]
            storb = 0.5 * alpha[i] * (1.0 - gamma[i] / twoplus[i, j])
            decayb = 0.5 * lambda_mc[i, j]
            sorbb = sgroup[i, j] * kd[i, j]

            bterms[i, j] = transb[i] + sorbb + decayb
            b[i, j] = timeb + bterms[i, j] + storb

            # BN, TGROUP, IGROUP for use in CONSER/REACT
            bn[i, j] = (timeb - btermsn[i, j]
                         - 0.5 * alpha[i] * (1.0 - gamman[i] / twoplus[i, j]))
            tgroup[i, j] = (0.5 * alpha[i] * (4.0 + gamma[i] - gamman[i])
                            / twoplus[i, j])
            igroup[i, j] = 0.5 * (qlatinn[i] * clatinn[i, j] / arean[i]
                                   + qlatin[i] * clatin[i, j] / area[i])

        # Decompose the matrix for this solute
        bwork[0, j] = b[0, j]
        for i in range(1, imax):
            awork[i, j] = avec[i] / bwork[i - 1, j]
            bwork[i, j] = b[i, j] - awork[i, j] * cvec[i - 1]

    return (gamma, aface, avec, cvec, awork, bwork, twoplus,
            bn, tgroup, igroup, bterms)


def preproc_all(imax, nsolute, grid, chem, sim, flow, pp=None):
    """Full preprocessing pipeline (PREPROC1 + PREPROC2 + PREPROC3).

    Fortran subroutine PREPROC (preproc.f).
    """
    chem_type = settype(sim.idecay, sim.isorb, sim.tstep)

    # PREPROC1 - H-groups
    (dface, hplusf, hplusb, hmultf, hmultb,
     hdiv, hdivf, hadv) = preproc1(imax, grid.disp, grid.deltax)

    if pp is None:
        pp = PreprocessedData()

    pp.dface = dface
    pp.hplusf = hplusf
    pp.hplusb = hplusb
    pp.hmultf = hmultf
    pp.hmultb = hmultb
    pp.hdiv = hdiv
    pp.hdivf = hdivf
    pp.hadv = hadv

    if chem_type == 'Steady-State':
        pp.timeb = 0.0
        return pp, chem_type

    # Compute timeb
    pp.timeb = 1.0 / (sim.tstep * 3600.0)

    # PREPROC2 - chemistry groups
    (pp.lam2dt, pp.lhatdt, pp.lhat2dt,
     pp.sgroup, pp.sgroup2) = preproc2(
        imax, nsolute, pp.timeb, chem.lambda2, chem.lamhat2,
        chem.lamhat, chem.rholam, chem.csback
    )

    # Initialize N-level arrays for first call
    # (PREPROC passes GAMMA for GAMMAN, BTERMS for BTERMSN, etc. on first call)
    if pp.gamman.size == 0:
        pp.gamman = np.zeros(imax)
        pp.btermsn = np.zeros((imax, nsolute))
        pp.qlatinn = grid.qlatin.copy()
        pp.clatinn = flow.clatin.copy()
        pp.arean = grid.area.copy()

    # PREPROC3
    (pp.gamma, pp.aface, pp.avec, pp.cvec, pp.awork, pp.bwork,
     pp.twoplus, pp.bn, pp.tgroup, pp.igroup, pp.bterms) = preproc3(
        imax, grid.deltax, grid.q, grid.area, dface, grid.qlatin,
        hplusf, hplusb, hmultf, hmultb, hdiv, hdivf, hadv,
        pp.timeb, nsolute, pp.lam2dt, pp.lhat2dt, chem.kd,
        grid.area2, grid.alpha, chem.lambda_mc, pp.sgroup,
        pp.btermsn, pp.gamman, pp.qlatinn, pp.clatinn, pp.arean,
        flow.clatin
    )

    return pp, chem_type


# ============================================================================
# Save N-level variables (SAVEN)
# ============================================================================

def saven(imax, nsolute, pp, grid, flow):
    """Save flow variables from time step N and recompute BN/TGROUP/IGROUP.

    Fortran subroutine SAVEN (saven.f).
    """
    pp.an = pp.avec.copy()
    pp.arean = grid.area.copy()
    pp.cn = pp.cvec.copy()
    pp.gamman = pp.gamma.copy()
    pp.qlatinn = grid.qlatin.copy()
    pp.clatinn = flow.clatin.copy()
    pp.btermsn = pp.bterms.copy()

    for i in range(imax):
        for j in range(nsolute):
            pp.bn[i, j] = (pp.timeb - pp.btermsn[i, j]
                           - 0.5 * grid.alpha[i]
                           * (1.0 - pp.gamman[i] / pp.twoplus[i, j]))
            pp.tgroup[i, j] = (0.5 * grid.alpha[i]
                               * (4.0 + pp.gamma[i] - pp.gamman[i])
                               / pp.twoplus[i, j])
            pp.igroup[i, j] = 0.5 * (pp.qlatinn[i] * pp.clatinn[i, j] / pp.arean[i]
                                      + grid.qlatin[i] * flow.clatin[i, j] / grid.area[i])

    # These only needed for first and last segments
    pp.qn = np.array([grid.q[0], grid.q[imax - 1]])
    pp.afacen = np.array([pp.aface[0], pp.aface[imax - 1]])


# ============================================================================
# Steady-state solver
# ============================================================================

def ssdiff(imax, deltax, q, usconc, alpha, area, area2, dface, dsbound,
           qlatin, clatin, hplusf, hplusb, hmultf, hmultb, hdiv, hdivf, hadv,
           nsolute, lambda_mc, lambda2, lamhat2, csback):
    """Compute steady-state main-channel concentrations.

    Fortran subroutine SSDIFF (ssdiff.f).
    """
    conc = np.zeros((imax, nsolute))

    for j in range(nsolute):
        a = np.zeros(imax)
        b = np.zeros(imax)
        c = np.zeros(imax)
        d = np.zeros(imax)
        aface_loc = np.zeros(imax)
        areadisp = np.zeros(imax + 1)  # 0:MAXSEG

        # Segment 0
        aface_loc[0] = hdiv[0] * area[1] + hdivf[0] * area[0]
        a[0] = 0.0

        # Advection
        b[0] = q[0] * hdivf[0] / (area[0] * deltax[0])
        c[0] = q[0] / (area[0] * hplusf[0])
        d[0] = q[0] * usconc[0, j] / (area[0] * deltax[0])

        # Dispersion
        areadisp[1] = aface_loc[0] * dface[0]
        areadisp[0] = areadisp[1]
        b[0] += 2.0 * (areadisp[1] / hplusf[0] + areadisp[0] / deltax[0]) / (area[0] * deltax[0])
        c[0] += -2.0 * areadisp[1] / (area[0] * hmultf[0])
        d[0] += 2.0 * areadisp[0] * usconc[0, j] / (area[0] * deltax[0] * deltax[0])

        # Lateral inflow
        b[0] += qlatin[0] / area[0]
        d[0] += qlatin[0] * clatin[0, j] / area[0]

        # Storage
        if alpha[0] != 0.0:
            denom = alpha[0] * area[0] + area2[0] * (lambda2[0, j] + lamhat2[0, j])
            b[0] += alpha[0] * area2[0] * (lambda2[0, j] + lamhat2[0, j]) / denom
            d[0] += alpha[0] * area2[0] * lamhat2[0, j] * csback[0, j] / denom

        # Decay
        b[0] += lambda_mc[0, j]

        # Interior segments
        for i in range(1, imax - 1):
            aface_loc[i] = hdiv[i] * area[i + 1] + hdivf[i] * area[i]

            # Advection
            a[i] = -q[i] / (area[i] * hplusb[i])
            b[i] = q[i] * 2.0 * hadv[i] / area[i]
            c[i] = q[i] / (area[i] * hplusf[i])
            d[i] = 0.0

            # Dispersion
            areadisp[i + 1] = aface_loc[i] * dface[i]
            a[i] += -2.0 * areadisp[i] / (area[i] * hmultb[i])
            b[i] += 2.0 * (areadisp[i + 1] / hplusf[i] + areadisp[i] / hplusb[i]) / (area[i] * deltax[i])
            c[i] += -2.0 * areadisp[i + 1] / (area[i] * hmultf[i])

            # Lateral inflow
            b[i] += qlatin[i] / area[i]
            d[i] += qlatin[i] * clatin[i, j] / area[i]

            # Storage
            if alpha[i] != 0.0:
                denom = alpha[i] * area[i] + area2[i] * (lambda2[i, j] + lamhat2[i, j])
                b[i] += alpha[i] * area2[i] * (lambda2[i, j] + lamhat2[i, j]) / denom
                d[i] += alpha[i] * area2[i] * lamhat2[i, j] * csback[i, j] / denom

            # Decay
            b[i] += lambda_mc[i, j]

        # Last segment
        i = imax - 1
        c[i] = 0.0
        aface_loc[i] = area[i]

        a[i] = -q[i] / (area[i] * hplusb[i])
        b[i] = q[i] * (1.0 - deltax[i - 1] / hplusb[i]) / (area[i] * deltax[i])
        d[i] = -q[i] * dsbound / (2.0 * area[i] * dface[i])

        a[i] += -2.0 * areadisp[i] / (area[i] * hmultb[i])
        b[i] += 2.0 * areadisp[i] / (area[i] * hmultb[i])
        d[i] += aface_loc[i] * dsbound / (area[i] * deltax[i])

        b[i] += qlatin[i] / area[i]
        d[i] += qlatin[i] * clatin[i, j] / area[i]

        if alpha[i] != 0.0:
            denom = alpha[i] * area[i] + area2[i] * (lambda2[i, j] + lamhat2[i, j])
            b[i] += alpha[i] * area2[i] * (lambda2[i, j] + lamhat2[i, j]) / denom
            d[i] += alpha[i] * area2[i] * lamhat2[i, j] * csback[i, j] / denom

        b[i] += lambda_mc[i, j]

        # Solve
        conc[:, j] = matrix_solve(imax, a, b, c, d)

    return conc


def ssconc(imax, conc, alpha, area, area2, lambda2, nsolute, lamhat2, csback, kd):
    """Compute steady-state storage zone and sorbed concentrations.

    Fortran subroutine SSCONC (ssconc.f).
    """
    conc2 = np.zeros((imax, nsolute))
    sorb = np.zeros((imax, nsolute))

    for j in range(nsolute):
        for i in range(imax):
            if alpha[i] != 0.0 or lamhat2[i, j] != 0.0:
                denom = alpha[i] * area[i] + area2[i] * (lambda2[i, j] + lamhat2[i, j])
                conc2[i, j] = (alpha[i] * area[i] * conc[i, j]
                               + area2[i] * lamhat2[i, j] * csback[i, j]) / denom
            else:
                conc2[i, j] = 0.0
            sorb[i, j] = kd[i, j] * conc[i, j]

    return conc2, sorb


def steady(imax, grid, chem, sim, pp, flow, usconc):
    """Compute initial/steady-state concentrations.

    Fortran subroutine STEADY (steady.f).
    """
    conc = ssdiff(
        imax, grid.deltax, grid.q, usconc, grid.alpha, grid.area, grid.area2,
        pp.dface, sim.dsbound, grid.qlatin, flow.clatin,
        pp.hplusf, pp.hplusb, pp.hmultf, pp.hmultb, pp.hdiv, pp.hdivf, pp.hadv,
        sim.nsolute, chem.lambda_mc, chem.lambda2, chem.lamhat2, chem.csback
    )

    conc2, sorb = ssconc(
        imax, conc, grid.alpha, grid.area, grid.area2,
        chem.lambda2, sim.nsolute, chem.lamhat2, chem.csback, chem.kd
    )

    return conc, conc2, sorb


# ============================================================================
# Dynamic solvers (Conservative and Reactive)
# ============================================================================

def conser(imax, jbound, deltax, q, usconc, usconcn, area, dface,
           dsbound, conc, conc2, nsolute, gamma, aface, awork, bwork,
           qn, arean, gamman, afacen, an, cn, cvec, twoplus, bn, tgroup, igroup):
    """Solve conservative transport for one time step.

    Fortran subroutine CONSER (conser.f).
    Updates conc and conc2 in place.
    """
    for j in range(nsolute):
        oldconc = conc[:, j].copy()
        d = np.zeros(imax)

        # Segment 0
        d[0] = (bn[0, 0] * conc[0, j]
                - cn[0] * conc[1, j]
                + tgroup[0, 0] * conc2[0, j]
                + igroup[0, j]
                + 0.5 * (qn[0] * usconcn[j] / (arean[0] * deltax[0])
                         + q[0] * usconc[jbound, j] / (area[0] * deltax[0]))
                + dface[0] * (afacen[0] * usconcn[j] / arean[0]
                              + aface[0] * usconc[jbound, j] / area[0])
                / (deltax[0] * deltax[0]))

        # Interior segments
        for i in range(1, imax - 1):
            d[i] = (-an[i] * conc[i - 1, j]
                    + bn[i, 0] * conc[i, j]
                    - cn[i] * conc[i + 1, j]
                    + tgroup[i, 0] * conc2[i, j]
                    + igroup[i, j])

        # Last segment
        i = imax - 1
        d[i] = (-an[i] * conc[i - 1, j]
                + bn[i, 0] * conc[i, j]
                + tgroup[i, 0] * conc2[i, j]
                + igroup[i, j]
                - 0.25 * dsbound / dface[i] * (qn[1] / arean[i] + q[i] / area[i])
                + 0.5 * dsbound / deltax[i] * (aface[i] / area[i] + afacen[1] / arean[i]))

        # Thomas algorithm - substitution step
        dd = d.copy()
        for i in range(1, imax):
            dd[i] = dd[i] - awork[i, j] * dd[i - 1]
        conc[imax - 1, j] = dd[imax - 1] / bwork[imax - 1, j]
        for i in range(imax - 2, -1, -1):
            conc[i, j] = (dd[i] - cvec[i] * conc[i + 1, j]) / bwork[i, j]

        # Storage zone concentration
        for i in range(imax):
            conc2[i, j] = ((2.0 - gamman[i]) * conc2[i, j]
                           + gamman[i] * oldconc[i] + gamma[i] * conc[i, j]) / twoplus[i, 0]

        # Save upstream BC for next step
        usconcn[j] = usconc[jbound, j]


def react(imax, jbound, deltax, q, usconc, usconcn, area, dface,
          dsbound, conc, conc2, nsolute, gamma, aface, awork, bwork,
          lam2dt, sgroup2, sgroup, lhatdt, sorb, lhat2dt, kd,
          qn, arean, gamman, afacen, an, cn, cvec, twoplus, alpha,
          bn, tgroup, igroup):
    """Solve reactive transport for one time step.

    Fortran subroutine REACT (react.f).
    Updates conc, conc2, and sorb in place.
    """
    for j in range(nsolute):
        oldconc = conc[:, j].copy()
        d = np.zeros(imax)

        # Segment 0
        d[0] = (bn[0, j] * conc[0, j]
                - cn[0] * conc[1, j]
                + tgroup[0, j] * conc2[0, j]
                + alpha[0] * sgroup2[0, j] / twoplus[0, j]
                + igroup[0, j]
                + 2.0 * sorb[0, j] * sgroup[0, j]
                + 0.5 * (qn[0] * usconcn[j] / (arean[0] * deltax[0])
                         + q[0] * usconc[jbound, j] / (area[0] * deltax[0]))
                + dface[0] * (afacen[0] * usconcn[j] / arean[0]
                              + aface[0] * usconc[jbound, j] / area[0])
                / (deltax[0] * deltax[0]))

        # Interior segments
        for i in range(1, imax - 1):
            d[i] = (-an[i] * conc[i - 1, j]
                    + bn[i, j] * conc[i, j]
                    - cn[i] * conc[i + 1, j]
                    + tgroup[i, j] * conc2[i, j]
                    + alpha[i] * sgroup2[i, j] / twoplus[i, j]
                    + igroup[i, j]
                    + 2.0 * sorb[i, j] * sgroup[i, j])

        # Last segment
        i = imax - 1
        d[i] = (-an[i] * conc[i - 1, j]
                + bn[i, j] * conc[i, j]
                + tgroup[i, j] * conc2[i, j]
                + alpha[i] * sgroup2[i, j] / twoplus[i, j]
                + igroup[i, j]
                + 2.0 * sorb[i, j] * sgroup[i, j]
                - 0.25 * dsbound / dface[i] * (qn[1] / arean[i] + q[i] / area[i])
                + 0.5 * dsbound / deltax[i] * (aface[i] / area[i] + afacen[1] / arean[i]))

        # Thomas algorithm - substitution step
        dd = d.copy()
        for i in range(1, imax):
            dd[i] = dd[i] - awork[i, j] * dd[i - 1]
        conc[imax - 1, j] = dd[imax - 1] / bwork[imax - 1, j]
        for i in range(imax - 2, -1, -1):
            conc[i, j] = (dd[i] - cvec[i] * conc[i + 1, j]) / bwork[i, j]

        # Storage and sorbed concentrations
        for i in range(imax):
            conc2[i, j] = ((2.0 - gamman[i] - lam2dt[i, j] - lhat2dt[i, j]) * conc2[i, j]
                           + gamman[i] * oldconc[i] + gamma[i] * conc[i, j]
                           + 2.0 * sgroup2[i, j]) / twoplus[i, j]
            sorb[i, j] = ((2.0 - lhatdt[i, j]) * sorb[i, j]
                          + kd[i, j] * lhatdt[i, j] * (conc[i, j] + oldconc[i])) / (2.0 + lhatdt[i, j])

        usconcn[j] = usconc[jbound, j]


# ============================================================================
# Boundary condition and flow change handling
# ============================================================================

def setstop(qstop, bcstop, ibound):
    """Determine next stopping time and type.

    Fortran subroutine SETSTOP (setstop.f).
    """
    if ibound == 3 and qstop < bcstop:
        bcstop = qstop

    if abs(qstop - bcstop) < 1.0e-7:
        return qstop, 'Both', bcstop
    elif qstop < bcstop:
        return qstop, 'QChange', bcstop
    else:
        return bcstop, 'BCondition', bcstop


def bcchange(nsolute, jbound, ibound, tstop, bcstop, tstep, time,
             ustime, usconc, usbc):
    """Update upstream boundary condition.

    Fortran subroutine BCCHANGE (bcchange.f).

    Returns
    -------
    jbound : int (updated)
    bcstop : float (updated)
    """
    from .io_utils import yinterp

    if ibound == 1 or ibound == 2:
        jbound += 1
        bcstop = ustime[jbound + 1] if jbound + 1 < len(ustime) else 999.0e99
    else:
        # Continuous BC (IBOUND=3)
        nbc = usbc.shape[0]
        while jbound + 1 < len(ustime) and time > ustime[jbound + 1]:
            jbound += 1
        for j in range(nsolute):
            j2 = min(jbound + 1, nbc - 1)
            usconc[jbound, j] = yinterp(
                time, ustime[jbound], ustime[min(jbound + 1, len(ustime) - 1)],
                usbc[min(jbound, nbc - 1), j], usbc[j2, j]
            )
        bcstop = tstop + tstep

    return jbound, bcstop


def qchange(imax, grid, flow, sim, jbound, qstop, qstep, tstop, usconc, usbc):
    """Update flow variables when flow changes.

    Fortran subroutine QCHANGE (qchange.f).
    """
    from .io_utils import readq_next, qainit

    # Read new flow data
    readq_next(flow, sim)
    # Re-initialize Q, AREA, QLATIN, CLATIN
    qainit(grid, flow, sim)

    # Update qstop
    qstop = tstop + qstep

    # If flux BC, update concentrations
    if sim.ibound == 2:
        for j in range(sim.nsolute):
            for i in range(jbound, sim.nbound):
                usconc[i, j] = usbc[i, j] / flow.qvalue[0]

    return qstop


def update(imax, grid, flow, chem, sim, pp, jbound, stoptype, qstop, qstep,
           ustime, tstop, bcstop, tstep, time, usconc, usbc):
    """Implement boundary condition and/or flow variable changes.

    Fortran subroutine UPDATE (update.f).
    """
    if stoptype == 'QChange':
        qstop = qchange(imax, grid, flow, sim, jbound, qstop, qstep, tstop, usconc, usbc)
        # Recompute PREPROC3
        (pp.gamma, pp.aface, pp.avec, pp.cvec, pp.awork, pp.bwork,
         pp.twoplus, pp.bn, pp.tgroup, pp.igroup, pp.bterms) = preproc3(
            imax, grid.deltax, grid.q, grid.area, pp.dface, grid.qlatin,
            pp.hplusf, pp.hplusb, pp.hmultf, pp.hmultb, pp.hdiv, pp.hdivf, pp.hadv,
            pp.timeb, sim.nsolute, pp.lam2dt, pp.lhat2dt, chem.kd,
            grid.area2, grid.alpha, chem.lambda_mc, pp.sgroup,
            pp.btermsn, pp.gamman, pp.qlatinn, pp.clatinn, pp.arean,
            flow.clatin
        )

    elif stoptype == 'BCondition':
        jbound, bcstop = bcchange(
            sim.nsolute, jbound, sim.ibound, tstop, bcstop, tstep, time,
            ustime, usconc, usbc
        )

    else:  # 'Both'
        qstop = qchange(imax, grid, flow, sim, jbound, qstop, qstep, tstop, usconc, usbc)
        (pp.gamma, pp.aface, pp.avec, pp.cvec, pp.awork, pp.bwork,
         pp.twoplus, pp.bn, pp.tgroup, pp.igroup, pp.bterms) = preproc3(
            imax, grid.deltax, grid.q, grid.area, pp.dface, grid.qlatin,
            pp.hplusf, pp.hplusb, pp.hmultf, pp.hmultb, pp.hdiv, pp.hdivf, pp.hadv,
            pp.timeb, sim.nsolute, pp.lam2dt, pp.lhat2dt, chem.kd,
            grid.area2, grid.alpha, chem.lambda_mc, pp.sgroup,
            pp.btermsn, pp.gamman, pp.qlatinn, pp.clatinn, pp.arean,
            flow.clatin
        )
        jbound, bcstop = bcchange(
            sim.nsolute, jbound, sim.ibound, tstop, bcstop, tstep, time,
            ustime, usconc, usbc
        )

    # Reset TSTOP
    tstop, stoptype, bcstop = setstop(qstop, bcstop, sim.ibound)

    return jbound, tstop, stoptype, qstop, bcstop


# ============================================================================
# Dynamic time-stepping (DYNAMIC)
# ============================================================================

def dynamic_step(imax, iprint, grid, sim, chem, pp, state, bc, flow,
                 time, tstep, qstep, chem_type, jbound, tstop, stoptype,
                 qstop, bcstop, echo_f=None):
    """Advance the solution by IPRINT time steps.

    Fortran subroutine DYNAMIC (dynamic.f).

    Returns updated: time, jbound, tstop, stoptype, qstop, bcstop
    """
    for _ in range(iprint):
        time += tstep

        # Check for boundary condition / flow changes
        while time > tstop + 1.0e-7:
            if abs(tstop - time + tstep) > 1.0e-5 and echo_f is not None:
                echo_f.write(
                    f'\n          WARNING:\n'
                    f'          Your request to change the boundary condition or\n'
                    f'          the flow variables at {tstop:11.5E} hours can not\n'
                    f'          be met because it is not aligned with the time\n'
                    f'          step.  The requested change is effective at '
                    f'{time - tstep:11.5E} hours.\n'
                )

            jbound, tstop, stoptype, qstop, bcstop = update(
                imax, grid, flow, chem, sim, pp, jbound, stoptype,
                qstop, qstep, bc.ustime, tstop, bcstop, tstep, time,
                bc.usconc, bc.usbc
            )

        # Compute concentrations
        if chem_type == 'Conservative':
            conser(
                imax, jbound, grid.deltax, grid.q, bc.usconc, bc.usconcn,
                grid.area, pp.dface, sim.dsbound, state.conc, state.conc2,
                sim.nsolute, pp.gamma, pp.aface, pp.awork, pp.bwork,
                pp.qn, pp.arean, pp.gamman, pp.afacen, pp.an, pp.cn,
                pp.cvec, pp.twoplus, pp.bn, pp.tgroup, pp.igroup
            )
        else:
            react(
                imax, jbound, grid.deltax, grid.q, bc.usconc, bc.usconcn,
                grid.area, pp.dface, sim.dsbound, state.conc, state.conc2,
                sim.nsolute, pp.gamma, pp.aface, pp.awork, pp.bwork,
                pp.lam2dt, pp.sgroup2, pp.sgroup, pp.lhatdt, state.sorb,
                pp.lhat2dt, chem.kd, pp.qn, pp.arean, pp.gamman, pp.afacen,
                pp.an, pp.cn, pp.cvec, pp.twoplus, grid.alpha,
                pp.bn, pp.tgroup, pp.igroup
            )

        # For unsteady flow, save N-level variables
        if qstep != 0.0:
            saven(imax, sim.nsolute, pp, grid, flow)

    return time, jbound, tstop, stoptype, qstop, bcstop
