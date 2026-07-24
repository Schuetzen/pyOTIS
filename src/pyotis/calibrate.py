"""
calibrate.py — Unified calibration driver for PyOTIS.

Wraps OTIS-P parameter estimation with a selectable transport solver and
attaches formal parameter uncertainty (standard errors, confidence
intervals, correlation) derived from the least-squares Jacobian. The
default (``solver='cn'``) reproduces the original OTIS-P behaviour
bit-for-bit; the uncertainty summary is additive and does not change any
estimated value.

Usage
-----
    from pyotis.calibrate import run_calibration
    results = run_calibration('control.inp', 'data.inp', 'star.inp')
    for reach_u in results['uncertainty']:
        if reach_u is not None:
            print(reach_u.summary())
"""
from __future__ import annotations

from .otisp import run_otisp as _run_otisp
from .uncertainty import uncertainty_from_lsq


def run_calibration(control_file, data_file, star_file,
                    solver='cn', output_dir=None, confidence=0.95):
    """Run parameter estimation with a selectable solver and uncertainty.

    Parameters
    ----------
    control_file : str — path to control.inp
    data_file : str — path to data.inp (observed breakthrough curves)
    star_file : str — path to star.inp (calibration flags and bounds)
    solver : str
        'cn' — Crank–Nicolson implicit (original OTIS-P, default).
        Other solvers are not yet wired into the objective function; they
        raise ``NotImplementedError`` rather than silently mis-calibrate.
    output_dir : str, optional
    confidence : float, optional
        Confidence level for parameter intervals (default 0.95).

    Returns
    -------
    results : dict
        The OTIS-P result dict, augmented with:
        - ``'uncertainty'``: list (one per reach) of
          :class:`~pyotis.uncertainty.ParameterUncertainty` or ``None``.
    """
    if solver != 'cn':
        raise NotImplementedError(
            f"Calibration with solver={solver!r} is not yet implemented. "
            f"Currently only solver='cn' (original OTIS-P) is supported. "
            f"The forward solver is pluggable, but the calibration "
            f"objective is presently wired to the CN path."
        )

    results = _run_otisp(control_file, data_file, star_file,
                         output_dir=output_dir)

    # Build uncertainty per reach from optimizer diagnostics (additive).
    uncertainties = []
    for diag in results.get('opt_diagnostics', []):
        if diag is None or diag.get('jac') is None or diag.get('residuals') is None:
            uncertainties.append(None)
            continue
        u = uncertainty_from_lsq(
            jac=diag['jac'],
            residuals=diag['residuals'],
            values=diag['values'],
            names=diag['names'],
            confidence=confidence,
        )
        uncertainties.append(u)
    results['uncertainty'] = uncertainties
    return results
