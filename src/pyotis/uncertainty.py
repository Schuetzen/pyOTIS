"""
uncertainty.py — Parameter uncertainty from a least-squares Jacobian.

OTIS-P (and PyOTIS ``run_calibration``) fit transport parameters by
non-linear least squares. SciPy's optimizer returns the Jacobian of the
residuals at the solution; from it we can form the classic Gauss–Newton
approximation to the parameter covariance matrix and report standard
errors and confidence intervals — information the legacy Fortran OTIS-P
exposed only partially.

This is standard regression theory, not a new numerical method:

    s²      = RSS / (m - p)                      (residual variance)
    Cov(p)  = s² (JᵀJ)⁻¹                          (parameter covariance)
    SE(p_i) = sqrt(Cov(p)_ii)                     (standard error)
    CI      = p_i ± t_{1-α/2, m-p} · SE(p_i)      (confidence interval)

where m is the number of observations and p the number of free
parameters. Correlations between parameters come from the off-diagonal
covariance entries.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np


@dataclass
class ParameterUncertainty:
    """Uncertainty summary for one calibrated parameter vector.

    Attributes
    ----------
    names : list of str
        Free-parameter names, in optimizer order.
    values : ndarray
        Estimated parameter values.
    std_errors : ndarray
        One-sigma standard errors.
    ci_lower, ci_upper : ndarray
        Confidence-interval bounds at :attr:`confidence`.
    covariance : ndarray
        Full (p x p) covariance matrix.
    correlation : ndarray
        Parameter correlation matrix.
    residual_variance : float
        s² = RSS / (m - p).
    dof : int
        Degrees of freedom m - p.
    confidence : float
        Confidence level used for the intervals (e.g. 0.95).
    """

    names: List[str]
    values: np.ndarray
    std_errors: np.ndarray
    ci_lower: np.ndarray
    ci_upper: np.ndarray
    covariance: np.ndarray
    correlation: np.ndarray
    residual_variance: float
    dof: int
    confidence: float = 0.95

    def to_dataframe(self):
        """Tidy per-parameter table (requires pandas)."""
        import pandas as pd

        return pd.DataFrame(
            {
                "parameter": self.names,
                "estimate": self.values,
                "std_error": self.std_errors,
                f"ci{int(self.confidence * 100)}_lower": self.ci_lower,
                f"ci{int(self.confidence * 100)}_upper": self.ci_upper,
                "cv_percent": 100.0 * self.std_errors
                / np.where(np.abs(self.values) > 0, np.abs(self.values), np.nan),
            }
        )

    def summary(self) -> str:  # pragma: no cover - cosmetic
        lines = [
            f"Parameter uncertainty ({int(self.confidence*100)}% CI, "
            f"dof={self.dof}, s^2={self.residual_variance:.4g})",
            f"{'parameter':>18s} {'estimate':>12s} {'std err':>12s} "
            f"{'CI lower':>12s} {'CI upper':>12s}",
        ]
        for i, nm in enumerate(self.names):
            lines.append(
                f"{nm:>18s} {self.values[i]:12.5g} {self.std_errors[i]:12.5g} "
                f"{self.ci_lower[i]:12.5g} {self.ci_upper[i]:12.5g}"
            )
        return "\n".join(lines)


def _t_critical(dof: int, confidence: float) -> float:
    """Two-sided Student-t critical value; falls back to normal if SciPy
    is unavailable or dof is non-positive."""
    alpha = 1.0 - confidence
    if dof > 0:
        try:
            from scipy import stats

            return float(stats.t.ppf(1.0 - alpha / 2.0, dof))
        except Exception:  # pragma: no cover
            pass
    # Normal approximation
    try:
        from scipy import stats

        return float(stats.norm.ppf(1.0 - alpha / 2.0))
    except Exception:  # pragma: no cover
        return 1.959963984540054  # 95% normal quantile


def uncertainty_from_lsq(
    jac: np.ndarray,
    residuals: np.ndarray,
    values: np.ndarray,
    names: Optional[List[str]] = None,
    confidence: float = 0.95,
) -> ParameterUncertainty:
    """Compute parameter uncertainty from a least-squares solution.

    Parameters
    ----------
    jac : ndarray, shape (m, p)
        Jacobian of the residual vector w.r.t. the free parameters at the
        optimum (``OptimizeResult.jac`` from ``scipy.optimize.least_squares``).
    residuals : ndarray, shape (m,)
        Residual vector at the optimum (``OptimizeResult.fun``).
    values : ndarray, shape (p,)
        Estimated free-parameter values.
    names : list of str, optional
        Parameter names; defaults to ``p0, p1, ...``.
    confidence : float, optional
        Confidence level for the intervals. Default 0.95.

    Returns
    -------
    ParameterUncertainty
    """
    jac = np.atleast_2d(np.asarray(jac, dtype=float))
    residuals = np.asarray(residuals, dtype=float).ravel()
    values = np.asarray(values, dtype=float).ravel()
    p = values.size
    m = residuals.size
    if names is None:
        names = [f"p{i}" for i in range(p)]

    dof = max(m - p, 1)
    rss = float(residuals @ residuals)
    s2 = rss / dof

    # (JᵀJ)⁻¹ via pseudo-inverse for robustness against rank deficiency.
    jtj = jac.T @ jac
    try:
        jtj_inv = np.linalg.inv(jtj)
    except np.linalg.LinAlgError:  # pragma: no cover
        jtj_inv = np.linalg.pinv(jtj)

    cov = s2 * jtj_inv
    diag = np.clip(np.diag(cov), 0.0, np.inf)
    se = np.sqrt(diag)

    # Correlation matrix
    with np.errstate(invalid="ignore", divide="ignore"):
        denom = np.outer(se, se)
        corr = np.where(denom > 0, cov / denom, 0.0)
    np.fill_diagonal(corr, 1.0)

    tcrit = _t_critical(dof, confidence)
    ci_lo = values - tcrit * se
    ci_hi = values + tcrit * se

    return ParameterUncertainty(
        names=list(names),
        values=values,
        std_errors=se,
        ci_lower=ci_lo,
        ci_upper=ci_hi,
        covariance=cov,
        correlation=corr,
        residual_variance=s2,
        dof=dof,
        confidence=confidence,
    )
