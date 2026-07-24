"""Unit tests for least-squares parameter uncertainty.

Validated against an ordinary-least-squares problem with a known
closed-form covariance, so the Gauss-Newton implementation is checked
against textbook regression theory rather than itself.
"""
import numpy as np
import pytest

from pyotis.uncertainty import uncertainty_from_lsq, ParameterUncertainty


def test_linear_regression_covariance_matches_closed_form():
    rng = np.random.default_rng(0)
    n = 50
    x = np.linspace(0, 10, n)
    X = np.column_stack([np.ones(n), x])          # design matrix (n, 2)
    beta_true = np.array([2.0, -0.5])
    noise = rng.normal(0, 0.3, n)
    y = X @ beta_true + noise

    # Fit by normal equations
    beta_hat = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta_hat                       # residuals
    # For a linear model, the residual Jacobian is -X.
    jac = -X

    u = uncertainty_from_lsq(jac, resid, beta_hat,
                             names=["intercept", "slope"])

    # Closed-form OLS covariance: s^2 (X^T X)^-1
    dof = n - 2
    s2 = float(resid @ resid) / dof
    cov_closed = s2 * np.linalg.inv(X.T @ X)

    assert isinstance(u, ParameterUncertainty)
    assert u.dof == dof
    np.testing.assert_allclose(u.covariance, cov_closed, rtol=1e-8)
    np.testing.assert_allclose(u.std_errors, np.sqrt(np.diag(cov_closed)),
                               rtol=1e-8)
    # 95% CI must bracket the estimate symmetrically
    assert np.all(u.ci_lower < u.values)
    assert np.all(u.values < u.ci_upper)


def test_correlation_diagonal_is_unity():
    jac = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
    resid = np.array([0.1, -0.2, 0.05])
    u = uncertainty_from_lsq(jac, resid, np.array([1.0, 2.0]))
    assert np.allclose(np.diag(u.correlation), 1.0)
    assert u.correlation.shape == (2, 2)


def test_to_dataframe_columns():
    pd = pytest.importorskip("pandas")
    jac = np.eye(2)
    u = uncertainty_from_lsq(jac, np.array([0.1, 0.1]), np.array([1.0, 2.0]),
                             names=["a", "b"])
    df = u.to_dataframe()
    assert list(df["parameter"]) == ["a", "b"]
    assert "std_error" in df.columns
