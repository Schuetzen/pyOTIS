"""Closed-form 1-D advection-dispersion reference solutions.

All solutions assume a constant discharge, constant cross-sectional area,
no transient-storage coupling (alpha = 0), no decay, and a semi-infinite
domain x >= 0.

Ogata--Banks (1961):  step inlet C(0, t) = C0 at t > 0 with C(x, 0) = 0.

    C(x, t) / C0 = 0.5 * [ erfc((x - u t) / (2 sqrt(D t))) +
                            exp(u x / D) * erfc((x + u t) / (2 sqrt(D t))) ]

The second term (the "back-correction") is numerically unstable because
erfc of a large positive argument underflows to 0 while exp(u x / D)
overflows.  We evaluate the product via erfcx, which is erfc(z) * exp(z^2),
eliminating the cancellation.
"""
from __future__ import annotations

import numpy as np
from scipy.special import erfc, erfcx


def ogata_banks(x, t, u: float, D: float, C0: float = 1.0):
    """Evaluate the Ogata--Banks (1961) step-inlet solution.

    Parameters
    ----------
    x : scalar or ndarray -- distance from inlet (m)
    t : scalar -- time (s) since the step
    u : scalar -- advection velocity (m/s)
    D : scalar -- longitudinal dispersion (m^2/s)
    C0 : scalar -- inlet step amplitude (concentration units)

    Returns
    -------
    C : same shape as x
    """
    x = np.asarray(x, dtype=float)
    t = np.asarray(t, dtype=float)
    # broadcast to a common shape
    x_b, t_b = np.broadcast_arrays(x, t)
    C = np.zeros(np.broadcast(x, t).shape, dtype=float)
    pos = t_b > 0
    if not np.any(pos):
        return C

    sqrtDt = np.sqrt(D * t_b[pos])
    a = (x_b[pos] - u * t_b[pos]) / (2.0 * sqrtDt)
    b = (x_b[pos] + u * t_b[pos]) / (2.0 * sqrtDt)

    term1 = erfc(a)
    # exp(u x / D) * erfc(b) without overflow:
    # exp(u x / D) * erfc(b) = erfcx(b) * exp(u x / D - b**2)
    expo = u * x_b[pos] / D - b ** 2
    term2 = erfcx(b) * np.exp(expo)
    C[pos] = 0.5 * C0 * (term1 + term2)
    return C


# ---------------------------------------------------------------------------
# Quick sanity check
# ---------------------------------------------------------------------------
if __name__ == '__main__':
    x = np.linspace(0, 1000, 201)
    C = ogata_banks(x, t=3600.0, u=0.1, D=2.0)
    print(f"max(C)  = {C.max():.6f}   (should approach 1)")
    print(f"C(x=0)  = {C[0]:.6f}     (should equal 1)")
    print(f"C(x=L)  = {C[-1]:.3e}    (should be ~0)")
