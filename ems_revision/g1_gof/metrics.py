"""Goodness-of-fit metrics for tracer breakthrough-curve comparisons.

All metrics follow the conventions of Moriasi et al. (2015,
*Transactions of the ASABE* 58(6), 1763--1785) and Gupta et al. (2009,
*J. Hydrology* 377(1--2), 80--91).

sim, obs : 1-D numpy arrays of the *same length*, paired in time.
"""
from __future__ import annotations

import numpy as np


def _pair(sim, obs):
    sim = np.asarray(sim, dtype=float)
    obs = np.asarray(obs, dtype=float)
    if sim.shape != obs.shape:
        raise ValueError(f"sim/obs shape mismatch: {sim.shape} vs {obs.shape}")
    mask = np.isfinite(sim) & np.isfinite(obs)
    return sim[mask], obs[mask]


def rmse(sim, obs):
    sim, obs = _pair(sim, obs)
    return float(np.sqrt(np.mean((sim - obs) ** 2)))


def mae(sim, obs):
    sim, obs = _pair(sim, obs)
    return float(np.mean(np.abs(sim - obs)))


def pbias(sim, obs):
    """Percent bias (%). Moriasi et al. (2015)."""
    sim, obs = _pair(sim, obs)
    denom = np.sum(obs)
    if denom == 0:
        return float('nan')
    return float(100.0 * np.sum(sim - obs) / denom)


def nse(sim, obs):
    """Nash--Sutcliffe efficiency. 1=perfect, 0=mean-of-obs skill, <0 worse."""
    sim, obs = _pair(sim, obs)
    denom = np.sum((obs - np.mean(obs)) ** 2)
    if denom == 0:
        return float('nan')
    return float(1.0 - np.sum((sim - obs) ** 2) / denom)


def kge(sim, obs):
    """Kling--Gupta efficiency (Gupta et al., 2009). 1=perfect."""
    sim, obs = _pair(sim, obs)
    if len(sim) < 2:
        return float('nan')
    r = np.corrcoef(sim, obs)[0, 1]
    mu_s, mu_o = np.mean(sim), np.mean(obs)
    sd_s, sd_o = np.std(sim, ddof=0), np.std(obs, ddof=0)
    if mu_o == 0 or sd_o == 0:
        return float('nan')
    alpha = sd_s / sd_o
    beta = mu_s / mu_o
    return float(1.0 - np.sqrt((r - 1) ** 2 + (alpha - 1) ** 2 + (beta - 1) ** 2))


def r2(sim, obs):
    """Coefficient of determination (squared Pearson correlation)."""
    sim, obs = _pair(sim, obs)
    if len(sim) < 2:
        return float('nan')
    r = np.corrcoef(sim, obs)[0, 1]
    return float(r ** 2)


def peak_error_pct(sim, obs):
    """Percent error on peak concentration."""
    sim, obs = _pair(sim, obs)
    if len(obs) == 0 or np.max(obs) == 0:
        return float('nan')
    return float(100.0 * (np.max(sim) - np.max(obs)) / np.max(obs))


def peak_time_error(sim_t, sim, obs_t, obs):
    """Absolute error on time-of-peak (same units as sim_t/obs_t)."""
    sim_t = np.asarray(sim_t, dtype=float)
    sim = np.asarray(sim, dtype=float)
    obs_t = np.asarray(obs_t, dtype=float)
    obs = np.asarray(obs, dtype=float)
    if len(sim) == 0 or len(obs) == 0:
        return float('nan')
    return float(sim_t[np.argmax(sim)] - obs_t[np.argmax(obs)])


def all_metrics(sim_t, sim, obs_t, obs):
    """Interpolate simulation onto observation times, then compute metrics.

    Returns
    -------
    dict with keys: n_obs, nse, kge, r2, rmse, mae, pbias,
                    peak_err_pct, peak_time_err_hr,
                    obs_max, sim_max.
    """
    sim_t = np.asarray(sim_t, dtype=float)
    sim = np.asarray(sim, dtype=float)
    obs_t = np.asarray(obs_t, dtype=float)
    obs = np.asarray(obs, dtype=float)

    # Keep only obs whose times are within the simulation window
    in_window = (obs_t >= sim_t.min()) & (obs_t <= sim_t.max())
    obs_t_w = obs_t[in_window]
    obs_w = obs[in_window]

    if len(obs_t_w) < 2:
        return {k: float('nan') for k in
                ['n_obs', 'nse', 'kge', 'r2', 'rmse', 'mae', 'pbias',
                 'peak_err_pct', 'peak_time_err_hr', 'obs_max', 'sim_max']}

    sim_at_obs = np.interp(obs_t_w, sim_t, sim)

    return {
        'n_obs': int(len(obs_t_w)),
        'nse': nse(sim_at_obs, obs_w),
        'kge': kge(sim_at_obs, obs_w),
        'r2': r2(sim_at_obs, obs_w),
        'rmse': rmse(sim_at_obs, obs_w),
        'mae': mae(sim_at_obs, obs_w),
        'pbias': pbias(sim_at_obs, obs_w),
        'peak_err_pct': peak_error_pct(sim_at_obs, obs_w),
        'peak_time_err_hr': peak_time_error(sim_t, sim, obs_t_w, obs_w),
        'obs_max': float(np.max(obs_w)),
        'sim_max': float(np.max(sim_at_obs)),
    }
