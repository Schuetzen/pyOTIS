"""
api.py — High-level, file-optional public API for PyOTIS.

This module is the ergonomic front door most users should reach for. It
sits on top of the verified numerical core and the unified intake layer
(:mod:`pyotis.config_schema`) and returns rich result objects
(:mod:`pyotis.results`). Every path here ultimately runs the same
verified solver, so nothing it offers changes a number.

Functions
---------
simulate(config, ...)
    Run a forward simulation from a YAML/dict/RunConfig or a control file,
    returning a :class:`~pyotis.results.SimulationResult`.
calibrate(config, data_file, star_file, ...)
    Run OTIS-P-style calibration and attach parameter uncertainty.
"""
from __future__ import annotations

from typing import Optional, Union

from .config_schema import RunConfig, load_config, materialize
from .driver import run_simulation
from .results import SimulationResult


def simulate(
    config: Union[str, dict, RunConfig],
    solver: Optional[str] = None,
    reactions: Optional[str] = None,
    output_dir: Optional[str] = None,
    reaction_params: Optional[dict] = None,
    check_stability: bool = True,
) -> SimulationResult:
    """Run a PyOTIS forward simulation and return a tidy result.

    Parameters
    ----------
    config : str | dict | RunConfig
        A path to a ``control.inp`` deck, a path to a YAML/JSON manifest,
        a mapping, or a :class:`RunConfig`. Bare control-file paths are
        accepted directly for backward comfort.
    solver : str, optional
        Override the solver named in *config* ('cn', 'ftcs', 'upwind').
    reactions : str, optional
        Override the reaction module ('none', 'first_order', 'qual2e').
    output_dir : str, optional
        Where legacy output files are written.
    reaction_params : dict, optional
        Extra parameters for the reaction module (e.g. QUAL2E reach/rate
        objects).
    check_stability : bool, optional
        For explicit solvers, compute and attach a stability report to the
        result metadata (and warn if the requested step is unstable).

    Returns
    -------
    SimulationResult
    """
    # Accept a bare control-file path without a manifest.
    if isinstance(config, str) and config.lower().endswith(".inp"):
        cfg = RunConfig(control_file=config)
    else:
        cfg = load_config(config)

    if solver is not None:
        cfg.solver = solver
    if reactions is not None:
        cfg.reactions = reactions
    if output_dir is not None:
        cfg.output_dir = output_dir

    control_file = materialize(cfg, cfg.output_dir)
    out_dir = cfg.output_dir

    metadata = {"config": cfg}

    if check_stability and cfg.solver in ("ftcs", "upwind"):
        metadata["stability"] = _stability_for(cfg)

    raw = run_simulation(
        control_file,
        solver=cfg.solver,
        reactions=cfg.reactions,
        output_dir=out_dir,
        reaction_params=reaction_params,
    )
    return SimulationResult.from_legacy(
        raw, solver=cfg.solver, reactions=cfg.reactions or "auto",
        metadata=metadata,
    )


def _stability_for(cfg: RunConfig):
    """Best-effort stability report for spec-driven explicit runs."""
    from .stability import check_explicit_stability

    if not cfg.reaches:
        return None
    dx = [r.length / r.nseg for r in cfg.reaches]
    area = [r.area for r in cfg.reaches]
    disp = [r.disp for r in cfg.reaches]
    q = [cfg.qstart for _ in cfg.reaches]
    dt_s = cfg.tstep * 3600.0
    return check_explicit_stability(dx, dt_s, area, q, disp, warn=True)


def calibrate(
    control_file: str,
    data_file: str,
    star_file: str,
    solver: str = "cn",
    output_dir: Optional[str] = None,
    confidence: float = 0.95,
):
    """Calibrate transport parameters and attach uncertainty.

    Thin wrapper over :func:`pyotis.calibrate.run_calibration` that also
    returns a per-reach :class:`~pyotis.uncertainty.ParameterUncertainty`
    when the optimizer exposes a Jacobian.

    Returns
    -------
    dict
        The legacy calibration result dict, augmented with an
        ``"uncertainty"`` key (list, one entry per reach or ``None``).
    """
    from .calibrate import run_calibration

    return run_calibration(
        control_file, data_file, star_file, solver=solver,
        output_dir=output_dir, confidence=confidence,
    )
