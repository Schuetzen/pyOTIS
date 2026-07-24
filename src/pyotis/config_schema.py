"""
config_schema.py — Unified, file-optional run configuration for PyOTIS.

The three legacy models take three structurally different inputs: OTIS and
OTIS-P read ``.inp`` decks; E-OTIS takes bare Python parameters. This
module is the single *intake* layer (PLAN.md §2.7) that collapses every
entry style into one run description a driver can consume, and adds a
modern YAML / dict / dataclass front door so users never have to
hand-edit fixed-column Fortran decks.

Two intake paths, one guarantee of equivalence:

* **File-driven** — a manifest points at existing ``control.inp`` decks.
  The run is delegated unchanged to the verified readers, so results are
  bit-for-bit with the legacy path.
* **Spec-driven** — a compact dict/YAML (or :class:`ReachSpec` objects)
  describes reaches, flow and boundary directly. The intake *emits a
  canonical ``.inp`` deck* from that spec and runs it through the same
  readers. Because the numbers travel the identical downstream path, the
  spec-driven result is bit-for-bit with an equivalent hand-written deck —
  the file-free API cannot perturb the physics.

This mirrors OTIS's own input contract rather than inventing a parallel
one, which keeps a single source of numerical truth.
"""
from __future__ import annotations

import os
import tempfile
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Union

import numpy as np


# --------------------------------------------------------------------------
# Spec dataclasses
# --------------------------------------------------------------------------
@dataclass
class ReachSpec:
    """One reach of a uniform-grid transport problem.

    Attributes
    ----------
    nseg : int
        Number of equal segments in the reach.
    length : float
        Reach length (m).
    disp : float
        Dispersion coefficient (m² s⁻¹).
    area2 : float
        Storage-zone cross-sectional area (m²).
    alpha : float
        Storage exchange coefficient (s⁻¹).
    area : float
        Main-channel cross-sectional area (m²).
    qlatin, qlatout : float
        Lateral inflow / outflow (m³ s⁻¹ per unit).
    clatin : float
        Lateral-inflow concentration.
    lambda_mc, lambda_sz : float
        First-order decay in main channel / storage zone (s⁻¹).
    """

    nseg: int
    length: float
    disp: float
    area: float
    area2: float = 0.0
    alpha: float = 0.0
    qlatin: float = 0.0
    qlatout: float = 0.0
    clatin: float = 0.0
    lambda_mc: float = 0.0
    lambda_sz: float = 0.0


@dataclass
class RunConfig:
    """A single unified run description.

    Either ``control_file`` (file-driven) OR ``reaches`` (spec-driven) is
    provided. ``solver`` and ``reactions`` are names resolved downstream by
    the driver's registry — this layer never branches on them.
    """

    solver: str = "cn"
    reactions: Optional[str] = None
    output_dir: Optional[str] = None

    # File-driven path
    control_file: Optional[str] = None

    # Spec-driven path
    title: str = "PyOTIS run"
    reaches: List[ReachSpec] = field(default_factory=list)
    qstart: float = 0.0
    tstart: float = 0.0
    tfinal: float = 0.0
    tstep: float = 0.0
    pstep: float = 0.0
    xstart: float = 0.0
    dsbound: float = 0.0
    prtopt: int = 2
    print_locations: Sequence[float] = field(default_factory=list)
    # Upstream boundary: list of (time, concentration)
    boundary: Sequence[Sequence[float]] = field(default_factory=list)
    ibound: int = 3

    # ------------------------------------------------------------------
    @property
    def is_file_driven(self) -> bool:
        return self.control_file is not None

    @property
    def has_decay(self) -> bool:
        return any(
            (r.lambda_mc != 0.0 or r.lambda_sz != 0.0) for r in self.reaches
        )


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
def load_config(source: Union[str, dict, RunConfig]) -> RunConfig:
    """Build a :class:`RunConfig` from a path, mapping, or config object.

    Parameters
    ----------
    source : str | dict | RunConfig
        A path to a ``.yaml``/``.yml``/``.json`` manifest, a mapping with
        the same keys, or an already-built :class:`RunConfig`.
    """
    if isinstance(source, RunConfig):
        return source
    if isinstance(source, str):
        data = _load_mapping_file(source)
    elif isinstance(source, dict):
        data = dict(source)
    else:  # pragma: no cover
        raise TypeError(f"Unsupported config source: {type(source)!r}")

    reaches = [
        r if isinstance(r, ReachSpec) else ReachSpec(**r)
        for r in data.pop("reaches", [])
    ]
    return RunConfig(reaches=reaches, **data)


def _load_mapping_file(path: str) -> dict:
    ext = os.path.splitext(path)[1].lower()
    with open(path, "r") as f:
        text = f.read()
    if ext in (".yaml", ".yml"):
        import yaml

        return yaml.safe_load(text)
    if ext == ".json":
        import json

        return json.loads(text)
    raise ValueError(f"Unrecognized config extension {ext!r} (use .yaml/.json)")


# --------------------------------------------------------------------------
# Deck emission (spec-driven path)
# --------------------------------------------------------------------------
def write_deck(cfg: RunConfig, directory: str) -> str:
    """Emit canonical ``control.inp``/``params.inp``/``q.inp`` for a spec.

    Returns the path to the written ``control.inp``. The emitted deck uses
    the exact fixed-column-tolerant format the OTIS readers expect, so a
    subsequent :func:`~pyotis.driver.run_simulation` produces numbers
    identical to a hand-written equivalent deck.
    """
    if not cfg.reaches:
        raise ValueError("Spec-driven config requires at least one reach.")
    os.makedirs(directory, exist_ok=True)

    idecay = 1 if cfg.has_decay else 0
    nreach = len(cfg.reaches)

    # ---- params.inp ----
    plines = [f"{cfg.title} | TITLE"]
    plines.append(f" {cfg.prtopt}            |      PRTOPT")
    plines.append(f" {cfg.pstep:.6g}         |      PSTEP  [hour]")
    plines.append(f" {cfg.tstep:.6g}         |      TSTEP  [hour]")
    plines.append(f" {cfg.tstart:.6g}        |      TSTART [hour]")
    plines.append(f" {cfg.tfinal:.6g}        |      TFINAL [hour]")
    plines.append(f" {cfg.xstart:.6g}        |      XSTART [L]")
    plines.append(f" {cfg.dsbound:.6g}       |      DSBOUND")
    plines.append(f"  {nreach}           |      NREACH")
    plines.append("# NSEG RCHLEN DISP AREA2 ALPHA")
    for r in cfg.reaches:
        plines.append(
            f"{r.nseg:<4d} {r.length:<12.6g} {r.disp:<12.6g} "
            f"{r.area2:<12.6g} {r.alpha:<12.6g}"
        )
    plines.append("# NSOLUTE IDECAY ISORB")
    plines.append(f"1    {idecay}    0")
    if idecay == 1:
        plines.append("# LAMBDA LAMBDA2 (per reach)")
        for r in cfg.reaches:
            plines.append(f"{r.lambda_mc:.6g}    {r.lambda_sz:.6g}")
    # print info
    locs = list(cfg.print_locations)
    plines.append(f"{len(locs)}     0             NPRINT IOPT")
    for x in locs:
        plines.append(f"{x:.6g}")
    # boundary
    bnd = list(cfg.boundary)
    plines.append(f"{len(bnd)}    {cfg.ibound}            NBOUND IBOUND")
    for row in bnd:
        t, c = row[0], row[1]
        plines.append(f"{t:.6g}         {c:.6g}")
    params_path = os.path.join(directory, "params.inp")
    with open(params_path, "w") as f:
        f.write("\n".join(plines) + "\n")

    # ---- q.inp (steady) ----
    qlines = [f"{0.0:.6g}                 QSTEP [hour]",
              f"{cfg.qstart:.6g}               QSTART"]
    qlines.append("# QLATIN QLATOUT AREA CLATIN")
    for r in cfg.reaches:
        qlines.append(
            f"{r.qlatin:.6g}         {r.qlatout:.6g}         "
            f"{r.area:.6g}         {r.clatin:.6g}"
        )
    q_path = os.path.join(directory, "q.inp")
    with open(q_path, "w") as f:
        f.write("\n".join(qlines) + "\n")

    # ---- control.inp ----
    control_path = os.path.join(directory, "control.inp")
    with open(control_path, "w") as f:
        f.write("params.inp\nq.inp\nsolute.out\n")

    return control_path


def materialize(cfg: RunConfig, directory: Optional[str] = None) -> str:
    """Resolve a config to a runnable ``control.inp`` path.

    File-driven configs return their existing control file untouched;
    spec-driven configs emit a deck (into *directory*, or a temp dir).
    """
    if cfg.is_file_driven:
        return cfg.control_file
    if directory is None:
        directory = tempfile.mkdtemp(prefix="pyotis_run_")
    return write_deck(cfg, directory)
