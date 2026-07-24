"""
results.py — Structured result objects for PyOTIS simulations.

The legacy drivers (``run_otis``, ``run_eotis``, ``run_otisp``) return
plain dictionaries. :class:`SimulationResult` wraps that dictionary in a
small, dependency-light object that adds convenience accessors, a tidy
``pandas`` export, and a one-line plotting helper, without changing any
numerical value. It is a *view* over the legacy dict — ``result.raw`` is
the original object — so nothing downstream is forced to adopt it.

Design note (PLAN.md §2.7 spirit): this layer knows nothing about how the
numbers were produced. It only reshapes an already-computed result.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import numpy as np


@dataclass
class SimulationResult:
    """A tidy view over a PyOTIS forward-simulation result dictionary.

    Parameters
    ----------
    times : ndarray
        Output times (hours) at each recorded step.
    conc : dict[float, ndarray]
        Main-channel breakthrough curve per print location (distance ->
        concentration time series).
    conc2 : dict[float, ndarray], optional
        Storage-zone breakthrough curve per print location.
    solver : str
        Name of the transport solver used ('cn', 'ftcs', 'upwind').
    reactions : str
        Name of the reaction module used ('none', 'first_order', 'qual2e').
    metadata : dict
        Free-form provenance (grid size, dt, stability report, ...).
    raw : dict
        The original result dictionary returned by the legacy driver.
    """

    times: np.ndarray
    conc: Dict[float, np.ndarray]
    conc2: Dict[float, np.ndarray] = field(default_factory=dict)
    solver: str = "cn"
    reactions: str = "none"
    metadata: Dict[str, Any] = field(default_factory=dict)
    raw: Optional[dict] = None

    # ------------------------------------------------------------------ views
    @property
    def locations(self) -> List[float]:
        """Sorted list of print-location distances."""
        return sorted(self.conc.keys())

    def breakthrough(self, location: float) -> np.ndarray:
        """Main-channel concentration time series at *location*.

        Chooses the nearest recorded print location if an exact match is
        not present, so callers need not remember the interpolated distance.
        """
        if location in self.conc:
            return np.asarray(self.conc[location])
        nearest = min(self.conc.keys(), key=lambda d: abs(d - location))
        return np.asarray(self.conc[nearest])

    def peak(self, location: float) -> Dict[str, float]:
        """Peak concentration and time-to-peak at *location*."""
        c = self.breakthrough(location)
        k = int(np.argmax(c))
        return {"peak_conc": float(c[k]), "time_to_peak": float(self.times[k])}

    # --------------------------------------------------------------- exports
    def to_dataframe(self):
        """Return a tidy ``pandas.DataFrame`` (long format).

        Columns: ``time``, ``location``, ``zone`` ('channel'|'storage'),
        ``concentration``. Requires pandas; imported lazily so the core
        package has no hard pandas dependency.
        """
        import pandas as pd

        rows = []
        for loc in self.locations:
            c = np.asarray(self.conc[loc])
            n = min(len(self.times), len(c))
            for t, val in zip(self.times[:n], c[:n]):
                rows.append((float(t), float(loc), "channel", float(val)))
            if loc in self.conc2:
                c2 = np.asarray(self.conc2[loc])
                n2 = min(len(self.times), len(c2))
                for t, val in zip(self.times[:n2], c2[:n2]):
                    rows.append((float(t), float(loc), "storage", float(val)))
        return pd.DataFrame(
            rows, columns=["time", "location", "zone", "concentration"]
        )

    def plot(self, ax=None, locations: Optional[List[float]] = None, **kwargs):
        """Plot main-channel breakthrough curves.

        Parameters
        ----------
        ax : matplotlib Axes, optional
            Axis to draw on; a new one is created if omitted.
        locations : list of float, optional
            Which print locations to draw; defaults to all.
        **kwargs
            Passed through to ``ax.plot``.
        """
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots(figsize=(7, 4))
        locs = locations if locations is not None else self.locations
        for loc in locs:
            c = np.asarray(self.conc[loc])
            n = min(len(self.times), len(c))
            ax.plot(self.times[:n], c[:n], label=f"x = {loc:g} m", **kwargs)
        ax.set_xlabel("Time (h)")
        ax.set_ylabel("Concentration")
        ax.legend(fontsize=8)
        return ax

    # ----------------------------------------------------------- constructors
    @classmethod
    def from_legacy(cls, result: dict, solver: str = "cn",
                    reactions: str = "none",
                    metadata: Optional[dict] = None) -> "SimulationResult":
        """Wrap a legacy ``run_otis`` / ``run_simulation`` result dict."""
        times = np.asarray(result.get("times", []))
        conc = {k: np.asarray(v) for k, v in result.get("conc", {}).items()}
        conc2 = {k: np.asarray(v) for k, v in result.get("conc2", {}).items()}
        return cls(times=times, conc=conc, conc2=conc2, solver=solver,
                   reactions=reactions, metadata=metadata or {}, raw=result)

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return (
            f"SimulationResult(solver={self.solver!r}, "
            f"reactions={self.reactions!r}, "
            f"n_times={len(self.times)}, "
            f"locations={self.locations})"
        )
