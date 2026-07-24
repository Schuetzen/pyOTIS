"""
qual2e.py — QUAL2E 9-species water-quality reaction module.

Wraps the existing eotis_reactions.py functions behind the
ReactionModule interface. No numerical code is duplicated.

Species: algae, DO, CBOD, organic-N, NH3-N, NO2-N, NO3-N,
         organic-P, dissolved-P.
"""
from .base import ReactionModule
from ..eotis_reactions import (
    SPECIES,
    ReachParams,
    BackgroundConc,
    ReactionParams,
    compute_temperature_adjusted,
    compute_reactions_mc as _compute_reactions_mc,
    compute_reactions_sz as _compute_reactions_sz,
)


class QUAL2EReaction(ReactionModule):
    """QUAL2E 9-species reaction network.

    Includes algal growth/respiration, nitrogen cycling (organic-N →
    NH3-N → NO2-N → NO3-N), phosphorus cycling, CBOD removal,
    reaeration, and dissolved oxygen coupling. All rates are
    temperature-adjusted using θ^(T-20).
    """

    def __init__(self):
        self._reach = None
        self._rp = None
        self._adj = None

    @property
    def species(self):
        return list(SPECIES)

    def initialize(self, reach=None, rp=None, bg=None, **kwargs):
        """Set up QUAL2E reaction parameters.

        Parameters
        ----------
        reach : ReachParams — reach geometry and temperature
        rp : ReactionParams — reaction rate constants
        bg : BackgroundConc — background concentrations (not used here,
             used for initial conditions in the driver)
        """
        self._reach = reach if reach is not None else ReachParams()
        self._rp = rp if rp is not None else ReactionParams()
        self._adj = compute_temperature_adjusted(
            self._rp, self._reach.temperature)

    def compute_source_mc(self, conc_dict, dt_days):
        """Compute main-channel QUAL2E reaction rates."""
        return _compute_reactions_mc(
            conc_dict, self._rp, self._reach, self._adj)

    def compute_source_sz(self, conc_dict, dt_days):
        """Compute storage-zone QUAL2E reaction rates."""
        return _compute_reactions_sz(
            conc_dict, self._rp, self._reach, self._adj)
