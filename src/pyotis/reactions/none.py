"""
none.py — Conservative transport (no reactions).
"""
from .base import ReactionModule


class NoReaction(ReactionModule):
    """No reaction source terms. Used for conservative tracer transport."""

    @property
    def species(self):
        return []

    def initialize(self, **kwargs):
        pass

    def compute_source_mc(self, conc_dict, dt_days):
        return {}

    def compute_source_sz(self, conc_dict, dt_days):
        return {}
