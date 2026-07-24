"""
reactions — Pluggable reaction modules for PyOTIS.

Reaction modules are registered by name in ``REACTION_REGISTRY``. The
driver resolves a reaction name through :func:`get_reaction` and never
branches on the name itself, so a new reaction network is added by
writing one file and registering it here — the driver is not edited.

Registered modules:
    'none'        — NoReaction         : conservative transport (default)
    'first_order' — FirstOrderReaction : first-order decay and sorption
    'qual2e'      — QUAL2EReaction      : nine-species QUAL2E network
"""
from .base import ReactionModule
from .none import NoReaction
from .first_order import FirstOrderReaction
from .qual2e import QUAL2EReaction

# name -> ReactionModule subclass
REACTION_REGISTRY = {}


def register_reaction(name):
    """Class decorator that registers a reaction module under *name*."""
    def _wrap(cls):
        REACTION_REGISTRY[name] = cls
        return cls
    return _wrap


def get_reaction(name):
    """Return the reaction-module class registered under *name*."""
    try:
        return REACTION_REGISTRY[name]
    except KeyError:
        raise ValueError(
            f"Unknown reaction {name!r}. Registered reactions: "
            f"{sorted(REACTION_REGISTRY)}."
        )


REACTION_REGISTRY.update({
    'none': NoReaction,
    'first_order': FirstOrderReaction,
    'qual2e': QUAL2EReaction,
})

__all__ = [
    'ReactionModule',
    'NoReaction', 'FirstOrderReaction', 'QUAL2EReaction',
    'REACTION_REGISTRY', 'register_reaction', 'get_reaction',
]
