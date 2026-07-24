"""
base.py — Abstract reaction module interface.

Reaction modules compute source/sink terms dC/dt for each species.
For explicit solvers (FTCS), these are added after the transport step.
For implicit solvers (CN), first-order reactions are embedded in the
tridiagonal coefficients during preprocessing and cannot use this
interface — they are handled internally by solver.py.
"""
from abc import ABC, abstractmethod


class ReactionModule(ABC):
    """Interface for reaction source terms."""

    @property
    @abstractmethod
    def species(self):
        """Return list of species names handled by this module."""
        raise NotImplementedError

    @abstractmethod
    def initialize(self, **kwargs):
        """Set up reaction parameters.

        Accepts keyword arguments specific to each reaction module.
        """
        raise NotImplementedError

    @abstractmethod
    def compute_source_mc(self, conc_dict, dt_days):
        """Compute main-channel reaction rates for interior nodes.

        Parameters
        ----------
        conc_dict : dict of {species_name: ndarray}
            Current concentrations at interior nodes.
        dt_days : float
            Time step in days (for rate constants in day⁻¹).

        Returns
        -------
        dCdt : dict of {species_name: ndarray}
            Reaction rates [concentration/day] at interior nodes.
        """
        raise NotImplementedError

    @abstractmethod
    def compute_source_sz(self, conc_dict, dt_days):
        """Compute storage-zone reaction rates for interior nodes.

        Same signature as compute_source_mc.
        """
        raise NotImplementedError
