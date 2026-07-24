"""
base.py — Abstract transport solver interface.

All solvers must implement this interface so that the unified driver
(driver.py) and calibration module (calibrate.py) can swap solvers
without changing the simulation loop.
"""
from abc import ABC, abstractmethod


class TransportSolver(ABC):
    """Interface for a one-dimensional transport solver."""

    @abstractmethod
    def preprocess(self, imax, nsolute, grid, chem, sim, flow, pp=None):
        """Compute time-invariant coefficients before the dynamic loop.

        Parameters
        ----------
        imax : int — number of segments
        nsolute : int — number of solute species
        grid : GridData — per-segment geometry arrays
        chem : ChemData — decay/sorption arrays
        sim : SimParams — simulation settings
        flow : FlowData — flow data
        pp : PreprocessedData or None — reuse existing container

        Returns
        -------
        pp : PreprocessedData — preprocessed coefficients
        chem_type : str — 'Steady-State', 'Conservative', or 'Reactive'
        """
        raise NotImplementedError

    @abstractmethod
    def steady_state(self, imax, grid, chem, sim, pp, flow, usconc):
        """Compute steady-state initial concentrations.

        Returns
        -------
        conc : ndarray (imax, nsolute)
        conc2 : ndarray (imax, nsolute)
        sorb : ndarray (imax, nsolute)
        """
        raise NotImplementedError

    @abstractmethod
    def dynamic_step(self, imax, iprint, grid, sim, chem, pp, state, bc,
                     flow, time, tstep, qstep, chem_type, jbound, tstop,
                     stoptype, qstop, bcstop, echo_f=None):
        """Advance the solution by iprint time steps.

        Returns
        -------
        time, jbound, tstop, stoptype, qstop, bcstop
        """
        raise NotImplementedError

    @abstractmethod
    def save_n_level(self, imax, nsolute, pp, grid, flow):
        """Save current-time-level variables for the next step."""
        raise NotImplementedError

    def check_stability(self, grid, sim):
        """Check CFL / stability constraints. Override if needed."""
        pass
