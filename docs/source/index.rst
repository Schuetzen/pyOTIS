PyOTIS documentation
====================

PyOTIS is a modular, component-based re-implementation of the USGS
OTIS / OTIS-P Fortran-77 solute-transport model and the MATLAB E-OTIS
reactive extension. It unifies three legacy models behind a single
four-layer framework — intake, transport solvers, reaction modules, and a
driver — exposed through an ergonomic, file-optional Python API. The same
verified numerical core powers legacy ``.inp`` decks, in-memory
dictionaries, and YAML manifests alike.

.. note::

   The transport core is verified **bit-for-bit** against the reference
   Fortran OTIS implementation: for the ``cn`` (Crank–Nicolson) solver with
   conservative or first-order reactions, PyOTIS reproduces the original
   solute concentrations to full numerical precision.

.. toctree::
   :maxdepth: 2
   :caption: Contents

   installation
   quickstart
   unified_framework
   api
   migration

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
