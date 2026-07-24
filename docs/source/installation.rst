Installation
============

Requirements
------------

PyOTIS requires Python 3.9 or newer. The numerical core depends only on
NumPy and SciPy; optional features (plotting, YAML manifests, the
Streamlit UI, and sensitivity analysis) pull in additional packages.

From PyPI
---------

Install the latest release from PyPI:

.. code-block:: console

   $ pip install pyotis

To pull in every optional dependency — plotting (``matplotlib``), tabular
output (``pandas``), YAML manifests (``PyYAML``), the interactive UI
(``streamlit``), and sensitivity analysis (``SALib``) — install the
``all`` extra:

.. code-block:: console

   $ pip install "pyotis[all]"

From source
-----------

Clone the repository and install in editable mode:

.. code-block:: console

   $ git clone https://github.com/christinachoi05/pyotis-ems.git
   $ cd pyotis-ems
   $ pip install -e ".[all]"

Verifying the installation
--------------------------

The test suite includes the bit-for-bit regression checks against the
reference Fortran OTIS output. Run it with ``pytest``:

.. code-block:: console

   $ pytest

A clean run confirms that your installation reproduces the verified
reference concentrations.
