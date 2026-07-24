Quickstart
==========

This page walks through four common ways to drive PyOTIS. Every path runs
the same verified numerical core and returns a
:class:`~pyotis.results.SimulationResult` (or, for calibration, a result
dictionary), so you can mix and match input styles freely.

The :func:`pyotis.simulate` entry point accepts a legacy control deck, an
in-memory ``dict``, a :class:`~pyotis.config_schema.RunConfig`, or a path
to a YAML manifest. It returns a :class:`~pyotis.results.SimulationResult`
whose key methods are:

* ``.to_dataframe()`` — tidy :class:`pandas.DataFrame` of the results
* ``.plot()`` — quick breakthrough-curve plot
* ``.locations`` — the print locations that were recorded
* ``.breakthrough(loc)`` — the concentration time series at a location
* ``.peak(loc)`` — the peak concentration and its arrival time at a location


(a) Run a legacy ``control.inp`` deck
-------------------------------------

Existing OTIS decks work unchanged. Point :func:`pyotis.simulate` at a
``control.inp`` file and it reads the associated ``params.inp``, ``q.inp``,
and boundary files exactly as the Fortran model would.

.. code-block:: python

   import pyotis

   result = pyotis.simulate("examples/app1/control.inp")

   df = result.to_dataframe()
   print(result.peak(38.0))       # peak concentration + arrival time
   result.plot()


(b) File-free, spec-driven ``dict`` run
---------------------------------------

No ``.inp`` files required — pass a plain dictionary describing the run.
Here we also override the solver and reaction module explicitly.

.. code-block:: python

   import pyotis

   result = pyotis.simulate(
       {
           "qstart": 0.0125,
           "tstart": 8.25, "tfinal": 24.0,
           "tstep": 0.05, "pstep": 0.1,
           "reaches": [
               {"nseg": 38, "length": 38.0, "disp": 0.12,
                "area": 0.30, "area2": 0.05, "alpha": 0.0},
           ],
           "print_locations": [38.0],
           "boundary": [[8.25, 3.7], [8.4, 11.4], [11.4, 3.7]],
       },
       solver="cn",
       reactions="first_order",
       output_dir="runs/spec_demo",
   )

   for loc in result.locations:
       curve = result.breakthrough(loc)
       print(loc, curve.max())


(c) YAML manifest run
---------------------

For reproducible, version-controlled experiments, keep the run
description in a YAML manifest and hand its path to
:func:`pyotis.simulate`.

.. code-block:: yaml

   # transport.yml
   solver: cn
   reactions: first_order
   qstart: 0.0125
   tstart: 8.25
   tfinal: 24.0
   tstep: 0.05
   pstep: 0.1
   reaches:
     - nseg: 38
       length: 38.0
       disp: 0.12
       area: 0.30
       area2: 0.05
       alpha: 0.0
   print_locations: [38.0]
   boundary:
     - [8.25, 3.7]
     - [8.4, 11.4]
     - [11.4, 3.7]

.. code-block:: python

   import pyotis

   result = pyotis.simulate("transport.yml")
   result.to_dataframe().to_csv("breakthrough.csv", index=False)


(d) Calibration with uncertainty
--------------------------------

:func:`pyotis.calibrate` performs OTIS-P-style parameter estimation and,
when the optimizer exposes a Jacobian, attaches formal parameter
uncertainty. The returned ``dict`` contains an ``"uncertainty"`` list of
:class:`~pyotis.uncertainty.ParameterUncertainty` objects — one per
calibrated reach.

Each :class:`~pyotis.uncertainty.ParameterUncertainty` exposes
``.values``, ``.std_errors``, ``.ci_lower``, ``.ci_upper``,
``.correlation``, along with ``.to_dataframe()`` and ``.summary()``.

.. code-block:: python

   import pyotis

   out = pyotis.calibrate(
       "examples/app3/control.inp",   # deck with calibration flags
       "examples/app3/data.inp",      # observed concentrations
       "examples/app3/star.inp",      # parameter start / bounds
   )

   for unc in out["uncertainty"]:
       print(unc.summary())            # human-readable report
       print(unc.to_dataframe())       # estimate, std error, CI, CV%

       print("estimates:  ", unc.values)
       print("std errors: ", unc.std_errors)
       print("95% CI:     ", list(zip(unc.ci_lower, unc.ci_upper)))
       print("correlation:\n", unc.correlation)
