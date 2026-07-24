Migrating from Fortran OTIS
===========================

PyOTIS is designed as a drop-in successor to the Fortran OTIS / OTIS-P
codes. **Existing decks keep working**: your ``control.inp`` and its
``params.inp``, ``q.inp``, ``data.inp``, and ``star.inp`` companions are
read exactly as before, and the legacy entry points still produce
bit-for-bit identical results. Migration is therefore optional and
incremental — adopt the new Python API where it helps, and leave the rest
untouched.

Concept mapping
---------------

The table below maps familiar Fortran OTIS concepts to their PyOTIS
equivalents.

============================= ================================================
Fortran OTIS                  PyOTIS
============================= ================================================
``control.inp``               Still read directly by
                              :func:`pyotis.simulate` (and
                              :func:`pyotis.run_otis`). No changes required.
``params.inp``                Still read as the parameter deck. Optionally
                              expressed as ``reaches`` in a dict/YAML config.
``q.inp``                     Still read as the flow / lateral-inflow deck.
``data.inp``                  Still read as observed data for calibration
                              (passed to :func:`pyotis.calibrate`).
``star.inp``                  Still read as the parameter start/bounds deck
                              for calibration.
(edit ``.inp`` files by hand) **New:** build the run from an in-memory
                              ``dict``, a
                              :class:`~pyotis.config_schema.RunConfig`, or a
                              YAML manifest — no files needed.
Run the ``otis`` executable   ``pyotis.simulate(config)`` returns a rich
                              :class:`~pyotis.results.SimulationResult`.
Run the ``otisp`` executable  ``pyotis.calibrate(control, data, star)``
                              returns estimates **and** parameter
                              uncertainty.
Parse fixed-width output      ``result.to_dataframe()`` /
                              ``result.breakthrough(loc)`` /
                              ``result.peak(loc)``.
============================= ================================================

Function mapping
----------------

============================= ================================================
Legacy call                   Recommended PyOTIS call
============================= ================================================
``run_otis`` (OTIS forward)   :func:`pyotis.simulate`
``run_otisp`` (OTIS-P)        :func:`pyotis.calibrate`
``run_eotis`` (E-OTIS)        :func:`pyotis.simulate` with
                              ``solver="ftcs", reactions="qual2e"``
============================= ================================================

Backward compatibility
----------------------

The legacy entry points are preserved and remain first-class:

* :func:`pyotis.run_otis`
* :func:`pyotis.run_otisp`
* :func:`pyotis.run_eotis`

All three are still callable with **unchanged behaviour** and produce the
same numbers as the original Fortran / MATLAB codes. The new
:func:`pyotis.simulate` and :func:`pyotis.calibrate` functions are
ergonomic front doors built on top of the very same verified core — they
change how you *describe* and *consume* a run, never the physics or the
numerics.
