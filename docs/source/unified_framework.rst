The Unified Framework
=====================

PyOTIS collapses three historically separate codes — OTIS, OTIS-P, and
E-OTIS — into a single framework built from four orthogonal layers. Any
model is just a particular choice of components plugged into that
framework, which is why one verified core can reproduce all three.

The four layers
---------------

**1. Intake.** The intake layer (:mod:`pyotis.config_schema`) normalizes
every input style — legacy ``.inp`` decks, in-memory dictionaries,
:class:`~pyotis.config_schema.RunConfig` objects, and YAML manifests —
into a single validated configuration. Downstream layers never see the
difference between a Fortran deck and a Python dict.

**2. Transport solvers.** The solver layer advances the advection–
dispersion–storage equations in space and time. Each solver is a
self-contained numerical scheme registered under a short name.

**3. Reaction modules.** The reaction layer adds source/sink chemistry on
top of conservative transport. Each module is registered under a short
name and can be composed with any solver.

**4. Driver.** The driver (:mod:`pyotis.driver`) owns the time loop. It
selects a solver and a reaction module from their registries, wires them
together, steps the simulation forward, and hands results to the output
layer. The driver is where calibration and post-processing hook in.

The solver registry
--------------------

Solvers are looked up by name from a registry, so adding a scheme is a
matter of registration — no changes to the driver.

============ =============================================================
Name         Scheme
============ =============================================================
``cn``       Crank–Nicolson (implicit, second-order, unconditionally
             stable). The verified OTIS core.
``ftcs``     Forward-Time Centred-Space (explicit). Used by E-OTIS for
             non-linear reaction coupling.
``upwind``   First-order upwind (explicit). Robust for advection-dominated
             regimes.
============ =============================================================

The reaction registry
----------------------

Reaction modules are likewise looked up by name:

================ =========================================================
Name             Chemistry
================ =========================================================
``none``         Conservative transport — no reaction term.
``first_order``  Linear first-order decay / uptake.
``qual2e``       Full non-linear QUAL2E reaction network (nutrients,
                 dissolved oxygen, algae, and coupled cycles).
================ =========================================================

The three-state reaction matrix
-------------------------------

Coupling reactions to transport is handled in one of three ways,
depending on the chemistry. This is the key to preserving bit-for-bit
fidelity while still supporting rich non-linear kinetics:

1. **Off.** With the ``none`` module there is no reaction term; the solver
   advances conservative transport alone.

2. **Linear, folded into the operator.** First-order (linear) reactions
   are folded directly into the Crank–Nicolson operator. Because the decay
   term is linear, it becomes part of the same tridiagonal system OTIS
   already solves — reproducing the Fortran result **bit-for-bit**, with no
   operator splitting and no splitting error.

3. **Non-linear, via Strang splitting.** The non-linear QUAL2E network
   cannot be folded into a linear operator, so the driver uses
   second-order **Strang (symmetric operator) splitting**: a half
   reaction step, a full transport step, and a second half reaction step.
   This keeps the coupling second-order accurate in time while letting the
   reaction integrator handle the stiff, non-linear kinetics.

The three legacy models as configurations
------------------------------------------

Every legacy model is simply a point in the solver × reaction space:

=========== ==================================== ==========================
Model       Configuration                         Notes
=========== ==================================== ==========================
**OTIS**    ``cn`` + ``none`` / ``first_order``   Verified transport core;
                                                  linear reactions folded
                                                  into the CN operator.
**OTIS-P**  ``cn`` + calibration                   OTIS transport wrapped in
                                                  parameter estimation and
                                                  uncertainty analysis.
**E-OTIS**  ``ftcs`` + ``qual2e``                  Explicit transport with
                                                  the non-linear QUAL2E
                                                  network via Strang
                                                  splitting.
=========== ==================================== ==========================

Because all three share the same intake, driver, and output layers,
switching models is a configuration change — ``solver=`` and
``reactions=`` on :func:`pyotis.simulate` — not a change of code path.
