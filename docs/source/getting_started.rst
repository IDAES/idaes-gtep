.. _getting_started:

Getting Started
===============

IDAES-GTEP is an open-source Python package for generation and
transmission expansion planning (GTEP). Expansion planning models help
utilities, system operators, and researchers decide which generators,
transmission lines, and storage units to build, retire, or keep in
service over a planning horizon of one or more investment stages so that
future demand is met at the lowest total cost. GTEP models couple the 
investment decisions with a representation of system
operation, such as unit commitment, economic dispatch, and power flow,
over representative periods of each stage. They then minimize the sum of
investment, operating, and penalty costs (such as unserved load).
IDAES-GTEP is built on the `Pyomo <https://www.pyomo.org/>`_ modeling
language and uses Pyomo's generalized disjunctive programming (GDP)
capabilities: logical choices, such as whether a unit is installed,
operational, retired, or extended, or whether a generator is on or off,
are written as disjunctions, which Pyomo then transforms into a
mixed-integer program that standard solvers can handle.

This page explains what a GTEP run consists of and how to run the
bundled 5-bus case. To install GTEP and a solver, see
:doc:`installation`. Later pages give more detail on the classes
inside GTEP and on the model itself: :ref:`configuration` lists 
options, :ref:`Modeling` describes the formulation, :ref:`Data` the data
handling, and :doc:`solving` the solution and results tools. To build
and run a system of your own, see :ref:`custom_system`.

.. raw:: html

   <style>
     /* Let long text in table cells wrap instead of running off the page */
     .wy-table-responsive table td, .wy-table-responsive table th { white-space: normal; }
     .wy-table-responsive { overflow: visible; }
   </style>

.. contents:: On this page
   :local:
   :depth: 1


How a GTEP run works
--------------------

Every GTEP run, whether from a Python script or from a TOML file, takes
the same five steps:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Step
     - What it does
   * - 1. Load the data
     - :class:`ExpansionPlanningData<gtep.gtep_data.ExpansionPlanningData>`
       sets the time structure (investment stages, representative
       periods, commitment and dispatch periods). Its
       ``load_prescient`` method reads a folder of CSV files in the
       RTS-GMLC format, using the Prescient and EGRET parsers.
   * - 2. Load the cost data
     - :class:`DataProcessing<gtep.gtep_data_processing.DataProcessing>`
       collects capital, operating, and fuel costs for each investment
       year, from the per-year cost columns of ``gen.csv``,
       ``branch.csv``, and ``storage.csv``, or from built-in defaults.
       This step is required: the model cannot be built without a
       ``DataProcessing`` object.
   * - 3. Build the model
     - :class:`ExpansionPlanningModel<gtep.gtep_model.ExpansionPlanningModel>`
       takes the data, the costs, and the model options, and
       ``create_model`` builds a Pyomo Generalized Disjunctive Program
       (GDP). Note that there are two modeling objects: the gtep `ExpansionPlanningModel` 
       and the Pyomo model object (contained inside the `ExpansionPlanningModel`)
   * - 4. Transform and solve
     - A Pyomo GDP transformation (usually ``gdp.bigm``) turns the
       disjunctions into a mixed-integer linear program, which any MILP
       solver (HiGHS, Gurobi, ...) can solve.
   * - 5. Inspect the results
     - Read values from the Pyomo model directly, or use
       :class:`ExpansionPlanningSolution<gtep.gtep_solution.ExpansionPlanningSolution>`
       to save JSON/CSV results and make plots.


Running the bundled 5-bus case
------------------------------

The repository includes a 5-bus test case in ``gtep/data/5bus`` and
two drivers that run it. Both build the model, solve it with HiGHS,
save the results, and make plots.

- ``gtep/driver.py`` is a plain Python script with every step and
  option written out. It is the best starting point for your own runs.
- ``gtep/driver_from_config.py`` reads all settings from a TOML file,
  such as ``gtep/examples/config_5bus.toml``. Every key it reads is
  listed in :ref:`config_toml`.

.. code-block:: bash

   cd gtep
   python driver.py
   python driver_from_config.py --config examples/config_5bus.toml

Run them from inside the ``gtep`` folder: the ``data_path`` in the TOML
file is relative to the folder you run from.

Both runs log this warning, which is expected for the 5-bus case:

.. code-block:: text

   Period_Resolution for REAL_TIME in simulation_objects.csv is 300 seconds,
   but GTEP currently assumes hourly (3600 second) data.

The 5-bus REAL_TIME files hold 5-minute values; GTEP reads the value at
the start of each hour.

.. tip::

   ``scale_loads`` multiplies every load by a factor of roughly 20
   (meant for one specific test case). It is ``False`` by default in
   ``ExpansionPlanningModel``, but the TOML driver uses ``true`` when
   the key is left out, and ``examples/config_5bus.toml`` sets it to
   ``true``. In your own TOML files, set ``scale_loads = false`` in
   ``[model]``. See :ref:`config_model_options`.


Next steps
----------

- :ref:`configuration`: every option for the data, costs, model,
  solver, and TOML driver.
- :ref:`Modeling`, :ref:`Data`, and :doc:`solving`: details of the
  classes inside GTEP and of the formulation.
- :ref:`custom_system`: the input files a new system needs, which of
  their columns are essential, and how to adapt the example drivers to
  run it.