.. _configuration:

Configuration Options
=====================

This page lists every setting that controls a GTEP run, grouped by the
step where it is set:

1. :ref:`config_data`: the time structure, set when creating
   ``ExpansionPlanningData`` and calling ``load_prescient``.
2. :ref:`config_costs`: where cost data comes from, set in
   ``DataProcessing.load_cost_data``.
3. :ref:`config_model_options`: which parts of the formulation are
   built, set in the ``config`` of ``ExpansionPlanningModel``.
4. :ref:`config_solve`: the GDP transformation and the solver.
5. :ref:`config_toml`: the keys of the TOML files read by
   ``driver_from_config.py``.
6. :ref:`config_fixed_values`: values that are set inside GTEP rather
   than read from the data, and how to change them.

For an introduction, see :ref:`getting_started` and
:ref:`custom_system`.

.. raw:: html

   <style>
     /* Let long text in table cells wrap instead of running off the page */
     .wy-table-responsive table td, .wy-table-responsive table th { white-space: normal; }
     .wy-table-responsive { overflow: visible; }
   </style>

.. contents:: On this page
   :local:
   :depth: 2


.. _config_data:

Time structure and data loading
-------------------------------

``ExpansionPlanningData(...)``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Argument
     - Default
     - Meaning
   * - ``years``
     - ``[2025, 2030, 2035]``
     - Year of each investment stage: stage 1 uses ``years[0]``, and
       so on. Must have at least ``stages`` entries. With a
       ``use_*_cost`` flag, cost columns are required for *every* year
       in the list.
   * - ``stages``
     - ``2``
     - Number of investment stages.
   * - ``num_reps``
     - ``4``
     - Representative periods per stage. Must equal the number of
       ``representative_dates`` if you pass them. Replaced by
       ``number_representative`` when a period-structure JSON file is
       given.
   * - ``duration_representative_period``
     - ``24``
     - Length of each representative period, in hours. It also sets
       how much data each period reads and how its weight is scaled.
   * - ``num_commit``
     - ``24``
     - Commitment periods per representative period. Keep this equal
       to ``duration_representative_period`` (one-hour commitment
       periods), because time-series data is read as one hourly value
       per commitment period. ``load_prescient`` logs a warning
       otherwise.
   * - ``num_dispatch``
     - ``1``
     - Dispatch periods per commitment period. Keep this at 1: all
       dispatch periods in a commitment period see the same data.
       ``load_prescient`` logs a warning otherwise.
   * - ``period_structure_json_file``
     - ``None``
     - Path to a JSON file with a full period structure: the number of
       representative periods, and the duration, commitment periods and
       dispatch periods of each one. When given, it replaces
       ``num_reps``, ``num_commit``, ``num_dispatch``, and
       ``duration_representative_period``, so representative periods
       can have different lengths. See :ref:`config_period_json`.
   * - ``save_period_structure_file``
     - ``False``
     - Write the period structure built from the scalar arguments to
       ``gtep/data/period_structure_from_gtep.json``, as a starting
       point for a custom JSON file.

GTEP checks that the commitment durations add up to each
representative period, and the dispatch durations to each commitment
period.

.. _config_period_json:

Representative periods of different lengths
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The period-structure JSON file has the same keys as the dictionary
returned by :func:`gtep.utils.generate_period_structure_dict`:
``number_representative``, and, keyed by representative period (and
then by commitment period), ``number_commitment``, ``number_dispatch``,
``duration_representative_period`` (hours), ``duration_commitment``
(hours), and ``duration_dispatch`` (minutes). The simplest way to write
one is to build it from that function. This example models one 24-hour
day and one 168-hour week, both with one-hour commitment periods:

.. code-block:: python

   import json
   from gtep.utils import generate_period_structure_dict

   day = generate_period_structure_dict(1, 24, 1, 24)     # 1 period, 24 commitment periods, 1 dispatch each, 24 h
   week = generate_period_structure_dict(1, 168, 1, 168)

   period_structure = {"number_representative": 2}
   for key in ["number_commitment", "number_dispatch", "duration_representative_period",
               "duration_commitment", "duration_dispatch"]:
       period_structure[key] = {1: day[key][1], 2: week[key][1]}

   with open("period_structure.json", "w") as f:
       json.dump(period_structure, f, indent=2)

   data_object = ExpansionPlanningData(
       years=[2025, 2030],
       stages=2,
       period_structure_json_file="period_structure.json",
   )
   data_object.load_prescient(
       data_path,
       representative_dates=["2020-01-28 00:00", "2020-07-05 00:00"],
   )

Representative period 1 starts at the first date and period 2 at the
second. With no weights given, both get a weight of 45.625, so the week
covers 168 / 192 of the year's hours (see ``representative_weights``
below).

``load_prescient(data_path, ...)``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Argument
     - Default
     - Meaning
   * - ``data_path``
     - required
     - The case folder. Its parent folder must contain
       ``required_data_files.csv``.
   * - ``representative_dates``
     - ``None``
     - List of start timestamps, ``"YYYY-MM-DD HH:MM"``, one per
       representative period, in period order. Each must be a timestamp
       in the loaded data, appear only once, and leave enough data after
       it for the whole period. If ``None``, GTEP uses January 28,
       April 23, July 5, and October 14 of the data's year (the first
       ``num_reps`` of them), plus random midnight timestamps (seed 42)
       beyond four. An error names any default date missing from the
       data.
   * - ``representative_weights``
     - ``None``
     - Dictionary ``{date: weight}`` with a key for every representative
       date. Operating costs are multiplied by these weights. How they
       are read depends on ``apply_weights_to_full_year``. If ``None``,
       every period starts with a weight of 1.
   * - ``apply_weights_to_full_year``
     - ``True``
     - If ``True``, the weights are relative. GTEP rescales them,
       keeping their ratios, so that the sum of weight × period duration
       equals ``hours_per_year``. Two 24-hour days with no weights get
       182.5 each; with weights 1 and 2, they get 121.67 and 243.33.
       All weights must then be positive. If ``False``, the weights are
       used as given (the number of times each period occurs per year)
       and are not checked.
   * - ``hours_per_year``
     - ``8760``
     - Hours the weights are scaled to cover when
       ``apply_weights_to_full_year`` is ``True``; ignored otherwise.
   * - ``start_date``
     - ``None``
     - First date to load. If ``None``, it is read from ``Date_From``
       (DAY_AHEAD column) in ``simulation_objects.csv``. Its year must
       match the first ``Year`` of the DAY_AHEAD files.
   * - ``options_dict``
     - ``None``
     - Options passed to Prescient's ``PrescientConfig``. GTEP sets
       ``num_days`` to 365 and ``ruc_horizon`` to 36 unless given.
       Set ``num_days`` when the data covers less than a year. Keep
       ``sced_frequency_minutes`` at its default of 60: it sets the
       data step that GTEP reads, and GTEP logs a warning for any
       other value.

``load_prescient`` also logs a warning when ``Period_Resolution`` in
``simulation_objects.csv`` is not 3600 seconds (the 5-bus case's
5-minute REAL_TIME data triggers it; GTEP then reads the value at the
start of each hour).


.. _config_costs:

Cost data
---------

``DataProcessing().load_cost_data(data_object, ...)`` must always be
called, and its result passed to ``ExpansionPlanningModel`` as
``cost_data``.

.. list-table::
   :header-rows: 1
   :widths: 24 12 64

   * - Argument
     - Default
     - Meaning
   * - ``data_object``
     - required
     - The loaded ``ExpansionPlanningData``. Its ``years`` decide which
       ``<cost>_<year>`` columns are read.
   * - ``use_gen_cost``
     - ``False``
     - Read ``fuel_cost_<year>``, ``lifetime_<year>``,
       ``capex_<year>``, ``fixed_ops_cost_<year>``, and
       ``var_ops_cost_<year>`` from ``gen.csv``. If ``False``: capex is
       1 $/MW, fixed and variable O&M are 0, and fuel cost is
       ``Fuel Price $/MMBTU`` × ``HR_avg_0``.
   * - ``use_branch_cost``
     - ``False``
     - Read ``lifetime_<year>``, ``capex_<year>``,
       ``fixed_ops_cost_<year>``, and ``var_ops_cost_<year>`` from
       ``branch.csv``. If ``False``: capex is 10,000,000 $/MW and O&M
       is 0.
   * - ``use_storage_cost``
     - ``False``
     - Read the same four columns from ``storage.csv``. If ``False``:
       capex is the ``investment_cost`` column and O&M is 0.
   * - ``data_path``
     - ``None``
     - The case folder; required when any flag is ``True``.

Units of the cost columns are listed in :ref:`gs_costs`.


.. _config_model_options:

Model options
-------------

Model options are set in a Pyomo ``ConfigBlock``. Set them when
creating the model, or on ``mod_object.config`` before calling
``create_model``:

.. code-block:: python

   mod_object = ExpansionPlanningModel(
       data=data_object,
       cost_data=cost_data,
       config={"flow_model": "DC", "transmission": True, "scale_loads": False},
   )

   # or, equivalently, before create_model():
   mod_object.config["storage"] = True

   mod_object.create_model()

Changing an option after ``create_model`` has no effect on the model
that was already built. Pass a misspelled option name and the
``ConfigBlock`` raises an error.

Summary
^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 28 16 56

   * - Option
     - Default
     - Short description
   * - ``include_investment``
     - ``True``
     - Allow building candidate (``-c``) generators and lines
   * - ``include_commitment``
     - ``True``
     - Model unit commitment (on/off, start-up, minimum up/down times)
   * - ``include_redispatch``
     - ``True``
     - Build dispatch periods; must currently stay ``True``
   * - ``include_cyclic_commitment``
     - ``False``
     - Wrap commitment constraints around each representative period
   * - ``include_cyclic_ramping``
     - ``False``
     - Wrap ramping constraints around each representative period
   * - ``flow_model``
     - ``"DC"``
     - Network model: ``"DC"``, ``"transport"``, ``"CP"``, ``"ACP"``, ``"ACR"``
   * - ``transmission``
     - ``False``
     - Allow building candidate lines and retiring/extending lines
   * - ``storage``
     - ``False``
     - Read ``storage.csv`` and model storage operation and investment
   * - ``fix_init_storage``
     - ``True``
     - Fix storage level at the start of each representative period
   * - ``hydro_advanced``
     - ``False``
     - Model ``HYDRO`` units separately from other renewables
   * - ``hydro_budgeted``
     - ``False``
     - Add hydro minimum output and energy budgets (needs
       ``hydro_advanced``)
   * - ``scale_loads``
     - ``False``
     - Multiply loads by a built-in growth factor (about 20 times)
   * - ``scale_texas_loads``
     - ``False``
     - Texas-case-specific load scaling

Investment
^^^^^^^^^^

``include_investment`` (default ``True``)
   When ``False``, candidate generators and candidate lines are fixed
   as not built. Existing assets can still be retired or extended. The
   investment-stage structure is built either way. Use it for a "no new
   build" reference case.

   .. note::

      Candidate storage units are currently *not* affected by this
      option and can still be built. For a run with no new storage,
      leave candidate rows out of ``storage.csv``.

``transmission`` (default ``False``)
   When ``True``, candidate lines (``-c`` in ``branch.csv``) can be
   built, and existing lines that are not marked ``Static Line = 1``
   get investment states (operational, retired, extended). When
   ``False``, candidate lines are dropped and existing lines are always
   in service.

``storage`` (default ``False``)
   When ``True``, ``storage.csv`` is read into the model: existing
   units operate, and candidates can be built. When ``False``, storage
   is ignored even if the file exists.

``fix_init_storage`` (default ``True``)
   When ``True``, the storage level at the first dispatch period of
   every representative period is fixed to
   ``initial_state_of_charge``. When ``False``, the model chooses the
   initial level. With ``True``, ``initial_state_of_charge`` must be at
   least ``minimum_state_of_charge``, or the model is infeasible.

Operations and time coupling
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``include_commitment`` (default ``True``)
   When ``True``, each thermal unit is on, off, starting up, or
   shutting down in each commitment period, with minimum output
   (``PMin MW``), start-up costs, minimum up and down times, and
   fixed O&M charged while committed. When ``False``, thermal units are
   always available between 0 and ``PMax MW``, and start-up costs and
   fixed O&M are left out. The model is much smaller and faster, but
   operating costs are lower.

``include_redispatch`` (default ``True``)
   Builds the dispatch periods inside each commitment period. Setting
   it to ``False`` currently fails during ``create_model``
   (``AttributeError: ... 'genShutdown'``), so leave it at ``True``.

``include_cyclic_commitment`` (default ``False``)
   When ``True``, the last commitment period of each representative
   period is treated as coming before the first, as if the period
   repeats. Start-up, shutdown, state-transition, and minimum up/down
   time constraints then wrap around. When ``False``, those constraints
   are left out for the first commitment period, so units can start or
   stop freely at the start of each period.

``include_cyclic_ramping`` (default ``False``)
   When ``True``, ramp limits also apply between the last dispatch
   period and the first one of each representative period. When
   ``False``, the first dispatch period has no ramp limit. (See
   Auer et al., *Connecting Representative Periods in Energy System
   Optimization Models using Markov Transition Matrices*,
   arXiv:2510.18555.)

Network
^^^^^^^

``flow_model`` (default ``"DC"``)

.. list-table::
   :header-rows: 1
   :widths: 14 56 30

   * - Value
     - Meaning
     - Problem class
   * - ``"DC"``
     - DC power flow: line flows follow bus angles and reactances
       (``X``), and are limited by ``Cont Rating``.
     - MILP after transformation
   * - ``"transport"``
     - Transport model: power is balanced at each bus, and line flows
       are limited by ``Cont Rating``, but flows do not depend on
       reactance.
     - MILP
   * - ``"CP"``
     - Copper plate: one system-wide power balance, no network limits.
       The only option that works with an empty ``branch.csv``.
     - MILP
   * - ``"ACP"``
     - AC power flow, polar form (voltage magnitudes and angles). Uses
       ``R``, ``B``, and reactive limits and loads.
     - Nonconvex MINLP; needs a suitable solver
   * - ``"ACR"``
     - AC power flow, rectangular form.
     - Nonconvex MINLP; needs a suitable solver

Hydro
^^^^^

``hydro_advanced`` (default ``False``)
   When ``True``, units with ``Unit Type = HYDRO`` are taken out of the
   renewable set and modeled in
   :mod:`gtep.model_library.hydropower_generation`. Candidate hydro
   units are not supported and are removed, with a warning.

``hydro_budgeted`` (default ``False``)
   Used only together with ``hydro_advanced=True``. Each hydro unit is
   dispatched between a minimum and a maximum, with an energy budget
   over each representative period, from
   ``DAY_AHEAD_hydro_min.csv`` and ``DAY_AHEAD_hydro_budget.csv``. See
   :ref:`Data` and :ref:`Modeling`.

Loads
^^^^^

``scale_loads`` (default ``False``)
   When ``True``, every load is multiplied by
   ``10 × (1 + (10 + stage) / (10 + number of stages))``, which is
   about 20. This was made for one test case. Leave it ``False`` for
   your own data unless that growth is really what you want: with
   ``True``, a system sized for its real loads will mostly shed load.
   Note that the TOML driver uses ``true`` when the key is left out
   (see :ref:`config_toml`).

``scale_texas_loads`` (default ``False``)
   Texas-case-specific scaling from a load forecast, by ``Zone``. Used
   only when ``scale_loads`` is ``False``. It needs the
   ``load_scaling`` data set up by
   ``ExpansionPlanningData.import_load_scaling``; not for general use.


.. _config_solve:

Transformation and solver
-------------------------

GTEP builds a Generalized Disjunctive Program. Before solving, apply a
Pyomo GDP transformation, then pass the model to a solver:

.. code-block:: python

   import pyomo.environ as pyo

   # Optional: tighten variable bounds inside disjuncts first
   pyo.TransformationFactory("gdp.bound_pretransformation").apply_to(mod_object.model)

   # Required: reformulate disjunctions
   pyo.TransformationFactory("gdp.bigm").apply_to(mod_object.model)

   opt = pyo.SolverFactory("highs")
   opt.options["time_limit"] = 3600      # solver-specific option names
   opt.options["mip_rel_gap"] = 0.01
   results = opt.solve(mod_object.model, tee=True)

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Choice
     - Notes
   * - ``gdp.bigm``
     - Big-M reformulation. The usual choice, used in all examples.
   * - ``gdp.bound_pretransformation``
     - Optional step before ``gdp.bigm``; can give tighter big-M
       values.
   * - ``gdp.hull``
     - Hull reformulation: a tighter relaxation but a larger model.
   * - Solver
     - Any Pyomo MILP solver for ``"DC"``, ``"transport"``, and
       ``"CP"``: ``"highs"`` (``pip install highspy``), ``"gurobi"``,
       ``"cplex"``, ``"xpress"``, ... Option names (time limit, MIP gap,
       threads) are those of the solver.

GTEP itself has no solver configuration options: the solver and its
options are chosen by the script that runs the model.


.. _config_toml:

TOML driver keys
----------------

``gtep/driver_from_config.py`` runs the whole workflow from a TOML
file:

.. code-block:: bash

   python driver_from_config.py --config examples/config_5bus.toml

The tables below list every key the driver reads, with the value used
when the key is left out. Some of these defaults differ from the class
defaults above. Keys not listed here are ignored without a warning.

``[logging]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``level``
     - ``"INFO"``
     - ``"DEBUG"``, ``"INFO"``, ``"WARNING"``, or ``"ERROR"``.

``[data]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``data_path``
     - required
     - Case folder, relative to the folder you run the driver from.
   * - ``stages``
     - ``2``
     - See :ref:`config_data`.
   * - ``num_reps``
     - ``2``
     -
   * - ``num_commit``
     - ``6``
     -
   * - ``num_dispatch``
     - ``4``
     - The driver defaults (6 one-hour commitment periods of 4
       dispatch periods each, in a 6-hour period) break the
       one-dispatch-period rule and log a warning; set these keys
       explicitly.
   * - ``duration_representative_period``
     - ``6``
     -
   * - ``representative_dates``
     - default dates
     - List of strings.
   * - ``representative_weights``
     - equal weights
     - A TOML table keyed by date, for example
       ``representative_weights = {"2020-01-28 00:00" = 1, "2020-07-05 00:00" = 2}``.
       A list does not work.
   * - ``apply_weights_to_full_year``
     - ``true``
     - See :ref:`config_data`. ``examples/config_5bus.toml`` sets it to
       ``false``.
   * - ``hours_per_year``
     - ``8760``
     -
   * - ``start_date``
     - from ``simulation_objects.csv``
     -

The driver does not pass ``years``, so the class default
``[2025, 2030, 2035]`` is always used, and ``period_structure_json_file``
cannot be set from TOML.

``[cost_data]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``use_gen_cost``
     - ``true``
     - See :ref:`config_costs`. Note the driver default is ``true``.
   * - ``use_branch_cost``
     - ``true``
     -
   * - ``use_storage_cost``
     - ``true``
     -

``[model]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``include_investment``
     - ``true``
     - See :ref:`config_model_options`.
   * - ``include_commitment``
     - ``true``
     -
   * - ``include_redispatch``
     - ``true``
     -
   * - ``flow_model``
     - ``"DC"``
     -
   * - ``scale_loads``
     - ``true``
     - Set ``false`` for your own data.
   * - ``scale_texas_loads``
     - ``false``
     -
   * - ``storage``
     - ``false``
     -
   * - ``transmission``
     - ``false``
     -
   * - ``hydro_advanced``
     - ``false``
     -

``include_cyclic_commitment``, ``include_cyclic_ramping``,
``fix_init_storage``, and ``hydro_budgeted`` are not read by the
driver; these options keep their class defaults when running from TOML.

``[transformations]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``bound_pretransformation``
     - ``false``
     - Apply ``gdp.bound_pretransformation`` first.
   * - ``gdp_transform``
     - ``"bigm"``
     - Name of the GDP transformation without the ``gdp.`` prefix
       (``"bigm"``, ``"hull"``, ...).

``[solver]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``solver_name``
     - ``"highs"``
     - Any name accepted by ``pyomo.environ.SolverFactory``.
   * - ``tee``
     - ``true``
     - Print the solver log.

Solver options such as a time limit or MIP gap cannot be set from TOML;
use a Python script for those.

``[results]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``dir_name``
     - ``"results"``
     - Base name of the results folder; the case folder name is
       appended (``results_5bus``).
   * - ``save_json``
     - ``true``
     - Save results as JSON files.
   * - ``value_threshold``
     - ``1e-3``
     - Values smaller than this are left out of the JSON files.

``[plots]``

.. list-table::
   :header-rows: 1
   :widths: 28 22 50

   * - Key
     - If omitted
     - Meaning
   * - ``enabled``
     - ``false``
     - Make generation-mix plots.
   * - ``case_json``
     - ``"combined"``
     - ``"combined"``, ``"dispatchables"``, or ``"renewables"``.
   * - ``plot_type``
     - ``"all"``
     - ``"piechart"``, ``"treemap"``, or ``"all"``.
   * - ``stackgraph``
     - ``false``
     - Make the dispatch stack graph for the representative days.
   * - ``analysis``
     - ``false``
     - Compute summary metrics and save ``analysis_metrics.csv``.


.. _config_fixed_values:

Values set inside GTEP
----------------------

Some parameters are not read from the input files but set by GTEP,
either in ``ExpansionPlanningData.load_default_data_settings`` or when
the model is built. They are listed here so that results can be
interpreted, and so that you know which ones you may want to change.

.. list-table::
   :header-rows: 1
   :widths: 34 22 44

   * - Quantity
     - Value
     - Where to change it
   * - Cost of unserved load
     - 30,000 $/MWh
     - ``m.loadShedCostperCurtailment`` (mutable)
   * - Cost of curtailed renewable output
     - 0 $/MWh
     - ``m.curtailmentCost`` (mutable)
   * - Generator lifetime
     - 3 stages; existing coal (``Fuel = C``) 2, candidate coal 1
     - ``lifetime`` in the generator data, before ``create_model``
   * - Branch and storage lifetime
     - 3 stages
     - Branch ``lifetime`` in the data; ``m.storageLifetime``
   * - Generator capital and extension multipliers
     - 1 and 0
     - ``capital_multiplier``, ``extension_multiplier`` in the
       generator data, before ``create_model``
   * - Cost of retiring a renewable unit, as a share of capex
     - 1.0 (thermal: 0.1)
     - ``m.retirementMultiplier`` (mutable)
   * - Maximum new capacity per region and stage
     - 1000 MW (thermal and renewable)
     - ``maxThermalInvestment``, ``maxRenewableInvestment`` on each
       investment-stage block
   * - Default ramp rate when ``Ramp Rate MW/Min`` is blank
     - 1 MW/min
     - ``Ramp Rate MW/Min`` in ``gen.csv``
   * - Spinning and quick-start reserve fractions, minimum reserve
       requirements
     - 0.1
     - Reserve requirement constraints are currently not active.

To change a value in the generator or branch data, edit
``data_object.md`` and ``data_object.representative_data`` after
``load_prescient`` and before ``create_model``. To change a mutable
parameter, set it after ``create_model`` and before solving:

.. code-block:: python

   mod_object.create_model()
   mod_object.model.loadShedCostperCurtailment = 10000  # $/MWh