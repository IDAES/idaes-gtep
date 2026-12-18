.. _custom_system:

Setting Up a Custom System
==========================

This page describes how to build and run a system of your own:

1. the input files a new system needs, and which of their columns are
   essential,
2. adapting the example drivers to run it,
3. choosing the time structure and representative periods,
4. checking the inputs and results, and
5. what to do when something goes wrong.

It assumes you have installed GTEP (:doc:`installation`) and run the
bundled 5-bus case (:ref:`getting_started`). Every option mentioned
here is described in :ref:`configuration`.

.. raw:: html

   <style>
     /* Let long text in table cells wrap instead of running off the page */
     .wy-table-responsive table td, .wy-table-responsive table th { white-space: normal; }
     .wy-table-responsive { overflow: visible; }
   </style>

.. contents:: On this page
   :local:
   :depth: 2


Input files
-----------

GTEP reads a folder of CSV files in the RTS-GMLC format used by
Prescient and EGRET. This section describes each file and marks which
of its columns are essential. The bundled ``gtep/data/5bus`` folder is
a complete working example of every file; the easiest way to start a
new system is to copy it and replace its contents.

Currently, GTEP is built on loading capabilities of prescient and EGRET. 
This means that several columns are expected in data files and will be read by EGRET but not used in GTEP. 
These are still listed as required columns, but the data in them largely does not matter. 
Many of these are noted below (e.g., ``V Mag`` in ``bus.csv``)

.. _gs_folder_layout:

Step 1: Create the folder layout
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Put each case in its own folder, and put a copy of
``gtep/data/required_data_files.csv`` in the folder *above* it:

.. code-block:: text

   my_cases/
   ├── required_data_files.csv      <- copied from gtep/data/
   └── my_case/                     <- the folder you pass to load_prescient
       ├── bus.csv
       ├── branch.csv
       ├── gen.csv
       ├── storage.csv              (only needed with storage=True)
       ├── timeseries_pointers.csv
       ├── simulation_objects.csv
       ├── DAY_AHEAD_load.csv
       ├── DAY_AHEAD_renewables.csv
       ├── REAL_TIME_load.csv
       └── REAL_TIME_renewables.csv

``load_prescient`` checks the columns of ``gen.csv``, ``bus.csv``, and
``branch.csv`` against ``required_data_files.csv`` before it parses
anything, and it looks for that file in the parent of the case folder.
If it is missing you get
``FileNotFoundError: Required data-file specification not found``.
(For the bundled cases, the file is already in ``gtep/data``.)

The table below lists every file GTEP reads:

.. list-table::
   :header-rows: 1
   :widths: 28 14 58

   * - File
     - Needed?
     - Contents
   * - ``bus.csv``
     - Yes
     - Buses, their area, and how each area's load is split among them
   * - ``branch.csv``
     - Yes
     - Lines and transformers, existing and candidate
   * - ``gen.csv``
     - Yes
     - Generators, existing and candidate, with costs
   * - ``timeseries_pointers.csv``
     - Yes
     - Which time-series file and column feeds each load area and
       renewable unit
   * - ``simulation_objects.csv``
     - Yes
     - Start date and resolution of the time series
   * - ``REAL_TIME_load.csv``, ``REAL_TIME_renewables.csv``
     - Yes
     - The load and renewable profiles that GTEP uses
   * - ``DAY_AHEAD_load.csv``, ``DAY_AHEAD_renewables.csv``
     - Yes
     - Must be present for the parser (and their first year must match
       the start date), but GTEP uses the REAL_TIME values
   * - ``storage.csv``
     - With ``storage=True``
     - Batteries, existing and candidate
   * - ``reserves.csv``
     - No
     - Reserve products (read by the parser; a warning is logged if it
       is missing)
   * - ``DAY_AHEAD_hydro_min.csv``, ``DAY_AHEAD_hydro_budget.csv``
     - No
     - Hydro minimum output and energy budgets, used with
       ``hydro_advanced`` and ``hydro_budgeted`` (see :ref:`Data`)

.. important::

   **GTEP takes its load and renewable profiles from the REAL_TIME
   files.** Prescient fills GTEP's data from its "actuals" model, which
   is read from ``REAL_TIME_load.csv`` and ``REAL_TIME_renewables.csv``,
   sampled at the start of each hour. The DAY_AHEAD files must still
   exist and cover the same dates. If your data is hourly, the easiest
   approach is to make the REAL_TIME files identical copies of the
   DAY_AHEAD files.


.. _gs_naming:

Naming conventions
^^^^^^^^^^^^^^^^^^

A few rules apply across all files:

- **Candidates end in** ``-c``. A generator, branch, or storage unit
  whose ID ends in ``-c`` (for example ``10_PV-c``) is a candidate: it
  does not exist at the start and the model may choose to build it.
  Everything else exists at the start. Do not use ``-c`` anywhere else
  in an ID: some parts of the code check whether ``-c`` appears
  *anywhere* in the name, so ``gas-cc_1`` would be treated as a
  candidate.
- **Buses are referred to by** ``Bus ID`` in ``gen.csv``,
  ``branch.csv``, and ``storage.csv``. Inside the model and in the
  results, buses are named by ``Bus Name``.
- **Generators are classified by** ``Unit Type``. ``WIND``, ``PV``,
  ``RTPV``, ``HYDRO``, and ``ROR`` (treated as ``HYDRO``) are
  renewable: their output limit comes from a time series and they are
  built in continuous amounts (MW). Every other unit type (``CT``,
  ``CC``, ``STEAM``, ``NUC``, ...) is thermal: it has a fixed capacity,
  commitment decisions, and is built all-or-nothing.
- **Time series are hourly.** GTEP currently reads one value per
  one-hour commitment period.

How to read the column tables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Each file below has a table of its columns with one of these labels:

- **Required**: the column must exist and every row (or every row of
  the stated kind) must have a value.
- **Column required**: the parser reads the column, so the header must
  exist, but values may be blank where noted.
- **Recommended**: optional, but without it the built-in default
  usually makes the results meaningless.
- **Optional** or **Not used**: may be left out.

Units are those the model assumes. GTEP does not convert units.


Step 2: Buses (``bus.csv``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 16 66

   * - Column
     - Status
     - Meaning and notes
   * - ``Bus ID``
     - Required
     - Unique ID (usually an integer). Other files refer to buses by
       this ID.
   * - ``Bus Name``
     - Required
     - Unique name. The model and the results use this name.
   * - ``BaseKV``
     - Required
     - Base voltage in kV; must be greater than 0.
   * - ``Bus Type``
     - Required
     - ``PQ``, ``PV``, or ``Ref``. Exactly one bus should be ``Ref``.
   * - ``MW Load``
     - Required
     - **The share of the area's load** placed at this bus, as a
       weight. Each hour, the area total from the load time series is
       split among the area's buses in proportion to ``MW Load``. For
       example, two buses in one area with ``MW Load`` 60 and 40 get
       60% and 40% of the area's load. A bus with 0 gets no load.
   * - ``MVAR Load``
     - Required
     - Reactive load weight; used only by the AC flow models. Use 0
       otherwise.
   * - ``V Mag``
     - Required
     - Voltage magnitude in p.u. (1 is fine).
   * - ``V Angle``
     - Required
     - Voltage angle in degrees; must be 0 for the ``Ref`` bus.
   * - ``Area``
     - Required
     - The load area. Columns of the load time-series file are area
       names, not bus IDs. Areas also define regions for reserve
       requirements.
   * - ``Zone``
     - Required
     - Used only by the Texas-specific load scaling
       (``scale_texas_loads``). Any value otherwise.
   * - ``Bus Lat``, ``Bus Long``
     - Optional
     - Not used by the model.


Step 3: Branches (``branch.csv``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 16 66

   * - Column
     - Status
     - Meaning and notes
   * - ``UID``
     - Required
     - Unique branch ID. End it with ``-c`` for a candidate line.
   * - ``From Bus``, ``To Bus``
     - Required
     - ``Bus ID`` of each end.
   * - ``R``
     - Required
     - Resistance in p.u. on a 100 MVA base (AC flow models only).
   * - ``X``
     - Required
     - Reactance in p.u. on a 100 MVA base. Used by the DC flow model;
       must not be 0.
   * - ``B``
     - Required
     - Charging susceptance in p.u. (AC flow models only).
   * - ``Cont Rating``
     - Required
     - Flow limit in MW. This is the rating the model uses.
   * - ``LTE Rating``, ``STE Rating``
     - Required
     - Emergency ratings in MW. Not used by the model, but they must
       have values.
   * - ``Tr Ratio``
     - Column required
     - Transformer tap ratio; 0 for a line. The parser reads this
       column, so include it even if all values are 0.
   * - ``Static Line``
     - Optional
     - 0 or 1 (default 0). With ``transmission=True``, existing lines
       marked 1 are kept as they are; lines marked 0 can also be
       retired or extended by the model.
   * - ``lifetime_<year>``, ``capex_<year>``, ``fixed_ops_cost_<year>``, ``var_ops_cost_<year>``
     - With ``use_branch_cost``
     - Per-year costs, see :ref:`gs_costs`.

Branches matter to the model only when ``flow_model`` is not ``"CP"``
(copper plate). Candidate lines (``-c``) are ignored unless
``transmission=True``.


Step 4: Generators (``gen.csv``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``gen.csv`` lists every generator, existing and candidate. It is the
file with the most columns, and several of them are read by the parser
even though the model does not use them. Starting from the 5-bus
``gen.csv`` header is the easiest way to get all of them. A minimal
header with every column the parser and the model need is:

.. code-block:: text

   GEN UID,Bus ID,Unit Type,Fuel,MW Inj,MVAR Inj,PMax MW,PMin MW,QMax MVAR,QMin MVAR,
   Ramp Rate MW/Min,Min Up Time Hr,Min Down Time Hr,Start Time Cold Hr,Start Time Warm Hr,
   Start Time Hot Hr,Start Heat Cold MBTU,Start Heat Warm MBTU,Start Heat Hot MBTU,
   Non Fuel Start Cost $,Fuel Price $/MMBTU,HR_avg_0

(one line in the file), followed by the cost columns of
:ref:`gs_costs` if you use them.

**Identity and size**

.. list-table::
   :header-rows: 1
   :widths: 22 16 62

   * - Column
     - Status
     - Meaning and notes
   * - ``GEN UID``
     - Required
     - Unique generator ID. End it with ``-c`` for a candidate.
   * - ``Bus ID``
     - Required
     - ``Bus ID`` from ``bus.csv``.
   * - ``Unit Type``
     - Required
     - Decides renewable versus thermal (see
       :ref:`gs_naming`).
   * - ``Fuel``
     - Required
     - Fuel label (for example ``NG``, ``Coal``, ``Wind``, ``Solar``).
       Informational, but must not be blank. Rows with
       ``Fuel = Storage`` are skipped by the parser.
   * - ``PMax MW``
     - Required
     - Capacity in MW, greater than 0. For a renewable unit this is the
       nameplate capacity that its time series is measured against.
   * - ``PMin MW``
     - Required
     - Minimum stable output in MW when a thermal unit is on. Use 0 for
       renewables.
   * - ``QMax MVAR``, ``QMin MVAR``
     - Required
     - Reactive limits; used only by the AC flow models.
   * - ``MW Inj``, ``MVAR Inj``
     - Column required
     - Initial injection. Not used by the model; use 0.

**Thermal operation** (values needed on thermal rows only; leave blank
for renewables)

.. list-table::
   :header-rows: 1
   :widths: 22 16 62

   * - Column
     - Status
     - Meaning and notes
   * - ``Ramp Rate MW/Min``
     - Required (thermal)
     - Ramp limit in MW per minute.
   * - ``Min Up Time Hr``, ``Min Down Time Hr``
     - Required (thermal)
     - Minimum up and down times in whole hours. A blank value on a
       thermal row fails with
       ``ValueError: cannot convert float NaN to integer``.
   * - ``Non Fuel Start Cost $``
     - Required (thermal)
     - Cost per start-up, in $.
   * - ``Fuel Price $/MMBTU``
     - Required (thermal)
     - Fuel price. Used with ``HR_avg_0`` when ``use_gen_cost=False``.
   * - ``HR_avg_0``
     - Recommended (thermal)
     - Average heat rate in **MMBTU/MWh** (for example 7.5). When
       ``use_gen_cost=False``, the fuel cost is
       ``Fuel Price $/MMBTU`` × ``HR_avg_0``, and a blank heat rate
       means a fuel cost of 0. Note that RTS-GMLC data gives heat
       rates in BTU/kWh (for example 7500); divide those by 1000.
   * - ``Start Time Hot Hr``, ``Start Time Warm Hr``, ``Start Time Cold Hr``,
       ``Start Heat Hot MBTU``, ``Start Heat Warm MBTU``, ``Start Heat Cold MBTU``
     - Column required
     - Read by the parser for thermal units; may be blank. Not used in
       GTEP's costs.
   * - ``Output_pct_<N>``, ``HR_incr_<N>``
     - Optional
     - Fuel-curve points. Not used by GTEP. If you include
       ``Output_pct_0``, the parser also builds a fuel curve from
       ``HR_avg_0`` and ``HR_incr_<N>`` (in BTU/kWh), so leave these
       columns out unless that data is consistent.
   * - ``V Setpoint p.u.``
     - Not used
     - May be left out.

**Costs per investment year**: ``fuel_cost_<year>``,
``lifetime_<year>``, ``capex_<year>``, ``fixed_ops_cost_<year>``,
``var_ops_cost_<year>``. Needed with ``use_gen_cost=True``; see
:ref:`gs_costs`.


Step 5: Time series
^^^^^^^^^^^^^^^^^^^

All four time-series files have the same layout: the columns ``Year``,
``Month``, ``Day``, and ``Period`` (the hour of the day, counting from
1 to 24), followed by one column per object:

- ``*_load.csv``: one column per **Area** (the ``Area`` values from
  ``bus.csv``), with the total load of the area in MW.
- ``*_renewables.csv``: one column per renewable ``GEN UID``,
  **including candidates**, with the available output in MW of a unit
  built at its full ``PMax MW``. The model divides by ``PMax MW`` to
  get a capacity factor, so for a candidate built at 30 of 60 MW,
  output is limited to half the series.

.. code-block:: text

   *_load.csv                         *_renewables.csv
   Year,Month,Day,Period,1,2          Year,Month,Day,Period,4_WIND,10_PV,4_WIND-c,10_PV-c
   2020,1,1,1,58.3,41.2               2020,1,1,1,31.0,0.0,31.0,0.0
   2020,1,1,2,55.8,39.9               2020,1,1,2,29.4,0.0,29.4,0.0
   ...                                ...

The data should cover a full year from the start date. By default
``load_prescient`` loads 365 days (the ``num_days`` Prescient option);
with less data, see :ref:`gs_short_data`. GTEP assumes one value per
hour and logs a warning if ``Period_Resolution`` in
``simulation_objects.csv`` is not 3600 seconds.


Step 6: Connect the time series (``timeseries_pointers.csv``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This file tells the parser which column of which file belongs to each
object. A load area or renewable unit without a row here gets no time
series.

For one load area and one wind unit, the file looks like this:

.. code-block:: text

   Simulation,Category,Object,Parameter,Data File
   DAY_AHEAD,Area,1,MW Load,DAY_AHEAD_load.csv
   DAY_AHEAD,Generator,4_WIND,PMax MW,DAY_AHEAD_renewables.csv
   REAL_TIME,Area,1,MW Load,REAL_TIME_load.csv
   REAL_TIME,Generator,4_WIND,PMax MW,REAL_TIME_renewables.csv

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Column
     - Meaning and notes
   * - ``Simulation``
     - ``DAY_AHEAD`` or ``REAL_TIME``. Add every row for both.
   * - ``Category``
     - ``Area`` for loads, ``Generator`` for renewables.
   * - ``Object``
     - The area name or ``GEN UID``. It must also be the column header
       in the data file.
   * - ``Parameter``
     - ``MW Load`` for areas; ``PMax MW`` for renewables. For hydro
       units, add a ``PMin MW`` row pointing at the same column to fix
       their output to the profile, as in the 5-bus case.
   * - ``Data File``
     - The file name, relative to the case folder.

.. warning::

   A renewable unit with no ``PMax MW`` row has **zero available
   output** in every hour, and GTEP does not warn you. Check that every
   renewable ``GEN UID`` in ``gen.csv``, candidates included, appears
   here for both ``DAY_AHEAD`` and ``REAL_TIME``.


Step 7: Set the dates and resolution (``simulation_objects.csv``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Copy this file from the 5-bus case and edit the dates. The rows GTEP
relies on are:

- ``Date_From``: the first timestamp of the data, in the ``DAY_AHEAD``
  column. It becomes the default start date, and its year must match
  the first ``Year`` in the DAY_AHEAD files.
- ``Period_Resolution``: seconds per period, 3600 for hourly data. GTEP
  logs a warning for any other value. The REAL_TIME column may be finer
  (the 5-bus case uses 300 s); GTEP then takes the value at the start of
  each hour.

The other rows (including ``Periods_per_Step``) are used by Prescient's
own simulations, not by GTEP, and can be left as they are.


Step 8 (optional): Storage (``storage.csv``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Storage is modeled only when the model option ``storage=True``. Without
the file, storage is skipped with a warning. ``gtep/data/5bus/storage.csv``
is a working example.

.. list-table::
   :header-rows: 1
   :widths: 28 16 56

   * - Column
     - Status
     - Meaning and notes
   * - ``name``
     - Required
     - Unique ID; end it with ``-c`` for a candidate.
   * - ``bus``
     - Required
     - ``Bus ID`` from ``bus.csv``.
   * - ``energy_capacity``
     - Required
     - MWh.
   * - ``initial_state_of_charge``
     - Required
     - MWh at the start of each representative period (with the default
       ``fix_init_storage=True``). Must be at least
       ``minimum_state_of_charge``, also for candidates, or the model
       is infeasible.
   * - ``minimum_state_of_charge``
     - Required
     - MWh.
   * - ``max_charge_rate``, ``min_charge_rate``, ``max_discharge_rate``, ``min_discharge_rate``
     - Required
     - MW. The minimums apply while charging or discharging.
   * - ``charge_efficiency``, ``discharge_efficiency``
     - Required
     - Fractions between 0 and 1.
   * - ``retention_rate_60min``
     - Required
     - Fraction of stored energy kept each hour.
   * - ``charge_cost``, ``discharge_cost``
     - Required
     - $/MWh.
   * - ``in_service``
     - Required
     - ``True`` for existing units, ``False`` for candidates.
   * - ``capital_multiplier``, ``extension_multiplier``
     - Required
     - Multipliers on the investment cost for building and for
       extending a unit's life (1 is a sensible default).
   * - ``investment_cost``
     - Required
     - $/MWh of energy capacity; used as capex when
       ``use_storage_cost=False``.
   * - ``generator``, ``storage_type``
     - Required by the spec
     - Not used by the model (``None`` and ``battery`` are fine).
   * - ``lifetime_<year>``, ``capex_<year>``, ``fixed_ops_cost_<year>``, ``var_ops_cost_<year>``
     - With ``use_storage_cost``
     - See :ref:`gs_costs`. Storage ``capex_<year>`` is in $/MWh.

Ramp and initial-rate columns (``ramp_up_input_60min``,
``initial_charge_rate``, ...) are allowed but not used by the model.


.. _gs_costs:

Step 9: Costs for each investment year
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Each investment stage is tied to a year from the ``years`` list of
``ExpansionPlanningData`` (stage 1 to the first year, and so on). With
``use_gen_cost``, ``use_branch_cost``, or ``use_storage_cost`` set to
``True``, ``DataProcessing`` reads costs from columns named
``<cost>_<year>`` in the matching file. The columns must exist for
**every year in** ``years``, even years beyond the number of stages,
and otherwise loading fails with ``Missing required cost data
columns``.

.. list-table::
   :header-rows: 1
   :widths: 24 30 46

   * - Column
     - Units
     - How the model uses it
   * - ``capex_<year>``
     - $/MW (generators, branches); $/MWh (storage)
     - Charged once, in the stage the asset is built, times its
       capacity.
   * - ``fixed_ops_cost_<year>``
     - $/MW per hour
     - Thermal units: per MW of capacity in each hour the unit is
       committed. Renewable units: per MW of ``PMax MW`` in every hour
       (currently also for candidates that are not built). Included
       only when ``include_commitment=True``.
   * - ``var_ops_cost_<year>``
     - $/MWh
     - Charged per MWh generated.
   * - ``fuel_cost_<year>``
     - $/MWh (generators only)
     - Fuel cost per MWh generated (that is, price × heat rate). Leave
       blank for units without fuel.
   * - ``lifetime_<year>``
     - (stages)
     - Must be present, but currently not used; see the note below.

Operating costs are computed for the representative periods and
multiplied by their weights. Investment costs are not annualized or
discounted, so choose capex values that are consistent with how many
years of operation one stage represents.

If a ``use_*_cost`` flag is ``False``, these defaults are used instead:
generator capex is 1 $/MW, branch capex is 10,000,000 $/MW, storage
capex is the ``investment_cost`` column, fixed and variable O&M are 0,
and generator fuel cost is ``Fuel Price $/MMBTU`` × ``HR_avg_0``. With
capex at 1 $/MW, candidate generators are almost free to build, so set
``use_gen_cost=True`` for any study with generator investment.

.. note::

   Asset lifetimes are currently set by GTEP, not read from the data:
   3 investment stages for every generator and branch (2 for existing
   coal units with ``Fuel = C``, 1 for candidate coal units), and 3 for
   storage. A thermal unit that reaches its lifetime must be retired or
   extended.


.. _gs_load_and_solve:

Running the new system
----------------------

Once the folder is complete, the quickest way to run it is to copy
``gtep/driver.py`` (or a TOML file for ``driver_from_config.py``) and
change these settings:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Setting
     - What to change
   * - ``data_path``
     - Point it at your case folder.
   * - ``years``, ``stages``
     - One year per investment stage. With a ``use_*_cost`` flag, the
       cost columns must exist for every year in ``years``.
   * - ``num_commit``, ``num_dispatch``, ``duration_representative_period``
     - Use ``num_commit = duration_representative_period`` and
       ``num_dispatch = 1``. The 5-bus examples use 6 commitment periods
       with 4 dispatch periods each, which logs a warning; see
       :ref:`gs_time_structure`.
   * - ``representative_dates``, ``representative_weights``
     - Dates inside your data, and weights for them. ``driver.py``
       passes ``apply_weights_to_full_year=False``; see
       :ref:`gs_time_structure`.
   * - ``use_gen_cost``, ``use_branch_cost``, ``use_storage_cost``
     - ``True`` if your files have the per-year cost columns
       (:ref:`gs_costs`).
   * - Model options
     - Keep ``scale_loads`` ``False``; turn on ``storage`` and
       ``transmission`` if you want those investments. All options are
       described in :ref:`config_model_options`.

Stripped of the result saving and plotting, the workflow is:

.. code-block:: python

   import pyomo.environ as pyo
   from gtep.gtep_data import ExpansionPlanningData
   from gtep.gtep_data_processing import DataProcessing
   from gtep.gtep_model import ExpansionPlanningModel

   data_path = "my_cases/my_case"

   # 1. Time structure and input data
   data_object = ExpansionPlanningData(
       years=[2025, 2030], stages=2,
       num_reps=2, duration_representative_period=24, num_commit=24, num_dispatch=1,
   )
   data_object.load_prescient(
       data_path,
       representative_dates=["2020-01-28 00:00", "2020-07-05 00:00"],
       representative_weights={"2020-01-28 00:00": 1, "2020-07-05 00:00": 1},
   )

   # 2. Cost data (required, even with all flags False)
   cost_data = DataProcessing()
   cost_data.load_cost_data(
       data_object=data_object,
       use_gen_cost=True, use_branch_cost=True, use_storage_cost=True,
       data_path=data_path,
   )

   # 3. Model
   mod_object = ExpansionPlanningModel(
       data=data_object, cost_data=cost_data,
       config={"scale_loads": False, "transmission": True, "storage": True},
   )
   mod_object.create_model()

   # 4. Transform and solve
   pyo.TransformationFactory("gdp.bigm").apply_to(mod_object.model)
   results = pyo.SolverFactory("highs").solve(mod_object.model, tee=True)

   # 5. Results
   print(results.solver.termination_condition)
   print("Total cost:", pyo.value(mod_object.model.total_cost_objective))

To save the results as JSON files and make plots, use
:class:`ExpansionPlanningSolution<gtep.gtep_solution.ExpansionPlanningSolution>`
as at the end of ``driver.py`` (see :doc:`solving`).

.. _gs_time_structure:


Choosing the time structure
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The time structure is set by the ``ExpansionPlanningData`` arguments
(all are described in :ref:`config_data`):

- ``stages`` investment stages, one per entry of ``years``;
- in each stage, ``num_reps`` representative periods of
  ``duration_representative_period`` hours;
- in each representative period, ``num_commit`` commitment periods;
- in each commitment period, ``num_dispatch`` dispatch periods.

.. important::

   Keep commitment periods one hour long and use one dispatch period
   per commitment period: ``num_commit =
   duration_representative_period`` and ``num_dispatch = 1``. GTEP
   reads one hourly value per commitment period, counting from the
   start of the representative period. With 6 commitment periods in a
   24-hour period, for example, the model would use hours 1 to 6 of
   the day as if each lasted 4 hours. Extra dispatch periods all see
   the same hourly value. ``load_prescient`` logs a warning
   (``GTEP currently requires one-hour commitment periods`` or
   ``... one-hour dispatch periods``) when either rule is broken.

Representative periods can have different lengths, for example a
24-hour day and a 168-hour week. Use ``period_structure_json_file``
for that: the JSON file gives the number of representative periods and
the duration and commitment periods of each one, and replaces
``num_reps``, ``num_commit``, ``num_dispatch`` and
``duration_representative_period`` (see :ref:`config_data`).

Representative periods start at the ``representative_dates`` you pass
to ``load_prescient``, written as ``"YYYY-MM-DD HH:MM"``. Each date must
be a timestamp in the data, appear only once, and leave enough data
after it for the whole period. If you do not pass dates, GTEP uses
January 28, April 23, July 5, and October 14 of the data's year (the
first ``num_reps`` of them), plus randomly chosen days when ``num_reps``
is larger than 4. Passing your own dates is recommended.

``representative_weights`` is a dictionary from each date to a weight
that says how much of the year that period stands for. Operating costs
are multiplied by the weights. By default
(``apply_weights_to_full_year=True``) the weights are **relative**:
GTEP rescales them, keeping their ratios, so that the periods together
cover one full year (``hours_per_year``, default 8760). For two 24-hour
days:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Weights passed
     - Weights used
   * - none
     - 182.5 and 182.5 (equal shares)
   * - ``1`` and ``2``
     - 121.67 and 243.33
   * - ``180`` and ``185``
     - 180 and 185 (they already cover 365 days)

A longer period covers more hours for the same weight: with a 24-hour
and a 48-hour period weighted 1 and 1, each gets 121.67, so the 48-hour
period covers two thirds of the year.

To give the number of times each period occurs per year yourself, pass
``apply_weights_to_full_year=False``. The weights are then used as
given and not checked. The bundled ``config_5bus.toml`` does this.

.. _gs_short_data:

Using less than a year of data
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The default representative dates run from January to October, so with
a shorter data set, pass your own dates. Also set ``num_days`` to the
number of days you have, so GTEP checks every period against the real
end of the data:

.. code-block:: python

   data_object.load_prescient(
       data_path,
       options_dict={"num_days": 30},
       representative_dates=["2020-01-05 00:00", "2020-01-20 00:00"],
   )

With no weights given, the two days each stand for half of the year.


Checking your inputs and results
--------------------------------

After ``load_prescient``, the parsed data is in ``data_object.md`` (an
EGRET ``ModelData``), and the data for each representative period is in
``data_object.representative_data``. Printing a few entries is the
quickest way to confirm that the files were read the way you meant:

.. code-block:: python

   elements = data_object.md.data["elements"]
   for gen, gen_data in elements["generator"].items():
       print(gen, gen_data["generator_type"], gen_data["in_service"], gen_data["p_max"])

   rep = data_object.representative_data[0].data["elements"]
   print(rep["load"]["<Bus Name>"]["p_load"]["values"][:24])          # MW, first period
   print(rep["generator"]["<renewable GEN UID>"]["p_max"]["values"][:24])

Check that:

- candidates have ``in_service`` equal to ``False``;
- every renewable unit has a time series (a ``dict`` with ``values``)
  for ``p_max``, not a single number;
- the loads are the size you expect after being split among buses.

After solving, check that:

- the termination condition is ``optimal``;
- load shed is zero or small (unserved load costs 30,000 $/MWh, so it
  dominates the objective if present);
- the objective is not 0. A zero objective usually means missing heat
  rates or fuel costs.

To save every result to JSON files and make the standard plots, see
:doc:`solving` and the end of ``gtep/driver.py``.


Troubleshooting
---------------

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - Symptom
     - Cause and fix
   * - ``FileNotFoundError: Required data-file specification not found``
     - ``required_data_files.csv`` is not in the parent folder of the
       case folder. See :ref:`gs_folder_layout`.
   * - ``ValueError: gen.csv is missing required column(s)`` or
       ``has missing values in required column``
     - A column listed as required in ``required_data_files.csv`` is
       missing or has blanks. The message names the column and rows.
   * - ``KeyError: 'MW Inj'`` (or ``'Min Down Time Hr'``,
       ``'Start Heat Hot MBTU'``, ``'Tr Ratio'``, ...)
     - The EGRET parser needs this column even though the model does
       not use it. Add the column; see the gen.csv and branch.csv
       tables.
   * - ``ValueError: cannot convert float NaN to integer``
     - A thermal unit has a blank ``Min Up Time Hr`` or
       ``Min Down Time Hr``.
   * - ``KeyError: 'REAL_TIME'``
     - The REAL_TIME files, or their rows in
       ``timeseries_pointers.csv``, are missing.
   * - ``AssertionError: Start date year ... does not match``
     - ``Date_From`` in ``simulation_objects.csv`` and the first
       ``Year`` of the DAY_AHEAD files disagree.
   * - ``The following default representative dates are not in the loaded input data``
     - No dates were passed and the data does not include all of the
       default days (January 28, April 23, July 5, October 14). Pass
       ``representative_dates``; see :ref:`gs_short_data`.
   * - ``The following representative_dates are not valid timestamps``
     - Dates must be written as ``"YYYY-MM-DD HH:MM"`` and lie inside
       the loaded data.
   * - ``The following representative periods run past the end of the loaded input data``
     - A period starts too close to the end of the data for its
       duration. Choose an earlier date, or check ``num_days``.
   * - ``Each representative period must have a different start date``
     - A date appears twice in ``representative_dates``. Weights are
       keyed by date, so each period needs its own start.
   * - ``representative_weights must be positive``
     - With ``apply_weights_to_full_year=True``, every weight must be
       greater than 0.
   * - Warning: ``GTEP currently requires one-hour commitment periods``
       (or ``... dispatch periods``)
     - ``num_commit`` is not equal to the period duration in hours, or
       ``num_dispatch`` is not 1. See :ref:`gs_time_structure`.
   * - ``Missing required cost data columns in gen.csv``
     - A ``use_*_cost`` flag is ``True`` but a ``<cost>_<year>`` column
       is missing for one of the ``years``. See :ref:`gs_costs`.
   * - Solver reports infeasible (with storage)
     - Check that ``initial_state_of_charge`` is at least
       ``minimum_state_of_charge`` for every storage unit.
   * - Objective is enormous; most cost is load shedding
     - ``scale_loads`` is ``True`` (the TOML driver's default), or the
       system has too little capacity or transmission. Set
       ``scale_loads`` to ``False`` first.
   * - Objective is 0 or implausibly small
     - Missing ``HR_avg_0`` (with ``use_gen_cost=False``) or
       ``fuel_cost_<year>`` values, or ``apply_weights_to_full_year=False``
       with small weights.
   * - A renewable unit never produces
     - Its ``PMax MW`` row is missing from ``timeseries_pointers.csv``,
       or its column is missing from the REAL_TIME renewables file.
   * - ``AttributeError: ... has no attribute 'genShutdown'``
     - ``include_redispatch`` was set to ``False``; this option must
       currently stay ``True``.