Solving
=======

After ``create_model``, the model is a Pyomo Generalized Disjunctive
Program. To solve it, apply a GDP transformation and pass the model to
a MILP solver::

    import pyomo.environ as pyo

    pyo.TransformationFactory("gdp.bigm").apply_to(mod_object.model)
    results = pyo.SolverFactory("highs").solve(mod_object.model, tee=True)

The available transformations and solver options are described in
:ref:`config_solve`.

Saving and Plotting Results
---------------------------
The :class:`ExpansionPlanningSolution<gtep.gtep_solution.ExpansionPlanningSolution>`
class saves and analyzes the results of a solved model. The end of
``gtep/driver.py`` shows the full sequence:

- ``create_results_directory`` makes a results folder;
- ``save_model_config_to_csv`` saves the model options used;
- ``save_results_in_json_files`` saves investments, generation, flows,
  load shed, curtailment, costs, and storage results as JSON files;
- ``create_plots`` makes pie charts and treemaps of the generation
  capacity mix from the saved files;
- ``create_stackgraph`` plots dispatch, load, and load shed over the
  representative periods;
- ``create_analysis`` computes summary metrics and can save them to CSV.

``gtep/driver_analysis.py`` repeats the plotting and analysis steps from
saved results without solving again.

.. automodule:: gtep.gtep_solution
    :members: ExpansionPlanningSolution