#################################################################################
# The Institute for the Design of Advanced Energy Systems Integrated Platform
# Framework (IDAES IP) was produced under the DOE Institute for the
# Design of Advanced Energy Systems (IDAES).
#
# Copyright (c) 2018-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory,
# National Technology & Engineering Solutions of Sandia, LLC, Carnegie Mellon
# University, West Virginia University Research Corporation, et al.
# All rights reserved.  Please see the files COPYRIGHT.md and LICENSE.md
# for full copyright and license information.
#################################################################################

# Generation and Transmission Expansion Planning
# IDAES project
# author: Kyle Skolfield, Thom R. Edwards
# date: 01/04/2024
# Model available at http://www.optimization-online.org/DB_FILE/2017/08/6162.pdf

import os
import csv
import json
import logging
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import plotly.graph_objects as go

from collections import namedtuple, defaultdict
from pathlib import Path

import pyomo.environ as pyo
import pyomo.gdp as gdp
from pyomo.environ import units as u
from pyomo.core.base.param import IndexedParam
from pyomo.core.base.expression import ScalarExpression, IndexedExpression

from gtep.gtep_model import ExpansionPlanningModel

logger = logging.getLogger(__name__)


class ExpansionPlanningSolution:
    """This class stores the solution to the ExpansionPlanningModel
    class for writing and visualization.

    """

    def __init__(self):
        self._get_generation_types()

    def _get_generation_types(self):
        """This method returns generation type labels and colors used
        in plots and stackgraphs.

        """

        GenerationType = namedtuple("GenerationType", ["label", "color"])
        tab20 = plt.get_cmap("tab20")

        def darken_color(hex_color, percent=0.2):
            hex_color = hex_color.lstrip("#")
            rgb = [int(hex_color[i : i + 2], 16) for i in (0, 2, 4)]
            darker_rgb = [max(0, int(c * (1 - percent))) for c in rgb]
            return "#" + "".join(f"{c:02x}" for c in darker_rgb)

        gas_cc = mcolors.to_hex(tab20(1))
        gas_ct = mcolors.to_hex(tab20(3))
        coal = mcolors.to_hex(tab20(5))
        nuclear = mcolors.to_hex(tab20(2))
        solar = mcolors.to_hex(tab20(9))
        rt_solar = mcolors.to_hex(tab20(8))
        wind = mcolors.to_hex(tab20(11))
        thermal = mcolors.to_hex(tab20(13))
        geothermal = mcolors.to_hex(tab20(12))
        steam = mcolors.to_hex(tab20(14))
        hydro = mcolors.to_hex(tab20(19))
        storage = mcolors.to_hex(tab20(15))
        biomass = mcolors.to_hex(tab20(16))
        other = mcolors.to_hex(tab20(0))
        other_renew = mcolors.to_hex(tab20(17))
        btm = mcolors.to_hex(tab20(18))
        imports = mcolors.to_hex(tab20(4))
        ic = mcolors.to_hex(tab20(6))
        fuel_cell = mcolors.to_hex(tab20(12))

        self.gen_types = {
            "CC": GenerationType("Gas CC", gas_cc),
            "CT": GenerationType("Gas CT", gas_ct),
            "COAL": GenerationType("Coal", coal),
            "NUC": GenerationType("Nuclear", nuclear),
            "PV": GenerationType("Solar", solar),
            "RTPV": GenerationType("RT Solar", rt_solar),
            "WIND": GenerationType("Wind", wind),
            "THERMAL": GenerationType("Thermal", thermal),
            "LFILL": GenerationType("Landfill Gas", thermal),
            "GEO": GenerationType("Geothermal", geothermal),
            "BIO": GenerationType("Biomass", biomass),
            "STEAM": GenerationType("Steam", steam),
            "OGS": GenerationType("Oil/Gas Steam", steam),
            "HYDRO": GenerationType("Hydro", hydro),
            "BATTERY": GenerationType("Storage", storage),
            "PS": GenerationType("Pumped Storage", storage),
            "OTHER": GenerationType("Other", other),
            "OTHER_RENEW": GenerationType("Other Renewables", other_renew),
            "IMPORTS": GenerationType("Imports", imports),
            "BEHIND_THE_METER": GenerationType("BTM", btm),
            "IC": GenerationType("Internal Combustion", ic),
            "FUEL_CELL": GenerationType("Fuel Cell", fuel_cell),
        }
        gen_types_candidate = {
            unit
            + "-c": GenerationType(
                gentype.label + " Candidate", darken_color(gentype.color)
            )
            for unit, gentype in self.gen_types.items()
        }
        for k, v in gen_types_candidate.items():
            self.gen_types[k] = v

    def load_from_model(self, gtep_model):
        """This method loads the results from the solved model
        and the metadata into the solution object.

        This method stores solver results, model dimensions, input
        data, and selected commitment/investment expression values
        from a solved ExpansionPlanningModel.

        """
        # Check that the input is a GTEP model object.
        if type(gtep_model) is not ExpansionPlanningModel:
            logger.warning(
                f"Solutions must be loaded from ExpansionPlanningModel objects, not %s"
                % type(gtep_model)
            )
            raise ValueError

        # Check that the model has solver results.
        if gtep_model.results is None:
            raise ValueError(
                "ExpansionPlanningSolution objects loaded from model must have a results component."
            )

        # Store solver results.
        self.results = gtep_model.results

        # Store model dimensions and formulation metadata.
        self.stages = gtep_model.stages
        self.formulation = gtep_model.formulation
        self.data = gtep_model.data
        self.num_reps = gtep_model.num_reps
        self.num_commit = gtep_model.num_commit
        self.num_dispatch = gtep_model.num_dispatch

        # Store selected expression values for validation/reporting.
        self.expressions = {
            expr.name: pyo.value(expr)
            for expr in gtep_model.model.component_data_objects(pyo.Expression)
            if ("Commitment" in expr.name) or ("Investment" in expr.name)
        }

    def _to_dict(self) -> dict:
        """This method converts solution results into a
        JSON-friendly dictionary.

        This method stores solver summary information, primal variable
        values, selected expression values, and nested result trees
        for downstream validation, reporting, or serialization.

        """

        # Store top-level solver results and expression values.
        results_dict = {
            "solution_loader": self.results.solution_loader,
            "termination_condition": self.results.termination_condition,
            "best_feasible_objective": self.results.best_feasible_objective,
            "best_objective_bound": self.results.best_objective_bound,
            "wallclock_time": self.results.wallclock_time,
            "expressions": self.expressions,
        }

        # Convert termination condition to a JSON-friendly dictionary.
        results_dict["termination_condition"] = {
            "value": self.results.termination_condition.value,
            "name": self.results.termination_condition.name,
        }

        # Store flat primal variable values.
        results_dict["solution_loader"] = {"primals": {}}
        for key, val in self.results.solution_loader.get_primals()._dict.items():
            tmp_key = key

            results_dict["solution_loader"]["primals"][tmp_key] = {
                "name": val[0].name,
                "value": val[0].value,
                "bounds": val[0].bounds,
            }

            # Add binary flag when applicable.
            if val[0].is_binary():
                results_dict["solution_loader"]["primals"][tmp_key]["is_binary"] = val[
                    0
                ].is_binary()

            # Add units when available.
            if val[0].get_units() is not None:
                results_dict["solution_loader"]["primals"][tmp_key]["units"] = (
                    val[0].get_units().name
                )
            else:
                results_dict["solution_loader"]["primals"][tmp_key]["units"] = val[
                    0
                ].get_units()

        # Initialize nested result trees.
        results_dict["primals_tree"] = {}
        results_dict["expressions_tree"] = {}
        for key, val in self.results.solution_loader.get_primals()._dict.items():
            # Split variable name to define nesting depth.
            split_name = val[0].name.split(".")

            tmp_dict = {
                "name": val[0].name,
                "value": val[0].value,
                "bounds": val[0].bounds,
            }

            # Add binary flag when applicable.
            if val[0].is_binary():
                tmp_dict["is_binary"] = val[0].is_binary()

            # Add units when available.
            if val[0].get_units() is not None:
                tmp_dict["units"] = val[0].get_units().name
            else:
                tmp_dict["units"] = val[0].get_units()

            # Add primal variable to nested dictionary.
            def nested_set(this_dict, key, val):
                if len(key) > 1:
                    if key[1] == "binary_indicator_var":
                        this_dict[key[0]] = val
                    else:
                        this_dict.setdefault(key[0], {})
                        nested_set(this_dict[key[0]], key[1:], val)
                else:
                    this_dict[key[0]] = val

            nested_set(results_dict["primals_tree"], split_name, tmp_dict)

        for key, val in self.expressions.items():
            # Split expression name to define nesting depth.
            split_name = key.split(".")

            tmp_dict = {"value": val}

            # Add expression to nested dictionary.
            def nested_set(this_dict, key, val):
                if len(key) > 1:
                    this_dict.setdefault(key[0], {})
                    nested_set(this_dict[key[0]], key[1:], val)
                else:
                    this_dict[key[0]] = val

            nested_set(results_dict["expressions_tree"], split_name, tmp_dict)

        # Store nested expression and primal trees on the solution
        # object.
        self.expressions_tree = results_dict["expressions_tree"]
        self.primals_tree = results_dict["primals_tree"]

        # Build final output dictionary.
        out_dict = {
            "data": self.data.representative_data[0].data,
            "results": results_dict,
        }

        return out_dict

    def read_json(self, filepath):
        # Read a json file
        json_filepath = Path(filepath)
        with open(json_filepath, "r") as fobj:
            json_read = json.loads(fobj.read())

        return json_read

    def to_nested_dict(self, dict_in):
        """Converts a flat dictionary with dot-separated keys into a
        nested dictionary: {time_key: {state: {gen_key: value}}}

        Ignores entries where the second part of the key is 'branch'.

        """

        ignore_this = "branch"
        out_dict = {}

        for key, val in dict_in.items():
            # split the name to figure out depth
            split_name = key.split(".")

            if ignore_this not in split_name[1]:
                # set toplevel defaults
                out_dict.setdefault(split_name[0], {})

                # split things by a predefined prefix
                out_dict[split_name[0]].setdefault(split_name[1], {})

                # specific_key = split_name[1].split(subsplit_key, 1)[1]
                specific_key = "".join(split_name[2:])
                out_dict[split_name[0]][split_name[1]][specific_key] = val

        return out_dict

    def create_results_directory(self, dir_name):
        """This method creates a directory to save model results.

        :param dir_name: Name or path of the directory where results
                         will be saved. Defaults to "results".
        :return: Directory name/path.

        """
        os.makedirs(dir_name, exist_ok=True)
        logger.info(f"\nCreating the directory '{dir_name}' to save the results. ")

        return dir_name

    def save_model_config_to_csv(self, gtep_model, dir_name):
        """Save model configuration settings to a CSV file.

        :param gtep_model: Expansion planning model object.
        :param dir_name: Directory where the CSV file is written.
        """
        config_csv_path = f"{dir_name}/model_config.csv"

        with open(config_csv_path, mode="w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["config_key", "config_value", "value_type"])

            for key, value in sorted(gtep_model.config.items()):
                writer.writerow([key, repr(value), type(value).__name__])

        logger.info(f">>>Saved model configuration to: {config_csv_path}")

    def save_results_in_json_files(self, gtep_model, dir_name, value_threshold=1e-3):
        """This method saves the model results to JSON files.

        Outputs include investments, load shed, costs, flows,
        generation, curtailment, loads, reserves, and storage
        charge/discharge. Creates the results directory if needed.

        Only variable values greater than or equal to the argument
        `value_threshold` are saved to avoid writing near-zero
        numerical values. The default threshold is 1e-3.

        :param gtep_model: Solved expansion planning model object.
        :param dir_name: Directory where JSON files are written.
        :param value_threshold: Minimum variable value to save in the
                                JSON outputs. Defaults to ``1e-3``.

        """

        folder_name = dir_name
        m = gtep_model.model

        valid_names = ["Inst", "Oper", "Disa", "Ext", "Ret"]
        renewable_investments = {}
        dispatchable_investments = {}
        storage_investments = {}
        load_shed = {}
        power_flow = {}
        generation = {}
        curtailment = {}
        reserves = {}
        charging = {}
        discharging = {}
        # Map each dispatch-level variable (by its name on its own
        # block) to the results dictionary it is saved in. Exact names
        # are used so that, e.g., renewableCurtailmentInvestment (a
        # cost in USD) is not saved as curtailment.
        # thermalReactiveGeneration (MVAr, AC flow models only) is
        # saved with generation.
        var_name_to_results = {
            "loadShed": load_shed,
            "spinningReserve": reserves,
            "quickstartReserve": reserves,
            "thermalGeneration": generation,
            "thermalReactiveGeneration": generation,
            "renewableGeneration": generation,
            "hydroGeneration": generation,
            "renewableCurtailment": curtailment,
            "storageCharged": charging,
            "storageDischarged": discharging,
        }

        for var in m.component_objects(pyo.Var, descend_into=True):
            results_dict = var_name_to_results.get(var.local_name)
            for index in var:
                # Save only values above value_threshold to avoid
                # writing near-zero numerical values. The threshold is
                # configurable with a default value of 1e-3.
                if var.local_name == "powerFlow":
                    if abs(pyo.value(var[index])) >= value_threshold:
                        power_flow[var.name + "." + str(index)] = pyo.value(var[index])
                elif results_dict is not None:
                    if pyo.value(var[index]) >= value_threshold:
                        results_dict[var.name + "." + str(index)] = pyo.value(
                            var[index]
                        )
                for name in valid_names:
                    if name in var.name:
                        if pyo.value(var[index]) >= value_threshold:
                            renewable_investments[var.name + "." + str(index)] = (
                                pyo.value(var[index])
                            )
        for var in m.component_objects(gdp.Disjunct, descend_into=True):
            for index in var:
                for name in valid_names:
                    if name in var.name and "stor" not in var.name:
                        if pyo.value(var[index].indicator_var) == True:
                            dispatchable_investments[var.name + "." + str(index)] = (
                                pyo.value(var[index].indicator_var)
                            )
                    # Storage status disjuncts (storOperational,
                    # storInstalled, ...) are saved separately since the
                    # generation-mix plots expect only gen.csv units in
                    # dispatchable_investments.
                    elif name in var.name and "stor" in var.name:
                        if pyo.value(var[index].indicator_var) == True:
                            storage_investments[var.name + "." + str(index)] = (
                                pyo.value(var[index].indicator_var)
                            )

        costs = {}
        for exp in m.component_objects(pyo.Expression, descend_into=True):
            if "Cost" in exp.name or "cost" in exp.name:
                for e in exp:
                    costs[exp[e].name] = pyo.value(exp[e])

        # Save objective value to costs dictionary
        for obj in m.component_objects(pyo.Objective, descend_into=True):
            # Scalar objective
            costs[obj.name] = pyo.value(obj)

        # Loads are currently read through Prescient, which maps them
        # to buses and stores them as indexed parameters. If a future
        # workflow loads non-Prescient scalar load parameters, this
        # logic may need to be updated.
        loads = {}
        for param in m.component_objects(pyo.Param, descend_into=True):
            if "commitment" in param.name and "loads" in param.name:
                if type(param) is IndexedParam:
                    for p in param:
                        loads[param[p].name] = pyo.value(param[p])

        rep_days = [pyo.value(m.representativeDate[p]) for p in m.representativePeriods]
        rep_days_weights = {
            pyo.value(m.representativeDate[p]): pyo.value(m.weights[p])
            for p in m.representativePeriods
        }

        # Save the date, weight, and durations of each representative
        # period, keyed by representative period number. These are
        # used in create_analysis() to compute weighted annual
        # energy. Durations are in hours.
        rep_period_info = {
            str(p): {
                "date": pyo.value(m.representativeDate[p]),
                "weight": pyo.value(m.weights[p]),
                "duration_hr": gtep_model.duration_representative_period[p],
                "commitment_duration_hr": {
                    str(c): gtep_model.duration_commitment[p][c]
                    for c in gtep_model.duration_commitment[p]
                },
                "dispatch_duration_hr": {
                    str(c): {
                        str(d): gtep_model.duration_dispatch[p][c][d] / 60
                        for d in gtep_model.duration_dispatch[p][c]
                    }
                    for c in gtep_model.duration_dispatch[p]
                },
            }
            for p in m.representativePeriods
        }

        # Count assets in model and save a json file with this
        # information. Here we turn any Pyomo Set (including RangeSet)
        # into a plain list. The assets saved are: buses, generators,
        # branches (lines), loads, and storage (the latter only if the
        # model was built with storage enabled. If not, storage will
        # be an empty list).
        names = [
            "load_buses",
            "buses",
            "generators",
            "thermalGenerators",
            "renewableGenerators",
            "lines",
        ]
        (
            load_buses,
            buses,
            generators,
            thermal_generators,
            renewable_generators,
            lines,
        ) = [list(getattr(m, n)) for n in names]
        storage = list(m.storage) if hasattr(m, "storage") else []

        # Save mapping for generator uid with type and pmax using
        # modeling data object `m.md`. This is used in create_plots()
        # to create the generation mix and stackgraph plots.
        gen_uid_to_type = {}
        gen_uid_to_pmax = {}

        for gen_id, gen_data in m.md.data["elements"]["generator"].items():
            # Get unit type
            gen_uid_to_type[gen_id] = str(gen_data.get("unit_type")).upper()

            # Get capacity based on generator type
            gen_type = gen_data.get("generator_type", "").lower()
            if gen_type == "thermal":
                # For thermal generators, use p_max
                p_max_value = gen_data.get("p_max")
                gen_uid_to_pmax[gen_id] = float(p_max_value)
            elif gen_type == "renewable":
                # For renewable generators, use nameplate
                nameplate_value = gen_data.get("nameplate")
                gen_uid_to_pmax[gen_id] = float(nameplate_value)
            else:
                gen_uid_to_pmax[gen_id] = 0.0
                logger.warning(
                    f"Generator {gen_id} (type: {gen_type}) has unexpected pmax"
                    " values. Setting to 0 for now. "
                )

        # Save years and stages and create the stage-to-year mapping
        # (stage 1 = year[0], stage 2 = year[1], etc.) and then save
        # the time mapping data in a dictionary.
        years = list(m.years) if hasattr(m, "years") else []
        stages = list(m.stages) if hasattr(m, "stages") else []
        stage_year_mapping = (
            {f"stage_{i+1}": years[i] for i in range(min(len(stages), len(years)))}
            if years and stages
            else {}
        )

        time_mapping_data = {
            "years": years,
            "stages": stages,
            "stage_year_mapping": stage_year_mapping,
        }

        # Extract years from time keys in system data and save it in a
        # new dictionary.
        system_data = m.md.data["system"]
        time_keys = system_data.get("time_keys", [])
        years = set()
        for time_key in time_keys:
            if "-" in time_key:  # Check if it's a date string
                year = time_key.split("-")[0]  # Get first part before first dash
                years.add(year)

        # Convert set to sorted list for JSON serialization
        years_list = sorted(years)
        years_data = {
            "years": years_list,
            "source": "time_keys from system data",
            "count": len(years_list),
        }

        # Output file names
        output_files = {
            "renewable_investments": renewable_investments,
            "dispatchable_investments": dispatchable_investments,
            "storage_investments": storage_investments,
            "load_shed": load_shed,
            "costs": costs,
            "flows": power_flow,
            "generation": generation,
            "curtailment": curtailment,
            "loads": loads,
            "reserves": reserves,
            "charging": charging,
            "discharging": discharging,
            "rep_days": rep_days,
            "rep_days_weights": rep_days_weights,
            "rep_period_info": rep_period_info,
            "list_load_buses": load_buses,
            "list_buses": buses,
            "list_generators": generators,
            "list_thermal_generators": thermal_generators,
            "list_renewable_generators": renewable_generators,
            "list_lines": lines,
            "list_storage": storage,  # an empty list if storage is set to False
            "gen_uid_to_type": gen_uid_to_type,
            "gen_uid_to_pmax": gen_uid_to_pmax,
            "time_mapping": time_mapping_data,
            "years_day_ahead": years_data,
        }

        if not os.path.exists(folder_name):
            os.makedirs(folder_name)

        for name, data in output_files.items():
            filename = f"{folder_name}/{name}.json"
            with open(filename, "w") as fil:
                json.dump(data, fil)

        logger.info(
            f"The following files have been created in the directory '{folder_name}':"
        )
        for name in output_files:
            logger.info(f" - {folder_name}/{name}.json")

    def create_plots(self, case_json, results_path, plot_type="all", savefig=True):
        """This method creates generation-mix plots from saved
        solution JSON files. These plots visualize the total amount
        of generation capacity available based on investment decisions.

        It reads investment results for renewable, dispatchable, or
        combined generation and maps generator/storage IDs to unit
        types using `gen.csv` and, when available, `storage.csv`. It
        creates interactive Plotly treemap and/or pie chart HTML.
        The figure(s) are returned and also saved to HTML
        file(s) in the results `plots` directory if `savefig=True`.

        :param case_json: Results group to plot. Options are
                          "renewables", "dispatchables", or
                          "combined".
        :param results_path: Directory containing saved JSON result
                             files.
        :param plot_type: Plot type to generate. Options are
                          "treemap", "piechart", or "all".
                          Defaults to "all".
        :param savefig:   Whether to write the figure(s) to file

        """

        # Read generators IDs mapped to Unit Type and
        # PMax. Reading from results files.
        gen_pmax_path = os.path.join(results_path, "gen_uid_to_pmax.json")
        gen_type_path = os.path.join(results_path, "gen_uid_to_type.json")
        self.gen_uid_to_type = self.read_json(gen_type_path)
        self.gen_uid_to_pmax = self.read_json(gen_pmax_path)

        if plot_type not in ["treemap", "piechart", "all"]:
            raise ValueError(
                f"Plot type '{plot_type}' is not supported. "
                "Please choose between 'treemap', 'piechart', or 'all."
            )

        if savefig:
            plots_dir = os.path.join(results_path, "plots")
            if not os.path.exists(plots_dir):
                os.makedirs(plots_dir)
                logger.info(
                    f"\nCreated the subdirectory '{plots_dir}' to save the plots."
                )

        def get_gen_arrays(gen_case_json, results_path, gen_types):
            """This function builds generation-mix dictionaries used
            by plotting functions.

            It reads generator and optional storage data, loads the
            selected investment JSON file, maps assets to generation
            types, and returns generation capacity by time period and
            unit type.

            :param gen_case_json: Results group to process, either
                                  "renewables" or "dispatchables".
            :param results_path: Directory containing saved JSON result
                                 files.
            :param gen_types: Mapping of supported unit types to
                                     plot labels and colors.
            :return: Tuple containing gen_mix, gen_mix_arrays,
                     and time_periods.

            """

            # Read and process saved JSON files for renewables and
            # dispatchables units.
            json_files = {
                "renewables": os.path.join(results_path, "renewable_investments.json"),
                "dispatchables": os.path.join(
                    results_path, "dispatchable_investments.json"
                ),
            }

            if gen_case_json not in json_files:
                raise ValueError(
                    f"Unsupported gen_case_json '{gen_case_json}'. "
                    "Choose 'renewables' or 'dispatchables'."
                )

            dict_in = self.to_nested_dict(self.read_json(json_files[gen_case_json]))

            # Collect all generator/storage keys that appear in the
            # investment results. For this, we loop over investment
            # stages/time keys, over investment-state dictionaries,
            # and at the end collect each generator/storage ID. Use
            # set() to remove duplicates.
            time_keys = list(dict_in.keys())
            keys_set = set()
            for time_key in time_keys:
                for state_dict in dict_in[time_key].values():
                    for asset in state_dict:
                        keys_set.add(asset)

            # Map generator keys to unit types and PMax MW
            gens_keys_to_type = {}
            gens_keys_to_pmax = {}
            for this_key in list(keys_set):
                if this_key in self.gen_uid_to_type:
                    unit_type = self.gen_uid_to_type.get(this_key)
                    pmax = self.gen_uid_to_pmax.get(this_key)
                else:
                    unit_type = None
                    pmax = 0

                # Make unit_type uppercase to ensure case-insensitive
                # matching
                unit_type_upper = unit_type.upper() if unit_type else None

                # Only use if in gen_types dictionary.
                if unit_type_upper and unit_type_upper in gen_types:
                    gens_keys_to_type[this_key] = unit_type_upper
                    gens_keys_to_pmax[this_key] = pmax
                else:
                    raise ValueError(
                        f"[ERROR] Generator or storage '{this_key}' has unknown or unsupported unit type '{unit_type}'."
                    )

            # After building gens_keys_to_type
            unique_types = set(gens_keys_to_type.values())
            gen_types_sorted = sorted(unique_types)  # Alphabetical order

            # Get the modeled year(s) from json file with day ahead
            # information. For this, read the years_day_ahead.json
            # file and extract the year's list.
            years_file_path = os.path.join(results_path, "years_day_ahead.json")
            with open(years_file_path, "r") as f:
                years_data = json.load(f)
            time_periods = years_data.get("years", [])

            # Build generation mix by time period and generation type
            gen_mix = {tp: {gt: 0.0 for gt in gen_types_sorted} for tp in time_periods}
            for tp in time_periods:
                for k, val in dict_in.items():
                    for state, gen_dict in val.items():
                        for gen, value in gen_dict.items():
                            unit_type = gens_keys_to_type.get(gen)
                            if gen_case_json == "dispatchables":
                                pmax = gens_keys_to_pmax.get(gen, 0.0)
                                if unit_type in gen_mix[tp]:
                                    gen_mix[tp][unit_type] += pmax * value
                            elif gen_case_json == "renewables":
                                if unit_type in gen_mix[tp]:
                                    gen_mix[tp][unit_type] += value

            gen_mix_arrays = {
                gen_type: np.array(
                    [gen_mix[tp].get(gen_type, 0.0) for tp in time_periods]
                )
                for gen_type in gen_types_sorted
            }

            return gen_mix, gen_mix_arrays, time_periods

        # Define functions to create a treemap and pie chart
        # interactive Plotly plots for the generation mix. The user
        # can select which one to use by setting up the plot_type
        # option.
        def plotly_treemap_gen_mix(
            gen_mix,
            gen_types,
            results_path,
            case_json,
            small_pct_threshold=5,
        ):
            """This function creates interactive Plotly treemap plots
            of generation mix.

            One HTML treemap is created and shows the share of
            generation capacity by the unit type defined in case_json.

            :param gen_mix: Dictionary of generation mix by time
                            period and unit type.
            :param gen_types: Mapping of unit types to plot labels and
                              colors.
            :param results_path: Directory where plot files are saved.
            :param case_json: Results group name used in output file
                              names. Options are "renewables",
                              "dispatchables", or "combined".
            :param small_pct_threshold: Minimum percentage used for
                                        displaying labels. Defaults to
                                        5.

            """

            for tp, mix in gen_mix.items():
                filtered_mix = {
                    k: v for k, v in mix.items() if v > 0 and k in gen_types
                }
                if not filtered_mix:
                    continue

                total = sum(filtered_mix.values())
                sorted_items = sorted(filtered_mix.items(), key=lambda x: -x[1])
                sizes = [v for k, v in sorted_items]
                pcts = [v / total * 100 for k, v in sorted_items]
                labels = []
                colors = []
                customdata = []

                for (k, v), pct in zip(sorted_items, pcts):
                    label = f"{gen_types[k].label}<br>{int(v)} MW<br>{pct:.1f}%"
                    labels.append(label if pct >= small_pct_threshold else "")
                    colors.append(gen_types[k].color)
                    customdata.append(f"{gen_types[k].label} ({int(v)} MW, {pct:.1f}%)")

                fig = go.Figure(
                    go.Treemap(
                        labels=[gen_types[k].label for k, v in sorted_items],
                        parents=[""] * len(sorted_items),
                        values=sizes,
                        marker=dict(colors=colors),
                        textinfo="label+value+percent entry",
                        hovertext=customdata,
                        hoverinfo="text",
                    )
                )

                fig.update_layout(
                    title=f"Generation Mix Treemap - {tp}",
                    width=900,
                    height=600,
                    margin=dict(t=50, l=25, r=25, b=25),
                )

                fname = f"{results_path}/plots/treemap_{case_json}_{tp}.html"
                return fig, fname

        def plotly_pie_gen_mix(gen_mix, gen_types, results_path, case_json):
            """This function creates interactive Plotly pie charts of
            generation mix.

            One HTML pie chart is created for each unit type and shows
            the share of generation capacity by unit type.

            :param gen_mix: Dictionary of generation mix by time period
                            and unit type.
            :param gen_types: Mapping of unit types to plot labels and
                              colors.
            :param results_path: Directory where plot files are saved.
            :param case_json: Results group name used in output file
                              names.

            """

            for tp, mix in gen_mix.items():
                filtered_mix = {
                    k: v for k, v in mix.items() if v > 0 and k in gen_types
                }
                if not filtered_mix:
                    continue

                sizes = [filtered_mix[k] for k in filtered_mix]
                total = sum(sizes)
                labels = [
                    f"{gen_types[k].label} ({int(filtered_mix[k])} MW, {filtered_mix[k]/total*100:.1f}%)"
                    for k in filtered_mix
                ]
                colors = [gen_types[k].color for k in filtered_mix]

                # Plotly pie chart
                fig = go.Figure(
                    go.Pie(
                        labels=[gen_types[k].label for k in filtered_mix],
                        values=sizes,
                        marker=dict(colors=colors, line=dict(color="white", width=1)),
                        textinfo="label+percent",
                        hoverinfo="label+value+percent",
                        pull=[0.05]
                        * len(sizes),  # Slightly "explode" all slices for separation
                        hole=0,  # 0 for pie, >0 for donut
                    )
                )

                fig.update_layout(
                    title=f"Generation Mix Pie Chart - {tp}",
                    width=700,
                    height=700,
                    margin=dict(t=50, l=25, r=25, b=25),
                    showlegend=True,
                )

                fname = f"{results_path}/plots/piechart_{case_json}_{tp}.html"
                return fig, fname

        # ------------------------------------------------------------
        # The creation of plots under create_plots starts here, after
        # the plotting helper functions.

        if case_json != "combined":
            # Create gen_mix dictionary and arrays needed to plot
            # renewables and dispatchables types in separate plots.
            gen_mix, gen_mix_arrays, time_periods = get_gen_arrays(
                case_json, results_path, self.gen_types
            )
        else:
            # Combine gen_mix dictionary and arrays needed to plot
            # renewables and dispatchables types in the same plot.
            gen_mix_ren, gen_mix_arrays_ren, time_periods_ren = get_gen_arrays(
                "renewables", results_path, self.gen_types
            )
            gen_mix_disp, gen_mix_arrays_disp, time_periods_disp = get_gen_arrays(
                "dispatchables", results_path, self.gen_types
            )

            # Check that time_periods are the same
            if time_periods_ren != time_periods_disp:
                raise ValueError(
                    "Time periods for renewables and dispatchables do not match!"
                )
            time_periods = time_periods_ren  # or use time_periods_disp too

            # Get the union of all time periods and all types
            all_time_periods = sorted(
                set(gen_mix_ren.keys()) | set(gen_mix_disp.keys())
            )
            all_types = sorted(
                set(
                    t
                    for mix in [gen_mix_ren, gen_mix_disp]
                    for v in mix.values()
                    for t in v
                )
            )

            # Merge gen_mix and gen_mix arrays
            gen_mix = {}
            for tp in all_time_periods:
                gen_mix[tp] = {}
                for gt in all_types:
                    val_ren = gen_mix_ren.get(tp, {}).get(gt, 0.0)
                    val_disp = gen_mix_disp.get(tp, {}).get(gt, 0.0)
                    gen_mix[tp][gt] = val_ren + val_disp

            gen_mix_arrays = {
                gt: np.array([gen_mix[tp].get(gt, 0.0) for tp in all_time_periods])
                for gt in all_types
            }

        figs, fnames = [], []
        if plot_type in ("treemap", "all"):
            fig, fname = plotly_treemap_gen_mix(
                gen_mix, self.gen_types, results_path, case_json
            )
            figs.append(fig), fnames.append(fname)
        if plot_type in ("piechart", "all"):
            fig, fname = plotly_pie_gen_mix(
                gen_mix, self.gen_types, results_path, case_json
            )
            figs.append(fig), fnames.append(fname)

        if savefig:
            for fig, fname in zip(figs, fnames):
                fig.write_html(fname)
                logger.info(f" -> Saved to {fname}")

        return figs[0] if len(figs) == 1 else figs

    def create_stackgraph(self, results_path, rep_days, savefig=True):
        """This method creates and saves an interactive stackgraph of
        dispatch results.

        This method reads saved JSON result files, organizes
        generation, storage charge/discharge if enabled, load, and
        load-shed values by stage, representative period, commitment
        period, and dispatch period, and creates a Plotly stacked bar
        chart with total load.

        :param results_path: Directory containing saved JSON result
                             files and where the plot will be saved.
        :param rep_days: List of representative day labels used for
                         formatting the x-axis.
        :param savefig: Whether to save the figure to file. Defaults
                            to `True`.

        """

        def load_json(name):
            with open(f"{results_path}/{name}.json", "r") as f:
                return json.load(f)

        gen_data = load_json("generation")
        loads_data = load_json("loads")
        load_shed_data = load_json("load_shed")
        reserves_data = load_json("reserves")
        charging_data = load_json("charging")
        discharging_data = load_json("discharging")

        # Use the generation-type mapping for stackgraph colors,
        # labels, and candidate hatch patterns.
        GEN_TYPES = {key: val.color for key, val in self.gen_types.items()}
        GEN_TYPE_ALIASES = {key: val.label for key, val in self.gen_types.items()}
        GEN_TYPE_HATCHES = {
            key: "/" if str(key).endswith("-c") else "" for key in GEN_TYPES
        }

        gen_uid_to_type_with_cand_names = {
            gen_uid: (gen_type + "-c" if gen_uid.endswith("-c") else gen_type)
            for gen_uid, gen_type in self.gen_uid_to_type.items()
        }
        missing_unit_types = [
            unit_type
            for unit_type in gen_uid_to_type_with_cand_names.values()
            if unit_type not in GEN_TYPES
        ]
        if missing_unit_types:
            raise ValueError(f"Unit type(s) {missing_unit_types} not recognized")

        # Create dictionary with generation by time index and
        # generator type for plotting. For this, parse each generation
        # variable name to recover its stage, representative period,
        # commitment period, dispatch period, and generator name.
        generation = {}
        for g, val in gen_data.items():
            c = list(pyo.ComponentUID(g)._cids)
            _, (stage,) = c.pop(0)
            if stage not in generation:
                generation[stage] = {}
            stage_dict = generation[stage]

            _, (period,) = c.pop(0)
            if period not in stage_dict:
                stage_dict[period] = {}
            period_dict = stage_dict[period]

            _, (commitment,) = c.pop(0)
            if commitment not in period_dict:
                period_dict[commitment] = {}
            commitment_dict = period_dict[commitment]

            _, (dispatch,) = c.pop(0)
            if dispatch not in commitment_dict:
                commitment_dict[dispatch] = dict.fromkeys(GEN_TYPES, 0)
            dispatch_dict = commitment_dict[dispatch]

            gen_name = str(c[-1][0])
            try:
                _type = gen_uid_to_type_with_cand_names[gen_name]
            except KeyError:
                raise RuntimeError(f"Cannot map generator name '{gen_name}' to type")
            dispatch_dict[_type] += val

        # Add battery charging data to generation structure
        for g, val in charging_data.items():
            c = list(pyo.ComponentUID(g)._cids)
            _, (stage,) = c.pop(0)
            if stage not in generation:
                generation[stage] = {}
            stage_dict = generation[stage]

            _, (period,) = c.pop(0)
            if period not in stage_dict:
                stage_dict[period] = {}
            period_dict = stage_dict[period]

            _, (commitment,) = c.pop(0)
            if commitment not in period_dict:
                period_dict[commitment] = {}
            commitment_dict = period_dict[commitment]

            _, (dispatch,) = c.pop(0)
            if dispatch not in commitment_dict:
                commitment_dict[dispatch] = dict.fromkeys(GEN_TYPES, 0)
            dispatch_dict = commitment_dict[dispatch]

            dispatch_dict["BATTERY"] -= val

        # Add battery discharging data to generation structure
        # Per request, plot discharge as negative (below x-axis)
        for g, val in discharging_data.items():
            c = list(pyo.ComponentUID(g)._cids)
            _, (stage,) = c.pop(0)
            if stage not in generation:
                generation[stage] = {}
            stage_dict = generation[stage]

            _, (period,) = c.pop(0)
            if period not in stage_dict:
                stage_dict[period] = {}
            period_dict = stage_dict[period]

            _, (commitment,) = c.pop(0)
            if commitment not in period_dict:
                period_dict[commitment] = {}
            commitment_dict = period_dict[commitment]

            _, (dispatch,) = c.pop(0)
            if dispatch not in commitment_dict:
                commitment_dict[dispatch] = dict.fromkeys(GEN_TYPES, 0)
            dispatch_dict = commitment_dict[dispatch]

            dispatch_dict["BATTERY"] += val

        total_charging = sum(charging_data.values())
        total_discharging = sum(discharging_data.values())

        charging_by_suffix = defaultdict(float)
        for g, val in charging_data.items():
            name = g.split(".")[-1]
            if name.endswith("_battery"):
                charging_by_suffix["battery"] += val
            elif name.endswith("_ps"):
                charging_by_suffix["ps"] += val
            else:
                charging_by_suffix["other"] += val

        discharging_by_suffix = defaultdict(float)
        for g, val in discharging_data.items():
            name = g.split(".")[-1]
            if name.endswith("_battery"):
                discharging_by_suffix["battery"] += val
            elif name.endswith("_ps"):
                discharging_by_suffix["ps"] += val
            else:
                discharging_by_suffix["other"] += val

        # Build and sort plotted time periods so bars appear in
        # stage, representative-period, commitment-period, dispatch
        # order.
        time_periods = [
            (s, p, c, d)
            for s in generation
            for p in generation[s]
            for c in generation[s][p]
            for d in generation[s][p][c]
        ]
        time_periods = sorted(
            time_periods,
            key=lambda item: (item[0], item[1], item[2], item[3]),
        )
        times = list(range(len(time_periods)))

        loads = {}
        for g, val in loads_data.items():
            c = list(pyo.ComponentUID(g)._cids)
            _, (stage,) = c.pop(0)
            if stage not in loads:
                loads[stage] = {}
            stage_dict = loads[stage]
            _, (period,) = c.pop(0)
            if period not in stage_dict:
                stage_dict[period] = {}
            period_dict = stage_dict[period]
            _, (commitment,) = c.pop(0)
            if commitment not in period_dict:
                period_dict[commitment] = 0
            period_dict[commitment] += val  # Sum all buses for this time period

        loads_trace = []
        for s, p, c, d in time_periods:
            try:
                total_load = loads[s][p][c]
            except KeyError:
                total_load = 0
            loads_trace.append(total_load)

        # Build load_shed dict: sum all buses for each (stage, period,
        # commitment, dispatch)
        load_shed = {}
        for g, val in load_shed_data.items():
            c = list(pyo.ComponentUID(g)._cids)
            _, (stage,) = c.pop(0)
            if stage not in load_shed:
                load_shed[stage] = {}
            stage_dict = load_shed[stage]
            _, (period,) = c.pop(0)
            if period not in stage_dict:
                stage_dict[period] = {}
            period_dict = stage_dict[period]
            _, (commitment,) = c.pop(0)
            if commitment not in period_dict:
                period_dict[commitment] = {}
            commitment_dict = period_dict[commitment]
            _, (dispatch,) = c.pop(0)
            if dispatch not in commitment_dict:
                commitment_dict[dispatch] = 0
            commitment_dict[dispatch] += val  # Sum all buses for this time period

        # Build load_shed_trace to match time_periods
        load_shed_trace = []
        for s, p, c, d in time_periods:
            try:
                total_shed = load_shed[s][p][c][d]
            except KeyError:
                total_shed = 0
            load_shed_trace.append(total_shed)

        # --------------------------------------------------------------
        # Build and save an interactive Plotly stackgraph of
        # generation results. The plot stacks generation by technology
        # over all representative periods, marks candidate resources
        # with a pattern, and includes load shed and total load as a
        # dashed line.
        n_rep_days = len(rep_days)
        rep_days_dt = [pd.to_datetime(d) for d in rep_days]

        # Identify stages present in the plotted results. For multiple
        # stages, the stackgraph is ordered as Stage 1 reps, then Stage
        # 2 reps, etc.
        stages = sorted({s for s, p, c, d in time_periods})
        n_stages = len(stages)
        n_stage_rep_blocks = n_stages * n_rep_days

        # Find where each stage/representative-period block starts in
        # the (sorted) plotted time periods. Blocks can have different
        # numbers of points when representative periods have
        # different durations.
        block_starts = {}
        for idx, (stage_key, rep_key, _, _) in enumerate(time_periods):
            if (stage_key, rep_key) not in block_starts:
                block_starts[(stage_key, rep_key)] = idx

        if len(block_starts) != n_stage_rep_blocks:
            raise ValueError(
                f"Found {len(block_starts)} stage/representative-period blocks "
                f"in the results, but expected {n_stage_rep_blocks} "
                f"({n_stages} stages x {n_rep_days} rep_days). "
                "Check time_periods, rep_days, and stages."
            )

        block_keys = list(block_starts)
        block_ends = {
            key: (
                block_starts[block_keys[i + 1]]
                if i + 1 < len(block_keys)
                else len(time_periods)
            )
            for i, key in enumerate(block_keys)
        }

        # Store the block positions so read_day_results() can find
        # each representative period in the plotted time periods.
        self.block_starts = block_starts
        self.block_ends = block_ends

        # Label the start of each representative period. If a
        # representative-period block has 24 plotted points, also
        # label its midpoint as 12:00. If it has more than 24 points
        # (a multi-day period), also label the start of each
        # following day. This assumes one plotted point per hour
        # (one-hour commitment periods with one dispatch period).
        tickvals = []
        ticktext = []
        rep_period_start_indices = []
        stage_start_indices = []

        multiple_stages = n_stages > 1

        for stage in stages:
            stage_blocks = [key for key in block_keys if key[0] == stage]
            stage_start_indices.append(block_starts[stage_blocks[0]])

            for key, day in zip(stage_blocks, rep_days_dt):
                start_idx = block_starts[key]
                n_points_in_block = block_ends[key] - start_idx

                rep_period_start_indices.append(start_idx)

                label = day.strftime("%b-%d 00:00")
                if multiple_stages:
                    label = f"Stage {stage} {label}"

                tickvals.append(start_idx)
                ticktext.append(label)

                if n_points_in_block == 24:
                    noon_idx = start_idx + 12
                    noon_label = day.strftime("%b-%d 12:00")
                    if multiple_stages:
                        noon_label = f"Stage {stage} {noon_label}"

                    tickvals.append(noon_idx)
                    ticktext.append(noon_label)

                for offset in range(24, n_points_in_block, 24):
                    day_label = (day + pd.Timedelta(hours=offset)).strftime(
                        "%b-%d 00:00"
                    )
                    if multiple_stages:
                        day_label = f"Stage {stage} {day_label}"

                    tickvals.append(start_idx + offset)
                    ticktext.append(day_label)

        # The x-axis for the bars is integer positions matching the
        # actual number of plotted time periods.
        times = list(range(len(time_periods)))

        # Prepare traces for each generator type
        traces = []
        for name, color in GEN_TYPES.items():
            label = GEN_TYPE_ALIASES.get(name, name)
            # One value per hour, for all representative days
            values = np.array(
                [generation[s][p][c][d][name] for s, p, c, d in time_periods]
            )
            if np.sum(values) == 0:
                continue
            pattern_shape = GEN_TYPE_HATCHES.get(name, "")
            # Use lower opacity for candidate types (those with a
            # hatch)
            opacity = 0.7 if pattern_shape else 1.0

            traces.append(
                go.Bar(
                    x=times,  # integer positions for each hour
                    y=values,
                    name=label,
                    marker_color=color,
                    marker_pattern_shape=pattern_shape,
                    opacity=opacity,
                    marker_line_width=0,  # remove white line
                )
            )
        # Add load shed as a stacked bar
        tab20 = plt.get_cmap("tab20")
        if np.sum(load_shed_trace) > 0:
            traces.append(
                go.Bar(
                    x=times,
                    y=load_shed_trace,
                    name="Load Shed",
                    marker_color=mcolors.to_hex(tab20(7)),
                    opacity=0.7,
                    marker_line_width=0,
                )
            )
        fig = go.Figure(data=traces)
        fig.add_trace(
            go.Scatter(
                x=times,
                y=loads_trace,
                mode="lines+markers",
                name="Total Load",
                line=dict(color="black", width=3, dash="dash"),
                marker=dict(size=4, color="black"),
                showlegend=True,
            )
        )
        fig.update_layout(
            barmode="relative",
            bargap=0,  # remove white spacing between bars
            title="Generation Mix (Representative Days)",
            xaxis=dict(
                title="Representative Periods by Investment Stage",
                tickmode="array",
                tickvals=tickvals,
                ticktext=ticktext,
                tickangle=45,
                automargin=True,
                range=[-0.5, len(time_periods) - 0.5],
                showgrid=True,
                gridcolor="gray",
                gridwidth=0.7,
                linecolor="black",
                mirror=True,
            ),
            yaxis=dict(
                title="Nameplate Capacity [MW]",
                showgrid=True,
                gridcolor="gray",
                gridwidth=0.7,
                linecolor="black",
                mirror=True,
            ),
            legend=dict(
                yanchor="middle",
                y=0.5,
                xanchor="left",
                x=1.02,
                font=dict(size=14),
                title="Generation Type",
            ),
            width=1200,
            height=600,
            plot_bgcolor="white",
            paper_bgcolor="white",
        )

        # Add vertical lines to visually separate representative
        # periods.
        for x in rep_period_start_indices[1:]:
            fig.add_vline(
                x=x,
                line=dict(color="gray", width=1, dash="dot"),
                opacity=0.5,
            )

        # Add stronger vertical lines to separate investment stages.
        if multiple_stages:
            for x in stage_start_indices[1:]:
                fig.add_vline(
                    x=x,
                    line=dict(color="black", width=2, dash="dash"),
                    opacity=0.8,
                )

        # Add a little space above the tallest bar
        all_series = {
            name: np.array(
                [generation[s][p][c][d][name] for s, p, c, d in time_periods]
            )
            for name in GEN_TYPES
        }

        positive_stack = np.sum(
            [np.clip(vals, 0, None) for vals in all_series.values()],
            axis=0,
        )
        negative_stack = np.sum(
            [np.clip(vals, None, 0) for vals in all_series.values()],
            axis=0,
        )

        ymin = negative_stack.min() if len(negative_stack) else 0
        ymax = positive_stack.max() if len(positive_stack) else 0

        if loads_trace:
            ymax = max(ymax, max(loads_trace))

        lower = ymin * 1.25 if ymin < 0 else -1
        upper = ymax * 1.25 if ymax > 0 else 1

        fig.update_yaxes(
            range=[lower, upper],
            zeroline=True,
            zerolinewidth=2,
            zerolinecolor="black",
        )

        if savefig:
            plot_path = f"{results_path}/plots/stackgraph_generators.html"
            fig.write_html(f"{plot_path}")
            logger.info(f" -> Saved interactive stackgraph to {plot_path}")

        self.time_periods = time_periods
        self.loads_trace = loads_trace
        self.load_shed_trace = load_shed_trace
        self.generation = generation

        return fig

    def create_analysis(
        self,
        results_path,
        save_csv=True,
        csv_path=None,
        cost_units="million",
    ):
        """This method analyzes the results of a GTEP model run.

        This method reads system information and results from saved
        JSON files to calculate aggregate solution metrics.

        Energy metrics (load, load shed, generation, curtailment, and
        storage charging/discharging) are annual values in GWh/yr for
        each investment stage: each saved MW value is multiplied by
        the duration of its period and by the weight of its
        representative period (from `rep_period_info.json`). Peak
        metrics are the largest system-wide total in any single
        period of each stage. Metrics reported per stage have the
        stage number in the `stage` column of the metrics table.

        :param results_path: Directory containing saved result JSON files.
        :param save_csv: If True, save calculated metrics to CSV.
                         Defaults to True.
        :param csv_path: Optional output path for the metrics CSV file.
                         If not provided, defaults to
                         ``results_path/analysis_metrics.csv``.
        :param cost_units: Units used for reporting costs. Options
                           are "million" or "billion". Defaults to
                           "million".


        :return: Tuple containing the metrics dictionary and metrics
                 DataFrame.

        """

        metrics_rows = []

        def record_metric(metric, value, units="", category="", stage=None):
            """Record metric. `stage` is the investment stage for
            metrics reported per stage, and None otherwise."""
            row = {
                "metric": metric,
                "category": category,
                "stage": stage,
                "value": value,
                "units": units,
            }

            metrics_rows.append(row)

        def load_result_json(filename):
            """This function loads a JSON result file."""

            result_file = os.path.join(results_path, filename)

            if not os.path.exists(result_file):
                raise FileNotFoundError(f"Could not find {filename} at: {result_file}")

            with open(result_file, "r") as f:
                return json.load(f)

        def count_buses():
            """This function returns the number of buses from results
            .json files.

            """

            total_buses = len(list(load_result_json("list_buses.json")))

            record_metric(
                metric="buses",
                value=total_buses,
                category="parameter_in_model",
            )

            return {"buses": int(total_buses)}

        def count_load_buses():
            """This function returns the number of load_buses from results
            .json files.

            """

            total_load_buses = len(list(load_result_json("list_load_buses.json")))

            record_metric(
                metric="load_buses",
                value=total_load_buses,
                category="parameter_in_model",
            )

            return {"load_buses": int(total_load_buses)}

        def count_assets(asset_set, metric_names):
            """This function returns total, existing, and candidate
            assets from results .json files.

            :param metric_names: Dictionary with keys 'total',
                                 'existing', 'candidate'

            """

            total_assets = len(list(asset_set))
            existing_assets = sum(
                1 for asset in asset_set if not str(asset).endswith("-c")
            )
            candidate_assets = sum(
                1 for asset in asset_set if str(asset).endswith("-c")
            )

            record_metric(
                metric=metric_names["total"],
                value=total_assets,
                category="parameter_in_model",
            )
            record_metric(
                metric=metric_names["existing"],
                value=existing_assets,
                category="parameter_in_model",
            )
            record_metric(
                metric=metric_names["candidate"],
                value=candidate_assets,
                category="parameter_in_model",
            )

            return {
                metric_names["total"]: int(total_assets),
                metric_names["existing"]: int(existing_assets),
                metric_names["candidate"]: int(candidate_assets),
            }

        # Representative-period weights and durations saved by
        # save_results_in_json_files(), and the investment stages in
        # the model.
        rep_info = load_result_json("rep_period_info.json")
        model_stages = load_result_json("time_mapping.json").get("stages", [])

        def parse_period_indices(key, num_levels):
            """This function returns the block indices (stage,
            representative period, commitment period[, dispatch
            period]) at the start of a saved result key, e.g.,
            `investmentStage[1].representativePeriod[2].commitmentPeriod[3].dispatchPeriod[1].thermalGeneration.gen`.

            """
            cids = list(pyo.ComponentUID(key)._cids)
            if len(cids) <= num_levels:
                raise ValueError(
                    f"Expected a result key with at least {num_levels} block "
                    f"levels, but got '{key}'."
                )
            indices = []
            for _, index in cids[:num_levels]:
                if len(index) != 1:
                    raise ValueError(f"Could not parse block indices in '{key}'.")
                indices.append(index[0])
            return tuple(indices)

        def weighted_energy_gwh_by_stage(data, level="dispatch"):
            """This function returns the annual energy (GWh) in each
            investment stage from MW values saved per dispatch period
            (level="dispatch") or per commitment period
            (level="commitment"): the sum of
            MW * period duration (hr) * representative period weight.
            Each stage represents one year.

            """
            by_stage = {stage: 0.0 for stage in model_stages}
            for key, mw in data.items():
                if level == "dispatch":
                    stage, rep, com, disp = parse_period_indices(key, 4)
                    info = rep_info[str(rep)]
                    hours = info["dispatch_duration_hr"][str(com)][str(disp)]
                else:
                    stage, rep, com = parse_period_indices(key, 3)
                    info = rep_info[str(rep)]
                    hours = info["commitment_duration_hr"][str(com)]
                by_stage[stage] = (
                    by_stage.get(stage, 0.0) + float(mw) * hours * info["weight"] / 1000
                )
            return by_stage

        def peak_gw_by_stage(data, level="dispatch"):
            """This function returns the largest system-wide total (GW)
            in any single dispatch period (level="dispatch") or
            commitment period (level="commitment") in each investment
            stage.

            """
            num_levels = 4 if level == "dispatch" else 3
            totals = {}
            for key, mw in data.items():
                period = parse_period_indices(key, num_levels)
                totals[period] = totals.get(period, 0.0) + float(mw)

            by_stage = {stage: 0.0 for stage in model_stages}
            for period, total_mw in totals.items():
                stage = period[0]
                by_stage[stage] = max(by_stage.get(stage, 0.0), total_mw / 1000)
            return by_stage

        def record_by_stage(metric, values_by_stage, units, category):
            """This function records one metric row per investment
            stage.

            """
            for stage, value in sorted(values_by_stage.items()):
                record_metric(
                    metric=metric,
                    value=value,
                    units=units,
                    category=category,
                    stage=stage,
                )

        def calculate_load_metrics():
            """This function reads loads.json and returns the annual
            load energy (GWh) and the peak system load (GW) in each
            investment stage.

            """
            loads_data = load_result_json("loads.json")

            total_gwh = weighted_energy_gwh_by_stage(loads_data, level="commitment")
            peak_gw = peak_gw_by_stage(loads_data, level="commitment")

            record_by_stage("total_load", total_gwh, "GWh/yr", "system_energy")
            record_by_stage("peak_load", peak_gw, "GW", "system_power")

            return {"total_load_gwh": total_gwh, "peak_load_gw": peak_gw}

        def calculate_load_shed_metrics():
            """This function reads load_shed.json and returns the annual
            load shed (GWh) in each investment stage.

            """
            load_shed_data = load_result_json("load_shed.json")

            total_gwh = weighted_energy_gwh_by_stage(load_shed_data)

            record_by_stage(
                "total_load_shed", total_gwh, "GWh/yr", "calculated_in_model"
            )

            return {"total_load_shed_gwh": total_gwh}

        def calculate_generation_metrics():
            """This function reads generation.json and returns the
            annual generation (GWh) and the peak system generation (GW)
            in each investment stage.

            """
            generation_data = load_result_json("generation.json")

            total_gwh = weighted_energy_gwh_by_stage(generation_data)
            peak_gw = peak_gw_by_stage(generation_data)

            record_by_stage("total_generation", total_gwh, "GWh/yr", "system_energy")
            record_by_stage("peak_generation", peak_gw, "GW", "system_power")

            return {"total_generation_gwh": total_gwh, "peak_generation_gw": peak_gw}

        def calculate_curtailment_metrics():
            """This function reads curtailment.json and returns the
            annual curtailment (GWh) in each investment stage.

            """
            curtailment_data = load_result_json("curtailment.json")

            total_gwh = weighted_energy_gwh_by_stage(curtailment_data)

            record_by_stage(
                "total_curtailment", total_gwh, "GWh/yr", "calculated_in_model"
            )

            return {"total_curtailment_gwh": total_gwh}

        def calculate_storage_operation_metrics():
            """This function reads charging.json and discharging.json
            and returns the annual storage charging and discharging
            (GWh) in each investment stage.

            """
            charging_gwh = weighted_energy_gwh_by_stage(
                load_result_json("charging.json")
            )
            discharging_gwh = weighted_energy_gwh_by_stage(
                load_result_json("discharging.json")
            )

            record_by_stage(
                "total_storage_charging", charging_gwh, "GWh/yr", "calculated_in_model"
            )
            record_by_stage(
                "total_storage_discharging",
                discharging_gwh,
                "GWh/yr",
                "calculated_in_model",
            )

            return {
                "total_storage_charging_gwh": charging_gwh,
                "total_storage_discharging_gwh": discharging_gwh,
            }

        def count_installed_assets(asset_set, metric):
            """This function returns the number of installed candidate
            assets from saved investment results.

            """

            installed_assets = set()

            investment_files = [
                "renewable_investments.json",
                "dispatchable_investments.json",
                "storage_investments.json",
            ]

            for investment_file in investment_files:
                # storage_investments.json is not written by older versions
                # adding this to support previous solution runs; could delete later
                if not os.path.exists(os.path.join(results_path, investment_file)):
                    continue
                investment_data = load_result_json(investment_file)

                for asset in asset_set:
                    asset = str(asset)

                    if not asset.endswith("-c"):
                        continue

                    for key, value in investment_data.items():
                        if "Installed" not in key:
                            continue

                        if not (
                            key.endswith(f".{asset}")
                            or key.endswith(f"[{asset}]")
                            or key.rsplit(".", 1)[-1].strip("'\"") == asset
                        ):
                            continue

                        if float(value) >= 0.001:
                            installed_assets.add(asset)

            count = len(installed_assets)

            record_metric(
                metric=metric,
                value=count,
                category="calculated_in_model",
            )

            return count

        def calculate_total_costs(cost_units="million"):
            """Return total objective and major objective components
            from `costs.json`.

            :param cost_units: Units used for reporting costs. Options
                               are "million" or "billion". Defaults to
                               "million".
            :return: Dictionary with total and component costs.

            """
            cost_scales = {
                "million": (1e6, "M$", "million"),
                "billion": (1e9, "B$", "billion"),
            }

            if cost_units not in cost_scales:
                raise ValueError(
                    f"Unsupported cost_units '{cost_units}'. "
                    "Choose 'million' or 'billion'."
                )

            scale_factor, units_label, output_suffix = cost_scales[cost_units]

            # Load the JSON file using the supplied helper
            costs = load_result_json("costs.json")

            # Keys that appear in the JSON (same ones that appear in
            # the model).
            cost_terms = {
                "total_objective_cost": "total_cost_objective",
                "total_operating_cost": "operatingCostTotal",
                "total_expansion_cost": "expansionCostTotal",
                "total_penalty_cost": "penaltyCostTotal",
            }

            outputs: Dict[str, float] = {}

            for metric, json_key in cost_terms.items():
                raw_value = costs.get(json_key)
                # value = pyo.value(expression, exception=False)

                if raw_value is None:
                    logger.warning(
                        "Key `%s` not found in costs.json. Skipping this metric.",
                        metric,
                    )
                    continue

                value = float(raw_value)
                scaled_value = float(value) / scale_factor

                record_metric(
                    metric=metric,
                    value=scaled_value,
                    units=units_label,
                    category="cost",
                )

                outputs[f"{metric}_{output_suffix}"] = scaled_value

            return outputs

        # Calculate analysis metrics from .json files. These metrics
        # summarize the number of assets, installed candidate assets,
        # and costs.
        lines = list(load_result_json("list_lines.json"))
        generators = list(load_result_json("list_generators.json"))
        thermal_generators = list(load_result_json("list_thermal_generators.json"))
        renewable_generators = list(load_result_json("list_renewable_generators.json"))
        storage = list(load_result_json("list_storage.json"))

        outputs = {}
        outputs.update(count_buses())
        outputs.update(count_load_buses())
        outputs.update(
            count_assets(
                lines,
                metric_names={
                    "total": "branches",
                    "existing": "existing_branches",
                    "candidate": "candidate_branches",
                },
            )
        )
        outputs.update(
            count_assets(
                generators,
                metric_names={
                    "total": "generators",
                    "existing": "existing_generators",
                    "candidate": "candidate_generators",
                },
            )
        )
        outputs.update(
            count_assets(
                thermal_generators,
                metric_names={
                    "total": "thermal_generators",
                    "existing": "existing_thermal_generators",
                    "candidate": "candidate_thermal_generators",
                },
            )
        )
        outputs.update(
            count_assets(
                renewable_generators,
                metric_names={
                    "total": "renewable_generators",
                    "existing": "existing_renewable_generators",
                    "candidate": "candidate_renewable_generators",
                },
            )
        )
        outputs.update(
            count_assets(
                storage,
                metric_names={
                    "total": "storage",
                    "existing": "existing_storage",
                    "candidate": "candidate_storage",
                },
            )
        )

        # Energy and peak metrics are dictionaries keyed by
        # investment stage.
        outputs.update(calculate_load_metrics())
        outputs.update(calculate_load_shed_metrics())
        outputs.update(calculate_generation_metrics())
        outputs.update(calculate_curtailment_metrics())
        outputs.update(calculate_storage_operation_metrics())
        outputs["installed_generators"] = count_installed_assets(
            generators, "installed_generators"
        )
        outputs["installed_branches"] = count_installed_assets(
            lines, "installed_branches"
        )
        outputs["installed_storage"] = count_installed_assets(
            storage, "installed_storage"
        )
        outputs.update(calculate_total_costs(cost_units=cost_units))

        metrics_df = pd.DataFrame(metrics_rows)

        if save_csv:
            if csv_path is None:
                csv_path = os.path.join(results_path, "analysis_metrics.csv")

            output_path = os.path.abspath(csv_path)
            os.makedirs(os.path.dirname(output_path), exist_ok=True)

            metrics_df.to_csv(output_path, index=False)

            logger.info(f"\nSaved analysis metrics to: {output_path}")

        return outputs, metrics_df

    def read_day_results(
        self,
        rep_days: list,
        target_day: str,
        target_hour: int | str | None = None,
        save_csv: bool = False,
        results_path: Path = None,
        stage: int | None = None,
    ) -> dict:
        """This method returns load and generation values for a single
        representative period and, optionally, a single hour from the
        computed stackgraph data.

        Parameters
        ----------
        rep_days : list[str]
            List of representative‑period start strings exactly as
            produced in `create_stackgraph` (e.g.
            `["2030-02-01 00:00", …]`).
        target_day : str
            Representative‑period start string to inspect (it must
            appear in `rep_days`).
        target_hour : int | str | None, optional
            Index of the plotted time period (dispatch period) from the
            start of the representative period, from 0 to the number
            of dispatch periods in it minus 1. This equals the hour
            when dispatch periods are one hour long. If `None` or
            `"all"`, the method returns totals over the full
            representative period; otherwise only the requested
            period is returned.
        save_csv : bool, default=False
            If True, save calculated metrics to CSV.
        results_path : Path
            Directory containing saved result JSON files.
        stage : int | None, optional
            Investment stage to read. Defaults to `None`, which reads
            the first stage.

        Returns
        -------
        dict
            A dictionary containing the requested values with the structure::

                {
                "day": <target_day>,
                "stage": <stage>,
                "hour": <hour or "all">,
                "load_mw": <float>,
                "load_shed_mw": <float>,
                "generation_mw": {
                    "<gen_type>": <float>,
                    …
                    }
                 }

        """

        # Locate the representative period index
        try:
            day_idx = rep_days.index(target_day)
        except ValueError as exc:
            raise ValueError(
                f"Target day '{target_day}' not found in rep_days."
            ) from exc

        # NOTE: Test only for the `block_starts` attribute. The data
        # attributes used in this method (self.time_periods,
        # self.loads_trace, self.load_shed_trace, self.generation,
        # self.block_starts, and self.block_ends) are currently
        # created together in `create_stackgraph`. If, in the future,
        # any of them are defined elsewhere, this check should be
        # updated.
        if not hasattr(self, "block_starts"):
            self.create_stackgraph(results_path, rep_days, savefig=False)

        # Find the block of plotted time periods for this stage and
        # representative period. Blocks can have different lengths
        # when representative periods have different durations.
        stages = sorted({block_stage for block_stage, _ in self.block_starts})
        if stage is None:
            stage = stages[0]
        elif stage not in stages:
            raise ValueError(f"Stage {stage} not found. Available stages: {stages}")

        stage_blocks = [key for key in self.block_starts if key[0] == stage]
        block_key = stage_blocks[day_idx]
        block_start = self.block_starts[block_key]
        n_points = self.block_ends[block_key] - block_start

        # Decide which indices we need to read
        if target_hour is None or target_hour == "all":
            # Return the whole representative period
            target_hour = "all"
            hour_range = range(n_points)
        else:
            if not (0 <= target_hour < n_points):
                raise ValueError(
                    f"The target_hour must be between 0 and {n_points - 1} "
                    f"for the representative period starting {target_day}."
                )
            hour_range = [target_hour]

        # Create dictionary to collect results
        day_results = {
            "day": target_day,
            "stage": stage,
            "hour": target_hour,
            "load_mw": 0.0,
            "load_shed_mw": 0.0,
            "generation_mw": {},  # filled per hour below
        }

        # List of all generation keys we care about from main
        # gen_types.
        gen_keys = list(self.gen_types.keys())

        for hour in hour_range:
            # Global index into the flat `loads_trace` and
            # `time_periods` list
            flat_idx = block_start + hour
            tp = self.time_periods[flat_idx]

            # Load
            load_mw = self.loads_trace[flat_idx]

            # Load shed
            load_shed_mw = self.load_shed_trace[flat_idx]

            # Sum across hours if we are returning the whole day
            day_results["load_mw"] += load_mw
            day_results["load_shed_mw"] += load_shed_mw

            # Generation
            gen_at_tp = self.generation[tp[0]][tp[1]][tp[2]][tp[3]]

            for gk in gen_keys:
                value = gen_at_tp.get(gk, 0.0)  # MW

                # Accumulate if we are returning the whole day
                day_results["generation_mw"].setdefault(gk, 0.0)
                day_results["generation_mw"][gk] += value

        if save_csv:
            results_path = os.path.join(
                results_path,
                f"day_results_{target_day.replace(":", "")}_{target_hour}.csv",
            )

            csv_path = os.path.abspath(results_path)
            os.makedirs(os.path.dirname(csv_path), exist_ok=True)

            # Write the CSV
            with open(csv_path, mode="w", newline="") as f:
                writer = csv.writer(f)

                writer.writerow(["day", day_results["day"]])
                writer.writerow(["stage", day_results["stage"]])
                writer.writerow(["hour", day_results["hour"]])
                writer.writerow(["total_load_mw", f"{day_results['load_mw']:.6f}"])
                writer.writerow(
                    ["total_load_shed_mw", f"{day_results['load_shed_mw']:.6f}"]
                )
                writer.writerow([])  # blank line
                writer.writerow(["generation_type", "value_mw"])

                for gen_type, val in sorted(day_results["generation_mw"].items()):
                    writer.writerow([gen_type, f"{val:.6f}"])

            logger.info(f"Day results saved to: {csv_path}")

        return day_results
