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

import json
import re
from pathlib import Path

import pandas as pd
import pyomo.common.unittest as unittest
import pyomo.environ as pyo
from pyomo.environ import TransformationFactory
from pyomo.common.tempfiles import TempfileManager

from gtep.gtep_solution import ExpansionPlanningSolution
from gtep.gtep_model import ExpansionPlanningModel
from gtep.tests.unit.utils_for_testing import create_model


def get_solved_model():
    """This function creates and solves a small GTEP model to test
    GTEP solution class.

    """

    mod_object = create_model(
        planning_data_args={
            "stages": 1,
            "num_reps": 1,
            "num_commit": 1,
            "num_dispatch": 1,
            "duration_representative_period": 1,
        },
        prescient_data_args={
            "representative_dates": ["2020-01-28 00:00"],
            "apply_weights_to_full_year": False,
        },
        use_gen_cost=True,
        use_branch_cost=True,
        use_storage_cost=True,
    )

    TransformationFactory("gdp.bound_pretransformation").apply_to(mod_object.model)
    TransformationFactory("gdp.bigm").apply_to(mod_object.model)

    opt = pyo.SolverFactory("highs")

    if not opt.available():
        raise unittest.SkipTest("Solver not available")

    mod_object.results = opt.solve(mod_object.model)

    return mod_object


def get_solved_variable_length_model(temp_dir):
    """This function creates and solves a small two-stage GTEP model
    whose two representative periods have different durations (2 and
    3 hours, with one-hour commitment periods and one dispatch period
    each). The period structure is written to a .json file in
    temp_dir. Used by other tests in this file for testing the solution
    functionalities with variable length files.
    """

    period_dict = {
        "number_representative": 2,
        "number_commitment": {1: 2, 2: 3},
        "number_dispatch": {1: {1: 1, 2: 1}, 2: {1: 1, 2: 1, 3: 1}},
        "duration_representative_period": {1: 2, 2: 3},
        "duration_commitment": {1: {1: 1, 2: 1}, 2: {1: 1, 2: 1, 3: 1}},
        "duration_dispatch": {
            1: {1: {1: 60}, 2: {1: 60}},
            2: {1: {1: 60}, 2: {1: 60}, 3: {1: 60}},
        },
    }

    json_path = Path(temp_dir) / "variable_length_period_structure.json"
    with open(json_path, "w") as f:
        json.dump(period_dict, f)

    mod_object = create_model(
        planning_data_args={
            "stages": 2,
            "period_structure_json_file": str(json_path),
        },
        prescient_data_args={
            "representative_dates": ["2020-01-28 00:00", "2020-07-05 00:00"],
            "representative_weights": {
                "2020-01-28 00:00": 1,
                "2020-07-05 00:00": 1,
            },
            "apply_weights_to_full_year": False,
        },
        use_gen_cost=True,
        use_branch_cost=True,
        use_storage_cost=True,
    )

    TransformationFactory("gdp.bound_pretransformation").apply_to(mod_object.model)
    TransformationFactory("gdp.bigm").apply_to(mod_object.model)

    opt = pyo.SolverFactory("highs")

    if not opt.available():
        raise unittest.SkipTest("Solver not available")

    mod_object.results = opt.solve(mod_object.model)

    return mod_object


class TestExpansionPlanningSolution(unittest.TestCase):
    def test_solution_init_and_generation_types(self):
        # Test that the solution class initializes with the given
        # input data.
        sol_object = ExpansionPlanningSolution()

        self.assertIn("CC", sol_object.gen_types)
        self.assertIn("CT", sol_object.gen_types)
        self.assertIn("PV", sol_object.gen_types)
        self.assertIn("WIND", sol_object.gen_types)
        self.assertIn("BATTERY", sol_object.gen_types)
        self.assertIn("OTHER", sol_object.gen_types)

        self.assertTrue(hasattr(sol_object.gen_types["CC"], "label"))
        self.assertTrue(hasattr(sol_object.gen_types["CC"], "color"))

    def test_create_results_directory_and_save_model_config(self):
        # Test the creation of the results directory and the model
        # configuration CSV output file.
        mod_object = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 1,
                "num_commit": 1,
                "num_dispatch": 1,
                "duration_representative_period": 1,
            },
        )

        sol_object = ExpansionPlanningSolution()

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            results_dir = temp_dir / "results_test"

            dir_name = sol_object.create_results_directory(results_dir)

            self.assertTrue(Path(dir_name).exists())
            self.assertTrue(Path(dir_name).is_dir())

            sol_object.save_model_config_to_csv(mod_object, dir_name)

            config_file = Path(dir_name) / "model_config.csv"
            self.assertTrue(config_file.exists())

            config_df = pd.read_csv(config_file)
            self.assertIn("config_key", config_df.columns)
            self.assertIn("config_value", config_df.columns)
            self.assertIn("value_type", config_df.columns)

    def test_save_results_in_json_files(self):
        # Test that the results of the solved model are written to
        # JSON files.
        mod_object = get_solved_model()
        sol_object = ExpansionPlanningSolution()

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            results_dir = sol_object.create_results_directory(temp_dir / "results")

            sol_object.save_results_in_json_files(
                mod_object,
                results_dir,
                value_threshold=1e-3,
            )

            expected_files_with_dicts = [
                "renewable_investments.json",
                "dispatchable_investments.json",
                "storage_investments.json",
                "load_shed.json",
                "costs.json",
                "flows.json",
                "generation.json",
                "curtailment.json",
                "loads.json",
                "reserves.json",
                "charging.json",
                "discharging.json",
                "rep_period_info.json",
            ]

            for filename in expected_files_with_dicts:
                file_path = Path(results_dir) / filename
                self.assertTrue(file_path.exists())

                with open(file_path, "r") as f:
                    data = json.load(f)

                self.assertIsInstance(data, dict)

            expected_files_with_lists = [
                "list_load_buses.json",
                "list_buses.json",
                "list_generators.json",
                "list_thermal_generators.json",
                "list_renewable_generators.json",
                "list_lines.json",
                "list_storage.json",
            ]

            for filename in expected_files_with_lists:
                file_path = Path(results_dir) / filename
                self.assertTrue(file_path.exists())

                with open(file_path, "r") as f:
                    data = json.load(f)

                self.assertIsInstance(data, list)

    def test_create_analysis_and_csv(self):
        # Test values saved using the create_analysis method.
        solved_mod = get_solved_model()
        sol_object = ExpansionPlanningSolution()

        # Create a temporary results directory and write all JSON
        # result files.
        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            results_dir = sol_object.create_results_directory(temp_dir / "results")

            # Write the JSON files.
            sol_object.save_results_in_json_files(
                solved_mod,
                results_dir,
                value_threshold=1e-3,
            )

            # Run the create_analysis method and save .csv file.
            outputs, metrics_df = sol_object.create_analysis(
                results_path=results_dir,
                save_csv=True,
                csv_path=f"{results_dir}/analysis_metrics.csv",
                cost_units="million",
            )

            # Verify the CSV file exists
            csv_file = results_dir / "analysis_metrics.csv"
            self.assertTrue(
                csv_file.exists(), msg="analysis_metrics.csv was not created"
            )

            # Load the CSV and sanity‑check its structure
            df = pd.read_csv(csv_file)

            # Expected columns – exactly the ones the method builds
            expected_cols = {"metric", "category", "stage", "value", "units"}
            self.assertTrue(
                expected_cols.issubset(df.columns),
                msg=f"CSV missing columns: {expected_cols - set(df.columns)}",
            )

            # Check metrics that must be present
            key_metrics = {
                "buses",
                "load_buses",
                "branches",
                "existing_branches",
                "candidate_branches",
                "generators",
                "existing_generators",
                "candidate_generators",
                "thermal_generators",
                "existing_thermal_generators",
                "candidate_thermal_generators",
                "renewable_generators",
                "existing_renewable_generators",
                "candidate_renewable_generators",
                "storage",
                "existing_storage",
                "candidate_storage",
                "total_load",
                "peak_load",
                "total_load_shed",
                "total_generation",
                "peak_generation",
                "total_curtailment",
                "total_storage_charging",
                "total_storage_discharging",
                "installed_generators",
                "installed_branches",
                "total_objective_cost",
                "total_operating_cost",
                "total_expansion_cost",
                "total_penalty_cost",
            }

            missing = key_metrics - set(df["metric"])
            self.assertFalse(
                missing,
                msg=f"The following expected metrics are absent from the CSV: {missing}",
            )

            # Expected values
            expected_values = [
                ("buses", "parameter_in_model", 5),
                ("load_buses", "parameter_in_model", 3),
                ("branches", "parameter_in_model", 7),
                ("existing_branches", "parameter_in_model", 7),
                ("candidate_branches", "parameter_in_model", 0),
                ("generators", "parameter_in_model", 12),
                ("existing_generators", "parameter_in_model", 8),
                ("candidate_generators", "parameter_in_model", 4),
                ("thermal_generators", "parameter_in_model", 4),
                ("existing_thermal_generators", "parameter_in_model", 4),
                ("candidate_thermal_generators", "parameter_in_model", 0),
                ("renewable_generators", "parameter_in_model", 8),
                ("existing_renewable_generators", "parameter_in_model", 4),
                ("candidate_renewable_generators", "parameter_in_model", 4),
                ("storage", "parameter_in_model", 0),
                ("existing_storage", "parameter_in_model", 0),
                ("candidate_storage", "parameter_in_model", 0),
            ]

            def _row_for(metric, category):
                matches = df[(df["metric"] == metric) & (df["category"] == category)]
                self.assertEqual(
                    len(matches),
                    1,
                    msg=f"Expected exactly one row for metric='{metric}', category='{category}'. "
                    f"Found {len(matches)}.",
                )
                return matches.iloc[0]

            # Perform the numeric assertions
            for metric, category, expected in expected_values:
                row = _row_for(metric, category)
                actual = row["value"]
                if isinstance(expected, float):
                    # Allow a tolerance for floating‑point rounding
                    self.assertAlmostEqual(
                        actual,
                        expected,
                        places=2,
                        msg=f"Metric '{metric}' (category={category}) value mismatch: "
                        f"expected {expected}, got {actual}",
                    )
                else:
                    # Integer values have an exact match
                    self.assertEqual(
                        actual,
                        expected,
                        msg=f"Metric '{metric}' (category={category}) value mismatch: "
                        f"expected {expected}, got {actual}",
                    )

    def test_save_rep_period_info(self):
        # Test that the weight and durations of each representative
        # period are saved. The two periods (2 and 3 hours) have equal
        # user weights, so each gets 8760 / (2 + 3) = 1752.
        sol_object = ExpansionPlanningSolution()

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            mod_object = get_solved_variable_length_model(temp_dir)
            results_dir = sol_object.create_results_directory(temp_dir / "results")

            sol_object.save_results_in_json_files(
                mod_object,
                results_dir,
                value_threshold=1e-3,
            )

            with open(Path(results_dir) / "rep_period_info.json", "r") as f:
                rep_info = json.load(f)

        self.assertEqual(set(rep_info), {"1", "2"})
        self.assertEqual(rep_info["1"]["date"], "2020-01-28 00:00")
        self.assertEqual(rep_info["2"]["date"], "2020-07-05 00:00")
        self.assertAlmostEqual(rep_info["1"]["weight"], 1)
        self.assertAlmostEqual(rep_info["2"]["weight"], 1)
        self.assertEqual(rep_info["1"]["duration_hr"], 2)
        self.assertEqual(rep_info["2"]["duration_hr"], 3)
        self.assertEqual(
            rep_info["2"]["commitment_duration_hr"], {"1": 1, "2": 1, "3": 1}
        )
        self.assertEqual(
            rep_info["2"]["dispatch_duration_hr"],
            {"1": {"1": 1.0}, "2": {"1": 1.0}, "3": {"1": 1.0}},
        )

    def test_saved_results_contain_only_dispatch_variables(self):
        # Test that generation, curtailment, load shed, and reserves
        # files only contain dispatch-level variables, e.g., not the
        # renewableCurtailmentInvestment cost variable.
        mod_object = get_solved_model()
        sol_object = ExpansionPlanningSolution()

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            results_dir = sol_object.create_results_directory(temp_dir / "results")

            sol_object.save_results_in_json_files(
                mod_object,
                results_dir,
                value_threshold=1e-3,
            )

            saved = {}
            for name in ["generation", "curtailment", "load_shed", "reserves"]:
                with open(Path(results_dir) / f"{name}.json", "r") as f:
                    saved[name] = json.load(f)

        self.assertTrue(saved["generation"])
        for name, data in saved.items():
            for key in data:
                with self.subTest(file=name, key=key):
                    self.assertIn(".dispatchPeriod[", key)
                    self.assertNotIn("Investment", key)
                    self.assertNotIn("Reactive", key)

    def test_create_analysis_weighted_energy_by_stage(self):
        # Test that create_analysis reports annual energy per stage as
        # the sum of MW * period duration * representative period
        # weight, for representative periods of different durations.
        sol_object = ExpansionPlanningSolution()

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            mod_object = get_solved_variable_length_model(temp_dir)
            results_dir = sol_object.create_results_directory(temp_dir / "results")

            sol_object.save_results_in_json_files(
                mod_object,
                results_dir,
                value_threshold=1e-3,
            )
            outputs, metrics_df = sol_object.create_analysis(
                results_path=results_dir,
                save_csv=False,
            )

            saved = {}
            for name in ["generation", "loads", "rep_period_info"]:
                with open(Path(results_dir) / f"{name}.json", "r") as f:
                    saved[name] = json.load(f)

        # Compute the expected values directly from the saved files.
        # All commitment and dispatch periods are 1 hour long.
        weights = {
            int(rep): info["weight"] for rep, info in saved["rep_period_info"].items()
        }

        expected_generation = {1: 0.0, 2: 0.0}
        expected_peak_generation = {1: 0.0, 2: 0.0}
        generation_by_period = {}
        for key, mw in saved["generation"].items():
            match = re.match(
                r"investmentStage\[(\d+)\]\.representativePeriod\[(\d+)\]"
                r"\.commitmentPeriod\[(\d+)\]\.dispatchPeriod\[(\d+)\]",
                key,
            )
            stage, rep, com, disp = (int(i) for i in match.groups())
            expected_generation[stage] += mw * 1.0 * weights[rep] / 1000
            period = (stage, rep, com, disp)
            generation_by_period[period] = generation_by_period.get(period, 0.0) + mw
        for (stage, _, _, _), total_mw in generation_by_period.items():
            expected_peak_generation[stage] = max(
                expected_peak_generation[stage], total_mw / 1000
            )

        expected_load = {1: 0.0, 2: 0.0}
        for key, mw in saved["loads"].items():
            match = re.match(
                r"investmentStage\[(\d+)\]\.representativePeriod\[(\d+)\]", key
            )
            stage, rep = (int(i) for i in match.groups())
            expected_load[stage] += mw * 1.0 * weights[rep] / 1000

        for stage in [1, 2]:
            with self.subTest(stage=stage):
                self.assertGreater(outputs["total_generation_gwh"][stage], 0)
                self.assertAlmostEqual(
                    outputs["total_generation_gwh"][stage],
                    expected_generation[stage],
                    places=6,
                )
                self.assertAlmostEqual(
                    outputs["peak_generation_gw"][stage],
                    expected_peak_generation[stage],
                    places=6,
                )
                self.assertAlmostEqual(
                    outputs["total_load_gwh"][stage], expected_load[stage], places=6
                )

        # The metrics table has one total_generation row per stage.
        generation_rows = metrics_df[metrics_df["metric"] == "total_generation"]
        self.assertEqual(sorted(generation_rows["stage"]), [1, 2])
        self.assertTrue((generation_rows["units"] == "GWh/yr").all())

    def test_read_day_results_variable_length(self):
        # Test read_day_results for representative periods of
        # different durations and for the second investment stage.
        sol_object = ExpansionPlanningSolution()
        rep_days = ["2020-01-28 00:00", "2020-07-05 00:00"]

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            mod_object = get_solved_variable_length_model(temp_dir)
            results_dir = sol_object.create_results_directory(temp_dir / "results")

            sol_object.save_results_in_json_files(
                mod_object,
                results_dir,
                value_threshold=1e-3,
            )
            sol_object.gen_uid_to_type = sol_object.read_json(
                Path(results_dir) / "gen_uid_to_type.json"
            )
            sol_object.create_stackgraph(results_dir, rep_days, savefig=False)

            # The 2-hour and 3-hour periods have 2 and 3 plotted points
            # in each stage.
            self.assertEqual(
                sol_object.block_ends[(1, 1)] - sol_object.block_starts[(1, 1)], 2
            )
            self.assertEqual(
                sol_object.block_ends[(2, 2)] - sol_object.block_starts[(2, 2)], 3
            )

            # Last hour of the 3-hour period in stage 2
            hour_result = sol_object.read_day_results(
                rep_days=rep_days,
                target_day="2020-07-05 00:00",
                target_hour=2,
                results_path=results_dir,
                stage=2,
            )
            flat_idx = sol_object.block_starts[(2, 2)] + 2
            self.assertEqual(hour_result["stage"], 2)
            self.assertEqual(sol_object.time_periods[flat_idx][:2], (2, 2))
            self.assertAlmostEqual(
                hour_result["load_mw"], sol_object.loads_trace[flat_idx]
            )

            # The whole 3-hour period (target_hour=None) sums its 3
            # points.
            period_result = sol_object.read_day_results(
                rep_days=rep_days,
                target_day="2020-07-05 00:00",
                results_path=results_dir,
                stage=2,
            )
            start = sol_object.block_starts[(2, 2)]
            self.assertEqual(period_result["hour"], "all")
            self.assertAlmostEqual(
                period_result["load_mw"],
                sum(sol_object.loads_trace[start : start + 3]),
            )

            # Hour 2 is past the end of the 2-hour period.
            with self.assertRaises(ValueError):
                sol_object.read_day_results(
                    rep_days=rep_days,
                    target_day="2020-01-28 00:00",
                    target_hour=2,
                    results_path=results_dir,
                )

            # Stage 3 does not exist.
            with self.assertRaises(ValueError):
                sol_object.read_day_results(
                    rep_days=rep_days,
                    target_day="2020-01-28 00:00",
                    target_hour=0,
                    results_path=results_dir,
                    stage=3,
                )
