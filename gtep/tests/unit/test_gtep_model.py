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
import pytest
from pathlib import Path

import pyomo.common.unittest as unittest
from pyomo.environ import ConcreteModel, SolverFactory, value, LogicalConstraint
from pyomo.environ import check_optimal_termination
from pyomo.environ import units as u
from pyomo.environ import TransformationFactory
from pyomo.util.check_units import (
    assert_units_consistent,
    _component_data_handlers,
    assert_units_equivalent,
)
from pyomo.common.tempfiles import TempfileManager

from gtep.gtep_model import ExpansionPlanningModel
from gtep.tests.unit.utils_for_testing import create_data, create_model
from egret.data.model_data import ModelData

curr_dir = Path(__file__).resolve().parent
Bus5_case_path = (curr_dir / ".." / ".." / "data" / "5bus").resolve()
Texas123_case_path = (curr_dir / ".." / ".." / "data" / "123_Bus_Resil_Week").resolve()


@pytest.fixture
def patch_unit_handlers():
    # This is a temporary hack to get the unit consistency tests working.
    # This disables units checking on LogicalConstraints. This code can be
    # deleted once a units checker for LogicalConstraints is added to Pyomo
    if LogicalConstraint in _component_data_handlers:
        print(
            "Warning: Found a unit checker for LogicalConstraints. This testing hack "
            "can likely be removed."
        )
        yield
    else:
        _component_data_handlers[LogicalConstraint] = None
        yield
        _component_data_handlers.pop(LogicalConstraint)


@pytest.mark.usefixtures("patch_unit_handlers")
class TestGTEP(unittest.TestCase):
    def test_model_init(self):
        # Test that the ExpansionPlanningModel object can read a default dataset and init
        # properly with default values, including building a Pyomo.ConcreteModel object
        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 3,
                "num_commit": 24,
                "num_dispatch": 4,
                "duration_representative_period": 24,
            },
        )
        self.assertIsInstance(modObject, ExpansionPlanningModel)
        self.assertIsInstance(modObject.model, ConcreteModel)
        self.assertEqual(modObject.stages, 1)
        self.assertEqual(modObject.formulation, None)
        self.assertIsInstance(modObject.model.md, ModelData)
        self.assertEqual(modObject.num_reps, 3)
        self.assertEqual(modObject.num_commit, {1: 24, 2: 24, 3: 24})
        self.assertEqual(
            modObject.num_dispatch,
            {
                1: {i: 4 for i in range(1, 25)},
                2: {i: 4 for i in range(1, 25)},
                3: {i: 4 for i in range(1, 25)},
            },
        )
        self.assertEqual(
            modObject.duration_representative_period, {1: 24, 2: 24, 3: 24}
        )
        self.assertEqual(
            modObject.duration_commitment,
            {
                1: {i: 1 for i in range(1, 25)},
                2: {i: 1 for i in range(1, 25)},
                3: {i: 1 for i in range(1, 25)},
            },
        )
        self.assertEqual(
            modObject.duration_dispatch,
            {
                1: {com: {disp: 15 for disp in range(1, 5)} for com in range(1, 25)},
                2: {com: {disp: 15 for disp in range(1, 5)} for com in range(1, 25)},
                3: {com: {disp: 15 for disp in range(1, 5)} for com in range(1, 25)},
            },
        )

        # Test that the ExpansionPlanningModel object can read a default dataset and init
        # properly with non-default values
        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 4,
                "num_commit": 12,
                "num_dispatch": 12,
                "duration_representative_period": 12,
            },
        )
        self.assertIsInstance(modObject, ExpansionPlanningModel)
        self.assertIsInstance(modObject.model, ConcreteModel)
        self.assertEqual(modObject.stages, 2)
        self.assertEqual(modObject.formulation, None)
        self.assertIsInstance(modObject.model.md, ModelData)
        self.assertEqual(modObject.num_reps, 4)
        self.assertEqual(modObject.num_commit, {1: 12, 2: 12, 3: 12, 4: 12})
        self.assertEqual(
            modObject.num_dispatch,
            {
                1: {i: 12 for i in range(1, 13)},
                2: {i: 12 for i in range(1, 13)},
                3: {i: 12 for i in range(1, 13)},
                4: {i: 12 for i in range(1, 13)},
            },
        )
        self.assertEqual(
            modObject.duration_representative_period, {1: 12, 2: 12, 3: 12, 4: 12}
        )
        self.assertEqual(
            modObject.duration_commitment,
            {
                1: {i: 1 for i in range(1, 13)},
                2: {i: 1 for i in range(1, 13)},
                3: {i: 1 for i in range(1, 13)},
                4: {i: 1 for i in range(1, 13)},
            },
        )
        self.assertEqual(
            modObject.duration_dispatch,
            {
                1: {com: {disp: 5 for disp in range(1, 13)} for com in range(1, 13)},
                2: {com: {disp: 5 for disp in range(1, 13)} for com in range(1, 13)},
                3: {com: {disp: 5 for disp in range(1, 13)} for com in range(1, 13)},
                4: {com: {disp: 5 for disp in range(1, 13)} for com in range(1, 13)},
            },
        )

        # We have expansion blocks and they are where and what we think they are
        expansion_blocks = modObject.model.component("investmentStage")
        self.assertEqual(len(expansion_blocks), 2)
        self.assertIs(modObject.model.investmentStage, expansion_blocks)

        # Each expansion block has 4 representative period blocks also, and they make sense
        # Well, at least the first expansion block

        representative_blocks_1 = expansion_blocks[1].component("representativePeriod")
        self.assertEqual(len(representative_blocks_1), 4)
        for p in modObject.model.representativePeriods:
            self.assertIs(
                expansion_blocks[1].representativePeriod[p], representative_blocks_1[p]
            )

        # First representative block should have commitment blocks...
        # As many as it has commitment periods assigned...
        # These may be not the most ideal comparisons
        commitment_block_q = representative_blocks_1[1].component("commitmentPeriod")
        self.assertEqual(
            len(commitment_block_q), len(representative_blocks_1[1].commitmentPeriods)
        )

        dispatch_block_1 = commitment_block_q[1].component("dispatchPeriod")
        self.assertEqual(
            len(dispatch_block_1), len(commitment_block_q[1].dispatchPeriods)
        )

    def test_model_unit_consistency(self):
        # Test that the ExpansionPlanningModel has consistent units and spot check that
        # components have their expected units
        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 2,
                "num_commit": 2,
                "num_dispatch": 2,
                "duration_representative_period": 2,
            },
        )
        m = modObject.model

        # Check for consistent units
        assert_units_consistent(m)

        # Check that subset of model components have expected units
        m_inv = m.investmentStage[1]
        m_rep_period = m_inv.representativePeriod[1]
        m_commit = m_rep_period.commitmentPeriod[1]
        m_disp = m_commit.dispatchPeriod[1]

        assert_units_equivalent(m_rep_period.representativePeriodLength, u.h)
        assert_units_equivalent(m_commit.commitmentPeriodLength, u.h)
        assert_units_equivalent(m_disp.dispatchPeriodLength, u.min)
        assert_units_equivalent(m.renewable_capacity_enforcement[1, "10_PV"].expr, u.MW)
        assert_units_equivalent(m_inv.renewable_curtailment_cost.expr, u.USD)
        assert_units_equivalent(m_disp.flow_balance["bus1"].expr, u.MW)
        assert_units_equivalent(m.rampUpRates, u.MW / u.min)
        for gen in m.generators:
            assert_units_equivalent(
                m.generatorInvestmentCost[gen, m_inv.year], u.USD / u.MW
            )
            assert_units_equivalent(
                m.generatorFixedCost[gen, m_inv.year], u.USD / u.h / u.MW
            )
            assert_units_equivalent(
                m.generatorVariableCost[gen, m_inv.year], u.USD / u.h / u.MW
            )
        assert_units_equivalent(m_disp.spinningReserve, u.MW)
        assert_units_equivalent(
            m_commit.genOn["3_CT"].operating_limit_min[1].expr,
            u.MW,
        )
        assert_units_equivalent(
            m_commit.genOn["4_STEAM"].max_spinning_reserve[1].expr,
        )

    def test_solve_bigm_and_scale_loads_false(self):
        # Solve the debug model as is
        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 1,
                "num_commit": 24,
                "num_dispatch": 1,
                "duration_representative_period": 24,
            },
            prescient_data_args={
                "representative_dates": ["2020-01-28 00:00"],
                "apply_weights_to_full_year": False,
            },
            config={
                "scale_loads": False,
            },
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        TransformationFactory("gdp.bound_pretransformation").apply_to(modObject.model)
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # previous successful objective values: 9207.95, 6078.86, 531860.15, 531883.43, 7977055.4,
        # 7977055.4, 7977150.30, 6986122.88, 7118266.88, 27944303.09, 28076447.10, 27944303.10, 29483643.26
        # 29615787.26, 29628029.26, 29653650.99, 29483172.79
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            16.57722, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_no_investment_and_scale_loads_false(self):
        # Solve the debug model with no investment
        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 1,
                "num_commit": 24,
                "num_dispatch": 1,
                "duration_representative_period": 24,
            },
            prescient_data_args={
                "representative_dates": ["2020-01-28 00:00"],
                "apply_weights_to_full_year": False,
            },
            config={
                "include_investment": False,
                "scale_loads": False,
            },
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        TransformationFactory("gdp.bound_pretransformation").apply_to(modObject.model)
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # previous successful objective values: 531860.15, 531883.43, 7977055.4, 7977055.4,
        # 7977150.30, 6986122.88, 7977169.84, 27944303.09, 31908490.95, 31908561.39
        # 31908498.69, 33109380.55, 33108841.92
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            525.50243, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_with_cost_data_and_commitment(self):
        # Test ExpansionPlanningModel with cost data
        # This model originated from driver_esr.py
        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 2,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 6,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": True,
                "transmission": True,
                "storage": False,
                "flow_model": "DC",
                "hydro_advanced": False,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
            prescient_data_args={
                "apply_weights_to_full_year": False,
            },
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # Check that no thermal generator goes directly from off to on or
        # from on to off (it must start up or shut down in between)
        m = modObject.model

        # Ensure that no commitment period goes from on -> off or off -> on; these should
        # all pass through the shutdown or startup variables first
        def in_state(comm_block, state, gen):
            return value(getattr(comm_block, state)[gen].binary_indicator_var) > 0.5

        for stage in m.stages:
            for rep_block in m.investmentStage[stage].representativePeriod.values():
                periods = list(rep_block.commitmentPeriods)
                for prev, curr in zip(periods, periods[1:]):
                    prev_block = rep_block.commitmentPeriod[prev]
                    curr_block = rep_block.commitmentPeriod[curr]
                    for gen in m.thermalGenerators:
                        for prev_state, curr_state in [
                            ("genOff", "genOn"),
                            ("genOn", "genOff"),
                        ]:
                            self.assertFalse(
                                in_state(prev_block, prev_state, gen)
                                and in_state(curr_block, curr_state, gen),
                                msg=f"{gen}: {prev_state} -> {curr_state} "
                                f"in commitment period {curr}",
                            )

        # previous successful objective values: 1524581869.89,
        # 779334165.7, 779344643.1, 779486340.91, 776765960.70,
        # 779494096.65, 723494956.65, 779494096.65, 779518592.60,
        # 779495688.36, 809995020.40 809990529.194, 779489272.81
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            725160175.65, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_with_cost_data_and_no_commitment(self):

        # This test verifies that the expansion planning model can be
        # built and solved using preprocessed cost data when unit
        # commitment is disabled. The test also checks unit
        # consistency and validates the resulting objective value
        # against an expected benchmark.

        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 2,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 6,
            },
            config={
                "include_investment": True,
                "include_commitment": False,
                "include_redispatch": True,
                "scale_loads": True,
                "transmission": True,
                "storage": False,
                "flow_model": "DC",
                "hydro_advanced": False,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
            prescient_data_args={
                "apply_weights_to_full_year": False,
            },
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # previous successful objective values: 1524533561.02, 926187704.4, 926194856.96,
        # 923474476.75, 926202612.69, 870203472.69, 723494956.65, 870593510.10, 809809257.84
        # 809801506.94, 779456658.16
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            725127561.00, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_with_cost_data_and_weights(self):

        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 12,
                "num_commit": 1,
                "num_dispatch": 1,
                "duration_representative_period": 1,
            },
            prescient_data_args={
                "representative_dates": [
                    "2020-01-01 00:00",
                    "2020-02-01 00:00",
                    "2020-03-01 00:00",
                    "2020-04-01 00:00",
                    "2020-05-01 00:00",
                    "2020-06-01 00:00",
                    "2020-07-01 00:00",
                    "2020-08-01 00:00",
                    "2020-09-01 00:00",
                    "2020-10-01 00:00",
                    "2020-11-01 00:00",
                    "2020-12-01 00:00",
                ],
                "representative_weights": {
                    "2020-01-01 00:00": 31,
                    "2020-02-01 00:00": 28,
                    "2020-03-01 00:00": 31,
                    "2020-04-01 00:00": 30,
                    "2020-05-01 00:00": 31,
                    "2020-06-01 00:00": 30,
                    "2020-07-01 00:00": 31,
                    "2020-08-01 00:00": 31,
                    "2020-09-01 00:00": 30,
                    "2020-10-01 00:00": 31,
                    "2020-11-01 00:00": 30,
                    "2020-12-01 00:00": 31,
                },
                "apply_weights_to_full_year": False,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": True,
                "transmission": True,
                "storage": False,
                "flow_model": "DC",
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # Previous values: 8584301655.08, 3545283964.22,
        # 3359204716.88, 3487926967.61, 13435364152.91,
        # 13573783610.18, 13435364152.91, 13960195443.17,
        # 14088696127.38 14096928573.71, 14098177616.52,
        # 13602265546.78
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            13437045305.34, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_period_structure_from_scalars(self):
        # Test period structure dictionary created using the provided
        # scalars
        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 2,
                "num_commit": 3,
                "num_dispatch": 4,
                "duration_representative_period": 3,
            },
        )

        # Assert that all values are as expected
        self.assertEqual(modObject.num_commit[1], 3)
        self.assertEqual(modObject.num_dispatch[2][3], 4)
        self.assertEqual(modObject.duration_representative_period[1], 3)
        self.assertEqual(modObject.duration_commitment[1][2], 1)
        self.assertEqual(modObject.duration_dispatch[2][3][4], 15)

        # Test custom period structure dictionary with irregular
        # values.
        period_dict = {
            "number_representative": 2,
            "number_commitment": {1: 2, 2: 3},
            "number_dispatch": {1: {1: 3, 2: 2}, 2: {1: 2, 2: 3, 3: 2}},
            "duration_representative_period": {1: 24, 2: 18},
            "duration_commitment": {1: {1: 12, 2: 12}, 2: {1: 6, 2: 6, 3: 6}},
            "duration_dispatch": {
                1: {1: {1: 360, 2: 180, 3: 180}, 2: {1: 360, 2: 360}},
                2: {
                    1: {1: 180, 2: 180},
                    2: {1: 120, 2: 120, 3: 120},
                    3: {1: 180, 2: 180},
                },
            },
        }

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            json_path = temp_dir / "test_custom_period_structure.json"
            with open(json_path, "w") as f:
                json.dump(period_dict, f, indent=2)

            # Test that the model correctly reads and assigns the
            # custom period structure values. For this, we instantiate
            # the model using the temp .json file.
            modObject = create_model(
                planning_data_args={
                    "period_structure_json_file": str(json_path),
                },
            )

            # Assert that we have the correct reading of the structure
            self.assertEqual(modObject.num_reps, 2)
            self.assertEqual(modObject.num_commit[2], 3)
            self.assertEqual(modObject.num_dispatch[2][2], 3)
            self.assertEqual(modObject.duration_commitment[2][2], 6)
            self.assertEqual(modObject.duration_dispatch[2][2][3], 120)
            self.assertEqual(modObject.duration_representative_period[2], 18)
            self.assertEqual(modObject.duration_dispatch[1][1][2], 180)
            self.assertEqual(modObject.duration_commitment[1][2], 12)

    def test_period_structure_consistency_errors(self):

        # Check that a consistency error is raised if
        # commitment/dispatch period durations do not sum to the
        # representative/commitment period duration when loading from
        # a .json file.  The test first creates and writes the .json
        # file, then checks for the error.
        period_dict = {
            "number_representative": 2,
            "number_commitment": {"1": 6, "2": 6},
            "number_dispatch": {
                "1": {"1": 4, "2": 4, "3": 4, "4": 4, "5": 4, "6": 4},
                "2": {"1": 4, "2": 4, "3": 4, "4": 4, "5": 4, "6": 4},
            },
            "duration_representative_period": {"1": 6, "2": 6},
            "duration_commitment": {
                "1": {"1": 1.0, "2": 1.0, "3": 1.0, "4": 1.0, "5": 1.0, "6": 3.0},
                "2": {"1": 1.0, "2": 1.0, "3": 2.0, "4": 1.0, "5": 1.0, "6": 1.0},
            },
            "duration_dispatch": {
                "1": {
                    "1": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "2": {"1": 25.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "3": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "4": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "5": {"1": 15.0, "2": 15.0, "3": 5.0, "4": 15.0},
                    "6": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                },
                "2": {
                    "1": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "2": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "3": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "4": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "5": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                    "6": {"1": 15.0, "2": 15.0, "3": 15.0, "4": 15.0},
                },
            },
        }

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            json_path = temp_dir / "test_consistency_errors_period_structure.json"
            with open(json_path, "w") as f:
                json.dump(period_dict, f, indent=2)

            # Create the data object using the temporary period
            # structure file, but do not instantiate the model.
            dataObject, dataProcessingObject = create_data(
                planning_data_args={
                    "period_structure_json_file": str(json_path),
                },
            )

            # Assert that the sum of commitment durations (20hr) does
            # not match the representative period duration (18hr)
            with self.assertRaises(ValueError) as cm:
                ExpansionPlanningModel(data=dataObject, cost_data=dataProcessingObject)

            self.assertIn(
                "Period structure consistency check failed:\n\nERROR: Found "
                "(2) mismatches for commitment period duration:",
                str(cm.exception),
            )

    def test_variable_length_representative_periods(self):
        # A 24-hour and a 48-hour representative period with equal
        # user weights should occur equally often, so each gets a
        # weight of 8760 / (24 + 48) and the 48-hour period covers
        # 2/3 of the year's hours.
        period_dict = {
            "number_representative": 2,
            "number_commitment": {1: 24, 2: 48},
            "number_dispatch": {
                1: {com: 1 for com in range(1, 25)},
                2: {com: 1 for com in range(1, 49)},
            },
            "duration_representative_period": {1: 24, 2: 48},
            "duration_commitment": {
                1: {com: 1 for com in range(1, 25)},
                2: {com: 1 for com in range(1, 49)},
            },
            "duration_dispatch": {
                1: {com: {1: 60} for com in range(1, 25)},
                2: {com: {1: 60} for com in range(1, 49)},
            },
        }

        with TempfileManager.new_context() as tempfile:
            temp_dir = Path(tempfile.mkdtemp())
            json_path = temp_dir / "test_variable_length_period_structure.json"
            with open(json_path, "w") as f:
                json.dump(period_dict, f, indent=2)

            modObject = create_model(
                planning_data_args={
                    "stages": 1,
                    "period_structure_json_file": str(json_path),
                },
                prescient_data_args={
                    "representative_dates": [
                        "2020-01-28 00:00",
                        "2020-07-05 00:00",
                    ],
                    "representative_weights": {
                        "2020-01-28 00:00": 1,
                        "2020-07-05 00:00": 1,
                    },
                },
            )

            m = modObject.model
            self.assertAlmostEqual(value(m.weights[1]), 121.666667, places=5)
            self.assertAlmostEqual(value(m.weights[2]), 121.666667, places=5)

            rep_blocks = m.investmentStage[1].representativePeriod
            self.assertEqual(value(rep_blocks[1].representativePeriodLength), 24)
            self.assertEqual(value(rep_blocks[2].representativePeriodLength), 48)
            self.assertEqual(len(rep_blocks[1].commitmentPeriods), 24)
            self.assertEqual(len(rep_blocks[2].commitmentPeriods), 48)

            # Hours covered by each period: weight * duration
            hours_1 = value(m.weights[1]) * 24
            hours_2 = value(m.weights[2]) * 48
            self.assertAlmostEqual(hours_1 + hours_2, 8760)
            self.assertAlmostEqual(hours_2 / (hours_1 + hours_2), 2 / 3)

    def test_with_cost_data_and_hydro(self):
        # This test verifies that the expansion planning model can be
        # built and solved using preprocessed cost data with advanced
        # hydropower enabled. The test also checks unit consistency
        # and validates the resulting objective value against an
        # expected benchmark.
        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 2,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 2,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": True,
                "transmission": True,
                "storage": False,
                "flow_model": "transport",
                "hydro_advanced": True,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
            prescient_data_args={
                "apply_weights_to_full_year": False,
            },
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # Previous values: 779418083.72, 767038945.08, 767708848.64,
        # 255902949.54, 241142049.55, 255902949.55 255908867.70,
        # 255903177.76, 259808297.97, 259828529.17
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            246246315.28, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_with_cost_data_and_hydro_budgeted(self):
        # This test verifies that the expansion planning model can be
        # built and solved using preprocessed cost data with advanced
        # hydropower and hydro energy budgets enabled. The hydro minimum
        # output and inflow budgets come from DAY_AHEAD_hydro_min.csv and
        # DAY_AHEAD_hydro_budget.csv in the 5-bus case. Commitment
        # periods are 1 hour long to match the hourly hydro files.

        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 2,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 2,
            },
            prescient_data_args={
                "representative_dates": ["2020-04-23 00:00", "2020-05-12 00:00"],
                "apply_weights_to_full_year": False,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": True,
                "transmission": True,
                "storage": False,
                "flow_model": "CP",
                "hydro_advanced": True,
                "hydro_budgeted": True,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
        )

        modObject.create_model()

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)
        self.assertTrue(check_optimal_termination(modObject.results))

        # Previous objective values: 140691801.64
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            140621134.67, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

        # Check that, over each representative period, hydro generation
        # plus spill equals the inflow budget, with no negative spill
        m = modObject.model
        for stage in m.stages:
            b_inv = m.investmentStage[stage]
            for rep in b_inv.representativePeriods:
                b_rep = b_inv.representativePeriod[rep]
                for gen in m.hydroGenerators:
                    generated = value(b_rep.hydroEnergyGenerated[gen])
                    spill = value(b_rep.hydroSpill[gen])
                    budget = value(b_rep.hydroEnergyBudget[gen])
                    self.assertGreaterEqual(spill, -1e-6)
                    self.assertAlmostEqual(generated + spill, budget, places=4)

    def test_Texas123_case(self):

        modObject = create_model(
            input_data_path=Texas123_case_path,
            planning_data_args={
                "stages": 1,
                "num_reps": 4,
                "num_commit": 2,
                "num_dispatch": 1,
                "duration_representative_period": 2,
            },
            prescient_data_args={
                "representative_dates": [
                    "2019-01-28 00:00",
                    "2019-04-23 00:00",
                    "2019-07-05 00:00",
                    "2019-10-14 00:00",
                ],
                "representative_weights": {
                    "2019-01-28 00:00": 115,
                    "2019-04-23 00:00": 95,
                    "2019-07-05 00:00": 50,
                    "2019-10-14 00:00": 105,
                },
                "apply_weights_to_full_year": False,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": False,
                "transmission": True,
                "storage": False,
                "flow_model": "transport",
            },
            use_gen_cost=False,
            use_branch_cost=False,
            use_storage_cost=False,
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        assert value(modObject.model.total_cost_objective) == pytest.approx(
            19696342600, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_Bus5_with_transport_model(self):

        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 2,
                "num_commit": 2,
                "num_dispatch": 1,
                "duration_representative_period": 2,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": False,
                "transmission": True,
                "storage": False,
                "flow_model": "transport",
                "hydro_advanced": True,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # Previous values: 241142049.55, 255902949.55, 255902380.68,
        # 255902630.95, 255923478.54, 259828529.17
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            28985714.13, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_with_cost_data_from_csv_files(self):
        # This test verifies that the expansion planning model can be
        # built and solved using cost data from the input data .csv
        # files.

        modObject = create_model(
            planning_data_args={
                "stages": 2,
                "num_reps": 4,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 6,
            },
            prescient_data_args={
                "representative_dates": [
                    "2020-01-28 00:00",
                    "2020-04-23 00:00",
                    "2020-07-05 00:00",
                    "2020-10-14 00:00",
                ],
                "representative_weights": {
                    "2020-01-28 00:00": 115,
                    "2020-04-23 00:00": 95,
                    "2020-07-05 00:00": 50,
                    "2020-10-14 00:00": 105,
                },
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": False,
                "transmission": True,
                "storage": False,
                "flow_model": "DC",
                "hydro_advanced": False,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # Previous values (with storage=True): 125950815.36,
        # 126029173.22, (with storage=False) 9603914.08, 9778744.84,
        # 20177781.05, 9778744.84 9781678.45, 39126713.80
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            33235734.28, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_Bus5_with_forecast_year_different_from_default(self):

        # This test verifies that the expansion planning model can be
        # built and solved using a forecast year different from the
        # default.
        modObject = create_model(
            planning_data_args={
                "years": [2030],
                "stages": 1,
                "num_reps": 4,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 6,
            },
            prescient_data_args={
                "representative_dates": [
                    "2020-01-28 00:00",
                    "2020-04-23 00:00",
                    "2020-07-05 00:00",
                    "2020-10-14 00:00",
                ],
                "representative_weights": {
                    "2020-01-28 00:00": 115,
                    "2020-04-23 00:00": 95,
                    "2020-07-05 00:00": 50,
                    "2020-10-14 00:00": 105,
                },
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": False,
                "transmission": True,
                "storage": False,
                "flow_model": "DC",
                "hydro_advanced": False,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)

        # Previous values: 241142049.55, 255902949.55, 255908867.70,
        # 255903177.76, 3577603.86, 3650853.17, 4889372.42,
        # 10088890.52, 4889372.42, 4890839.23, 19563356.90
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            16993389.83, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)

    def test_with_cost_data_and_storage(self):

        # Test ExpansionPlanningModel with cost data and storage. This
        # uses the same setup as test_with_cost_data_and_commitment
        # with storage turned on.
        modObject = create_model(
            planning_data_args={
                "stages": 1,
                "num_reps": 2,
                "num_commit": 6,
                "num_dispatch": 4,
                "duration_representative_period": 6,
            },
            config={
                "include_investment": True,
                "include_commitment": True,
                "include_redispatch": True,
                "scale_loads": False,
                "transmission": True,
                "storage": True,
                "flow_model": "transport",
                "hydro_advanced": False,
            },
            use_gen_cost=True,
            use_branch_cost=True,
            use_storage_cost=True,
            prescient_data_args={
                "apply_weights_to_full_year": False,
            },
        )

        # Check for consistent units
        # Note: Need to do this check before applying the GDP transformations
        assert_units_consistent(modObject.model)

        opt = SolverFactory("highs")
        if not opt.available():
            raise unittest.SkipTest("Solver not available")

        # Apply transformations to logical terms
        TransformationFactory("gdp.bigm").apply_to(modObject.model)

        modObject.results = opt.solve(modObject.model)
        self.assertTrue(check_optimal_termination(modObject.results))

        # Previous successful objective values: 779551084.11
        assert value(modObject.model.total_cost_objective) == pytest.approx(
            20238.85617, rel=1e-4
        )

        assert_units_equivalent(modObject.model.total_cost_objective.expr, u.USD)
