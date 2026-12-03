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

"""Variables and Constraints for the Representative Periods in the
Generation and Transmission Expansion Planning (GTEP) Model

"""

import pyomo.environ as pyo
from pyomo.environ import units as u
from math import ceil
import gtep.model_library.hydropower_generation as hydro


def add_time_links(b: pyo.Block):
    """
    :param b:           Representative period block
    """
    m = b.model()

    b.commitDispatchPairs = pyo.Set(
        initialize=[
            (c, d)
            for c in b.commitmentPeriods
            for d in b.commitmentPeriod[c].dispatchPeriods
        ],
        ordered=True,
        dimen=2,
    )
    b.commitDispatchPairsNotFirst = pyo.Set(
        initialize=list(b.commitDispatchPairs)[1:],
        ordered=True,
        dimen=2,
    )

    if m.config["storage"]:
        b.retainedStorageChargeLevelFromPrev = pyo.Expression(
            b.commitDispatchPairsNotFirst,
            m.storage,
            # retention rate is a % / hr, so we convert the dispatchPeriodLength
            # to hours. Retained charge level is the original charge level
            # minus the charge level times (1 - retention rate) times period length
            initialize={
                ((c, d), bat): (
                    b.commitmentPeriod[b.commitDispatchPairs.prev((c, d))[0]]
                    .dispatchPeriod[b.commitDispatchPairs.prev((c, d))[1]]
                    .storageChargeLevel[bat]
                    - b.commitmentPeriod[b.commitDispatchPairs.prev((c, d))[0]]
                    .dispatchPeriod[b.commitDispatchPairs.prev((c, d))[1]]
                    .storageChargeLevel[bat]
                    * (1 / u.hr - m.storageRetentionRate[bat])
                    * u.convert(
                        b.commitmentPeriod[b.commitDispatchPairs.prev((c, d))[0]]
                        .dispatchPeriod[b.commitDispatchPairs.prev((c, d))[1]]
                        .dispatchPeriodLength,
                        u.hr,
                    )
                )
                for (c, d) in b.commitDispatchPairsNotFirst
                for bat in m.storage
            },
        )


def add_representative_period_variables(b, rep_per):
    # [ESR WIP: This variable is never used. Should we remove it?]
    m = b.model()
    b.renewableSurplusRepresentative = pyo.Var(
        within=pyo.Reals, initialize=0, units=u.USD
    )

    if m.config["advanced_hydro"]:
        hydro.add_representative_hydropower(b, rep_per)


def add_representative_period_logical_constraints(b, rep_per):
    m = b.model()
    i_p = b.parent_block()

    def ramp_rate_fraction(
        b,
        ramp_rate_mw_per_min,
        commitmentPeriod,
        thermalGen,
    ):
        """This function converts ramp rate from MW/min to fraction of
        capacity per commitment period.

        If thermal capacity is zero, return 1 to avoid division by
        zero and represent no additional ramping restriction.

        """

        thermal_capacity_mw = m.thermalCapacity[thermalGen]

        if pyo.value(thermal_capacity_mw) == 0:
            return 1

        commitment_duration_hr = b.commitmentPeriod[
            commitmentPeriod
        ].commitmentPeriodLength
        commitment_duration_min = pyo.units.convert(
            commitment_duration_hr,
            to_units=u.minutes,
        )

        return pyo.value(
            ramp_rate_mw_per_min * commitment_duration_min / thermal_capacity_mw
        )

    commitment_periods = list(b.commitmentPeriods)
    num_commitment_periods = len(commitment_periods)

    # With cyclic commitment, the representative period is assumed to
    # repeat, so the last commitment period comes before the first one.
    # A single commitment period has nothing to link to.
    cyclic = m.config["include_cyclic_commitment"] and num_commitment_periods > 1

    def previous_periods(commitmentPeriod, num_periods):
        """Return up to num_periods commitment periods before
        commitmentPeriod, most recent first.

        Without cyclic commitment, the list stops at the first commitment
        period. With cyclic commitment, it wraps around to the last
        commitment period, and holds at most num_commitment_periods - 1
        periods so that no period is counted twice.

        `num_periods` argument is the minimum up or down time 
        """
        idx = commitment_periods.index(commitmentPeriod)
        if cyclic:
            # cyclic loop sback around in reverse order
            # so if commitmentPeriod = 2 then idx = 1; if 
            # num_commitment_periods = 8 and num_periods = 4,
            # then commitmentPeriod =2 returns the commitment periods
            # indexed by the set [1, 0, 7, 6]
            num_periods = min(num_periods, num_commitment_periods - 1)
            return [
                commitment_periods[(idx - k) % num_commitment_periods]
                for k in range(1, num_periods + 1)
            ]
        num_periods = min(num_periods, idx)
        return [commitment_periods[idx - k] for k in range(1, num_periods + 1)]

    def gen_state(commitmentPeriod, state, thermalGen):
        """Return the indicator variable of a generator state disjunct
        (genOn, genStartup, genShutdown, or genOff) in a commitment
        period."""
        return getattr(b.commitmentPeriod[commitmentPeriod], state)[
            thermalGen
        ].indicator_var

    # [TODO: The required numbers of periods below need to be updated
    # for variable length commitment periods. Do this by (pre)
    # processing the set of commitment periods for req_shutdown_periods.]
    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_shutdown(b, commitmentPeriod, thermalGen):
        req_shutdown_periods = ceil(
            1
            / ramp_rate_fraction(
                b, m.rampDownRates[thermalGen], commitmentPeriod, thermalGen
            )
        )
        prev_periods = previous_periods(commitmentPeriod, req_shutdown_periods)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return (
            pyo.atmost(
                req_shutdown_periods - 1,
                [gen_state(c, "genShutdown", thermalGen) for c in prev_periods],
            )
            .land(gen_state(prev_periods[0], "genShutdown", thermalGen))
            .implies(gen_state(commitmentPeriod, "genShutdown", thermalGen))
        )

    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_off_after_shutdown(b, commitmentPeriod, thermalGen):
        # Must match req_shutdown_periods in consistent_commitment_shutdown.
        # If the two differ, a generator in shutdown is forced both to stay
        # in shutdown and to turn off, so it can never shut down.
        req_shutdown_periods = ceil(
            1
            / ramp_rate_fraction(
                b, m.rampDownRates[thermalGen], commitmentPeriod, thermalGen
            )
        )
        prev_periods = previous_periods(commitmentPeriod, req_shutdown_periods)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return (
            pyo.atleast(
                req_shutdown_periods,
                [gen_state(c, "genShutdown", thermalGen) for c in prev_periods],
            )
            .land(gen_state(prev_periods[0], "genShutdown", thermalGen))
            .implies(gen_state(commitmentPeriod, "genOff", thermalGen))
        )

    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_startup(b, commitmentPeriod, thermalGen):
        req_startup_periods = ceil(
            1
            / ramp_rate_fraction(
                b, m.rampUpRates[thermalGen], commitmentPeriod, thermalGen
            )
        )
        prev_periods = previous_periods(commitmentPeriod, req_startup_periods)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return (
            pyo.atmost(
                req_startup_periods - 1,
                [gen_state(c, "genStartup", thermalGen) for c in prev_periods],
            )
            .land(gen_state(prev_periods[0], "genStartup", thermalGen))
            .implies(gen_state(commitmentPeriod, "genStartup", thermalGen))
        )

    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_on_after_startup(b, commitmentPeriod, thermalGen):
        req_startup_periods = ceil(
            1
            / ramp_rate_fraction(
                b, m.rampUpRates[thermalGen], commitmentPeriod, thermalGen
            )
        )
        prev_periods = previous_periods(commitmentPeriod, req_startup_periods)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return (
            pyo.atleast(
                req_startup_periods,
                [gen_state(c, "genStartup", thermalGen) for c in prev_periods],
            )
            .land(gen_state(prev_periods[0], "genStartup", thermalGen))
            .implies(gen_state(commitmentPeriod, "genOn", thermalGen))
        )

    # The constraints above keep a generator in startup (shutdown) for the
    # required number of periods and then move it to on (off). The two
    # constraints below complete the allowed state transitions,
    #
    #   off      -> off or startup
    #   startup  -> startup or on      (constraints above)
    #   on       -> on or shutdown
    #   shutdown -> shutdown or off    (constraints above)
    #
    # so a generator cannot go directly from off to on (avoiding startup
    # costs) or from on to off (skipping shutdown).
    @b.LogicalConstraint(
        b.commitmentPeriods,
        m.thermalGenerators,
        doc="A generator that is off can only stay off or start up",
    )
    def consistent_commitment_off_to_startup(b, commitmentPeriod, thermalGen):
        prev_periods = previous_periods(commitmentPeriod, 1)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return gen_state(prev_periods[0], "genOff", thermalGen).implies(
            pyo.lor(
                gen_state(commitmentPeriod, "genOff", thermalGen),
                gen_state(commitmentPeriod, "genStartup", thermalGen),
            )
        )

    @b.LogicalConstraint(
        b.commitmentPeriods,
        m.thermalGenerators,
        doc="A generator that is on can only stay on or shut down",
    )
    def consistent_commitment_on_to_shutdown(b, commitmentPeriod, thermalGen):
        prev_periods = previous_periods(commitmentPeriod, 1)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return gen_state(prev_periods[0], "genOn", thermalGen).implies(
            pyo.lor(
                gen_state(commitmentPeriod, "genOn", thermalGen),
                gen_state(commitmentPeriod, "genShutdown", thermalGen),
            )
        )

    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_uptime(b, commitmentPeriod, thermalGen):
        min_up_time = int(m.md.data["elements"]["generator"][thermalGen]["min_up_time"])
        prev_periods = previous_periods(commitmentPeriod, min_up_time)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return (
            pyo.atmost(
                min_up_time - 1,
                [gen_state(c, "genOn", thermalGen) for c in prev_periods],
            )
            .land(gen_state(prev_periods[0], "genOn", thermalGen))
            .implies(gen_state(commitmentPeriod, "genOn", thermalGen))
        )

    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_downtime(b, commitmentPeriod, thermalGen):
        min_down_time = int(
            m.md.data["elements"]["generator"][thermalGen]["min_down_time"]
        )
        prev_periods = previous_periods(commitmentPeriod, min_down_time)
        if not prev_periods:
            return pyo.LogicalConstraint.Skip
        return (
            pyo.atmost(
                min_down_time - 1,
                [gen_state(c, "genOff", thermalGen) for c in prev_periods],
            )
            .land(gen_state(prev_periods[0], "genOff", thermalGen))
            .implies(gen_state(commitmentPeriod, "genOff", thermalGen))
        )

    # Add legacy equation. Check with team if we need to keep this
    # equation.
    """
    # [TODO: Is this constraint necessary?]
    @b.LogicalConstraint(b.commitmentPeriods, m.thermalGenerators)
    def consistent_commitment_shutdown_after_uptime(
        b, commitmentPeriod, thermalGen
    ):
        return (
            (
                atleast(
                    int(
                        m.md.data["elements"]["generator"][thermalGen][
                            "min_up_time"
                        ]
                    ),
                    [
                        b.commitmentPeriod[commitmentPeriod - j - 1]
                        .genOn[thermalGen]
                        .indicator_var
                        for j in range(
                            min(
                                int(
                                    m.md.data["elements"]["generator"][thermalGen][
                                        "min_up_time"
                                    ]
                                ),
                                commitmentPeriod - 1,
                            )
                        )
                    ],
                ).land(
                    b.commitmentPeriod[commitmentPeriod - 1]
                    .genOn[thermalGen]
                    .indicator_var
                )
            ).implies(
                b.commitmentPeriod[commitmentPeriod].genOn[thermalGen].indicator_var
                | b.commitmentPeriod[commitmentPeriod]
                .genShutdown[thermalGen]
                .indicator_var
            )
            if commitmentPeriod != 1
            else LogicalConstraint.Skip
        )
    """
