# 5-Bus Case Data

## Introduction

This directory contains the input data files for the 5-bus test case
used in the expansion planning model GTEP. The case is based on the
original 5-bus dataset, with selected modifications made to support
model testing and debugging.

## Modifications from Original Dataset

This dataset applies the following modifications:

| File | Modification | Reason |
|---|---|---|
| `gen.csv` | Removed original heat rate data from the `HR_avg_0`, `HR_incr_1`, `HR_incr_2`, and `HR_incr_3` columns and populated with arbitrary values | The original data did not provide units for these values |
| | Divided the original "capex_{year} by 100  | The values were too high, causing investment costs to outweigh operating costs and leading the model to avoid candidate generators when investment was enabled. These adaptations are for tutorial purposes.|

The following heat rate values were removed from `gen.csv`:

| GEN UID | HR_avg_0 | HR_incr_1 | HR_incr_2 | HR_incr_3 |
|---|---:|---:|---:|---:|
| `3_CT` | 135722.5 | 97862.5 | 98072.5 | 107135 |
| `10_STEAM` | 30166.66667 | 14402.61434 | 17182.46753 | 18283.66017 |
| `4_CC` | 51019.54545 | 26818.18182 | 29550.90909 | 30308.18182 |
| `4_STEAM` | 179457.9999 | 124504.3483 | 125050 | 133643.478 |

These values were removed because their units were not specified in
the original dataset. We repopulated with arbitrary values, and the 
user will want to set more realistic values for heat rate, fuel price, or 
fuel cost when doing more than just exploring or testing the software. 

## Storage data

Storage data has been added (`storage.csv`). This data is taken from
`9_bus_GTEP_dir/storage.csv`, with a few modifications:
- The `bus` column was adjusted to reflect valid IDs from this directory's `bus.csv`
- The `name` column was similarly changed
- The following columns were scaled down by 100x to better match the scale of
generation/loads for the 5bus case: `energy_capacity`, `initial_state_of_charge`,
`end_state_of_charge`, `minimum_state_of_charge`, `max_discharge_rate`, `min_discharge_rate`,
`max_charge_rate`, `min_charge_rate`, `ramp_up_input_60min`,`ramp_down_input_60min`,
`ramp_up_output_60min`, `ramp_down_output_60min`, and `investment_cost`
- The retention rates of the existing batteries were set to 95% for testing purposes

## Branch data modifications

A few further changes were made to `branch.csv`:
- Quotes removed from branch UIDs
- Columns `Cont Rating`, `LTE Rating`, and `STE Rating` were scaled up by 10x to better match
the scale of generation/loads for the 5bus case.

## Year Cost Data in Input Data Files

This case includes cost data for generators, branches, and storage
assets across three years: 2025, 2030, and 2035. The data is stored in
the following CSV files: `gen.csv`, `branch.csv`, and
`storage.csv`. Each file includes cost values in columns formatted as
`{cost_type}_{year}`, covering capex, fixed operating costs, and
variable costs. The data is processed and stored in dictionaries
within `gtep_data_processing.py`: `gen_cost_from_csv_data`,
`branch_cost_from_csv_data`, and `storage_cost_from_csv_data`.

To use this cost feature, enable the following configuration options
in your driver:

    ```bash
    use_gen_cost = True
    use_branch_cost = True
    use_storage_cost = True
    ```

Note that the input CSV values are illustrative examples for
populating cost parameters in the model (assumed values). For branches
and storage, all cost values are set to 0, except for lifetime, which
has a default value of 3 (as defined in `gtep_data_processing.py`).

## References

1. (Pending)
