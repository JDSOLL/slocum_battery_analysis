"""
run_battery_analysis.py
======================

Short, user-friendly runner for the glider_battery library.

This file is meant for:
- VS Code Python files with #%% cells
- Spyder
- Jupyter users who prefer a script

Edit ONLY the "USER SETTINGS" section to switch gliders, date ranges, or plot families.

Tip:
- Start with plot_sets=["trends"] to sanity-check your file, then expand.

"""

#%% 1) IMPORTS
from glider_battery import BatteryConfig, run_battery_workflow

#%% 2) USER SETTINGS (EDIT HERE ONLY)
# -----------------------------------------------------------------------------
# Choose a glider preset OR edit csv_path/glider_name manually.
# -----------------------------------------------------------------------------
GLIDER_PRESETS = {
    # Examples — replace paths with your local paths
    "Franklin": {
        "csv_path": r"/path/to/franklin_lion_rechargeables_data.csv",
        "glider_name": "Franklin",
        "segment_by_serial": False,
        "plot_repair_line": False,
    },
    "Angus": {
        "csv_path": r"/path/to/angus_lion_rechargeables_data.csv",
        "glider_name": "Angus",
        "segment_by_serial": True,     # serials replaced
        "plot_repair_line": True,
        "replacement_date_str": "04082024",
    },
    "Unit_1091": {
        "csv_path": r"/path/to/1091_lion_rechargeables_data.csv",
        "glider_name": "unit_1091",
    },
}

# Pick ONE:
ACTIVE_GLI = "Franklin"   # <- change this to "Angus", "Unit_1091", etc.

# Create config from preset, then customize:
cfg = BatteryConfig(**GLIDER_PRESETS[ACTIVE_GLI])

# --- Global filters ---
cfg.plot_start_date = None     # e.g. "2025-07-01"
cfg.plot_end_date = None       # e.g. "2025-12-31"
cfg.cell_numbers = None        # e.g. [0, 2, 3]

# --- Plot families to generate ---
# Options: "trends", "prepost", "projections"
cfg.plot_sets = ["trends", "prepost"]

# --- Plot behavior ---
cfg.include_bad_readings_in_plots = False  # True to see -1/0 on trend plots (diagnostics)
cfg.use_consistent_ylim = True             # shared y-axis across sections for same metric
cfg.fixed_ylims["remain_capacity"] = None  # e.g. (8750, 9700)

# --- Saving ---
cfg.save_outputs = False
cfg.output_dir = "battery_outputs"
cfg.close_figures_after_save = True  # avoids too-many-figures warnings if saving a lot

# --- Projections (optional) ---
cfg.projection_baseline_date = None  # e.g. "2026-03-03"
cfg.projection_event_filter = None   # e.g. ["pre mission"] or ["post mission"]
cfg.projection_min_points = 3

#%% 3) RUN
results, figures = run_battery_workflow(cfg)

#%% 4) QUICK LOOKS (tables)
print("\nQC summary:")
print(results["qc_summary"])

print("\nRepresentative daily (head):")
print(results["rep_daily_plot"].head())

print("\nMatched pre/post pairs (head):")
print(results["matched_cell_pairs"].head())

# If projections enabled:
if "proj_remain_cells" in results:
    print("\nCapacity projections (head):")
    print(results["proj_remain_cells"].head())

if "proj_voltage_abs" in results:
    print("\nVoltage undervolt projections (head):")
    print(results["proj_voltage_abs"].head())
