####################
Project Title: Slocum Battery Analysis
Author: Joshua D. Soll, Skidaway Institute of Oceanography
Date: 05/05/2026
Description: This project is meant to serve as a tool for Slocum glider users, including ourselves, Skidaway Institute of Oceanography, to investigate and track Slocum glider battery performance over time. This repo and code were designed for use with interrogating TWR lithium rechargeable battery packs, but could be tweaked to work with other types of batteries.
Contact: Joshua Soll, joshuasoll440@gmail.com
####################

# Glider "Talk Battery" Analysis Repo

This repository contains a small workflow for extracting, cleaning, and visualizing Slocum “talk battery” data.

It is designed for operational battery tracking:
- identifying failing / drifting cells
- comparing pre-mission vs post-mission cell state
- tracking trends in remaining capacity (RC), full charge capacity (FCC), and voltage over time
- producing standardized plots and tables for long-term monitoring

## Files

- **'glider_battery.py'**  
  Library code (functions + a single runner function). Designed to be like a "package" that you import

- **'run_battery_analysis.py'**  
  Short runner script for generating plots and summaries. This is the file most users should open, edit, and configure.

## Quick start

1) Install Python dependencies (recommended: a dedicated environment)

```bash
pip install pandas numpy matplotlib
```

2) Put your CSV(s) somewhere on your machine.

3) Open 'run_battery_analysis.py' and edit only the **USER SETTINGS** cell:
- choose a preset (or add your own)
- set your date range and/or specific cells
- choose which plot sets to generate
- toggle True/False for saving outputs

Then run the file.

## Included datasheet CSV columns
#### Fill these columns out using the data outputs from "talk battery"
**Required for basic coding, but recommend to fill out all columns**
- 'date' : 'MMDDYYYY' (or 7 digits without leading zero) optionally with a suffix letter like MMDDYYYYA (if multiple readings taken in one day)
- 'battery_type' : one of '$R,0', '$R,1', '$R,3'
- 'batt_num' : cell number (0–6 for $R,0 and $R,1; 0–9 for $R,3)
- 'remain_capacity' : remaining capacity (mAh)
- 'full_charge_capacity' : full charge capacity (mAh)

**Strongly recommended**
- 'event' : "pre mission", "post mission", "battery check" (describing when/for what reason readings were taken)
- 'glider_name' : used for filtering -- Skidaway has a separate datasheet for each glider, but you could also use one datasheet for all
- 'serial' : cell serial (allows “segment_by_serial” behavior if cells were replaced, tracking cells before/after replacement)

**Optional**
- 'time' : `HH:MM:SS` (enables recharge-rate style analyses if you extend the library)
- `voltage_mV` : measured voltage per cell (mV)
- `temperature_K` : temperature (K)

## Core concepts

### Representative daily reads
If multiple reads occur on the same day (suffix A/B/C or time stamps), the Python workflow chooses one “representative” row per day per cell using:
1) best 'event' priority (pre mission -> battery check -> post mission by default)
2) then the latest suffix/time within that best event

### "Valid" data
For most calculations, "valid" rows are those with positive values:
- capacity calculations require 'remain_capacity > 0' and 'full_charge_capacity > 0'
- voltage calculations require 'voltage_mV > 0'
*note that values < 0 or temperature readings that are extremely high often represent bad readings, but could also mean a cell is inactive/not installed*
*It is important to run the "talk battery" process several times for each battery type to get a good reading for each cell.

You can still *plot* bad readings on trend plots by setting:
`cfg.include_bad_readings_in_plots = True`

### Plot families (plot_sets)
You can generate only what you need:
- 'trends' : FCC, remaining capacity, and voltage over time by cell and section; plotted separately
- 'prepost' : grouped pre vs post mission readings as bars by mission pair and battery section
- 'projections` : optional linear projections to % of baseline (capacity) and absolute undervolt thresholds (voltage); allows you to roughly project, based on slopes of change in existing battery readings, when cells will reach e.g., 75% or 25% of baseline charge; these plots are best for a chunk of readings that are taken under the same circumstances (i.e., not under load; charged once then read over several weeks)

## Tips for sharing internally or publicly

- Add your glider fleet’s default presets in 'GLIDER_PRESETS'
- Keep the SOP and the CSV battery datasheet template with the repo
- Encourage consistent labeling in the 'event' column

## Citation/attribution
If you adapt this workflow, please cite your lab/team and include a short note describing any modifications.

## Installation & Setup (Mac/Windows)

This toolkit can be used in two ways:

1) **Simple "same-folder" usage** (no installation): keep 'glider_battery.py' in the same folder as your runner script.
2) **Recommended: Editable install**: download the repo as-is, install 'glider_battery.py' as a package once, then you can import 'glider_battery' from anywhere.

The instructions below cover the recommended **option 2** above, which is the cleanest option for use/sharing in a lab.

---

### A) Prerequisites

- **Python 3.10+** (3.12 works great)
- `pip` available

Check your Python in terminal/command line:
**NOTE: type the following lines between the ` symbols individually**
**Windows NOTE: use `py -3` instead of `python3` in commands below, unless your system is set up differently**

```bash
python3 --version
python3 -m pip --version
```

---

### B) Editable install (recommended)

From a terminal **in the repository root** (the folder that contains `pyproject.toml`):
**NOTE: type the following lines between the ` symbols individually**
**NOTE: the period in the lines below are not a typo. This is required to properly run these lines.**

**Mac/Linux**
```bash
cd /computer/path/to/slocum_battery_analysis
python3 -m pip install -e .
```

**Windows (PowerShell)**
```powershell
cd C:\computer\path\to\slocum_battery_analysis
py -3 -m pip install -e .
```

This creates a local, editable install. You should now be able to use the runner script.


---

### C) Verify the install

**Mac/Linux**
```bash
python3 -c "import glider_battery; print(glider_battery.__file__)"
```

**Windows**
```powershell
py -3 -c "import glider_battery; print(glider_battery.__file__)"
```

If it prints a path like `.../slocum_battery_analysis/src/glider_battery/__init__.py`, you're good.

---

### D) Running the example runner

Run the example script:

**Recommended** Open `examples/run_battery_analysis.py` in Visual Studio Code/Spyder and run the '#%%' chunks.

OR, in terminal/command line

**Mac/Linux**
```bash
python3 examples/run_battery_analysis.py
```

**Windows**
```powershell
py -3 examples\run_battery_analysis.py
```

---

## Jupyter/VS Code Notebook users (important)

If you install the package while a notebook kernel is already running, you may still see:

`ModuleNotFoundError: No module named 'glider_battery'`

**Fix:** after installing, **restart the kernel** and try the import again.

To confirm which Python your notebook is using, run:

```python
import sys
print(sys.executable)
```

If you need to install into the exact notebook kernel environment, run:

```python
import sys
!{sys.executable} -m pip install -e /path/to/slocum_battery_analysis
```

Then restart the kernel.

---

## Notes

### Why an `*.egg-info/` folder appears
During installation, pip/setuptools creates an '*.egg-info/' directory (metadata). This is normal.
If you use Git, add this to `.gitignore`:

```gitignore
*.egg-info/
__pycache__/
*.pyc
.DS_Store
dist/
build/
```
