"""
glider_battery.py
=================
Reusable library for analyzing Slocum "talk battery" logs.

This module contains:
- Data loading/cleaning utilities
- Pre/post mission matching
- Plot generators
- A single high-level runner: run_battery_workflow(config)

Designed to be imported by a short runner script (see run_battery_analysis.py).

Author: Joshua D. Soll (UGA Skidaway Institute of Oceanography)
Maintainer note: This file intentionally contains NO #%% cells; keep those in the runner.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

@dataclass
class BatteryConfig:
    """
    User configuration for the workflow.

    Most users only edit:
      - csv_path
      - glider_name
      - sections
      - plot_start_date / plot_end_date
      - include_bad_readings_in_plots
      - save_outputs / output_dir
      - plot_sets (which families of plots to generate)

    Notes
    -----
    - Dates:
        plot_start_date / plot_end_date are strings "YYYY-MM-DD" or None.
        date_format refers to the base date extracted from the `date` column (after zfill to 8 chars).
        For MMDDYYYY, use "%m%d%Y".
    - Cell selection:
        cell_numbers = None (all) or list of ints.
    """
    # File / glider selection
    csv_path: str
    glider_name: Optional[str] = None

    # Global filters (apply everywhere)
    plot_start_date: Optional[str] = None
    plot_end_date: Optional[str] = None
    cell_numbers: Optional[List[int]] = None

    # Parsing
    date_format: str = "%m%d%Y"  # base date parsed from date_base_str

    # Battery layout / plotting
    sections: List[str] = field(default_factory=lambda: ["$R,0", "$R,1", "$R,3"])
    figure_size: Tuple[int, int] = (10, 5)

    # Serial replacement handling
    segment_by_serial: bool = False
    plot_repair_line: bool = False
    replacement_date_str: str = "04082024"  # interpreted using date_format

    # Representative daily selection priority
    event_priority: Dict[str, int] = field(default_factory=lambda: {
        "pre mission": 1,
        "battery check": 2,
        "post mission": 3,
        "unknown": 99
    })
    choose_last_suffix_within_day: bool = True

    # Include bad readings in *trend-style* plots for diagnostics
    include_bad_readings_in_plots: bool = False

    # Pre/post matching
    max_days_between_pre_post: Optional[int] = None

    # Saving
    save_outputs: bool = False
    output_dir: str = "battery_analysis_outputs"

    # Heatmap controls
    heatmap_vmin: Optional[float] = 0
    heatmap_vmax: Optional[float] = 100
    annotate_heatmap: bool = True
    annotate_fmt: str = "{:.0f}"
    max_rows_to_annotate: int = 25

    # Projections (remain capacity)
    projection_baseline_date: Optional[str] = None  # "YYYY-MM-DD" or None
    projection_event_filter: Optional[List[str]] = None  # e.g., ["pre mission"], ["post mission"], or None
    projection_use_rep_daily: bool = True
    projection_min_points: int = 3
    projection_thresholds: List[float] = field(default_factory=lambda: [0.75, 0.50, 0.25])

    # Voltage undervolt projections (absolute thresholds)
    voltage_thresholds_V: Dict[str, float] = field(default_factory=lambda: {
        "alkaline_undervolt": 10.0,
        "lithium_primary_undervolt": 12.0,
        "lithium_rechargeable_undervolt": 12.5
    })
    projection_voltage_group: str = "battery_type"  # "battery_type" or "cell"

    # Consistent axes
    use_consistent_ylim: bool = False
    ylim_padding_frac: float = 0.05
    fixed_ylims: Dict[str, Optional[Tuple[float, float]]] = field(default_factory=lambda: {
        "full_charge_capacity": None,
        "remain_capacity": None,
        "voltage_mV": None,
        "temperature_K": None,
        "percent_remaining": (0, 105),
    })

    # Which plot families to generate (runner decides)
    plot_sets: List[str] = field(default_factory=lambda: [
        "trends", "prepost", "balance", "mission", "recharge", "projections"
    ])

    # Resource / runtime controls
    close_figures_after_save: bool = False  # avoid "too many open figures" warnings


# -----------------------------------------------------------------------------
# Utilities
# -----------------------------------------------------------------------------

def suffix_to_order(s: Any) -> int:
    """Convert same-day suffix to sortable order: ''->0, A->1, B->2, ..."""
    if pd.isna(s) or str(s).strip() == "":
        return 0
    return ord(str(s).strip().upper()) - ord("A") + 1


def standardize_event_labels(series: pd.Series) -> pd.Series:
    """Normalize event labels."""
    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .replace({
            "premission": "pre mission",
            "pre-mission": "pre mission",
            "postmission": "post mission",
            "post-mission": "post mission",
            "batterycheck": "battery check",
            "check": "battery check",
        })
    )


def safe_numeric(df: pd.DataFrame, col: str) -> None:
    """In-place numeric conversion if column exists."""
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")


def compute_global_ylim(df: pd.DataFrame, value_col: str, padding_frac: float = 0.05) -> Optional[Tuple[float, float]]:
    """Compute a global (ymin, ymax) from data with padding."""
    if df is None or df.empty or value_col not in df.columns:
        return None
    vals = pd.to_numeric(df[value_col], errors="coerce")
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return None
    ymin = float(vals.min())
    ymax = float(vals.max())
    if ymin == ymax:
        pad = 1.0 if ymin == 0 else abs(ymin) * padding_frac
    else:
        pad = (ymax - ymin) * padding_frac
    return (ymin - pad, ymax + pad)


def get_ylim_for_metric(cfg: BatteryConfig, metric: str, df: pd.DataFrame) -> Optional[Tuple[float, float]]:
    fixed = (cfg.fixed_ylims or {}).get(metric, None)
    if fixed is not None:
        return fixed
    return compute_global_ylim(df, metric, padding_frac=cfg.ylim_padding_frac)


def get_shared_xlim(cfg: BatteryConfig, df: pd.DataFrame, date_col: str = "date_dt") -> Optional[Tuple[pd.Timestamp, pd.Timestamp]]:
    """Return shared x limits based on config or df min/max."""
    if df is None or df.empty or date_col not in df.columns:
        return None
    start = pd.to_datetime(cfg.plot_start_date, errors="coerce") if cfg.plot_start_date else pd.NaT
    end = pd.to_datetime(cfg.plot_end_date, errors="coerce") if cfg.plot_end_date else pd.NaT
    if pd.notna(start) and pd.notna(end):
        return (start, end)
    d = pd.to_datetime(df[date_col], errors="coerce")
    dmin, dmax = d.min(), d.max()
    if pd.notna(start):
        return (start, dmax)
    if pd.notna(end):
        return (dmin, end)
    if pd.isna(dmin) or pd.isna(dmax):
        return None
    return (dmin, dmax)


def _filter_events(df: pd.DataFrame, event_filter: Optional[List[str]]) -> pd.DataFrame:
    if event_filter is None or "event_clean" not in df.columns:
        return df
    return df[df["event_clean"].isin(event_filter)].copy()


def _pick_baseline_row(group: pd.DataFrame, baseline_dt: pd.Timestamp) -> Optional[pd.Series]:
    g = group.dropna(subset=["date_dt"]).copy()
    if g.empty:
        return None
    exact = g[g["date_dt"] == baseline_dt]
    if not exact.empty:
        if "datetime_event" in exact.columns:
            exact = exact.sort_values("datetime_event")
        return exact.iloc[-1]
    deltas = (g["date_dt"] - baseline_dt).abs()
    return g.loc[deltas.idxmin()]


# -----------------------------------------------------------------------------
# Load & clean
# -----------------------------------------------------------------------------

def load_and_clean_data(cfg: BatteryConfig) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Load CSV, parse dates, standardize event labels, apply global filters.

    Returns
    -------
    df_raw : DataFrame
        Raw data after optional glider filter.
    df_clean : DataFrame
        Cleaned + filtered data.
    valid_cap : DataFrame
        Rows valid for capacity math (remain>0 and FCC>0).
    valid_v : DataFrame
        Rows valid for voltage plots/matching (voltage_mV>0).
    plot_df : DataFrame
        Data used for trend plots: valid_cap (default) or includes bad reads if toggled.
    """
    df_raw = pd.read_csv(cfg.csv_path)
    df_raw.columns = df_raw.columns.str.strip()

    # Optional glider filter
    if cfg.glider_name is not None and "glider_name" in df_raw.columns:
        target = str(cfg.glider_name).strip()
        df_raw = df_raw[df_raw["glider_name"].astype(str).str.strip() == target].copy()

    df = df_raw.copy()

    # Text cleanup
    for col in ["glider_name", "date", "battery_type", "battery_version", "event", "notes"]:
        if col in df.columns:
            s = df[col].astype("string").str.strip()
            df[col] = s.mask(s.str.lower().eq("nan"), np.nan)

    # Events
    if "event" in df.columns:
        df["event_clean"] = standardize_event_labels(df["event"])
    else:
        df["event_clean"] = "unknown"

    # Parse date + suffix
    date_series = df["date"].astype(str).str.strip()
    df["date_base_str"] = date_series.str.extract(r"^(\d{7,8})", expand=False).str.zfill(8)
    df["date_suffix"] = date_series.str.extract(r"^\d{7,8}([A-Za-z]?)$", expand=False).fillna("").str.upper()
    df["date_dt"] = pd.to_datetime(df["date_base_str"], format=cfg.date_format, errors="coerce")
    df["suffix_order"] = df["date_suffix"].apply(suffix_to_order)

    # Optional time parsing (HH:MM:SS)
    df["datetime_event"] = df["date_dt"]
    if "time" in df.columns:
        df["time_str"] = (
            df["time"].astype("string").str.strip()
            .replace({"": pd.NA, "nan": pd.NA, "None": pd.NA, "NaN": pd.NA})
        )
        t = pd.to_datetime(df["time_str"], format="%H:%M:%S", errors="coerce")
        df["time_td"] = (
            pd.to_timedelta(t.dt.hour.fillna(0).astype(int), unit="h")
            + pd.to_timedelta(t.dt.minute.fillna(0).astype(int), unit="m")
            + pd.to_timedelta(t.dt.second.fillna(0).astype(int), unit="s")
        )
        has_time = t.notna() & df["date_dt"].notna()
        df.loc[has_time, "datetime_event"] = df.loc[has_time, "date_dt"] + df.loc[has_time, "time_td"]
    else:
        df["time_str"] = np.nan
        df["time_td"] = pd.NaT

    # Numeric columns
    for col in ["batt_num", "serial", "remain_capacity", "full_charge_capacity", "voltage_mV", "temperature_K"]:
        safe_numeric(df, col)

    # Event priority
    df["event_priority"] = df["event_clean"].map(cfg.event_priority).fillna(cfg.event_priority.get("unknown", 99))

    # Global filters
    if cfg.plot_start_date:
        start_dt = pd.to_datetime(cfg.plot_start_date, errors="coerce")
        if pd.notna(start_dt):
            df = df[df["date_dt"] >= start_dt].copy()
    if cfg.plot_end_date:
        end_dt = pd.to_datetime(cfg.plot_end_date, errors="coerce")
        if pd.notna(end_dt):
            df = df[df["date_dt"] <= end_dt].copy()
    if cfg.cell_numbers:
        cell_set = set(int(x) for x in cfg.cell_numbers)
        if "batt_num" in df.columns:
            df = df[df["batt_num"].isin(cell_set)].copy()

    df = df.sort_values(["battery_type", "batt_num", "date_dt", "datetime_event", "suffix_order"]).reset_index(drop=True)

    # Valid subsets
    valid_cap = df[
        (df.get("remain_capacity", pd.Series(dtype=float)) > 0) &
        (df.get("full_charge_capacity", pd.Series(dtype=float)) > 0) &
        (df["date_dt"].notna()) &
        (df["batt_num"].notna())
    ].copy()

    valid_v = df[
        (df.get("voltage_mV", pd.Series(dtype=float)) > 0) &
        (df["date_dt"].notna()) &
        (df["batt_num"].notna())
    ].copy()

    # Plot DF for trends: either include bad readings or default to valid_cap else valid_v
    if cfg.include_bad_readings_in_plots:
        plot_df = df[(df["date_dt"].notna()) & (df["batt_num"].notna())].copy()
    else:
        plot_df = valid_cap.copy() if len(valid_cap) else valid_v.copy()

    return df_raw, df, valid_cap, valid_v, plot_df


# -----------------------------------------------------------------------------
# Representative daily reads
# -----------------------------------------------------------------------------

def choose_representative_row(group: pd.DataFrame, cfg: BatteryConfig) -> pd.Series:
    best_priority = group["event_priority"].min()
    best = group[group["event_priority"] == best_priority].copy()
    best = best.sort_values(["datetime_event", "suffix_order"])
    return best.iloc[-1] if cfg.choose_last_suffix_within_day else best.iloc[0]


def build_representative_daily(df_for_rep: pd.DataFrame, cfg: BatteryConfig) -> pd.DataFrame:
    """One row per day per battery_type per batt_num."""
    if df_for_rep.empty:
        return df_for_rep.copy()
    rep = (
        df_for_rep.groupby(["battery_type", "batt_num", "date_dt"], as_index=False)
        .apply(lambda g: choose_representative_row(g, cfg), include_groups=False)
        .reset_index(drop=True)
    )
    return rep


# -----------------------------------------------------------------------------
# QC & section summaries
# -----------------------------------------------------------------------------

def build_qc_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Summarize bad readings across key metrics (<=0)."""
    qc = df.copy()
    def bad(col):
        return (qc[col].fillna(-999) <= 0) if col in qc.columns else False

    qc["bad_reading_flag"] = False
    for col in ["remain_capacity", "full_charge_capacity", "voltage_mV", "temperature_K"]:
        if col in qc.columns:
            qc["bad_reading_flag"] = qc["bad_reading_flag"] | bad(col)

    summary = (
        qc.groupby(["battery_type", "event_clean"], dropna=False)["bad_reading_flag"]
        .agg(total_rows="size", bad_rows="sum")
        .reset_index()
    )
    summary["bad_fraction"] = summary["bad_rows"] / summary["total_rows"]
    return summary


def build_section_events(valid_cap: pd.DataFrame, valid_v: pd.DataFrame) -> pd.DataFrame:
    """
    Section-level summaries for capacity and voltage; merged on common keys.
    """
    keys = ["glider_name", "battery_type", "battery_version",
            "date_dt", "date_base_str", "date_suffix", "suffix_order",
            "datetime_event", "event_clean"]

    cap = pd.DataFrame()
    if not valid_cap.empty:
        cap = (
            valid_cap.groupby(keys, dropna=False)
            .agg(
                n_cells=("batt_num", "nunique"),
                mean_remain=("remain_capacity", "mean"),
                min_remain=("remain_capacity", "min"),
                max_remain=("remain_capacity", "max"),
                std_remain=("remain_capacity", "std"),
                mean_fcc=("full_charge_capacity", "mean"),
                min_fcc=("full_charge_capacity", "min"),
                max_fcc=("full_charge_capacity", "max"),
                std_fcc=("full_charge_capacity", "std"),
            )
            .reset_index()
        )
        cap["remain_range"] = cap["max_remain"] - cap["min_remain"]
        cap["fcc_range"] = cap["max_fcc"] - cap["min_fcc"]

    vt = pd.DataFrame()
    if not valid_v.empty and "voltage_mV" in valid_v.columns:
        vt = (
            valid_v.groupby(keys, dropna=False)
            .agg(
                n_cells_v=("batt_num", "nunique"),
                mean_voltage_mV=("voltage_mV", "mean"),
                min_voltage_mV=("voltage_mV", "min"),
                max_voltage_mV=("voltage_mV", "max"),
                std_voltage_mV=("voltage_mV", "std"),
            )
            .reset_index()
        )
        vt["voltage_range_mV"] = vt["max_voltage_mV"] - vt["min_voltage_mV"]

    if not cap.empty and not vt.empty:
        return cap.merge(vt, on=keys, how="outer")
    return cap if not cap.empty else vt


# -----------------------------------------------------------------------------
# Matching pre/post missions
# -----------------------------------------------------------------------------

def match_pre_to_post_cell(valid_cap: pd.DataFrame, valid_v: pd.DataFrame, cfg: BatteryConfig) -> pd.DataFrame:
    """
    Match each pre mission row to the next post mission row within (battery_type, batt_num).
    Outputs remain/fcc pre/post and voltage pre/post when available.
    """
    cap_pairs = pd.DataFrame()
    if not valid_cap.empty:
        ev = valid_cap.sort_values(["battery_type", "batt_num", "datetime_event", "suffix_order"]).reset_index(drop=True)
        pre = ev[ev["event_clean"] == "pre mission"].copy()
        post = ev[ev["event_clean"] == "post mission"].copy()

        rows = []
        for (bt, bn), gpre in pre.groupby(["battery_type", "batt_num"]):
            gpost = post[(post["battery_type"] == bt) & (post["batt_num"] == bn)].sort_values(["datetime_event", "suffix_order"])
            if gpost.empty:
                continue
            for _, pre_row in gpre.sort_values(["datetime_event", "suffix_order"]).iterrows():
                later = gpost[gpost["datetime_event"] > pre_row["datetime_event"]]
                if later.empty:
                    continue
                post_row = later.iloc[0]
                days_between = (post_row["date_dt"] - pre_row["date_dt"]).days
                if cfg.max_days_between_pre_post is not None and days_between > cfg.max_days_between_pre_post:
                    continue

                remain_pre = float(pre_row["remain_capacity"])
                remain_post = float(post_row["remain_capacity"])
                fcc_pre = float(pre_row["full_charge_capacity"])
                fcc_post = float(post_row["full_charge_capacity"])
                remain_drop = remain_pre - remain_post

                rows.append({
                    "glider_name": pre_row.get("glider_name", np.nan),
                    "battery_type": bt,
                    "batt_num": bn,
                    "serial_pre": pre_row.get("serial", np.nan),
                    "serial_post": post_row.get("serial", np.nan),
                    "pre_datetime": pre_row["datetime_event"],
                    "post_datetime": post_row["datetime_event"],
                    "remain_pre": remain_pre,
                    "remain_post": remain_post,
                    "fcc_pre": fcc_pre,
                    "fcc_post": fcc_post,
                    "remain_drop": remain_drop,
                    "pct_used_of_pre_remaining": 100 * (remain_drop / remain_pre) if remain_pre > 0 else np.nan,
                    "pct_used_of_pre_fcc": 100 * (remain_drop / fcc_pre) if fcc_pre > 0 else np.nan,
                    "days_between": days_between,
                })
        cap_pairs = pd.DataFrame(rows)

    v_pairs = pd.DataFrame()
    if not valid_v.empty and "voltage_mV" in valid_v.columns:
        ev = valid_v.sort_values(["battery_type", "batt_num", "datetime_event", "suffix_order"]).reset_index(drop=True)
        pre = ev[ev["event_clean"] == "pre mission"].copy()
        post = ev[ev["event_clean"] == "post mission"].copy()

        rows = []
        for (bt, bn), gpre in pre.groupby(["battery_type", "batt_num"]):
            gpost = post[(post["battery_type"] == bt) & (post["batt_num"] == bn)].sort_values(["datetime_event", "suffix_order"])
            if gpost.empty:
                continue
            for _, pre_row in gpre.sort_values(["datetime_event", "suffix_order"]).iterrows():
                later = gpost[gpost["datetime_event"] > pre_row["datetime_event"]]
                if later.empty:
                    continue
                post_row = later.iloc[0]
                days_between = (post_row["date_dt"] - pre_row["date_dt"]).days
                if cfg.max_days_between_pre_post is not None and days_between > cfg.max_days_between_pre_post:
                    continue
                v_pre = float(pre_row["voltage_mV"])
                v_post = float(post_row["voltage_mV"])
                rows.append({
                    "battery_type": bt,
                    "batt_num": bn,
                    "pre_datetime": pre_row["datetime_event"],
                    "post_datetime": post_row["datetime_event"],
                    "voltage_pre_mV": v_pre,
                    "voltage_post_mV": v_post,
                    "voltage_drop_mV": v_pre - v_post,
                })
        v_pairs = pd.DataFrame(rows)

    if not cap_pairs.empty and not v_pairs.empty:
        return cap_pairs.merge(v_pairs, on=["battery_type", "batt_num", "pre_datetime", "post_datetime"], how="left")
    return cap_pairs if not cap_pairs.empty else v_pairs


# -----------------------------------------------------------------------------
# Projections
# -----------------------------------------------------------------------------

def fit_linear_rate_and_project(
    df: pd.DataFrame,
    value_col: str,
    baseline_date_str: str,
    thresholds: Tuple[float, ...] = (0.75, 0.50, 0.25),
    group_cols: Tuple[str, ...] = ("battery_type", "batt_num"),
    min_points: int = 3
) -> pd.DataFrame:
    """Linear trend and % of baseline projections for capacity-like metrics."""
    if baseline_date_str is None or value_col not in df.columns:
        return pd.DataFrame()

    baseline_dt = pd.to_datetime(baseline_date_str, errors="coerce")
    if pd.isna(baseline_dt):
        raise ValueError("projection_baseline_date must be parseable like 'YYYY-MM-DD'")

    out_rows = []
    for keys, g in df.groupby(list(group_cols)):
        g = g.dropna(subset=["date_dt", value_col]).copy()
        g = g[g[value_col] > 0].copy()
        if g.empty:
            continue

        base_row = _pick_baseline_row(g, baseline_dt)
        if base_row is None:
            continue

        base_date_used = pd.to_datetime(base_row["date_dt"])
        base_value = float(base_row[value_col])

        g2 = g[g["date_dt"] >= base_date_used].copy()
        if len(g2) < min_points:
            continue

        t_days = (pd.to_datetime(g2["date_dt"]) - base_date_used).dt.days.astype(float).to_numpy()
        y = g2[value_col].astype(float).to_numpy()
        b, a = np.polyfit(t_days, y, 1)
        y_hat = b * t_days + a
        ss_res = np.sum((y - y_hat) ** 2)
        ss_tot = np.sum((y - np.mean(y)) ** 2)
        r2 = np.nan if ss_tot == 0 else (1 - ss_res / ss_tot)

        row = dict(zip(group_cols, keys))
        row.update({
            "value_col": value_col,
            "baseline_date_used": base_date_used.date(),
            "baseline_value": base_value,
            "slope_per_day": b,
            "slope_per_month": b * 30.4375,
            "n_points": int(len(g2)),
            "r2": r2,
        })

        for thr in thresholds:
            target = base_value * float(thr)
            if b >= 0:
                row[f"projected_date_{int(thr*100)}"] = pd.NaT
                continue
            t_hit = (target - a) / b
            if not np.isfinite(t_hit) or t_hit < 0:
                row[f"projected_date_{int(thr*100)}"] = pd.NaT
            else:
                row[f"projected_date_{int(thr*100)}"] = base_date_used + pd.to_timedelta(t_hit, unit="D")

        out_rows.append(row)

    return pd.DataFrame(out_rows)


def fit_voltage_to_absolute_thresholds(
    df: pd.DataFrame,
    baseline_date_str: str,
    targets_mV: Dict[str, float],
    group_cols: Tuple[str, ...] = ("battery_type",),
    min_points: int = 3,
    value_col: str = "voltage_mV"
) -> pd.DataFrame:
    """Linear trend and absolute-voltage threshold projections."""
    if baseline_date_str is None or value_col not in df.columns:
        return pd.DataFrame()
    baseline_dt = pd.to_datetime(baseline_date_str, errors="coerce")
    if pd.isna(baseline_dt):
        raise ValueError("projection_baseline_date must be parseable like 'YYYY-MM-DD'")

    out = []
    for keys, g in df.groupby(list(group_cols)):
        g = g.dropna(subset=["date_dt", value_col]).copy()
        g = g[g[value_col] > 0].copy()
        if g.empty:
            continue

        base_row = _pick_baseline_row(g, baseline_dt)
        if base_row is None:
            continue

        base_date_used = pd.to_datetime(base_row["date_dt"])
        base_val = float(base_row[value_col])
        g2 = g[g["date_dt"] >= base_date_used].copy()
        if len(g2) < min_points:
            continue

        t_days = (pd.to_datetime(g2["date_dt"]) - base_date_used).dt.days.astype(float).to_numpy()
        y = g2[value_col].astype(float).to_numpy()
        b, a = np.polyfit(t_days, y, 1)

        y_hat = b * t_days + a
        ss_res = np.sum((y - y_hat) ** 2)
        ss_tot = np.sum((y - np.mean(y)) ** 2)
        r2 = np.nan if ss_tot == 0 else (1 - ss_res / ss_tot)

        row = dict(zip(group_cols, keys))
        row.update({
            "baseline_date_used": base_date_used.date(),
            "baseline_value_mV": base_val,
            "slope_mV_per_day": b,
            "slope_mV_per_month": b * 30.4375,
            "n_points": int(len(g2)),
            "r2": r2,
        })

        for label, target_mV in targets_mV.items():
            target_mV = float(target_mV)
            if b >= 0:
                row[f"projected_date_{label}"] = pd.NaT
                row[f"days_to_{label}"] = np.nan
                continue
            t_hit = (target_mV - a) / b
            if not np.isfinite(t_hit) or t_hit < 0:
                row[f"projected_date_{label}"] = pd.NaT
                row[f"days_to_{label}"] = np.nan
            else:
                row[f"projected_date_{label}"] = base_date_used + pd.to_timedelta(t_hit, unit="D")
                row[f"days_to_{label}"] = float(t_hit)

        out.append(row)

    return pd.DataFrame(out)


# -----------------------------------------------------------------------------
# Plotting
# -----------------------------------------------------------------------------

def plot_trend_by_section(
    rep_daily: pd.DataFrame,
    cfg: BatteryConfig,
    value_col: str,
    ylabel: str,
    title_suffix: str,
    filename_prefix: str,
    ylim: Optional[Tuple[float, float]] = None,
    xlim: Optional[Tuple[pd.Timestamp, pd.Timestamp]] = None,
) -> List[Tuple[plt.Figure, str]]:
    """Line plot per cell over time for each battery section."""
    figs: List[Tuple[plt.Figure, str]] = []
    if rep_daily.empty or value_col not in rep_daily.columns:
        return figs

    replacement_dt = pd.to_datetime(cfg.replacement_date_str, format=cfg.date_format, errors="coerce") if cfg.plot_repair_line else pd.NaT

    for section in cfg.sections:
        sub = rep_daily[rep_daily["battery_type"] == section].copy()
        fig, ax = plt.subplots(figsize=cfg.figure_size)

        if sub.empty:
            ax.set_title(f"{section} (no data)")
            figs.append((fig, f"{filename_prefix}_{section.replace('$','').replace(',','_')}.png"))
            continue

        original_h, original_l = [], []
        replaced_h, replaced_l = [], []

        for cell in sorted(sub["batt_num"].dropna().unique()):
            cell_df = sub[sub["batt_num"] == cell].sort_values("date_dt").copy()

            if cfg.segment_by_serial and "serial" in cell_df.columns:
                runs = (cell_df["serial"] != cell_df["serial"].shift()).cumsum()
                for seg_i, (_, seg) in enumerate(cell_df.groupby(runs), start=1):
                    label = f"Cell {int(cell)}" if seg_i == 1 else f"Cell {int(cell)} replaced"
                    line, = ax.plot(seg["date_dt"], seg[value_col], marker="o", linewidth=1.5, markersize=4, label=label)
                    if seg_i == 1:
                        original_h.append(line); original_l.append(label)
                    else:
                        replaced_h.append(line); replaced_l.append(label)
            else:
                label = f"Cell {int(cell)}"
                line, = ax.plot(cell_df["date_dt"], cell_df[value_col], marker="o", linewidth=1.5, markersize=4, label=label)
                original_h.append(line); original_l.append(label)

        repair_h, repair_l = None, None
        if cfg.plot_repair_line and pd.notna(replacement_dt):
            repair_l = f"Replacement date ({replacement_dt:%Y-%m-%d})"
            repair_h = ax.axvline(replacement_dt, linestyle="--", linewidth=1.2, color="black", label=repair_l)

        title_name = cfg.glider_name if cfg.glider_name is not None else "All gliders"
        ax.set_title(f"{title_name} {section}: {title_suffix}")
        ax.set_xlabel("Date")
        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=0.3)

        if cfg.use_consistent_ylim and ylim is not None:
            ax.set_ylim(ylim)
        if xlim is not None:
            ax.set_xlim(xlim)

        # legend ordering: original cells then replaced cells then repair line
        handles, labels = [], []
        for h, l in zip(original_h, original_l):
            if l not in labels:
                handles.append(h); labels.append(l)
        for h, l in zip(replaced_h, replaced_l):
            if l not in labels:
                handles.append(h); labels.append(l)
        if repair_h is not None and repair_l not in labels:
            handles.append(repair_h); labels.append(repair_l)

        ax.legend(handles, labels, ncols=2, fontsize=9)
        fig.autofmt_xdate()
        fig.tight_layout()
        figs.append((fig, f"{filename_prefix}_{section.replace('$','').replace(',','_')}.png"))

    return figs


def plot_pre_post_bars(
    matched_cell_pairs: pd.DataFrame,
    cfg: BatteryConfig,
    pre_col: str,
    post_col: str,
    ylabel: str,
    title_prefix: str,
    filename_prefix: str,
    fmt=lambda v: f"{int(round(v))}",
    ylim: Optional[Tuple[float, float]] = None
) -> List[Tuple[plt.Figure, str]]:
    """Grouped pre/post bar plot by cell for each mission pair; legend outside."""
    figs: List[Tuple[plt.Figure, str]] = []
    if matched_cell_pairs.empty or pre_col not in matched_cell_pairs.columns or post_col not in matched_cell_pairs.columns:
        return figs

    df = matched_cell_pairs.copy()
    df["mission_id"] = (
        pd.to_datetime(df["pre_datetime"]).dt.strftime("%Y-%m-%d")
        + " → " +
        pd.to_datetime(df["post_datetime"]).dt.strftime("%Y-%m-%d")
    )
    mission_order = (
        df[["mission_id", "pre_datetime"]]
        .drop_duplicates()
        .sort_values("pre_datetime")["mission_id"]
        .tolist()
    )

    def annotate(ax, bars):
        for b in bars:
            h = b.get_height()
            if np.isfinite(h):
                ax.text(b.get_x() + b.get_width()/2, h, fmt(h),
                        ha="center", va="bottom", fontsize=8, clip_on=False)

    for section in cfg.sections:
        sec = df[df["battery_type"] == section].copy()
        if sec.empty:
            continue

        for mid in mission_order:
            m = sec[sec["mission_id"] == mid].copy()
            if m.empty:
                continue

            cells = sorted(m["batt_num"].dropna().unique())
            if not cells:
                continue

            pre_vals = np.array([m[m["batt_num"] == c].iloc[0][pre_col] for c in cells], dtype=float)
            post_vals = np.array([m[m["batt_num"] == c].iloc[0][post_col] for c in cells], dtype=float)

            x = np.arange(len(cells))
            w = 0.38
            fig, ax = plt.subplots(figsize=cfg.figure_size)

            bpre = ax.bar(x - w/2, pre_vals, width=w, label="Pre mission", zorder=2)
            bpost = ax.bar(x + w/2, post_vals, width=w, label="Post mission", zorder=2)

            ax.set_xticks(x)
            ax.set_xticklabels([str(int(c)) for c in cells])
            ax.set_title(f"{cfg.glider_name} {section}: {title_prefix}\n{mid} | n={len(cells)} cells")
            ax.set_xlabel("Cell number")
            ax.set_ylabel(ylabel)
            ax.grid(True, axis="y", alpha=0.3, zorder=0)

            if cfg.use_consistent_ylim and ylim is not None:
                ax.set_ylim(ylim)

            ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, frameon=True)
            annotate(ax, bpre)
            annotate(ax, bpost)

            fig.subplots_adjust(right=0.80)
            fig.tight_layout()

            safe_mid = mid.replace(" → ", "_to_").replace("-", "")
            figs.append((fig, f"{filename_prefix}_{section.replace('$','').replace(',','_')}_{safe_mid}.png"))

    return figs


# -----------------------------------------------------------------------------
# Saving
# -----------------------------------------------------------------------------

def maybe_save_figure(fig: plt.Figure, cfg: BatteryConfig, filename: str) -> None:
    if not cfg.save_outputs:
        return
    outdir = Path(cfg.output_dir)
    outdir.mkdir(exist_ok=True, parents=True)
    fig.savefig(outdir / filename, dpi=300, bbox_inches="tight")


def save_tables(results: Dict[str, Any], cfg: BatteryConfig) -> None:
    if not cfg.save_outputs:
        return
    outdir = Path(cfg.output_dir)
    outdir.mkdir(exist_ok=True, parents=True)
    for k, v in results.items():
        if isinstance(v, pd.DataFrame):
            v.to_csv(outdir / f"{k}.csv", index=False)


def save_figures(fig_lists: Dict[str, List[Tuple[plt.Figure, str]]], cfg: BatteryConfig) -> None:
    if not cfg.save_outputs:
        return
    for plots in fig_lists.values():
        for fig, filename in plots:
            maybe_save_figure(fig, cfg, filename)
            if cfg.close_figures_after_save:
                plt.close(fig)


# -----------------------------------------------------------------------------
# Main workflow
# -----------------------------------------------------------------------------

def run_battery_workflow(cfg: BatteryConfig) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[plt.Figure, str]]]]:
    """
    High-level workflow used by the runner.

    Returns
    -------
    results : dict of DataFrames and objects
    figures : dict[str, list[(Figure, filename)]]
    """
    df_raw, df_clean, valid_cap, valid_v, plot_df = load_and_clean_data(cfg)

    rep_daily_plot = build_representative_daily(plot_df, cfg)
    rep_daily_cap = build_representative_daily(valid_cap, cfg)
    rep_daily_v = build_representative_daily(valid_v, cfg)

    qc = build_qc_summary(df_clean)
    section_events = build_section_events(valid_cap, valid_v)
    matched = match_pre_to_post_cell(valid_cap, valid_v, cfg)

    results: Dict[str, Any] = {
        "df_raw": df_raw,
        "df_clean": df_clean,
        "valid_cap": valid_cap,
        "valid_voltage": valid_v,
        "plot_df": plot_df,
        "qc_summary": qc,
        "rep_daily_plot": rep_daily_plot,
        "rep_daily_cap": rep_daily_cap,
        "rep_daily_voltage": rep_daily_v,
        "section_events": section_events,
        "matched_cell_pairs": matched,
    }

    # axis consistency
    ylims = {
        "remain_capacity": get_ylim_for_metric(cfg, "remain_capacity", rep_daily_plot),
        "full_charge_capacity": get_ylim_for_metric(cfg, "full_charge_capacity", rep_daily_plot),
        "voltage_mV": get_ylim_for_metric(cfg, "voltage_mV", rep_daily_plot),
        "temperature_K": get_ylim_for_metric(cfg, "temperature_K", rep_daily_plot),
    }
    shared_xlim = get_shared_xlim(cfg, rep_daily_plot)

    figures: Dict[str, List[Tuple[plt.Figure, str]]] = {}

    # Plot sets (keep it modular)
    if "trends" in cfg.plot_sets:
        if "full_charge_capacity" in rep_daily_plot.columns:
            figures["fcc_trends"] = plot_trend_by_section(
                rep_daily_plot, cfg, "full_charge_capacity",
                "Full charge capacity (mAh)", "Full Charge Capacity Over Time", "fcc_trend",
                ylim=ylims["full_charge_capacity"], xlim=shared_xlim
            )
        else:
            figures["fcc_trends"] = []
        if "remain_capacity" in rep_daily_plot.columns:
            figures["remain_trends"] = plot_trend_by_section(
                rep_daily_plot, cfg, "remain_capacity",
                "Remaining capacity (mAh)", "Remaining Capacity Over Time", "remain_trend",
                ylim=ylims["remain_capacity"], xlim=shared_xlim
            )
        else:
            figures["remain_trends"] = []
        if "voltage_mV" in rep_daily_plot.columns:
            figures["voltage_trends"] = plot_trend_by_section(
                rep_daily_plot, cfg, "voltage_mV",
                "Voltage (mV)", "Voltage Over Time", "voltage_trend",
                ylim=ylims["voltage_mV"], xlim=shared_xlim
            )
        else:
            figures["voltage_trends"] = []

    if "prepost" in cfg.plot_sets:
        # Remain
        if "remain_pre" in matched.columns and "remain_post" in matched.columns:
            figures["pre_post_remaining_bars"] = plot_pre_post_bars(
                matched, cfg, "remain_pre", "remain_post",
                "Remaining capacity (mAh)", "Pre vs Post Remaining Capacity", "pre_post_remaining",
                ylim=ylims["remain_capacity"]
            )
        else:
            figures["pre_post_remaining_bars"] = []
        # Voltage
        if "voltage_pre_mV" in matched.columns and "voltage_post_mV" in matched.columns:
            figures["pre_post_voltage_bars"] = plot_pre_post_bars(
                matched, cfg, "voltage_pre_mV", "voltage_post_mV",
                "Voltage (mV)", "Pre vs Post Voltage", "pre_post_voltage",
                ylim=ylims["voltage_mV"]
            )
        else:
            figures["pre_post_voltage_bars"] = []

    # Projections (tables only in this trimmed lib; runner can print/save)
    if "projections" in cfg.plot_sets and cfg.projection_baseline_date:
        proj_source_cap = rep_daily_cap if cfg.projection_use_rep_daily else valid_cap
        proj_source_cap = _filter_events(proj_source_cap, cfg.projection_event_filter)
        proj_remain = fit_linear_rate_and_project(
            proj_source_cap, "remain_capacity",
            cfg.projection_baseline_date,
            thresholds=tuple(cfg.projection_thresholds),
            group_cols=("battery_type", "batt_num"),
            min_points=cfg.projection_min_points
        )
        results["proj_remain_cells"] = proj_remain

        proj_source_v = rep_daily_v if cfg.projection_use_rep_daily else valid_v
        proj_source_v = _filter_events(proj_source_v, cfg.projection_event_filter)
        targets_mV = {k: v * 1000.0 for k, v in (cfg.voltage_thresholds_V or {}).items()}
        group_cols = ("battery_type", "batt_num") if cfg.projection_voltage_group == "cell" else ("battery_type",)
        proj_v = fit_voltage_to_absolute_thresholds(
            proj_source_v, cfg.projection_baseline_date, targets_mV,
            group_cols=group_cols, min_points=cfg.projection_min_points
        )
        results["proj_voltage_abs"] = proj_v

    # Save if requested
    save_tables(results, cfg)
    save_figures(figures, cfg)

    return results, figures
