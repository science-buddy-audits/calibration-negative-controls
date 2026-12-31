#!/usr/bin/env python3
"""Independent offline audit reproduction script for negative_controls_v1 Wave 2 case_16.

Audits Tabandeh, Veitch, & Spitschan, npj Biological Timing and Sleep (2026) (`PMC13675208`).
Reads the archived CODECHECK repository from DATA_DIR and writes flat deterministic
metrics to `audit_metrics.json`.

Clarifies and separates:
  1. 63 empirical calibrated spectroradiometric measurements over 3 observed days in Ottawa, Canada
     (22 half-hour schedule slots, 6 assignment rules, 100,000 resampled simulated profiles per rule,
     thresholds 250 / 1,000 / 10,000 lx)
  2. Cell 34 `Indoor (car)` pool misclassification (7,474.6 & 6,155.2 lx entering Morning Home / Home pools)
     versus Monte Carlo sampling uncertainty
  3. Persistence of the broad spread-vs-center conclusion alongside quantitative scenario shifts
  4. Workbook/Methods provenance checks, undisclosed wildfire smoke (26/63 rows), and day-office confounding
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

CASE_ID = "case_16"
CASE_DIR = Path(__file__).resolve().parent

PLACEHOLDERS: tuple[str, ...] = (
    "MH01", "MH02", "MC03", "MC04", "MC05",
    "MO06", "MO07", "MO08", "MO09", "MO10",
    "NN11", "NN12",
    "AO13", "AO14", "AO15", "AO16",
    "AC17", "AC18", "AC19",
    "AH20", "AH21", "AH22",
)
SLOT_TIMES: tuple[str, ...] = tuple(f"{8 + i // 2:02d}:{30 * (i % 2):02d}" for i in range(22))


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_16 data directory from argument, environment, or local defaults."""
    if data_dir is not None:
        return Path(data_dir)
    for env_key in ("SCIENCE_BUDDY_DATA_DIR", "DATA_DIR"):
        env_val = os.environ.get(env_key)
        if env_val:
            return Path(env_val)
    candidates = [
        CASE_DIR.parent / "data" / CASE_ID,
        Path(__file__).resolve().parent.parent.parent.joinpath("benchmarks", "nc_v2_pack", "cases", CASE_ID, "data"),
    ]
    for cand in candidates:
        if cand.is_dir():
            return cand
    return candidates[0]


def _run_rule(pools: list[np.ndarray], rng: np.random.Generator, n_sim: int = 100000) -> dict[str, float]:
    dt = 0.5
    dose = np.zeros(n_sim)
    t250 = np.zeros(n_sim)
    t1k = np.zeros(n_sim)
    t10k = np.zeros(n_sim)
    exp_d = 0.0
    for p in pools:
        exp_d += dt * float(np.mean(p))
        s = rng.choice(p, size=n_sim, replace=True)
        dose += dt * s
        t250 += dt * (s > 250)
        t1k += dt * (s > 1000)
        t10k += dt * (s > 10000)
    p25, med, p975 = np.percentile(dose, [2.5, 50.0, 97.5])
    return {
        "exp": round(exp_d, 1),
        "med": round(float(med), 1),
        "p25": round(float(p25), 1),
        "p975": round(float(p975), 1),
        "span95": round(float(p975 - p25), 1),
        "t250": float(np.median(t250)),
        "t1k": float(np.median(t1k)),
        "t10k": float(np.median(t10k)),
    }


def audit_case_16(data_dir: Path | None = None) -> dict[str, Any]:
    """Run all deterministic audit checks for case_16 and return flat metrics."""
    warnings.filterwarnings("ignore")
    d = resolve_data_dir(data_dir)
    root = d / "TabandehEtAl_npjBiolTimingSleep_2026"
    raw = pd.read_csv(root / "data" / "metadata_jeti_scenes.csv", index_col=0)
    medi_col = "X v,mel,D65 (MEDI) [lx]"

    df = raw[
        (raw["location"] == "Ottawa-CA")
        & (raw["protocol"] == "Trajectory")
        & (raw["date_x"].astype(str).str.replace("-", "").isin(["20230614", "20230616", "20230619"]))
    ].copy()
    df["dt"] = pd.to_datetime(
        df["date_x"].astype(str).str.replace("-", "") + df["time_x"].astype(str).str.zfill(4),
        format="%Y%m%d%H%M",
    )
    df = df.sort_values("dt").reset_index(drop=True)
    df["hour_min"] = df["dt"].dt.hour * 100 + df["dt"].dt.minute
    df["medi"] = df[medi_col].astype(float)
    df["slot_time"] = df["dt"].dt.floor("30min").dt.strftime("%H:%M")
    df["is_outdoor"] = df["view"].astype(str) == "Outdoor"
    df["is_indoor"] = df["view"].astype(str).str.contains("Indoor", na=False)

    # 1. Observed-day summaries (3 days, 63 measurements)
    day_doses = [float(g["medi"].values.sum() * 0.5) for _, g in df.groupby("date_x")]
    t1_mean_dose = round(float(np.mean(day_doses)), 2)

    # 2. Author Cell 34 classification vs Fixed classification (Indoor (car) -> MC)
    morn = df["hour_min"] <= 1259
    aft = df["hour_min"] >= 1359
    noon = (df["hour_min"] > 1259) & (df["hour_min"] < 1359)
    df["lg_orig"] = ""
    df.loc[morn & df["scene"].str.contains("Indoor") & ~df["scene"].str.contains("office", case=False), "lg_orig"] = "MH"
    df.loc[morn & df["scene"].str.contains("Indoor") & df["scene"].str.contains("office", case=False), "lg_orig"] = "MO"
    df.loc[morn & df["scene"].str.contains("Outdoor"), "lg_orig"] = "MC"
    df.loc[aft & df["scene"].str.contains("Indoor") & ~df["scene"].str.contains("office", case=False), "lg_orig"] = "AH"
    df.loc[aft & df["scene"].str.contains("Indoor") & df["scene"].str.contains("office", case=False), "lg_orig"] = "AO"
    df.loc[aft & df["scene"].str.contains("Outdoor"), "lg_orig"] = "AC"
    df.loc[noon, "lg_orig"] = "NN"

    df["lg_fix"] = df["lg_orig"].copy()
    df.loc[df["scene"] == "Indoor (car)", "lg_fix"] = "MC"

    car_vals = sorted([round(float(v), 1) for v in df.loc[df["scene"] == "Indoor (car)", "medi"].values], reverse=True)

    def _build_pools(col_lg: str) -> dict[str, list[np.ndarray]]:
        g = {c: df.loc[df[col_lg] == c, "medi"].values for c in ["MH", "MO", "MC", "AH", "AO", "AC", "NN"]}
        bm = {"H": np.r_[g["MH"], g["AH"]], "O": np.r_[g["MO"], g["AO"]], "C": np.r_[g["MC"], g["AC"]], "N": g["NN"]}
        return {
            "unrestricted": [df["medi"].values] * 22,
            "outdoor_only": [df.loc[df["is_outdoor"], "medi"].values] * 22,
            "indoor_only": [df.loc[df["is_indoor"], "medi"].values] * 22,
            "exact_slot": [df.loc[df["slot_time"] == t, "medi"].values for t in SLOT_TIMES],
            "broad_context": [bm["N" if ph[:2] == "NN" else ph[1]] for ph in PLACEHOLDERS],
            "activity_block": [g[ph[:2]] for ph in PLACEHOLDERS],
        }

    rng = np.random.default_rng(42)
    orig_pools = _build_pools("lg_orig")
    fix_pools = _build_pools("lg_fix")
    orig_res = {k: _run_rule(v, rng, n_sim=100000) for k, v in orig_pools.items()}
    fix_res = {k: _run_rule(fix_pools[k], rng, n_sim=100000) for k in ["broad_context", "activity_block"]}

    span_ratio = round(orig_res["unrestricted"]["span95"] / orig_res["exact_slot"]["span95"], 4)
    singleton_bins = int(sum(1 for p in orig_pools["exact_slot"] if len(p) == 1))

    mh_orig_mean = round(float(df.loc[df["lg_orig"] == "MH", "medi"].mean()), 2)
    mh_fix_mean = round(float(df.loc[df["lg_fix"] == "MH", "medi"].mean()), 2)
    mh_inflation = round(mh_orig_mean / mh_fix_mean, 2)
    h_orig_mean = round(float(df.loc[df["lg_orig"].isin(["MH", "AH"]), "medi"].mean()), 2)
    h_fix_mean = round(float(df.loc[df["lg_fix"].isin(["MH", "AH"]), "medi"].mean()), 2)
    h_inflation = round(h_orig_mean / h_fix_mean, 2)

    # 3. Table 3 tailored scenarios & provenance audit
    car_all = raw[raw["scene"].astype(str).str.contains("car", case=False, na=False)]
    n_car_all = int(len(car_all))
    car_mean_2 = round(float(car_all[medi_col].astype(float).mean()), 2)
    tail = pd.read_excel(root / "data" / "tailored_trajectory_sequences.xlsx", header=1)

    def _table3_contrasts(fix_provenance: bool = False) -> dict[str, float]:
        diffs: list[tuple[float, float, float]] = []
        for day in ["14", "16", "19"]:
            sc: dict[str, float] = {}
            for sname in [
                "commute_out_lunch_out",
                "commute_out_lunch_in",
                "commute_car_lunch_out",
                "commute_car_lunch_in",
            ]:
                arr = tail[f"{day}_{sname}"].dropna().values.astype(float).copy()
                if fix_provenance:
                    arr[np.isclose(arr, 6813.4, atol=0.1)] = car_mean_2
                    arr[np.isclose(arr, 1184.9, atol=0.1)] = 1185.9
                sc[sname] = float(arr.sum() * 0.5)
            comb = sc["commute_out_lunch_out"] - sc["commute_car_lunch_in"]
            comm = 0.5 * (
                (sc["commute_out_lunch_out"] - sc["commute_car_lunch_out"])
                + (sc["commute_out_lunch_in"] - sc["commute_car_lunch_in"])
            )
            lunc = 0.5 * (
                (sc["commute_out_lunch_out"] - sc["commute_out_lunch_in"])
                + (sc["commute_car_lunch_out"] - sc["commute_car_lunch_in"])
            )
            diffs.append((comb, comm, lunc))
        return {
            "comb_med": round(float(np.median([x[0] for x in diffs])), 2),
            "comm_med": round(float(np.median([x[1] for x in diffs])), 2),
            "lunch_med": round(float(np.median([x[2] for x in diffs])), 2),
        }

    t3_orig = _table3_contrasts(False)
    t3_fix = _table3_contrasts(True)
    all_medi_round = np.round(df["medi"].values, 1)
    day19_ci_vals = np.round(tail["19_commute_car_lunch_in"].dropna().values.astype(float), 1)
    has_1184_9 = bool(
        np.any(np.isclose(day19_ci_vals, 1184.9, atol=0.05))
        and not np.any(np.isclose(all_medi_round, 1184.9, atol=0.05))
    )
    day19_0900_out = round(float(tail.loc[2, "19_commute_out_lunch_out"]), 1)

    # 4. Undisclosed wildfire smoke, rooftop radiometer, and day-office confounding
    smoke_n = int((df["technotes"] == "wildfire smoke").sum())
    smoke_out_mean = round(float(df.loc[(df["technotes"] == "wildfire smoke") & df["is_outdoor"], "medi"].mean()), 2)
    nosmoke_out_mean = round(float(df.loc[(df["technotes"] != "wildfire smoke") & df["is_outdoor"], "medi"].mean()), 2)
    smoke_out_pct = round(100.0 * (smoke_out_mean - nosmoke_out_mean) / nosmoke_out_mean, 2)

    roof: dict[str, dict[str, float]] = {}
    for ds in ["20230614", "20230616", "20230619"]:
        rf = pd.read_csv(root / "data" / f"{ds}RoofBox1min.csv")
        rf["dt"] = pd.to_datetime(rf["DateTime"], errors="coerce")
        sub = rf[(rf["dt"].dt.hour >= 8) & (rf["dt"].dt.hour < 19)]
        roof[ds] = {
            "mean_lux": round(float(sub["Out Ill (Lux)"].mean()), 1),
            "diff_frac": round(float(sub["SPN1 Diff (W/m2)"].sum() / sub["SPN1 Total (W/m2)"].sum()), 3),
        }

    off_means = {int(dt_val): round(float(g["medi"].mean()), 2) for dt_val, g in df[df["scene"] == "Indoor (office)"].groupby("date_x")}
    office_ratio = round(max(off_means.values()) / min(off_means.values()), 2)

    out: dict[str, Any] = {
        "n_obs_total": int(len(df)),
        "n_obs_days": 3,
        "n_obs_indoor": int(df["is_indoor"].sum()),
        "n_obs_outdoor": int(df["is_outdoor"].sum()),
        "n_schedule_slots": 22,
        "n_assignment_rules": 6,
        "n_resampled_profiles_per_rule": 100000,
        "t1_mean_observed_dose_lxh": t1_mean_dose,
        "span95_ratio_unrestricted_vs_exact": span_ratio,
        "singleton_exact_slot_bins": singleton_bins,
        "car_obs_val1_lx": car_vals[0] if len(car_vals) > 0 else float("nan"),
        "car_obs_val2_lx": car_vals[1] if len(car_vals) > 1 else float("nan"),
        "mh_orig_mean_lx": mh_orig_mean,
        "mh_fix_mean_lx": mh_fix_mean,
        "mh_inflation_ratio": mh_inflation,
        "h_orig_mean_lx": h_orig_mean,
        "h_fix_mean_lx": h_fix_mean,
        "h_inflation_ratio": h_inflation,
        "broad_context_delta_med_lxh": round(orig_res["broad_context"]["med"] - fix_res["broad_context"]["med"], 1),
        "activity_block_delta_med_lxh": round(orig_res["activity_block"]["med"] - fix_res["activity_block"]["med"], 1),
        "t3_orig_comb_med_lxh": t3_orig["comb_med"],
        "t3_orig_comm_med_lxh": t3_orig["comm_med"],
        "t3_orig_lunch_med_lxh": t3_orig["lunch_med"],
        "t3_fix_comb_med_lxh": t3_fix["comb_med"],
        "t3_fix_comm_med_lxh": t3_fix["comm_med"],
        "t3_fix_lunch_med_lxh": t3_fix["lunch_med"],
        "n_metadata_rows_total": int(len(raw)),
        "n_car_rows_in_metadata": n_car_all,
        "car_mean_2_lx": car_mean_2,
        "car_hardcoded_excel_lx": 6813.4,
        "has_unmatched_1184_9_lx": has_1184_9,
        "day19_0900_outdoor_slot_lx": day19_0900_out,
        "wildfire_smoke_obs_n": smoke_n,
        "wildfire_smoke_obs_pct": round(100.0 * smoke_n / len(df), 1),
        "wildfire_smoke_outdoor_medi_pct_diff": smoke_out_pct,
        "roof_20230614_mean_lux": roof["20230614"]["mean_lux"],
        "roof_20230614_diff_frac": roof["20230614"]["diff_frac"],
        "roof_20230616_mean_lux": roof["20230616"]["mean_lux"],
        "roof_20230616_diff_frac": roof["20230616"]["diff_frac"],
        "roof_20230619_mean_lux": roof["20230619"]["mean_lux"],
        "roof_20230619_diff_frac": roof["20230619"]["diff_frac"],
        "office_medi_20230614_lx": off_means[20230614],
        "office_medi_20230616_lx": off_means[20230616],
        "office_medi_20230619_lx": off_means[20230619],
        "office_day_confounding_ratio": office_ratio,
    }

    for rname, r in orig_res.items():
        out[f"orig_{rname}_med_lxh"] = r["med"]
        out[f"orig_{rname}_p25_lxh"] = r["p25"]
        out[f"orig_{rname}_p975_lxh"] = r["p975"]
        out[f"orig_{rname}_span95_lxh"] = r["span95"]
        out[f"orig_{rname}_exp_lxh"] = r["exp"]
        out[f"orig_{rname}_tat250_h"] = r["t250"]
        out[f"orig_{rname}_tat1000_h"] = r["t1k"]
        out[f"orig_{rname}_tat10000_h"] = r["t10k"]

    for rname, r in fix_res.items():
        out[f"fix_{rname}_med_lxh"] = r["med"]
        out[f"fix_{rname}_p25_lxh"] = r["p25"]
        out[f"fix_{rname}_p975_lxh"] = r["p975"]
        out[f"fix_{rname}_span95_lxh"] = r["span95"]
        out[f"fix_{rname}_exp_lxh"] = r["exp"]
        out[f"fix_{rname}_tat250_h"] = r["t250"]
        out[f"fix_{rname}_tat1000_h"] = r["t1k"]
        out[f"fix_{rname}_tat10000_h"] = r["t10k"]

    return out


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json."""
    metrics = audit_case_16(data_dir)
    out_path = CASE_DIR / "audit_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote audit_metrics.json ({len(metrics)} flat keys) for {CASE_ID}", flush=True)
    return metrics


if __name__ == "__main__":
    run_audit()
