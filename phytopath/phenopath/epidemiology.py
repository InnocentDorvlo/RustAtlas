"""
Module 5B: Quantitative Plant Disease Epidemiology, Virulence Diversity & Heat-Immunity GxE.

Provides standardized epidemiological metrics across cereal & dicot pathosystems:
  1. AUDPC (Area Under the Disease Progress Curve), relative AUDPC (rAUDPC),
     and apparent logistic infection rate (r_L) per genotype x environment x race.
  2. Pathogen Race Virulence Complexity & Diversity (Shannon H', Simpson 1-D,
     mean virulence complexity per isolate across differential host sets).
  3. Heat/Drought-Immunity Sensitivity Index: identifies temperature-sensitive
     R-genes (loss of immunity under heat) vs. thermostable / stress-resilient lines.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


def compute_audpc(
    progress_csv: str | Path,
    out_csv: str | Path | None = None,
) -> pd.DataFrame:
    """
    Compute AUDPC, rAUDPC, final severity, and logistic apparent infection rate.

    Required columns in progress_csv:
      - genotype, env (optional), race (optional), rep (optional)
      - day (numeric days post inoculation / days after sowing)
      - severity_pct (0..100 disease severity)
    """
    df = pd.read_csv(progress_csv)
    group_cols = [c for c in ["genotype", "env", "race", "rep"] if c in df.columns]
    if not group_cols:
        group_cols = ["genotype"]

    rows: List[Dict[str, object]] = []
    for keys, grp in df.groupby(group_cols):
        g = grp.sort_values("day")
        t = g["day"].to_numpy(dtype=float)
        y = g["severity_pct"].to_numpy(dtype=float)
        if len(t) < 2:
            continue

        # Trapezoidal AUDPC
        audpc = float(np.sum(0.5 * (y[:-1] + y[1:]) * np.diff(t)))
        duration = float(t[-1] - t[0])
        raudpc = audpc / (100.0 * duration) if duration > 0 else 0.0

        # Logistic apparent infection rate: slope of logit(y/100) vs day
        p = np.clip(y / 100.0, 1e-4, 1.0 - 1e-4)
        logits = np.log(p / (1.0 - p))
        slope = float(np.polyfit(t, logits, 1)[0]) if np.std(t) > 0 else 0.0

        key_vals = keys if isinstance(keys, tuple) else (keys,)
        row = dict(zip(group_cols, key_vals))
        row.update(
            {
                "n_timepoints": len(t),
                "duration_days": round(duration, 2),
                "initial_severity_pct": round(float(y[0]), 2),
                "final_severity_pct": round(float(y[-1]), 2),
                "AUDPC": round(audpc, 2),
                "rAUDPC": round(raudpc, 4),
                "logistic_rate_rL": round(slope, 4),
            }
        )
        rows.append(row)

    res = pd.DataFrame(rows).sort_values("rAUDPC", ascending=True).reset_index(drop=True)
    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(out_path, index=False)
    return res


def compute_virulence_diversity(
    differential_csv: str | Path,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """
    Analyze pathogen isolate virulence matrix across differential host R-genes.

    Required columns: isolate_id, followed by one binary column per differential R-gene
    (1 = virulent on that R-gene, 0 = avirulent).
    """
    df = pd.read_csv(differential_csv)
    r_cols = [c for c in df.columns if c not in ("isolate_id", "region", "year")]
    mat = df[r_cols].to_numpy(dtype=int)

    # Race pathotype binary string
    pathotypes = ["".join(str(x) for x in row) for row in mat]
    complexity = mat.sum(axis=1)

    _, counts = np.unique(pathotypes, return_counts=True)
    freqs = counts / counts.sum()
    shannon_h = float(-np.sum(freqs * np.log(freqs)))
    simpson_d = float(1.0 - np.sum(freqs ** 2))

    # Per R-gene virulence frequency (critical for deciding which R-genes are still effective!)
    r_eff = pd.DataFrame(
        {
            "R_gene": r_cols,
            "virulence_freq": np.round(mat.mean(axis=0), 4),
            "field_efficacy_pct": np.round(100.0 * (1.0 - mat.mean(axis=0)), 2),
            "deployment_status": [
                "EFFECTIVE" if vf <= 0.15 else ("PARTIALLY_ERODED" if vf <= 0.50 else "DEFEATED")
                for vf in mat.mean(axis=0)
            ],
        }
    ).sort_values("virulence_freq")

    summary = {
        "n_isolates": int(len(df)),
        "n_differential_R_genes": int(len(r_cols)),
        "n_unique_races": int(len(counts)),
        "mean_virulence_complexity": round(float(complexity.mean()), 2),
        "max_virulence_complexity": int(complexity.max()),
        "shannon_diversity_H": round(shannon_h, 4),
        "simpson_diversity_1_D": round(simpson_d, 4),
        "effective_R_genes": r_eff[r_eff["deployment_status"] == "EFFECTIVE"]["R_gene"].tolist(),
        "defeated_R_genes": r_eff[r_eff["deployment_status"] == "DEFEATED"]["R_gene"].tolist(),
    }
    return r_eff.reset_index(drop=True), summary


def analyze_heat_immunity_sensitivity(
    audpc_df: pd.DataFrame,
    control_env: str = "Control_20C",
    stress_env: str = "HeatDrought_32C",
) -> pd.DataFrame:
    """
    Quantify temperature/drought breakdown of disease resistance across genotypes.
    Flags thermosensitive R-genes (low rAUDPC at 20C, sharp jump at 32C) vs.
    thermostable resistance lines.
    """
    piv = (
        audpc_df.groupby(["genotype", "env"])["rAUDPC"]
        .mean()
        .unstack()
        .reset_index()
    )
    if control_env not in piv.columns or stress_env not in piv.columns:
        raise ValueError(f"Expected environments '{control_env}' and '{stress_env}' in AUDPC table.")

    piv["delta_rAUDPC_stress"] = (piv[stress_env] - piv[control_env]).round(4)
    piv["thermostability_class"] = [
        "THERMOSTABLE_RESISTANT"
        if (c <= 0.20 and s <= 0.25)
        else (
            "HEAT_SENSITIVE_R_BREAKDOWN"
            if (c <= 0.20 and (s - c) >= 0.20)
            else ("HIGH_TEMP_APR_HTAP" if (c >= 0.30 and s <= 0.20) else "SUSCEPTIBLE_OR_MODERATE")
        )
        for c, s in zip(piv[control_env], piv[stress_env])
    ]
    return piv.sort_values([stress_env, control_env]).reset_index(drop=True)
