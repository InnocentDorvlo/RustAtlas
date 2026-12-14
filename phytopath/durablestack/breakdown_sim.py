"""
Module 6B: Host-Pathogen Co-Evolution & Resistance Durability Forward Simulator.

Quantitatively compares deployment strategies over T growing seasons under realistic
pathogen evolutionary dynamics (supporting haploid/asexual fungi/bacteria AND
dikaryotic n+n rust fungi with somatic LOH & stepwise virulence mutation):
  - Strategy 1: Single Major R-gene (monoculture)
  - Strategy 2: Dual Major R-gene Pyramid (2 distinct classes, no APR)
  - Strategy 3: Durable Stack (2 distinct Major R-classes + quantitative APR backbone)
  - Strategy 4: Polygenic APR-only (partial resistance, low selection pressure)

Outputs per-season pathogen virulence frequency, field disease severity, time-to-breakdown
(seasons until severity >= 25%), and a publication-ready durability curve figure.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def simulate_resistance_durability(
    n_seasons: int = 20,
    n_replicates: int = 50,
    pathogen_ploidy: str = "dikaryon",
    mutation_rate: float = 1e-4,
    loh_rate: float = 5e-3,
    virulence_fitness_cost: float = 0.08,
    apr_suppression: float = 0.65,
    seed: int = 42,
    out_dir: str | Path | None = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Simulate field durability of 4 resistance deployment strategies over `n_seasons`.
    """
    rng = np.random.default_rng(seed)

    strategies = {
        "Single_Major_R": {"n_R": 1, "has_apr": False},
        "Dual_R_Pyramid": {"n_R": 2, "has_apr": False},
        "Durable_2R_plus_APR": {"n_R": 2, "has_apr": True},
        "Polygenic_APR_Only": {"n_R": 0, "has_apr": True},
    }

    records: List[Dict[str, object]] = []
    breakdown_rows: List[Dict[str, object]] = []

    for strat_name, cfg in strategies.items():
        n_R = cfg["n_R"]
        has_apr = cfg["has_apr"]
        breakdown_times = []

        for rep in range(n_replicates):
            # Track frequency of virulent genotypes capable of defeating ALL deployed Major R-genes
            if n_R == 0:
                vir_freq = 1.0
            else:
                # Initial standing virulence frequency drops exponentially with number of stacked independent R classes
                p_single_init = 0.015 if pathogen_ploidy == "haploid" else 0.008
                vir_freq = float(np.clip(rng.normal(p_single_init ** n_R, (p_single_init ** n_R) * 0.25), 1e-7, 0.2))

            broken_season = n_seasons + 1
            for season in range(1, n_seasons + 1):
                if n_R > 0:
                    # Effective mutational/LOH influx of new double/single escape genotypes
                    if pathogen_ploidy == "dikaryon":
                        # Heterozygous Avr/avr isolates can undergo somatic LOH to avr/avr
                        influx = (mutation_rate + 0.15 * loh_rate) ** n_R
                    else:
                        influx = mutation_rate ** n_R

                    # Selection advantage on resistant host: virulent strains reproduce freely,
                    # avirulent strains are blocked (fitness ~0.02); APR reduces epidemic multiplication rate
                    # and blunts selective differential between virulent & avirulent strains!
                    apr_factor = (1.0 - apr_suppression) if has_apr else 1.0
                    w_vir = (1.0 - virulence_fitness_cost * n_R) * (0.45 + 0.55 * apr_factor)
                    w_avir = 0.08 if not has_apr else 0.16

                    # Stochastic demographic & migration noise
                    p = min(1.0, vir_freq + influx * rng.lognormal(0.0, 0.4))
                    w_bar = p * w_vir + (1.0 - p) * w_avir
                    # Growth rate dampened when APR keeps inoculum size low
                    step_strength = 0.55 if has_apr else 1.0
                    p_next = p + step_strength * ((p * w_vir / max(w_bar, 1e-9)) - p)
                    vir_freq = float(np.clip(p_next, 0.0, 1.0))

                # Realized field disease severity (%)
                if n_R == 0:
                    base_sev = 100.0 * (1.0 - apr_suppression)
                else:
                    max_sev = 100.0 * (1.0 - apr_suppression) if has_apr else 92.0
                    base_sev = max_sev * vir_freq + 2.0 * (1.0 - vir_freq)
                severity = float(np.clip(base_sev + rng.normal(0.0, 1.8), 0.0, 100.0))

                if severity >= 25.0 and broken_season > n_seasons:
                    broken_season = season

                records.append(
                    {
                        "strategy": strat_name,
                        "replicate": rep,
                        "season": season,
                        "virulent_race_freq": round(vir_freq, 5),
                        "field_severity_pct": round(severity, 2),
                    }
                )
            breakdown_times.append(broken_season)

        bt = np.array(breakdown_times, dtype=float)
        breakdown_rows.append(
            {
                "strategy": strat_name,
                "pathogen_ploidy": pathogen_ploidy,
                "median_seasons_to_breakdown": round(float(np.median(bt)), 1),
                "pct_replicates_durable_full_horizon": round(100.0 * float((bt > n_seasons).mean()), 1),
                "mean_final_severity_pct": round(
                    float(pd.DataFrame(records).query("strategy == @strat_name and season == @n_seasons")["field_severity_pct"].mean()),
                    2,
                ),
            }
        )

    traj_df = pd.DataFrame(records)
    summary_df = pd.DataFrame(breakdown_rows).sort_values("median_seasons_to_breakdown", ascending=False).reset_index(drop=True)

    if out_dir is not None:
        out_root = Path(out_dir)
        out_root.mkdir(parents=True, exist_ok=True)
        traj_df.to_csv(out_root / "durability_trajectories.csv", index=False)
        summary_df.to_csv(out_root / "durability_summary.csv", index=False)

        # Publication durability plot
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=200)
        palette = {
            "Single_Major_R": "#DC2626",
            "Dual_R_Pyramid": "#D97706",
            "Durable_2R_plus_APR": "#059669",
            "Polygenic_APR_Only": "#2563EB",
        }
        for strat, grp in traj_df.groupby("strategy"):
            stats_s = grp.groupby("season")["field_severity_pct"].agg(["mean", "std"]).reset_index()
            c = palette.get(strat, "#374151")
            ax.fill_between(
                stats_s["season"],
                np.clip(stats_s["mean"] - stats_s["std"], 0, 100),
                np.clip(stats_s["mean"] + stats_s["std"], 0, 100),
                color=c,
                alpha=0.16,
            )
            ax.plot(stats_s["season"], stats_s["mean"], color=c, lw=2.3, label=strat.replace("_", " "))
        ax.axhline(25.0, color="#6B7280", ls="--", lw=1.2, label="Economic Breakdown Threshold (25%)")
        ax.set_xlabel("Growing Season")
        ax.set_ylabel("Field Disease Severity (%)")
        ax.set_title(f"Resistance Durability Under {pathogen_ploidy.capitalize()} Pathogen Co-Evolution")
        ax.set_ylim(0, 100)
        ax.legend(frameon=False, fontsize=8.5)
        ax.spines[["top", "right"]].set_visible(False)
        plt.tight_layout()
        fig.savefig(out_root / "resistance_durability_curves.png", dpi=200)
        plt.close(fig)

    return traj_df, summary_df
