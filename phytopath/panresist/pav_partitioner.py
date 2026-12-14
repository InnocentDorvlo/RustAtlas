"""
Module 4A: Super-Pangenome Core-to-Dispensable Partitioning & Heaps' Law Openness Fit.

Analyzes gene/NLR/WTK presence-absence (PAV) or copy-number (CNV) matrices across
multi-genome / multi-subgenome assemblies:
  - Partitions loci into Core (>=95%), Soft-core (80-<95%), Shell (20-<80%), Cloud (<20%)
  - Fits Heaps' law (pan-size = kappa * N^gamma) via bootstrap permutations to test
    whether the resistance-gene repertoire is Open (gamma > 0) or Closed
  - Emits per-locus statistics CSV, summary JSON, and publication-quality saturation plot
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def _heaps_model(n: np.ndarray, kappa: float, gamma: float) -> np.ndarray:
    return kappa * np.power(n, gamma)


def analyze_pangenome_pav(
    matrix_csv: str | Path,
    id_col: str = "locus_id",
    n_boot: int = 100,
    seed: int = 42,
    out_dir: str | Path | None = None,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """
    Partition a PAV/CNV matrix (rows=loci, columns=genomes/subgenomes, values=copy counts >=0)
    and compute Heaps' law pangenome saturation curves.
    """
    df = pd.read_csv(matrix_csv)
    meta_cols = [c for c in [id_col, "gene_class", "chrom", "subgenome"] if c in df.columns]
    genome_cols = [c for c in df.columns if c not in meta_cols]
    if len(genome_cols) < 3:
        raise ValueError("Need at least 3 genome/subgenome columns in PAV/CNV matrix.")

    cnv = df[genome_cols].to_numpy(dtype=float)
    pav = (cnv > 0).astype(int)
    n_loci, n_genomes = pav.shape

    present_counts = pav.sum(axis=1)
    present_frac = present_counts / n_genomes

    def _tier(f: float) -> str:
        if f >= 0.95:
            return "Core"
        if f >= 0.80:
            return "Soft-core"
        if f >= 0.20:
            return "Shell"
        return "Cloud"

    locus_stats = df[meta_cols].copy()
    locus_stats["genomes_present"] = present_counts
    locus_stats["presence_freq"] = np.round(present_frac, 4)
    locus_stats["pangenome_tier"] = [_tier(f) for f in present_frac]
    locus_stats["mean_cnv"] = np.round(cnv.mean(axis=1), 3)
    locus_stats["max_cnv"] = cnv.max(axis=1).astype(int)
    locus_stats["cnv_sd"] = np.round(cnv.std(axis=1), 3)

    # Bootstrap permutation saturation curves
    rng = np.random.default_rng(seed)
    pan_curves = np.zeros((n_boot, n_genomes), dtype=float)
    core_curves = np.zeros((n_boot, n_genomes), dtype=float)

    for b in range(n_boot):
        order = rng.permutation(n_genomes)
        ordered = pav[:, order]
        cum_present = np.cumsum(ordered, axis=1)
        pan_curves[b] = (cum_present > 0).sum(axis=0)
        core_curves[b] = (cum_present == np.arange(1, n_genomes + 1)).sum(axis=0)

    x_n = np.arange(1, n_genomes + 1, dtype=float)
    pan_mean = pan_curves.mean(axis=0)
    pan_sd = pan_curves.std(axis=0)
    core_mean = core_curves.mean(axis=0)
    core_sd = core_curves.std(axis=0)

    # Fit Heaps' law: P(N) = kappa * N^gamma (new genes decay as N^(gamma - 1))
    popt, _ = curve_fit(_heaps_model, x_n, pan_mean, p0=[pan_mean[0], 0.2], bounds=([0.0, 0.0], [1e7, 1.5]))
    kappa, gamma = float(popt[0]), float(popt[1])
    alpha_heaps = 1.0 - gamma  # Open if alpha <= 1 (i.e. gamma > 0)

    tier_counts = locus_stats["pangenome_tier"].value_counts().to_dict()
    summary: Dict[str, object] = {
        "n_loci": int(n_loci),
        "n_genomes": int(n_genomes),
        "tier_counts": {k: int(tier_counts.get(k, 0)) for k in ("Core", "Soft-core", "Shell", "Cloud")},
        "heaps_kappa": round(kappa, 3),
        "heaps_gamma": round(gamma, 4),
        "heaps_alpha": round(alpha_heaps, 4),
        "pangenome_status": "Open (active R-gene turnover)" if gamma > 0.05 else "Near-closed",
        "final_pan_size": round(float(pan_mean[-1]), 1),
        "final_core_size": round(float(core_mean[-1]), 1),
    }

    if out_dir is not None:
        out_root = Path(out_dir)
        out_root.mkdir(parents=True, exist_ok=True)
        locus_stats.to_csv(out_root / "pangenome_locus_partition.csv", index=False)
        (out_root / "pangenome_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

        # Publication-grade 2-panel figure
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=200)
        ax1.fill_between(x_n, pan_mean - pan_sd, pan_mean + pan_sd, color="#2563EB", alpha=0.2)
        ax1.plot(x_n, pan_mean, color="#1D4ED8", lw=2.2, label=f"Pan-genome ($\\gamma={gamma:.3f}$)")
        ax1.fill_between(x_n, core_mean - core_sd, core_mean + core_sd, color="#DC2626", alpha=0.2)
        ax1.plot(x_n, core_mean, color="#B91C1C", lw=2.2, label="Strict Core")
        ax1.set_xlabel("Number of Genomes / Subgenomes ($N$)")
        ax1.set_ylabel("Number of Resistance Loci")
        ax1.set_title("Super-Pangenome Saturation (Heaps' Law)")
        ax1.legend(frameon=False)
        ax1.spines[["top", "right"]].set_visible(False)

        tiers = ["Core", "Soft-core", "Shell", "Cloud"]
        colors = ["#1E3A8A", "#3B82F6", "#F59E0B", "#EF4444"]
        vals = [summary["tier_counts"][t] for t in tiers]
        bars = ax2.bar(tiers, vals, color=colors, edgecolor="#1F2937", linewidth=0.7)
        for bar, v in zip(bars, vals):
            ax2.text(bar.get_x() + bar.get_width() / 2, v + 0.5, str(v), ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax2.set_ylabel("Number of Loci")
        ax2.set_title("Core-to-Dispensable Partitioning")
        ax2.spines[["top", "right"]].set_visible(False)

        plt.tight_layout()
        fig.savefig(out_root / "pangenome_saturation.png", dpi=200)
        plt.close(fig)

    return locus_stats, summary
