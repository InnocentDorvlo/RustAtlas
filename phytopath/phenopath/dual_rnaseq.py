"""
Module 5C: Host-Pathogen Dual RNA-seq Co-Expression & Immunity-Stress Crosstalk Profiler.

Links simultaneous host (e.g., NLRs, WTKs, CBP60/SA regulators, heat-shock factors)
and pathogen (secreted effectors / Avrs) expression profiles across infection timepoints
or stress treatments:
  - Identifies significant positive/negative host-pathogen gene correlation pairs
    (e.g., effector induction suppressing host SA/CBP60 targets or activating R-genes)
  - Computes sample-level Immune Activation vs. Growth/Abiotic Stress balance scores.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats


def analyze_dual_rnaseq_crosstalk(
    host_expr_csv: str | Path,
    pathogen_expr_csv: str | Path,
    min_abs_r: float = 0.70,
    max_pvalue: float = 0.05,
    out_csv: str | Path | None = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Correlate host immune/stress genes against pathogen effectors across shared samples.

    Required format for both CSVs:
      - gene_id, module (e.g., NLR, SA_CBP60, HeatStress, Growth, Effector), followed by
        sample expression columns (TPM or log2-normalized counts).
    """
    host = pd.read_csv(host_expr_csv)
    path = pd.read_csv(pathogen_expr_csv)

    meta = {"gene_id", "module", "annotation"}
    shared_samples = [c for c in host.columns if c in path.columns and c not in meta]
    if len(shared_samples) < 4:
        raise ValueError(f"Need >=4 shared Dual RNA-seq samples; found {len(shared_samples)}.")

    H = host[shared_samples].to_numpy(dtype=float)
    P = path[shared_samples].to_numpy(dtype=float)

    edges: List[Dict[str, object]] = []
    for i in range(len(host)):
        if np.std(H[i]) < 1e-8:
            continue
        for j in range(len(path)):
            if np.std(P[j]) < 1e-8:
                continue
            r_val, p_val = stats.pearsonr(H[i], P[j])
            if abs(r_val) >= min_abs_r and p_val <= max_pvalue:
                edges.append(
                    {
                        "host_gene": host.at[i, "gene_id"],
                        "host_module": host.at[i, "module"] if "module" in host.columns else "Host",
                        "pathogen_gene": path.at[j, "gene_id"],
                        "pathogen_module": path.at[j, "module"] if "module" in path.columns else "Pathogen",
                        "pearson_r": round(float(r_val), 4),
                        "pvalue": float(p_val),
                        "interaction_type": "CO_INDUCED_RECOGNITION_OR_RESPONSE" if r_val > 0 else "EFFECTOR_SUPPRESSION_CANDIDATE",
                    }
                )

    edges_df = pd.DataFrame(edges)
    if not edges_df.empty:
        edges_df = edges_df.sort_values("pvalue").reset_index(drop=True)

    # Module-level mean z-score activity across samples (Growth-Defense / Heat-Immunity trajectory)
    z_host = (H - H.mean(axis=1, keepdims=True)) / np.maximum(H.std(axis=1, keepdims=True), 1e-8)
    z_df = pd.DataFrame(z_host, columns=shared_samples)
    z_df["module"] = host["module"] if "module" in host.columns else "Host"
    module_summary = z_df.groupby("module")[shared_samples].mean().round(3).reset_index()

    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        edges_df.to_csv(out_path, index=False)

    return edges_df, module_summary
