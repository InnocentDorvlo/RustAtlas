"""
Module 4B: Alien Introgression Breakpoint & Linkage-Drag Profiler.

Critical for wild-relative resistance breeding (e.g., Aegilops speltoides Lr28,
Triticum dicoccoides wild emmer NLRs, Solanum wild-relative late blight Rpi genes):
  - Detects alien/wild donor introgression segments per breeding line from SNP/haploblock
    donor-identity matrices
  - Computes introgression span (Mb), flanking crossover breakpoints around the target R-locus,
    and per-line Introgression Fitness Index:
        IFI = w_res * Resistance_Gain - w_drag * Linkage_Drag_Penalty
  - Ranks recombinant progeny for rapid alien-segment shrinkage & background recovery.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


def profile_introgression_drag(
    blocks_csv: str | Path,
    target_chrom: str,
    target_pos_mb: float,
    w_res: float = 1.0,
    w_drag: float = 1.0,
    donor_threshold: float = 0.6,
    out_csv: str | Path | None = None,
) -> pd.DataFrame:
    """
    Profile alien introgression size and linkage drag across recombinant lines.

    Required columns in blocks_csv:
      - block_id, chrom, start_mb, end_mb
      - resistance_effect (additive or fixed resistance gain of donor allele)
      - agronomic_drag (negative yield/quality/maturity penalty when donor allele present; >=0 magnitude)
      - One column per breeding line with donor ancestry fraction in [0, 1]
        (0 = elite recipient, 0.5 = heterozygous introgression, 1 = homozygous donor).
    """
    df = pd.read_csv(blocks_csv)
    meta = ["block_id", "chrom", "start_mb", "end_mb", "resistance_effect", "agronomic_drag"]
    line_cols = [c for c in df.columns if c not in meta]

    chrom_df = df[df["chrom"].astype(str) == str(target_chrom)].sort_values("start_mb").reset_index(drop=True)
    if chrom_df.empty:
        raise ValueError(f"Chromosome '{target_chrom}' not found in {blocks_csv}.")

    # Identify target R-gene block containing or nearest to target_pos_mb
    midpoints = 0.5 * (chrom_df["start_mb"].to_numpy() + chrom_df["end_mb"].to_numpy())
    target_idx = int(np.argmin(np.abs(midpoints - target_pos_mb)))
    target_block_id = str(chrom_df.at[target_idx, "block_id"])

    rows: List[Dict[str, object]] = []
    for line in line_cols:
        anc = chrom_df[line].to_numpy(dtype=float)
        carries_target = bool(anc[target_idx] >= donor_threshold)

        # Expand left and right from target_idx while contiguous donor ancestry >= threshold
        left_idx = target_idx
        right_idx = target_idx
        if carries_target:
            while left_idx > 0 and anc[left_idx - 1] >= donor_threshold:
                left_idx -= 1
            while right_idx < len(chrom_df) - 1 and anc[right_idx + 1] >= donor_threshold:
                right_idx += 1
            seg_start = float(chrom_df.at[left_idx, "start_mb"])
            seg_end = float(chrom_df.at[right_idx, "end_mb"])
            seg_len_mb = round(seg_end - seg_start, 3)
            n_donor_blocks = right_idx - left_idx + 1
        else:
            seg_start, seg_end, seg_len_mb, n_donor_blocks = np.nan, np.nan, 0.0, 0

        # Genome-wide elite background recovery (excluding target block)
        all_anc = df[line].to_numpy(dtype=float)
        bg_mask = df["block_id"].astype(str).to_numpy() != target_block_id
        elite_recovery_pct = round(100.0 * float(1.0 - all_anc[bg_mask].mean()), 2)

        # Resistance gain & linkage drag penalty on target chromosome
        res_gain = float(np.sum(anc * chrom_df["resistance_effect"].to_numpy(dtype=float)))
        drag_pen = float(np.sum(anc * chrom_df["agronomic_drag"].to_numpy(dtype=float)))
        ifi = w_res * res_gain - w_drag * drag_pen

        rows.append(
            {
                "line_id": line,
                "target_block": target_block_id,
                "carries_target_R": carries_target,
                "introgression_start_mb": seg_start,
                "introgression_end_mb": seg_end,
                "introgression_span_mb": seg_len_mb,
                "contiguous_donor_blocks": n_donor_blocks,
                "elite_background_recovery_pct": elite_recovery_pct,
                "resistance_gain": round(res_gain, 3),
                "linkage_drag_penalty": round(drag_pen, 3),
                "introgression_fitness_index": round(ifi, 3),
                "selection_tier": (
                    "IDEAL_RECOMBINANT"
                    if (carries_target and seg_len_mb <= 5.0 and drag_pen <= 1.0)
                    else ("CANDIDATE_SHRINK_FURTHER" if carries_target else "SUSCEPTIBLE_NO_R")
                ),
            }
        )

    res = pd.DataFrame(rows).sort_values(
        by=["carries_target_R", "introgression_fitness_index", "introgression_span_mb"],
        ascending=[False, False, True],
    ).reset_index(drop=True)

    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(out_path, index=False)
    return res
