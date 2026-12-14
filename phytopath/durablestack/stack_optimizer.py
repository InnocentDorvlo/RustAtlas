"""
Module 6A: Pathogen-Informed Mechanistic Durable Resistance Stack Optimizer.

Extends HapSelect-style localGEBV / Optimal Haplotype Stacking (OHS) with hard
molecular plant pathology constraints:
  1. Structural-Class Diversity: rewards combining mechanistically distinct R-classes
     (e.g., CNL + WTK + RLK + non-canonical APR such as ABC/hexose transporter)
  2. Broad-Spectrum APR Backbone: requires >= min_apr_loci quantitative APR blocks
  3. Paired-NLR Co-Selection: enforces that sensor + helper NLR pairs (e.g., TdCNL1/TdCNL5,
     RGA4/RGA5, RPS4/RRS1) only grant resistance when BOTH partners are present in the stack
  4. Suppressor Exclusion: penalizes founder sets carrying known R-gene suppressor haplotypes
  5. Linkage-Drag & Agronomic Guardrail: jointly optimizes polygenic yield/heat localGEBV
     while penalizing excessive alien linkage drag.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


def optimize_durable_stack(
    blocks_meta_csv: str | Path,
    founders_hap_csv: str | Path,
    n_parents: int = 4,
    min_apr_loci: int = 1,
    min_distinct_r_classes: int = 2,
    w_res: float = 1.5,
    w_agron: float = 1.0,
    w_drag: float = 1.2,
    pop_size: int = 120,
    n_generations: int = 150,
    seed: int = 42,
    out_dir: str | Path | None = None,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """
    Run a Genetic Algorithm (GA) to select an optimal founder parent panel for
    assembling a durable, multi-class resistance + agronomic ideotype.

    Required columns in blocks_meta_csv:
      - block_id, locus_role ('Major_R', 'APR', 'Background', 'Suppressor')
      - mech_class (e.g., 'CNL', 'TNL', 'WTK', 'APR_Transporter', 'APR_QTL', 'Polygenic', 'Suppressor')
      - resistance_val, agronomic_val, drag_penalty
      - paired_partner (optional: block_id of required sensor/helper partner, else 'None')
      - field_efficacy (0..1 fraction of current pathogen population controlled)

    Required columns in founders_hap_csv:
      - block_id, followed by one column per candidate parent line (1 = carries favorable haplotype, 0 = absent)
    """
    meta = pd.read_csv(blocks_meta_csv)
    haps = pd.read_csv(founders_hap_csv)
    merged = pd.merge(meta, haps, on="block_id", how="inner")

    meta_cols = set(meta.columns)
    parent_cols = [c for c in merged.columns if c not in meta_cols]
    n_candidates = len(parent_cols)
    if n_candidates < n_parents:
        raise ValueError(f"Requested {n_parents} parents, but only {n_candidates} candidates available.")

    H = merged[parent_cols].to_numpy(dtype=float)  # (n_blocks, n_candidates)
    roles = merged["locus_role"].astype(str).tolist()
    classes = merged["mech_class"].astype(str).tolist()
    res_val = merged["resistance_val"].to_numpy(dtype=float)
    agron_val = merged["agronomic_val"].to_numpy(dtype=float)
    drag_val = merged["drag_penalty"].to_numpy(dtype=float)
    efficacy = merged["field_efficacy"].to_numpy(dtype=float) if "field_efficacy" in merged.columns else np.ones(len(merged))
    partners = merged["paired_partner"].fillna("None").astype(str).tolist() if "paired_partner" in merged.columns else ["None"] * len(merged)
    block_to_idx = {str(b): i for i, b in enumerate(merged["block_id"])}

    def _evaluate_panel(parent_indices: np.ndarray) -> Tuple[float, Dict[str, object]]:
        # Stackable coverage: maximum favorable haplotype available across chosen parents (OHS principle)
        sub = H[:, parent_indices]
        stack_present = (sub.max(axis=1) >= 0.5).astype(float)

        # Enforce paired-NLR coupling: if partner missing, neither yields resistance
        effective_present = stack_present.copy()
        for i, partner_id in enumerate(partners):
            if partner_id != "None" and partner_id in block_to_idx:
                p_idx = block_to_idx[partner_id]
                if stack_present[p_idx] < 0.5:
                    effective_present[i] = 0.0

        # Effective resistance weighted by current pathogen-population efficacy
        res_score = float(np.sum(effective_present * res_val * efficacy))
        agron_score = float(np.sum(stack_present * agron_val))
        drag_score = float(np.sum(stack_present * drag_val))

        # Mechanistic diversity & constraints
        apr_covered = sum(1 for i, r in enumerate(roles) if r == "APR" and effective_present[i] > 0.5)
        major_classes = {
            classes[i]
            for i, r in enumerate(roles)
            if r == "Major_R" and effective_present[i] > 0.5 and efficacy[i] >= 0.5
        }
        suppressors_present = sum(1 for i, r in enumerate(roles) if r == "Suppressor" and stack_present[i] > 0.5)

        # Genetic diversity bonus (mean pairwise Euclidean distance among selected parents)
        if len(parent_indices) > 1:
            dists = []
            for a in range(len(parent_indices)):
                for b in range(a + 1, len(parent_indices)):
                    dists.append(float(np.mean(np.abs(sub[:, a] - sub[:, b]))))
            div_bonus = 2.0 * float(np.mean(dists))
        else:
            div_bonus = 0.0

        # Hard constraint penalties
        penalty = 0.0
        if apr_covered < min_apr_loci:
            penalty += 15.0 * (min_apr_loci - apr_covered)
        if len(major_classes) < min_distinct_r_classes:
            penalty += 12.0 * (min_distinct_r_classes - len(major_classes))
        penalty += 20.0 * suppressors_present

        # Class-diversity synergy bonus (reward multi-class pyramids)
        synergy_bonus = 3.5 * len(major_classes) + 2.5 * min(apr_covered, 3)

        fitness = w_res * res_score + w_agron * agron_score - w_drag * drag_score + synergy_bonus + div_bonus - penalty

        details = {
            "fitness": round(fitness, 3),
            "resistance_score": round(res_score, 3),
            "agronomic_score": round(agron_score, 3),
            "linkage_drag": round(drag_score, 3),
            "apr_loci_covered": int(apr_covered),
            "distinct_major_R_classes": sorted(major_classes),
            "suppressors_included": int(suppressors_present),
            "parent_diversity": round(div_bonus / 2.0, 4),
            "stacked_blocks": [str(merged.at[i, "block_id"]) for i in range(len(merged)) if effective_present[i] > 0.5 and roles[i] in ("Major_R", "APR")],
        }
        return fitness, details

    # Genetic Algorithm over parent subsets
    rng = np.random.default_rng(seed)
    population = [np.sort(rng.choice(n_candidates, size=n_parents, replace=False)) for _ in range(pop_size)]

    best_idx = population[0]
    best_fit, best_det = _evaluate_panel(best_idx)

    for _ in range(n_generations):
        scored = []
        for ind in population:
            f, _ = _evaluate_panel(ind)
            scored.append((f, ind))
        scored.sort(key=lambda x: x[0], reverse=True)
        if scored[0][0] > best_fit:
            best_fit, best_det = _evaluate_panel(scored[0][1])
            best_idx = scored[0][1].copy()

        # Elitism + crossover + mutation
        elites = [ind.copy() for _, ind in scored[: max(4, pop_size // 5)]]
        next_pop = elites[:]
        while len(next_pop) < pop_size:
            p1 = elites[int(rng.integers(0, len(elites)))]
            p2 = elites[int(rng.integers(0, len(elites)))]
            pool = np.unique(np.concatenate([p1, p2]))
            if len(pool) >= n_parents:
                child = np.sort(rng.choice(pool, size=n_parents, replace=False))
            else:
                child = np.sort(rng.choice(n_candidates, size=n_parents, replace=False))
            # Mutate one parent with probability 0.35
            if rng.random() < 0.35:
                avail = np.setdiff1d(np.arange(n_candidates), child)
                if len(avail) > 0:
                    pos = int(rng.integers(0, n_parents))
                    child[pos] = int(rng.choice(avail))
                    child = np.sort(child)
            next_pop.append(child)
        population = next_pop

    # Benchmark against naive truncation selection (top n_parents by total raw score)
    naive_scores = (H * (w_res * res_val[:, None] * efficacy[:, None] + w_agron * agron_val[:, None] - w_drag * drag_val[:, None])).sum(axis=0)
    naive_idx = np.argsort(naive_scores)[::-1][:n_parents]
    _, naive_det = _evaluate_panel(naive_idx)

    selected_parents = [parent_cols[i] for i in best_idx]
    naive_parents = [parent_cols[i] for i in naive_idx]

    parent_table = pd.DataFrame(
        [
            {
                "parent_id": parent_cols[i],
                "selected_by_GA": i in best_idx,
                "selected_by_truncation": i in naive_idx,
                "n_major_R": int(sum(1 for r_i, r in enumerate(roles) if r == "Major_R" and H[r_i, i] >= 0.5)),
                "n_APR": int(sum(1 for r_i, r in enumerate(roles) if r == "APR" and H[r_i, i] >= 0.5)),
                "has_suppressor": bool(any(r == "Suppressor" and H[r_i, i] >= 0.5 for r_i, r in enumerate(roles))),
                "raw_index_score": round(float(naive_scores[i]), 3),
            }
            for i in range(n_candidates)
        ]
    ).sort_values(["selected_by_GA", "raw_index_score"], ascending=[False, False]).reset_index(drop=True)

    summary = {
        "n_parents_selected": n_parents,
        "ga_optimal_parents": selected_parents,
        "ga_metrics": best_det,
        "truncation_baseline_parents": naive_parents,
        "truncation_metrics": naive_det,
        "fitness_gain_over_truncation": round(best_det["fitness"] - naive_det["fitness"], 3),
    }

    if out_dir is not None:
        out_root = Path(out_dir)
        out_root.mkdir(parents=True, exist_ok=True)
        parent_table.to_csv(out_root / "founder_selection_comparison.csv", index=False)
        (out_root / "durable_stack_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    return parent_table, summary
