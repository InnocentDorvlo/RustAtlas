"""
Module 1B: MutRNA-Seq / MutRenSeq / MutChromSeq Causal R-Gene Candidate Ranker.

Aggregates variant calls across multiple independent susceptible EMS mutants vs.
resistant wild-type control, scores canonical EMS G:C -> A:T transitions,
nonsynonymous/nonsense/splice impact, independent mutant allele convergence,
and ranks candidate transcripts/genes statistically (binomial/Poisson enrichment).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats


IMPACT_WEIGHTS: Dict[str, float] = {
    "stop_gained": 3.0,
    "frameshift": 3.0,
    "splice_site": 2.8,
    "start_lost": 2.8,
    "missense": 2.0,
    "inframe_indel": 1.8,
    "synonymous": 0.2,
    "utr": 0.1,
    "intronic": 0.05,
}

EMS_TRANSITIONS = {("G", "A"), ("C", "T")}


def rank_ems_candidates(
    variants_csv: str | Path,
    total_mutants: int | None = None,
    min_dp: int = 10,
    min_alt_af: float = 0.75,
    out_csv: str | Path | None = None,
) -> pd.DataFrame:
    """
    Rank candidate R-genes from multi-mutant EMS variant table.

    Required columns in variants_csv:
      - gene_id: Gene / transcript / contig ID
      - mutant_id: Independent mutant line name
      - pos: Position along transcript/contig
      - ref: Reference allele (A/C/G/T)
      - alt: Alternate allele
      - dp: Read depth
      - alt_af: Alternate allele frequency (0..1)
      - consequence: e.g. missense, stop_gained, splice_site, synonymous
    Optional columns:
      - wt_alt_af: Alternate allele frequency in resistant wild-type control
      - gene_length_bp: CDS length for mutation-rate normalization
      - receptor_class: Optional annotation from nlr_wtk_scanner
    """
    df = pd.read_csv(variants_csv)
    if df.empty:
        return pd.DataFrame()

    if total_mutants is None:
        total_mutants = int(df["mutant_id"].nunique())

    # Filter low-depth, heterozygous/sequencing-error noise, and WT background SNPs
    filt = df[(df["dp"] >= min_dp) & (df["alt_af"] >= min_alt_af)].copy()
    if "wt_alt_af" in filt.columns:
        filt = filt[filt["wt_alt_af"].fillna(0.0) <= 0.10].copy()

    if filt.empty:
        return pd.DataFrame()

    filt["is_ems_canonical"] = [
        (str(r).upper(), str(a).upper()) in EMS_TRANSITIONS
        for r, a in zip(filt["ref"], filt["alt"])
    ]
    filt["impact_weight"] = filt["consequence"].str.lower().map(IMPACT_WEIGHTS).fillna(0.5)
    filt["is_functional"] = filt["impact_weight"] >= 1.5

    # Estimate background per-gene per-mutant functional mutation probability
    n_genes_observed = max(int(filt["gene_id"].nunique()), 50)
    bg_rate = min(0.05, max(0.001, filt["is_functional"].sum() / (n_genes_observed * max(total_mutants, 1))))

    rows: List[Dict[str, object]] = []
    for gene_id, grp in filt.groupby("gene_id"):
        func = grp[grp["is_functional"]]
        n_mutants_hit = int(func["mutant_id"].nunique())
        n_unique_alleles = int(func[["pos", "alt"]].drop_duplicates().shape[0])
        n_ems_func = int(func["is_ems_canonical"].sum())
        n_lof = int(func["consequence"].str.lower().isin(["stop_gained", "frameshift", "splice_site", "start_lost"]).sum())

        # Binomial survival function for observing >= n_mutants_hit independent mutants
        pval = float(stats.binom.sf(n_mutants_hit - 1, total_mutants, bg_rate)) if n_mutants_hit > 0 else 1.0

        # Composite causal priority score
        convergence_frac = n_mutants_hit / max(total_mutants, 1)
        ems_ratio = n_ems_func / max(len(func), 1)
        mean_impact = float(func["impact_weight"].mean()) if len(func) else 0.0
        receptor_bonus = 0.0
        rec_class = "Unknown"
        if "receptor_class" in grp.columns:
            rec_class = str(grp["receptor_class"].iloc[0])
            if rec_class not in ("None", "Non-Receptor", "Unknown", "nan"):
                receptor_bonus = 1.5

        causal_score = (
            10.0 * convergence_frac
            + 2.0 * n_unique_alleles
            + 1.5 * n_lof
            + 2.0 * ems_ratio
            + mean_impact
            + receptor_bonus
        )

        rows.append(
            {
                "gene_id": gene_id,
                "receptor_class": rec_class,
                "mutants_with_functional_var": n_mutants_hit,
                "total_mutants": total_mutants,
                "mutant_convergence_pct": round(100.0 * convergence_frac, 1),
                "unique_functional_alleles": n_unique_alleles,
                "lof_mutations": n_lof,
                "ems_canonical_pct": round(100.0 * ems_ratio, 1),
                "binomial_pvalue": pval,
                "causal_priority_score": round(causal_score, 3),
                "mutants_hit": ";".join(sorted(func["mutant_id"].unique())),
            }
        )

    res = pd.DataFrame(rows).sort_values(
        by=["mutants_with_functional_var", "causal_priority_score"],
        ascending=[False, False],
    ).reset_index(drop=True)

    # Benjamini-Hochberg FDR
    m = len(res)
    if m > 0:
        order = np.argsort(res["binomial_pvalue"].values)
        ranks = np.empty(m, dtype=float)
        ranks[order] = np.arange(1, m + 1)
        fdr = np.minimum(1.0, res["binomial_pvalue"].values * m / ranks)
        # enforce monotonicity
        fdr_sorted = np.minimum.accumulate(fdr[order][::-1])[::-1]
        fdr_final = np.empty(m, dtype=float)
        fdr_final[order] = fdr_sorted
        res["fdr_qvalue"] = fdr_final

    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(out_path, index=False)
    return res
