"""
Module 2B: Pathogen Avr-Gene Association (k-mer / SNP / PAV GWAS with Dikaryon Support).

Maps isolate virulence phenotypes (Avirulent = 0, Virulent = 1 on a host line carrying
a specific R-gene) against pathogen genomic variants (SNPs, PAVs, or k-mer presence).

Explicitly handles both:
  - Haploid / Bacterial / Diploid homozygous models (0/1)
  - Dikaryotic rust fungi (Puccinia spp., n+n): under gene-for-gene dominance,
    avirulence is dominant (Avr/Avr or Avr/avr -> Avirulent), while virulence
    requires homozygous loss/escape (avr/avr -> Virulent), e.g., via LOH or
    deletion of the remaining functional haplotype!
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats


def run_avr_gwas(
    geno_csv: str | Path,
    pheno_csv: str | Path,
    ploidy_mode: str = "dikaryon_recessive_virulence",
    out_csv: str | Path | None = None,
) -> pd.DataFrame:
    """
    Run pathogen Avr association scan.

    Parameters
    ----------
    geno_csv : Path
        CSV with columns: variant_id, chrom, pos, gene_id (optional), followed by
        one column per isolate. Genotypes encoded as:
          - 0 = reference (Avr/Avr or present)
          - 1 = heterozygous (Avr/avr in dikaryon/diploid)
          - 2 = homozygous alternate / deleted (avr/avr or absent)
          (For haploid/PAV matrices, 0/1 is also supported.)
    pheno_csv : Path
        CSV with columns: isolate_id, virulent (0 = Avirulent on R-line, 1 = Virulent).
    ploidy_mode : {'dikaryon_recessive_virulence', 'additive', 'haploid_binary'}
    """
    geno = pd.read_csv(geno_csv)
    pheno = pd.read_csv(pheno_csv)

    meta_cols = [c for c in ["variant_id", "chrom", "pos", "gene_id", "annotation"] if c in geno.columns]
    iso_map = dict(zip(pheno["isolate_id"].astype(str), pheno["virulent"].astype(int)))
    shared_isos = [c for c in geno.columns if c in iso_map]
    if len(shared_isos) < 4:
        raise ValueError(f"Need at least 4 shared pathogen isolates between genotype and phenotype; found {len(shared_isos)}.")

    y = np.array([iso_map[i] for i in shared_isos], dtype=int)
    G = geno[shared_isos].to_numpy(dtype=float)

    rows: List[Dict[str, object]] = []
    for idx in range(len(geno)):
        g_raw = G[idx]
        valid = ~np.isnan(g_raw)
        if valid.sum() < 4:
            continue
        gv = g_raw[valid]
        yv = y[valid]

        if ploidy_mode == "dikaryon_recessive_virulence":
            # Virulence (1) expected only when both nuclei lack functional Avr (genotype == 2)
            carrier_vir = (gv >= 1.5).astype(int)
            a = int(((carrier_vir == 1) & (yv == 1)).sum())
            b = int(((carrier_vir == 1) & (yv == 0)).sum())
            c = int(((carrier_vir == 0) & (yv == 1)).sum())
            d = int(((carrier_vir == 0) & (yv == 0)).sum())
            odds, pval = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
            concordance = (a + d) / len(yv)
            het_avir_rate = float((yv[gv == 1] == 0).mean()) if (gv == 1).any() else np.nan
        elif ploidy_mode == "haploid_binary":
            carrier_vir = (gv >= 0.5).astype(int)
            a = int(((carrier_vir == 1) & (yv == 1)).sum())
            b = int(((carrier_vir == 1) & (yv == 0)).sum())
            c = int(((carrier_vir == 0) & (yv == 1)).sum())
            d = int(((carrier_vir == 0) & (yv == 0)).sum())
            odds, pval = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
            concordance = max((a + d), (b + c)) / len(yv)
            het_avir_rate = np.nan
        else:
            # Additive point-biserial correlation
            if np.std(gv) == 0 or np.std(yv) == 0:
                pval, odds, concordance = 1.0, 1.0, 0.5
            else:
                r_val, pval = stats.pearsonr(gv, yv)
                odds = float(r_val)
                concordance = float(abs(r_val))
            het_avir_rate = np.nan

        row = {col: geno.iloc[idx][col] for col in meta_cols}
        row.update(
            {
                "n_isolates": int(valid.sum()),
                "virulence_concordance": round(float(concordance), 4),
                "effect_or_odds": round(float(odds), 4) if np.isfinite(odds) else 999.0,
                "pvalue": float(pval),
                "neg_log10_p": round(float(-np.log10(max(pval, 1e-300))), 3),
                "dikaryon_het_avirulent_rate": round(het_avir_rate, 3) if not np.isnan(het_avir_rate) else np.nan,
            }
        )
        rows.append(row)

    res = pd.DataFrame(rows).sort_values("pvalue", ascending=True).reset_index(drop=True)
    # Benjamini-Hochberg FDR
    m = len(res)
    if m > 0:
        pvals = res["pvalue"].values
        ranks = np.arange(1, m + 1)
        q = np.minimum(1.0, pvals * m / ranks)
        res["fdr_qvalue"] = np.minimum.accumulate(q[::-1])[::-1]

    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(out_path, index=False)
    return res
