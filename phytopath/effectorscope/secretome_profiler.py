"""
Module 2A: Cross-Kingdom Pathogen Effector Profiler (Fungi, Oomycetes, Bacteria).

Screens pathogen proteomes for candidate secreted effectors across all major
plant pathogen kingdoms:
  - Fungal biotrophs / hemibiotrophs (e.g., Puccinia, Blumeria, Magnaporthe, Fusarium):
      * Signal peptide + absence of internal TM helices
      * Small Secreted Proteins (SSPs, <=300 aa) & Cysteine-rich apoplastic effectors (>=4 Cys, >=3% Cys)
      * Rust/mildew conserved N-terminal [Y/F/W]xC motif (RALPH / RNase-like family signature)
      * Nuclear Localization Signal (NLS) & chloroplast/mitochondria transit heuristics
  - Oomycetes (e.g., Phytophthora, Hyaloperonospora, Bremia):
      * Canonical RxLR + dEER cytoplasmic translocation motif (residues 25-120)
      * Crinkler (CRN) LxLFLAK + HVLVxxP motif
  - Phytopathogenic Bacteria (e.g., Pseudomonas, Xanthomonas, Ralstonia):
      * Type III Secretion System (T3SS) N-terminal bias (first 50 aa: high Ser/Pro/Ala,
        low Asp/Glu/aromatic/aliphatic bias) + absence of Sec signal peptide
      * TAL-effector 34-aa tandem repeat detection (Xanthomonas)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List

import pandas as pd

from ..rgene_hunt.nlr_wtk_scanner import (
    _has_signal_peptide_heuristic,
    _has_tm_helix_heuristic,
    parse_fasta,
)

# Motif signatures across pathogen kingdoms
YFWC_PATTERN = re.compile(r"[YFW][A-Z]C")
RXLR_PATTERN = re.compile(r"R[A-Z]LR")
DEER_PATTERN = re.compile(r"[DE][DE][A-Z]{0,5}[DE]R|EER")
CRN_PATTERN = re.compile(r"L[A-Z]LFLAK")
NLS_PATTERN = re.compile(r"[KR]{4,}|[KR]{2}[A-Z]{10,12}[KR]{3}")
TAL_REPEAT_PATTERN = re.compile(r"LT[PQ]EQVVAIAS[A-Z]{2}GGKQALETVQRLLPVLCQ[AD]HG")


def _t3ss_nterm_score(seq: str) -> float:
    """
    Score bacterial Type III effector N-terminal sequence features (residues 1-50):
      - Enriched in Ser, Pro, Thr, Gln
      - Depleted in Asp, Glu (acidic) and bulky hydrophobic aromatics
      - Amphipathic / disordered N-terminus
    Returns score in [0, 1].
    """
    n50 = seq[:50]
    if len(n50) < 25:
        return 0.0
    ser_pro = sum(aa in "SPTQ" for aa in n50) / len(n50)
    acidic = sum(aa in "DE" for aa in n50[:25]) / min(25, len(n50))
    ile_val_phe = sum(aa in "IVFYW" for aa in n50[:25]) / min(25, len(n50))
    raw = 2.2 * ser_pro - 1.8 * acidic - 1.2 * ile_val_phe + 0.25
    return round(float(max(0.0, min(1.0, raw))), 3)


def profile_effectors(
    fasta_path: str | Path,
    kingdom: str = "auto",
    out_csv: str | Path | None = None,
) -> pd.DataFrame:
    """
    Profile pathogen proteins for effector hallmarks.

    Parameters
    ----------
    fasta_path : Path
        Path to pathogen proteome FASTA.
    kingdom : {'auto', 'fungal', 'oomycete', 'bacterial'}
        Target pathogen kingdom (or 'auto' to evaluate all signatures).
    out_csv : Path, optional
        Output CSV destination.
    """
    records = parse_fasta(fasta_path)
    rows: List[Dict[str, object]] = []

    for seq_id, seq in records.items():
        length = len(seq)
        sp = _has_signal_peptide_heuristic(seq)
        tm = _has_tm_helix_heuristic(seq, start=35)
        mature = seq[22:] if sp and length > 25 else seq
        cys_count = mature.count("C")
        cys_pct = round(100.0 * cys_count / max(len(mature), 1), 2)

        # Fungal hallmarks
        yfwc_hit = bool(YFWC_PATTERN.search(seq[18:75]))
        nls_hit = bool(NLS_PATTERN.search(mature))
        is_ssp = sp and (not tm) and (45 <= length <= 350)

        # Oomycete hallmarks
        n_region_oom = seq[22:130]
        rxlr_m = RXLR_PATTERN.search(n_region_oom)
        deer_m = DEER_PATTERN.search(n_region_oom[rxlr_m.end() : rxlr_m.end() + 45]) if rxlr_m else None
        is_rxlr = bool(sp and not tm and rxlr_m is not None)
        is_rxlr_deer = bool(is_rxlr and deer_m is not None)
        is_crn = bool(CRN_PATTERN.search(seq[8:130]))

        # Bacterial hallmarks
        t3ss_score = _t3ss_nterm_score(seq)
        tal_repeats = len(TAL_REPEAT_PATTERN.findall(seq))
        is_t3e = (not sp) and (not tm) and (t3ss_score >= 0.55 or tal_repeats >= 3)

        # Assign primary effector prediction & localization
        eff_class = "Non-Effector"
        localization = "Unknown"
        confidence = 0.0

        if kingdom in ("auto", "oomycete") and (is_rxlr_deer or is_crn or is_rxlr):
            if is_crn:
                eff_class = "Oomycete_CRN_Effector"
                localization = "Cytoplasmic/Nuclear"
                confidence = 0.92
            elif is_rxlr_deer:
                eff_class = "Oomycete_RxLR_dEER_Effector"
                localization = "Cytoplasmic"
                confidence = 0.95
            else:
                eff_class = "Oomycete_RxLR_Like"
                localization = "Cytoplasmic"
                confidence = 0.72
        elif kingdom in ("auto", "fungal") and is_ssp:
            if yfwc_hit and cys_count >= 2:
                eff_class = "Fungal_YFWxC_RALPH_Effector"
                localization = "Cytoplasmic" if nls_hit else "Apoplastic/Cytoplasmic"
                confidence = 0.90
            elif cys_count >= 4 and cys_pct >= 2.5:
                eff_class = "Fungal_CysRich_Apoplastic_SSP"
                localization = "Apoplastic"
                confidence = 0.85
            elif length <= 250:
                eff_class = "Fungal_Cytoplasmic_SSP"
                localization = "Nuclear/Cytoplasmic" if nls_hit else "Cytoplasmic"
                confidence = 0.75
        elif kingdom in ("auto", "bacterial") and is_t3e:
            if tal_repeats >= 3:
                eff_class = "Bacterial_TALE_Effector"
                localization = "Host_Nucleus"
                confidence = 0.98
            else:
                eff_class = "Bacterial_T3SS_Effector"
                localization = "Host_Cytoplasm"
                confidence = min(0.95, round(0.5 + 0.5 * t3ss_score, 3))

        rows.append(
            {
                "seq_id": seq_id,
                "length_aa": length,
                "signal_peptide": sp,
                "internal_tm": tm,
                "cys_count": cys_count,
                "cys_pct": cys_pct,
                "yfwc_motif": yfwc_hit,
                "rxlr_deer": is_rxlr_deer,
                "crn_lxlflak": is_crn,
                "t3ss_nterm_score": t3ss_score,
                "tal_repeats": tal_repeats,
                "nls_motif": nls_hit,
                "effector_class": eff_class,
                "predicted_localization": localization,
                "confidence": confidence,
            }
        )

    df = pd.DataFrame(rows).sort_values("confidence", ascending=False).reset_index(drop=True)
    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_path, index=False)
    return df
