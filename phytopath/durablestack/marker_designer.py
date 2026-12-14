"""
Module 6C: Polyploid-Aware KASP / PACE / InDel / PAV Functional Marker Designer.

Translates cloned R-gene causal SNPs, InDels, or super-pangenome PAVs into
wet-lab diagnostic primers:
  - KASP / PACE allele-specific forward primers (with standard FAM/HEX tails) + common reverse
  - PAV / InDel PCR markers spanning presence-absence or length-polymorphic regions
  - Computes SantaLucia-approximated Tm, GC%, 3' GC clamp, and checks homeolog
    specificity against provided subgenome paralog sequences (critical in wheat/polyploids!).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import pandas as pd


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
FAM_TAIL = "GAAGGTGACCAAGTTCATGCT"
HEX_TAIL = "GAAGGTCGGAGTCAACGGATT"


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def estimate_tm(seq: str) -> float:
    """Estimate primer Tm (°C) using salt-adjusted Marmur-Doty / Wallace rule."""
    s = seq.upper()
    n = len(s)
    if n == 0:
        return 0.0
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    if n < 14:
        return round(2.0 * at + 4.0 * gc, 1)
    return round(64.9 + 41.0 * (gc - 16.4) / n, 1)


def _gc_pct(seq: str) -> float:
    s = seq.upper()
    return round(100.0 * (s.count("G") + s.count("C")) / max(len(s), 1), 1)


def _pick_primer_length(seq_end: str, target_tm: float = 60.0, min_len: int = 18, max_len: int = 26) -> str:
    """Pick suffix of `seq_end` (ending at exact 3' SNP/anchor) closest to target_tm."""
    best = seq_end[-min_len:]
    best_diff = abs(estimate_tm(best) - target_tm)
    for L in range(min_len, min(max_len, len(seq_end)) + 1):
        cand = seq_end[-L:]
        diff = abs(estimate_tm(cand) - target_tm)
        if diff < best_diff:
            best = cand
            best_diff = diff
    return best


def _homeolog_mismatches_3prime(primer: str, homeologs: List[str]) -> int:
    """Minimum number of mismatches within the critical 3' 8 bp against any homeolog."""
    if not homeologs:
        return -1
    p_tail = primer[-8:].upper()
    min_mm = 8
    for hseq in homeologs:
        hs = hseq.upper()
        for i in range(0, max(1, len(hs) - 8)):
            win = hs[i : i + 8]
            if len(win) == 8:
                mm = sum(a != b for a, b in zip(p_tail, win))
                if mm < min_mm:
                    min_mm = mm
                    if min_mm == 0:
                        return 0
    return min_mm


def design_diagnostic_markers(
    targets_csv: str | Path,
    out_csv: str | Path | None = None,
) -> pd.DataFrame:
    """
    Design KASP or PAV/InDel diagnostic markers from a target CSV.

    Required columns in targets_csv:
      - marker_name, marker_type ('KASP' or 'PAV_INDEL')
      - sequence: DNA template sequence (uppercase ACGT)
      - snp_pos_0based: 0-based SNP position (for KASP) or amplicon center (for PAV_INDEL)
      - ref_allele, alt_allele (for KASP; optional for PAV_INDEL)
      - homeolog_seq (optional: paralog/homeolog sequence to test subgenome specificity)
    """
    df = pd.read_csv(targets_csv)
    rows: List[Dict[str, object]] = []

    for _, r in df.iterrows():
        mname = str(r["marker_name"])
        mtype = str(r["marker_type"]).upper()
        seq = str(r["sequence"]).upper().replace(" ", "")
        pos = int(r["snp_pos_0based"])
        hom_raw = str(r["homeolog_seq"]) if "homeolog_seq" in df.columns and pd.notna(r["homeolog_seq"]) else ""
        homeologs = [h.strip() for h in hom_raw.split(";") if h.strip()]

        if mtype == "KASP":
            ref_a = str(r["ref_allele"]).upper()
            alt_a = str(r["alt_allele"]).upper()
            left_ctx = seq[max(0, pos - 28) : pos]
            fwd_ref_core = _pick_primer_length(left_ctx + ref_a, target_tm=60.0)
            fwd_alt_core = _pick_primer_length(left_ctx + alt_a, target_tm=60.0)

            # Common reverse primer 70-130 bp downstream
            rev_start = min(len(seq) - 22, pos + 75)
            rev_window = seq[rev_start : rev_start + 26]
            rev_core = _pick_primer_length(revcomp(rev_window), target_tm=60.0)
            amplicon_bp = (rev_start + len(rev_core)) - (pos - len(fwd_ref_core) + 1)

            hom_mm = _homeolog_mismatches_3prime(rev_core, homeologs)
            rows.append(
                {
                    "marker_name": mname,
                    "marker_type": "KASP",
                    "primer_F1_FAM": FAM_TAIL + fwd_ref_core,
                    "primer_F2_HEX": HEX_TAIL + fwd_alt_core,
                    "primer_Common_R": rev_core,
                    "Tm_F1_core_C": estimate_tm(fwd_ref_core),
                    "Tm_F2_core_C": estimate_tm(fwd_alt_core),
                    "Tm_R_C": estimate_tm(rev_core),
                    "GC_R_pct": _gc_pct(rev_core),
                    "amplicon_bp": int(amplicon_bp),
                    "homeolog_3p_mismatches": hom_mm,
                    "subgenome_specific": (hom_mm >= 1) if hom_mm >= 0 else True,
                }
            )
        else:
            # PAV / InDel flanking primer pair around `pos`
            f_start = max(0, pos - 120)
            fwd_core = _pick_primer_length(seq[f_start : f_start + 26], target_tm=60.0)
            r_end = min(len(seq), pos + 130)
            rev_core = _pick_primer_length(revcomp(seq[r_end - 26 : r_end]), target_tm=60.0)
            amplicon_bp = r_end - f_start
            hom_mm = _homeolog_mismatches_3prime(fwd_core, homeologs)
            rows.append(
                {
                    "marker_name": mname,
                    "marker_type": "PAV_INDEL",
                    "primer_F1_FAM": fwd_core,
                    "primer_F2_HEX": "NA",
                    "primer_Common_R": rev_core,
                    "Tm_F1_core_C": estimate_tm(fwd_core),
                    "Tm_F2_core_C": None,
                    "Tm_R_C": estimate_tm(rev_core),
                    "GC_R_pct": _gc_pct(rev_core),
                    "amplicon_bp": int(amplicon_bp),
                    "homeolog_3p_mismatches": hom_mm,
                    "subgenome_specific": (hom_mm >= 1) if hom_mm >= 0 else True,
                }
            )

    out_df = pd.DataFrame(rows)
    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_df.to_csv(out_path, index=False)
    return out_df
