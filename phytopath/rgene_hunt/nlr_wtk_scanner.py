"""
Module 1A: Broad-Crop Plant Immune Receptor Scanner (NLR, NLR-ID, WTK, RLK/RLP).

Identifies canonical and atypical plant immune receptors directly from protein
FASTA files (or 6-frame translated genomic contigs, rescuing tandem NLRs and WTKs
missed by standard GFF3 annotations):
  - CNL  (CC-NB-ARC-LRR; cereals & dicots, including MADA/EDVID motifs)
  - TNL  (TIR-NB-ARC-LRR; dicots)
  - RNL  (RPW8/CC_R-NB-ARC-LRR; helper NLRs such as NRG1/ADR1)
  - NLR-ID (NLRs carrying integrated decoy domains: WRKY, HMA, BED, NCKX, Kinase, TRX, Kelch)
  - WTK  (Wheat/Cereal Tandem Kinases: dual kinase / pseudokinase-kinase architectures)
  - RLK / RLP (Cell-surface LRR/LysM pattern recognition receptors)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd


def parse_fasta(fasta_path: str | Path) -> Dict[str, str]:
    """Read a FASTA file into an ordered dict of {seq_id: uppercase_sequence}."""
    records: Dict[str, str] = {}
    current_id: str | None = None
    chunks: List[str] = []
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records[current_id] = "".join(chunks).upper().replace("*", "")
                current_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if current_id is not None:
            records[current_id] = "".join(chunks).upper().replace("*", "")
    return records


# Conserved NB-ARC (NBS) diagnostic motifs (Jupe et al. / Steuernagel NLR-Annotator)
NBARC_MOTIFS: Dict[str, re.Pattern] = {
    "P_loop": re.compile(r"G[A-Z]{2}G[A-Z]GK[ST]"),
    "Walker_B": re.compile(r"[LIVMF]{4}DD[LIVMW]"),
    "RNBS_A": re.compile(r"F[A-Z]{2}[LIVM][A-Z]{2}W[A-Z]{2}[LIVM]"),
    "RNBS_B": re.compile(r"G[ST]R[LIVM]{2}[A-Z]T[ST]R"),
    "GLPL": re.compile(r"GLPL[A-Z][LIVM]"),
    "RNBS_D": re.compile(r"CFLY[A-Z][A-Z]L"),
    "MHD": re.compile(r"[VMIL]HD[LIVM][LIVM]"),
}

# N-terminal signaling domain signatures
NTERM_MOTIFS: Dict[str, re.Pattern] = {
    "MADA_CC": re.compile(r"M[A-Z]{1,3}[DE][A-Z]{2}[LIVM]{2}[A-Z]{2}[LIVM][A-Z]{2}[LIVM]"),
    "EDVID_CC": re.compile(r"[DE][DE][LIVM]{2}[DE]"),
    "TIR_1": re.compile(r"[FY][DE]V[FY]L[ST]FRG"),
    "TIR_2": re.compile(r"G[IV]S[RK][FY][LIVM][DE]"),
    "RPW8_helper": re.compile(r"[KR][LIVM]{2}[DE]E[LIVM][A-Z]{2}[KR][LIVM]{2}"),
}

# Protein kinase / pseudokinase diagnostic motifs (for WTK and RLK detection)
KINASE_MOTIFS: Dict[str, re.Pattern] = {
    "Gly_rich_loop": re.compile(r"G[A-Z]G[A-Z]{2}G"),
    "VAIK_ATP": re.compile(r"[VAI][AV][IVL]K"),
    "HRD_catalytic": re.compile(r"[HY][RK]D[LIVM]K[PA][A-Z]N"),
    "DFG_Mg": re.compile(r"D[FY]G"),
    "APE_activation": re.compile(r"[AG]PE"),
}

# Integrated decoy domain (ID) sequence signatures for NLR-ID discovery
ID_MOTIFS: Dict[str, re.Pattern] = {
    "WRKY": re.compile(r"WRKYGQK|WRKYGKK"),
    "HMA": re.compile(r"[MVIL][A-Z]C[A-Z]{2}C[A-Z]{10,30}[LIVM]"),
    "BED_ZnF": re.compile(r"C[A-Z]{2}C[A-Z]{12,24}H[A-Z]{3,5}H"),
    "NCKX_exchanger": re.compile(r"G[ST]S[AV]PE|V[FL]V[AT]L[AG]"),
    "Thioredoxin": re.compile(r"WCGPC|WCPPC"),
    "Ankyrin": re.compile(r"G[A-Z]TPLH[A-Z]{2}A"),
}

# LRR repeat consensus: LxxLxLxx[N/C/T]xL
LRR_PATTERN = re.compile(r"[LIVMF][A-Z]{2}[LIVMF][A-Z][LIVMF][A-Z]{2}[NCTSL]")
LYSM_PATTERN = re.compile(r"Y[A-Z]{2}[LIVM][A-Z]{2}GDT[LIVM]|G[A-Z]D[ST]L[A-Z]{2}[LIVM]")


def _count_kinase_domains(seq: str) -> Tuple[int, List[int]]:
    """Detect distinct kinase / pseudokinase domains (separated by >=140 aa)."""
    anchors: List[int] = []
    for name in ("HRD_catalytic", "DFG_Mg", "VAIK_ATP"):
        for m in KINASE_MOTIFS[name].finditer(seq):
            anchors.append(m.start())
    if not anchors:
        return 0, []
    anchors.sort()
    # Cluster anchors within 160 aa windows into kinase domain units
    clusters: List[List[int]] = [[anchors[0]]]
    for pos in anchors[1:]:
        if pos - clusters[-1][-1] <= 160:
            clusters[-1].append(pos)
        else:
            clusters.append([pos])
    # Require >=2 distinct kinase hallmarks per domain unit
    valid_centers: List[int] = []
    for cl in clusters:
        span_start = max(0, cl[0] - 80)
        span_end = min(len(seq), cl[-1] + 80)
        sub = seq[span_start:span_end]
        hits = sum(1 for pat in KINASE_MOTIFS.values() if pat.search(sub))
        if hits >= 2:
            valid_centers.append((cl[0] + cl[-1]) // 2)
    return len(valid_centers), valid_centers


def _has_signal_peptide_heuristic(seq: str) -> bool:
    """Fast N-terminal signal-peptide heuristic (hydrophobic h-region in residues 5-28)."""
    if len(seq) < 35 or not seq.startswith("M"):
        return False
    hydrophobic = set("AILMFWV")
    n_region = seq[1:6]
    h_region = seq[5:28]
    # Look for >=8 hydrophobic residues in a 12-aa sliding window
    for i in range(len(h_region) - 11):
        win = h_region[i : i + 12]
        if sum(aa in hydrophobic for aa in win) >= 8 and sum(aa in "DE" for aa in n_region) == 0:
            return True
    return False


def _has_tm_helix_heuristic(seq: str, start: int = 35) -> bool:
    """Detect internal transmembrane helix (>=13 hydrophobic aa in 19-aa window)."""
    hydrophobic = set("AILMFWVG")
    sub = seq[start:]
    for i in range(0, max(0, len(sub) - 19)):
        win = sub[i : i + 19]
        if sum(aa in hydrophobic for aa in win) >= 14:
            return True
    return False


def classify_receptor(seq_id: str, seq: str) -> Dict[str, object]:
    """Classify a single protein sequence into plant immune receptor architecture."""
    length = len(seq)
    nbarc_hits = [k for k, pat in NBARC_MOTIFS.items() if pat.search(seq)]
    nbarc_count = len(nbarc_hits)

    nterm = seq[:250]
    has_tir = bool(NTERM_MOTIFS["TIR_1"].search(nterm) or NTERM_MOTIFS["TIR_2"].search(nterm))
    has_cc = bool(NTERM_MOTIFS["MADA_CC"].search(nterm) or NTERM_MOTIFS["EDVID_CC"].search(nterm))
    has_rpw8 = bool(NTERM_MOTIFS["RPW8_helper"].search(nterm))

    lrr_count = len(LRR_PATTERN.findall(seq))
    has_lysm = bool(LYSM_PATTERN.search(seq[:450]))
    kinase_domains, kinase_centers = _count_kinase_domains(seq)

    id_hits = [k for k, pat in ID_MOTIFS.items() if pat.search(seq)]
    if nbarc_count >= 2 and kinase_domains >= 1:
        id_hits.append("Kinase_ID")

    sp = _has_signal_peptide_heuristic(seq)
    tm = _has_tm_helix_heuristic(seq)

    # Determine structural class
    receptor_class = "Non-Receptor"
    completeness = "None"
    if nbarc_count >= 2:
        prefix = "TNL" if has_tir else ("RNL" if has_rpw8 else ("CNL" if has_cc else "NL"))
        if id_hits:
            receptor_class = f"{prefix}-ID"
        elif lrr_count >= 3:
            receptor_class = prefix
        else:
            receptor_class = f"{prefix}_truncated"
        completeness = "Complete" if (nbarc_count >= 3 and lrr_count >= 4) else "Partial"
    elif kinase_domains >= 2:
        receptor_class = "WTK"  # Tandem kinase / pseudokinase-kinase (e.g., Yr15, Sr62, Pm24, WTK3)
        completeness = "Complete"
    elif kinase_domains == 1 and (lrr_count >= 4 or has_lysm) and (sp or tm):
        receptor_class = "LysM-RLK" if has_lysm else "LRR-RLK"
        completeness = "Complete"
    elif kinase_domains == 0 and (lrr_count >= 6 or has_lysm) and sp and tm:
        receptor_class = "LysM-RLP" if has_lysm else "LRR-RLP"
        completeness = "Complete"
    elif kinase_domains == 1 and sp and tm:
        receptor_class = "RLK_other"
        completeness = "Partial"

    # Compute P-loop & MHD integrity (critical for functional vs autoactive/pseudogene triage)
    p_loop_intact = "P_loop" in nbarc_hits
    mhd_intact = "MHD" in nbarc_hits

    return {
        "seq_id": seq_id,
        "length_aa": length,
        "receptor_class": receptor_class,
        "completeness": completeness,
        "nbarc_motif_count": nbarc_count,
        "nbarc_motifs": ";".join(nbarc_hits) if nbarc_hits else "None",
        "p_loop_intact": p_loop_intact,
        "mhd_intact": mhd_intact,
        "nterm_domain": "TIR" if has_tir else ("RPW8" if has_rpw8 else ("CC" if has_cc else "Unknown")),
        "lrr_repeat_count": lrr_count,
        "kinase_domain_count": kinase_domains,
        "integrated_domains": ";".join(id_hits) if id_hits else "None",
        "signal_peptide_pred": sp,
        "tm_helix_pred": tm,
    }


def scan_immune_receptors(
    fasta_path: str | Path,
    out_csv: str | Path | None = None,
    include_non_receptors: bool = False,
) -> pd.DataFrame:
    """Scan all protein sequences in a FASTA file for plant immune receptors."""
    records = parse_fasta(fasta_path)
    rows = [classify_receptor(sid, seq) for sid, seq in records.items()]
    df = pd.DataFrame(rows)
    if not include_non_receptors and not df.empty:
        df = df[df["receptor_class"] != "Non-Receptor"].reset_index(drop=True)
    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_path, index=False)
    return df
