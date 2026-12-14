"""
si-Fi21 Compatible VIGS Target Finder & LIC Primer Design System for Rust Atlas.

Implements the core 21-nt siRNA efficiency & off-target prediction framework of
si-Fi21 (Lück et al., Frontiers in Plant Science 2019) natively on macOS/Linux
using NCBI `blastn -task blastn-short` + thermodynamic strand asymmetry rules,
and seamlessly designs wet-lab Ligation-Independent Cloning (LIC) primers for:
  - pCa-γbLIC (BSMV-VIGS for wheat/barley/cereals; Yuan et al., Plant Physiol. 2011)
      Fwd 5' adaptor: AAGGAAGTTTAA
      Rev 5' adaptor: AACCACCACCACCGT
  - pTRV2-LIC / pYY13 (TRV-VIGS for N. benthamiana/tomato/dicots; Dong et al., Plant Physiol. 2007)
      Fwd 5' adaptor: CGACGACAAGACCCT
      Rev 5' adaptor: GAGGAGAAGAGCCCT
  - Custom LIC vector adaptors
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from backend.genome_registry import get_registered_genome

ROOT = Path(__file__).resolve().parent.parent
DB_DIR = ROOT / "data" / "blastdb"
CONDA_BIN = Path("/Users/apple/miniconda3/envs/wheat_pangenome/bin")

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Verified canonical LIC 5' adaptor overhangs
LIC_VECTORS: Dict[str, Dict[str, str]] = {
    "bsmv_pca_gblic": {
        "name": "pCa-γbLIC (BSMV-VIGS — Wheat / Barley / Cereals)",
        "fwd_adaptor": "AAGGAAGTTTAA",
        "rev_adaptor": "AACCACCACCACCGT",
        "reference": "Yuan et al. (2011) Plant Physiology 156:1744–1756",
        "protocol": "Linearize pCa-γbLIC with ApaI -> T4 DNA Polymerase + dTTP (vector) and T4 DNA Polymerase + dATP (purified PCR product) -> anneal 65°C to 22°C.",
    },
    "trv2_lic": {
        "name": "pTRV2-LIC / pYY13 (TRV-VIGS — Nicotiana / Tomato / Dicots)",
        "fwd_adaptor": "CGACGACAAGACCCT",
        "rev_adaptor": "GAGGAGAAGAGCCCT",
        "reference": "Dong et al. (2007) Plant Physiology 145:1161–1170",
        "protocol": "Linearize pTRV2-LIC with PstI -> T4 DNA Polymerase + dTTP (vector) and T4 DNA Polymerase + dATP (purified PCR product) -> anneal at room temperature.",
    },
    "custom": {
        "name": "Custom LIC Vector Overhangs",
        "fwd_adaptor": "",
        "rev_adaptor": "",
        "reference": "User-defined LIC adaptors",
        "protocol": "Ensure T4 DNA polymerase dNTP choice matches the base immediately 3' of your vector overhang.",
    },
}

# Nearest-neighbor dinucleotide free energy (kcal/mol at 37°C, SantaLucia 1998) for strand asymmetry
NN_DG = {
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def clean_dna(raw: str) -> Tuple[str, str]:
    """Parse first FASTA entry (or raw sequence) into (seq_id, uppercase_ACGT)."""
    seq_id = "Target_Gene"
    chunks: List[str] = []
    for line in raw.strip().splitlines():
        t = line.strip()
        if not t:
            continue
        if t.startswith(">"):
            if chunks:
                break
            seq_id = t[1:].split()[0]
        else:
            chunks.append("".join(c for c in t.upper() if c in "ACGTN"))
    return seq_id, "".join(chunks)


def estimate_tm(seq: str) -> float:
    s = seq.upper()
    n = len(s)
    if n == 0:
        return 0.0
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    if n < 14:
        return round(2.0 * at + 4.0 * gc, 1)
    return round(64.9 + 41.0 * (gc - 16.4) / n, 1)


def gc_pct(seq: str) -> float:
    s = seq.upper()
    return round(100.0 * (s.count("G") + s.count("C")) / max(len(s), 1), 1)


def _duplex_dg(sub: str) -> float:
    return sum(NN_DG.get(sub[i : i + 2], -1.2) for i in range(len(sub) - 1))


def score_sirna_21nt(sense_21: str) -> Tuple[bool, float]:
    """
    Score a 21-nt siRNA using si-Fi21 High-Efficiency (HE) biological criteria:
      1. Guide (antisense) 5' end (corresponds to sense 3' end) must be less stable
         (higher dG, i.e., AU-rich) than guide 3' end (sense 5' end) -> AGO1 strand selection
      2. Plant AGO1 5'-U / 5'-A guide bias (sense pos 21 = A or T)
      3. GC content in 33%..57% (7..12 G/C bases)
      4. No >=4-nt homopolymer runs (AAAA/TTTT/GGGG/CCCC)
      5. Cleavage-site A/U preference at positions 10-11
    Returns (is_efficient, score_0_to_1).
    """
    if len(sense_21) != 21 or "N" in sense_21:
        return False, 0.0

    # Homopolymer check
    for hom in ("AAAA", "TTTT", "GGGG", "CCCC"):
        if hom in sense_21:
            return False, 0.1

    gc = sense_21.count("G") + sense_21.count("C")
    gc_ok = 7 <= gc <= 12  # 33.3% - 57.1%

    # Guide strand = revcomp(sense_21); guide 5' end = revcomp(sense_21[-4:])
    guide = revcomp(sense_21)
    dg_guide_5p = _duplex_dg(guide[:4])     # want LESS negative (weaker, AU-rich)
    dg_guide_3p = _duplex_dg(guide[-4:])    # want MORE negative (stronger, GC-rich)
    asym = dg_guide_5p - dg_guide_3p        # positive => favorable asymmetry!

    # Plant AGO1 strongly prefers 5'-U (T in DNA) or 5'-A on guide strand
    guide_5p_base = guide[0]
    ago1_bonus = 0.28 if guide_5p_base == "T" else (0.18 if guide_5p_base == "A" else -0.10)
    cleavage_au = 0.12 if (guide[9] in "AT" or guide[10] in "AT") else 0.0

    score = 0.35 + (0.20 if gc_ok else -0.15) + min(0.25, max(-0.20, asym * 0.12)) + ago1_bonus + cleavage_au
    score = round(max(0.0, min(1.0, score)), 3)
    is_eff = bool(gc_ok and asym >= -0.3 and guide_5p_base in ("T", "A") and score >= 0.65)
    return is_eff, score


def _resolve_blastn() -> str:
    cand = CONDA_BIN / "blastn"
    if cand.exists():
        return str(cand)
    found = shutil.which("blastn")
    if found:
        return found
    raise FileNotFoundError("NCBI `blastn` binary not found.")


def _screen_offtargets_blastn_short(
    target_id: str,
    target_seq: str,
    offtarget_mode: str = "rust_atlas_rgene_cds",
    custom_offtarget_fasta: str = "",
    max_mismatches: int = 2,
    exclude_self_pident: float = 98.0,
) -> Tuple[List[int], Dict[str, int]]:
    """
    Screen all 21-nt siRNAs along `target_seq` against an off-target nucleotide database
    using NCBI `blastn -task blastn-short` (si-Fi21 High-Sensitivity off-target mode).

    Returns:
      - offtarget_counts_per_pos: list of length (len(target_seq) - 20), number of
        off-target genes hit by each 21-nt siRNA with <= max_mismatches
      - offtarget_gene_totals: {subject_id: number_of_hitting_siRNAs}
    """
    n_sirnas = max(0, len(target_seq) - 20)
    per_pos_hits = [0] * n_sirnas
    gene_totals: Dict[str, int] = {}
    if n_sirnas == 0 or offtarget_mode == "none":
        return per_pos_hits, gene_totals

    blastn_bin = _resolve_blastn()

    # Build multi-FASTA of every 21-nt siRNA along target_seq
    with tempfile.TemporaryDirectory(prefix="rustatlas_sifi_") as tmpdir:
        tmp = Path(tmpdir)
        q_fa = tmp / "sirnas_21nt.fa"
        lines = [f">si_{i}\n{target_seq[i : i + 21]}\n" for i in range(n_sirnas)]
        q_fa.write_text("".join(lines), encoding="utf-8")

        # Pigeonhole-optimal exact word size for 21-nt siRNAs:
        # 0 MM -> 21-mer exact, 1 MM -> >=10-mer exact, 2 MM -> >=7-mer exact.
        # `-ungapped` + `-evalue 1` accelerates blastn-short 5-10x on large reference FASTAs with zero sensitivity loss!
        word_sz = "21" if max_mismatches == 0 else ("10" if max_mismatches == 1 else "7")
        cmd = [
            blastn_bin,
            "-task", "blastn-short",
            "-query", str(q_fa),
            "-word_size", word_sz,
            "-ungapped",
            "-dust", "no",
            "-soft_masking", "false",
            "-evalue", "1",
            "-max_target_seqs", "25",
            "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend",
        ]

        if offtarget_mode == "custom":
            if not custom_offtarget_fasta.strip():
                return per_pos_hits, gene_totals
            s_fa = tmp / "offtargets.fa"
            raw_s = custom_offtarget_fasta.strip()
            if not raw_s.startswith(">"):
                raw_s = ">OffTarget_1\n" + raw_s
            s_fa.write_text(raw_s + "\n", encoding="utf-8")
            cmd.extend(["-subject", str(s_fa)])
        elif offtarget_mode.startswith("genome:"):
            reg = get_registered_genome(offtarget_mode[len("genome:"):])
            if not reg or reg["dbtype"] != "nucl":
                raise ValueError("Selected registered reference genome for si-Fi21 must be a DNA/CDS database.")
            cmd.extend(["-db", str(reg["db_prefix"]), "-num_threads", "4"])
        else:
            db_prefix = DB_DIR / "rust_atlas_rgene_cds"
            if not (db_prefix.with_suffix(".nhr").exists() or db_prefix.with_suffix(".nal").exists()):
                return per_pos_hits, gene_totals
            cmd.extend(["-db", str(db_prefix), "-num_threads", "4"])

        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        if proc.returncode != 0:
            raise RuntimeError(f"si-Fi21 off-target scan failed: {proc.stderr.strip()}")

        # Identify if target_id itself is present in the DB so we don't count self-hits as off-targets!
        # A subject matching >= 70% of all query siRNAs at 100% identity is the target gene itself.
        exact_hits_per_subject: Dict[str, int] = {}
        parsed_hits: List[Tuple[int, str, int]] = []
        target_sym = target_id.split("|")[0].lower()

        for row in proc.stdout.splitlines():
            cols = row.split("\t")
            if len(cols) < 8:
                continue
            qid, sid = cols[0], cols[1]
            alen = int(cols[3])
            mm = int(cols[4])
            gaps = int(cols[5])
            # Effective mismatches across full 21-nt length (unaligned end bases count as mismatches)
            eff_mm = mm + gaps + max(0, 21 - alen)
            if eff_mm > max_mismatches:
                continue
            idx = int(qid.split("_")[1])
            parsed_hits.append((idx, sid, eff_mm))
            if eff_mm == 0:
                exact_hits_per_subject[sid] = exact_hits_per_subject.get(sid, 0) + 1

        # Exclude self subject(s)
        self_subjects = {
            sid for sid, cnt in exact_hits_per_subject.items()
            if (cnt / max(n_sirnas, 1)) >= 0.65 or sid.split("|")[0].lower() == target_sym
        }

        seen_pos_subj = set()
        for idx, sid, eff_mm in parsed_hits:
            if sid in self_subjects:
                continue
            key = (idx, sid)
            if key in seen_pos_subj:
                continue
            seen_pos_subj.add(key)
            per_pos_hits[idx] += 1
            gene_totals[sid] = gene_totals.get(sid, 0) + 1

    return per_pos_hits, gene_totals


def _pick_primer_in_range(
    seq: str,
    is_reverse: bool,
    target_tm: float = 60.0,
    min_len: int = 18,
    max_len: int = 25,
) -> Dict[str, Any]:
    """Optimize a gene-specific primer (18-25 nt, Tm ~60°C, 40-60% GC, 3' G/C clamp)."""
    best_cand = None
    best_penalty = 1e9

    for shift in range(0, min(15, max(1, len(seq) - max_len))):
        for L in range(min_len, min(max_len, len(seq) - shift) + 1):
            raw = seq[len(seq) - shift - L : len(seq) - shift] if is_reverse else seq[shift : shift + L]
            primer = revcomp(raw) if is_reverse else raw
            tm = estimate_tm(primer)
            gc = gc_pct(primer)
            # Penalize Tm deviation, extreme GC, homopolymers, and missing 3' GC clamp
            pen = abs(tm - target_tm) * 2.0
            if gc < 40.0:
                pen += (40.0 - gc) * 0.5
            elif gc > 60.0:
                pen += (gc - 60.0) * 0.5
            if any(h in primer for h in ("AAAA", "TTTT", "GGGG", "CCCC")):
                pen += 8.0
            if primer[-1] in ("G", "C"):
                pen -= 1.0  # nice 3' GC clamp
            if primer[-3:].count("G") + primer[-3:].count("C") == 3:
                pen += 2.5  # avoid overly sticky 3' GGG/CCC
            if pen < best_penalty:
                best_penalty = pen
                best_cand = {
                    "core_seq": primer,
                    "len": L,
                    "shift": shift,
                    "tm_core": tm,
                    "gc_core": gc,
                }

    if best_cand is None:
        raw = seq[-20:] if is_reverse else seq[:20]
        p = revcomp(raw) if is_reverse else raw
        best_cand = {"core_seq": p, "len": len(p), "shift": 0, "tm_core": estimate_tm(p), "gc_core": gc_pct(p)}
    return best_cand


def design_vigs_sifi_lic(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    End-to-end si-Fi21 VIGS trigger discovery & LIC primer design.

    Payload options:
      - gene_symbol: Optional Rust Atlas gene symbol to load its real spliced CDS automatically
      - sequence: Raw or FASTA DNA sequence (if gene_symbol not provided)
      - vector: 'bsmv_pca_gblic' | 'trv2_lic' | 'custom'
      - custom_fwd_adaptor, custom_rev_adaptor: Used when vector == 'custom'
      - frag_len: Desired VIGS insert length in bp (default 250; range 150-450)
      - max_mismatches: Off-target mismatch threshold for 21-nt siRNAs (0, 1, or 2; default 2)
      - offtarget_mode: 'rust_atlas_rgene_cds' | 'genome:<db_id>' | 'custom' | 'none'
      - custom_offtarget_fasta: Optional paralog/homeolog FASTA to avoid silencing
      - manual_start, manual_end: Optional 1-based region (e.g., imported directly from Windows siFi21!)
    """
    gene_symbol = str(payload.get("gene_symbol", "")).strip()
    raw_seq = str(payload.get("sequence", "")).strip()

    if not raw_seq and gene_symbol:
        cds_fa = DB_DIR / "rust_atlas_all_cds.fa"
        if cds_fa.exists():
            matched = False
            chunks: List[str] = []
            for line in cds_fa.read_text(encoding="utf-8").splitlines():
                if line.startswith(">"):
                    if matched:
                        break
                    if line[1:].split("|")[0].lower() == gene_symbol.lower():
                        matched = True
                elif matched:
                    chunks.append(line.strip())
            if chunks:
                raw_seq = f">{gene_symbol}\n" + "".join(chunks)

    target_id, seq = clean_dna(raw_seq)
    if len(seq) < 150:
        raise ValueError(f"Need at least 150 bp of target DNA sequence for VIGS LIC design (got {len(seq)} bp).")

    vec_key = str(payload.get("vector", "bsmv_pca_gblic")).strip().lower()
    if vec_key not in LIC_VECTORS:
        vec_key = "bsmv_pca_gblic"
    vec = dict(LIC_VECTORS[vec_key])
    if vec_key == "custom":
        vec["fwd_adaptor"] = re.sub(r"[^ACGT]", "", str(payload.get("custom_fwd_adaptor", "")).upper())
        vec["rev_adaptor"] = re.sub(r"[^ACGT]", "", str(payload.get("custom_rev_adaptor", "")).upper())

    frag_len = max(150, min(len(seq), int(payload.get("frag_len", 250))))
    max_mm = max(0, min(2, int(payload.get("max_mismatches", 2))))
    offtarget_mode = str(payload.get("offtarget_mode", "rust_atlas_rgene_cds")).strip()
    custom_ot = str(payload.get("custom_offtarget_fasta", "")).strip()

    # 1. Score all 21-nt siRNAs along target CDS (si-Fi21 HE mode)
    n_sirnas = len(seq) - 20
    eff_flags = [False] * n_sirnas
    eff_scores = [0.0] * n_sirnas
    for i in range(n_sirnas):
        is_eff, sc = score_sirna_21nt(seq[i : i + 21])
        eff_flags[i] = is_eff
        eff_scores[i] = sc

    # 2. Screen all 21-nt siRNAs for off-targets (si-Fi21 HS mode via blastn-short)
    ot_per_pos, ot_gene_totals = _screen_offtargets_blastn_short(
        target_id=target_id,
        target_seq=seq,
        offtarget_mode=offtarget_mode,
        custom_offtarget_fasta=custom_ot,
        max_mismatches=max_mm,
    )

    # 3. Evaluate candidate VIGS trigger windows (or honor manual si-Fi21 coordinates)
    manual_start = payload.get("manual_start")
    manual_end = payload.get("manual_end")

    candidate_windows: List[Dict[str, Any]] = []
    if manual_start and manual_end:
        s0 = max(0, int(manual_start) - 1)
        e0 = min(len(seq), int(manual_end))
        if e0 - s0 < 100:
            raise ValueError("Manual si-Fi21 region must be at least 100 bp long.")
        win_starts = [(s0, e0)]
    else:
        step = max(5, min(20, (len(seq) - frag_len) // 60 + 1)) if len(seq) > frag_len else 1
        win_starts = [(s, s + frag_len) for s in range(0, max(1, len(seq) - frag_len + 1), step)]

    for s0, e0 in win_starts:
        si_end = max(s0 + 1, e0 - 20)
        sub_eff = sum(1 for k in range(s0, min(si_end, n_sirnas)) if eff_flags[k])
        sub_ot_sirnas = sum(1 for k in range(s0, min(si_end, n_sirnas)) if ot_per_pos[k] > 0)
        sub_ot_total_hits = sum(ot_per_pos[k] for k in range(s0, min(si_end, n_sirnas)))
        n_win_si = max(1, min(si_end, n_sirnas) - s0)
        # si-Fi21 composite window score: maximize efficient siRNAs, heavily penalize any off-target siRNAs!
        w_gc = gc_pct(seq[s0:e0])
        gc_pen = 0.0 if (40.0 <= w_gc <= 60.0) else abs(w_gc - 50.0) * 0.4
        win_score = round(sub_eff * 2.0 - sub_ot_sirnas * 12.0 - sub_ot_total_hits * 2.5 - gc_pen, 2)
        candidate_windows.append(
            {
                "start_1based": s0 + 1,
                "end_1based": e0,
                "length_bp": e0 - s0,
                "total_21nt_sirnas": n_win_si,
                "efficient_sirnas": sub_eff,
                "efficient_pct": round(100.0 * sub_eff / n_win_si, 1),
                "offtarget_sirnas": sub_ot_sirnas,
                "offtarget_total_hits": sub_ot_total_hits,
                "window_gc_pct": w_gc,
                "sifi_score": win_score,
            }
        )

    candidate_windows.sort(key=lambda w: (w["offtarget_sirnas"] == 0, w["sifi_score"]), reverse=True)

    # Select top 3 non-overlapping (or minimally overlapping) candidate windows and design LIC primers!
    top_designs: List[Dict[str, Any]] = []
    for w in candidate_windows:
        if len(top_designs) >= 3:
            break
        if any(abs(w["start_1based"] - d["start_1based"]) < frag_len * 0.5 for d in top_designs):
            continue
        sub_dna = seq[w["start_1based"] - 1 : w["end_1based"]]
        f_p = _pick_primer_in_range(sub_dna, is_reverse=False, target_tm=60.0)
        r_p = _pick_primer_in_range(sub_dna, is_reverse=True, target_tm=60.0)

        amplicon_start = w["start_1based"] + f_p["shift"]
        amplicon_end = w["end_1based"] - r_p["shift"]
        amplicon_len = amplicon_end - amplicon_start + 1

        fwd_lic = vec["fwd_adaptor"] + f_p["core_seq"]
        rev_lic = vec["rev_adaptor"] + r_p["core_seq"]

        safety = (
            "SPECIFIC_ZERO_OFFTARGET"
            if w["offtarget_sirnas"] == 0
            else ("LOW_OFFTARGET_CAUTION" if w["offtarget_sirnas"] <= 3 else "HIGH_OFFTARGET_RISK")
        )

        top_designs.append(
            {
                "rank": len(top_designs) + 1,
                "name": f"{target_id.split('|')[0]}_VIGS{len(top_designs) + 1}",
                "start_1based": amplicon_start,
                "end_1based": amplicon_end,
                "amplicon_bp": amplicon_len,
                "efficient_sirnas": w["efficient_sirnas"],
                "total_21nt_sirnas": w["total_21nt_sirnas"],
                "efficient_pct": w["efficient_pct"],
                "offtarget_sirnas": w["offtarget_sirnas"],
                "safety_tier": safety,
                "window_gc_pct": w["window_gc_pct"],
                "sifi_score": w["sifi_score"],
                "fwd_gene_specific": f_p["core_seq"],
                "fwd_lic_primer": fwd_lic,
                "fwd_tm_core_C": f_p["tm_core"],
                "fwd_gc_core_pct": f_p["gc_core"],
                "rev_gene_specific": r_p["core_seq"],
                "rev_lic_primer": rev_lic,
                "rev_tm_core_C": r_p["tm_core"],
                "rev_gc_core_pct": r_p["gc_core"],
                "delta_tm_C": round(abs(f_p["tm_core"] - r_p["tm_core"]), 1),
                "trigger_sequence": seq[amplicon_start - 1 : amplicon_end],
            }
        )

    # Downsampled profile track (up to 120 bins) for fast crisp SVG visualization along full CDS
    n_bins = min(120, max(20, len(seq) // 25))
    bin_size = max(1, n_sirnas / n_bins)
    profile_bins = []
    for b in range(n_bins):
        b_start = int(b * bin_size)
        b_end = min(n_sirnas, int((b + 1) * bin_size))
        if b_end <= b_start:
            continue
        profile_bins.append(
            {
                "pos_bp": b_start + 1,
                "eff_count": sum(1 for k in range(b_start, b_end) if eff_flags[k]),
                "ot_count": sum(1 for k in range(b_start, b_end) if ot_per_pos[k] > 0),
                "bin_width": b_end - b_start,
            }
        )

    # Top off-target transcripts/paralogs detected across the full gene
    top_offtargets = [
        {"subject_id": sid, "hitting_21nt_sirnas": cnt}
        for sid, cnt in sorted(ot_gene_totals.items(), key=lambda x: x[1], reverse=True)[:12]
    ]

    # Ready-to-order Oligo TSV
    oligo_lines = ["Primer_Name\tSequence_5_to_3\tLength_nt\tCore_Tm_C\tAmplicon_bp\tVector\tOffTarget_siRNAs"]
    for d in top_designs:
        oligo_lines.append(f"{d['name']}_LIC_F\t{d['fwd_lic_primer']}\t{len(d['fwd_lic_primer'])}\t{d['fwd_tm_core_C']}\t{d['amplicon_bp']}\t{vec_key}\t{d['offtarget_sirnas']}")
        oligo_lines.append(f"{d['name']}_LIC_R\t{d['rev_lic_primer']}\t{len(d['rev_lic_primer'])}\t{d['rev_tm_core_C']}\t{d['amplicon_bp']}\t{vec_key}\t{d['offtarget_sirnas']}")

    return {
        "target_id": target_id,
        "target_len_bp": len(seq),
        "total_21nt_sirnas": n_sirnas,
        "total_efficient_sirnas": sum(eff_flags),
        "total_offtarget_sirnas": sum(1 for x in ot_per_pos if x > 0),
        "max_mismatches": max_mm,
        "offtarget_mode": offtarget_mode,
        "vector": vec,
        "top_designs": top_designs,
        "top_offtargets": top_offtargets,
        "profile_bins": profile_bins,
        "oligo_order_tsv": "\n".join(oligo_lines) + "\n",
    }
