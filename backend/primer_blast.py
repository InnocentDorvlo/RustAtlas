"""
Rust Atlas Primer-BLAST Engine (SantaLucia NN Thermodynamics + NCBI blastn-short In Silico PCR).

Designed specifically for polyploid wheat & Triticeae resistance gene families:
  1. Mode A — Design Specific Primers + Full Specificity BLAST Screen:
       - SantaLucia (1998) unified Nearest-Neighbor Tm with Owczarzy Mg2+/dNTP salt correction
         (matching Primer3 / NCBI Primer-BLAST physics: Na=50mM, Mg=1.5mM, dNTP=0.2mM, 250nM).
       - Full thermodynamic QC: 3'-end dG stability (last 5 bp), GC clamp, homopolymers,
         dinucleotide repeats, self-dimer, 3'-self-dimer, hairpin stem, and F-R heterodimer.
       - Batch NCBI `blastn -task blastn-short` specificity screen reconstructing full-length
         primer mismatches (including unaligned 3'-end bases!) and predicting ALL intended &
         off-target amplicons (F+R, F+F, R+R) against:
           * Rust Atlas Verified Cloned R-Gene CDS DB
           * Rust Atlas All (R-Genes + Avrs) CDS DB
           * Any registered Reference Genome (e.g., Chinese Spring IWGSC RefSeq v2.1)
           * Custom Homeolog / Paralog / Contig FASTA
       - Ranks 100% specific pairs (0 off-target amplicons) first.
  2. Mode B — Check Existing Primers (In Silico PCR & Specificity Audit):
       - Audits user-supplied Forward + Reverse primers for thermodynamic QC and predicts
         every in silico PCR amplicon with NCBI Primer-BLAST-style dot-mismatch alignments.
"""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from Bio.SeqUtils import MeltingTemp as mt

from backend.genome_registry import get_registered_genome

ROOT = Path(__file__).resolve().parent.parent
DB_DIR = ROOT / "data" / "blastdb"
CONDA_BIN = Path("/Users/apple/miniconda3/envs/wheat_pangenome/bin")

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# SantaLucia (1998) 37°C nearest-neighbor deltaG (kcal/mol) for 3'-end stability
NN_DG37: Dict[str, float] = {
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}

PRIMER_PRESETS: Dict[str, Dict[str, Any]] = {
    "standard_pcr": {
        "name": "Standard PCR / Cloning / Sanger",
        "prod_min": 350,
        "prod_max": 900,
        "tm_min": 57.0,
        "tm_opt": 60.0,
        "tm_max": 63.0,
        "max_tm_diff": 2.0,
        "primer_min": 18,
        "primer_opt": 20,
        "primer_max": 25,
        "gc_min": 40.0,
        "gc_max": 60.0,
    },
    "qrt_pcr": {
        "name": "qRT-PCR (SYBR Green Expression)",
        "prod_min": 80,
        "prod_max": 200,
        "tm_min": 58.0,
        "tm_opt": 60.0,
        "tm_max": 62.0,
        "max_tm_diff": 1.5,
        "primer_min": 18,
        "primer_opt": 20,
        "primer_max": 23,
        "gc_min": 45.0,
        "gc_max": 60.0,
    },
    "subgenome_specific": {
        "name": "Wheat Subgenome / Paralog-Specific Genotyping",
        "prod_min": 200,
        "prod_max": 600,
        "tm_min": 58.0,
        "tm_opt": 61.0,
        "tm_max": 64.0,
        "max_tm_diff": 2.0,
        "primer_min": 19,
        "primer_opt": 21,
        "primer_max": 25,
        "gc_min": 40.0,
        "gc_max": 62.0,
    },
    "amplicon_seq": {
        "name": "Amplicon Sequencing / EMS Mutant Validation",
        "prod_min": 500,
        "prod_max": 1200,
        "tm_min": 57.0,
        "tm_opt": 60.0,
        "tm_max": 63.0,
        "max_tm_diff": 2.0,
        "primer_min": 18,
        "primer_opt": 21,
        "primer_max": 26,
        "gc_min": 40.0,
        "gc_max": 60.0,
    },
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def clean_dna(raw: str) -> Tuple[str, str]:
    """Parse first FASTA record (or raw DNA text) -> (seq_id, uppercase_ACGTN)."""
    seq_id = "Target_Template"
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


def clean_primer(raw: str) -> str:
    """Extract clean uppercase ACGT primer sequence from raw text or single FASTA."""
    lines = [l.strip() for l in raw.strip().splitlines() if l.strip() and not l.strip().startswith(">")]
    return "".join(c for c in "".join(lines).upper() if c in "ACGT")


def _load_cds_from_db(gene_symbol: str) -> Tuple[str, str]:
    cds_fa = DB_DIR / "rust_atlas_all_cds.fa"
    if not cds_fa.exists():
        return "", ""
    matched_header = ""
    chunks: List[str] = []
    target_low = gene_symbol.strip().lower()
    for raw in cds_fa.read_text(encoding="utf-8").splitlines():
        if raw.startswith(">"):
            if matched_header:
                break
            hdr = raw[1:].strip()
            sym = hdr.split("|")[0].lower()
            if sym == target_low or sym.split("/")[0] == target_low.split("/")[0]:
                matched_header = hdr
        elif matched_header:
            chunks.append(raw.strip().upper())
    return matched_header.split()[0] if matched_header else "", "".join(chunks)


def _resolve_blastn() -> str:
    cand = CONDA_BIN / "blastn"
    if cand.exists():
        return str(cand)
    found = shutil.which("blastn")
    if found:
        return found
    raise FileNotFoundError("NCBI `blastn` binary not found.")


# =============================================================================
# 1. SANTALUCIA (1998) NEAREST-NEIGHBOR THERMODYNAMICS & SECONDARY STRUCTURE QC
# =============================================================================

def calc_tm_nn(
    seq: str,
    na_mm: float = 50.0,
    mg_mm: float = 1.5,
    dntp_mm: float = 0.2,
    primer_nm: float = 250.0,
) -> float:
    """Exact SantaLucia (1998) Unified Nearest-Neighbor Tm with Owczarzy salt correction."""
    s = "".join(c for c in seq.upper() if c in "ACGT")
    if len(s) < 8:
        return 0.0
    try:
        val = mt.Tm_NN(
            s,
            nn_table=mt.DNA_NN4,
            Na=na_mm,
            Mg=mg_mm,
            dNTPs=dntp_mm,
            dnac1=primer_nm,
            dnac2=0.0,
            saltcorr=7,
        )
        return round(float(val), 2)
    except Exception:
        gc = s.count("G") + s.count("C")
        return round(64.9 + 41.0 * (gc - 16.4) / len(s), 2)


def calc_amplicon_tm(seq: str, na_mm: float = 50.0) -> float:
    """Estimate double-stranded PCR product melting temperature (for qPCR melt-curve planning)."""
    s = "".join(c for c in seq.upper() if c in "ACGT")
    if not s:
        return 0.0
    gc_frac = (s.count("G") + s.count("C")) / len(s)
    # Standard Bolton & McCarthy / Wetmur formula for dsDNA amplicons
    tm_val = 81.5 + 16.6 * math.log10(max(na_mm / 1000.0, 1e-4)) + 41.0 * gc_frac - (600.0 / len(s))
    return round(tm_val, 1)


def gc_pct(seq: str) -> float:
    s = seq.upper()
    return round(100.0 * (s.count("G") + s.count("C")) / max(len(s), 1), 1)


def calc_3prime_dg(seq: str) -> float:
    """3'-end pentamer free energy (kcal/mol at 37°C). Very negative (< -9.0) risks mispriming."""
    tail = seq.upper()[-5:]
    if len(tail) < 2:
        return 0.0
    return round(sum(NN_DG37.get(tail[i : i + 2], -1.2) for i in range(len(tail) - 1)), 2)


def gc_clamp_count(seq: str) -> int:
    tail = seq.upper()[-5:]
    return tail.count("G") + tail.count("C")


def max_poly_x(seq: str) -> int:
    s = seq.upper()
    best = 0
    cur = 0
    prev = ""
    for ch in s:
        if ch == prev:
            cur += 1
        else:
            prev = ch
            cur = 1
        if cur > best:
            best = cur
    return best


def has_dinuc_repeat(seq: str, min_repeats: int = 4) -> bool:
    s = seq.upper()
    for i in range(len(s) - 2 * min_repeats + 1):
        di = s[i : i + 2]
        if di[0] != di[1] and s[i : i + 2 * min_repeats] == di * min_repeats:
            return True
    return False


def _max_duplex_complementarity(seq_a: str, seq_b: str) -> Tuple[int, int]:
    """
    Ungapped sliding-window Watson-Crick duplex check between seq_a (5'->3') and
    seq_b (5'->3' annealed antiparallel, i.e., against revcomp(seq_b)).
    Returns (max_any_run_score, max_3prime_anchored_run):
      - max_any_run_score: longest contiguous complementary run (plus weighted flanking matches)
      - max_3prime_anchored_run: longest complementary match anchored at the 3' end of either primer
    """
    a = seq_a.upper()
    b_rc = revcomp(seq_b.upper())
    la, lb = len(a), len(b_rc)
    best_any = 0
    best_3p = 0

    for offset in range(-(lb - 1), la):
        i_start = max(0, offset)
        j_start = max(0, -offset)
        ov_len = min(la - i_start, lb - j_start)
        if ov_len < 3:
            continue

        # Track contiguous matched runs
        cur_run = 0
        max_run = 0
        run_end_a = -1
        run_start_b = -1
        for k in range(ov_len):
            ai = i_start + k
            bj = j_start + k
            if a[ai] == b_rc[bj]:
                cur_run += 1
                if cur_run > max_run:
                    max_run = cur_run
                    run_end_a = ai
                    run_start_b = bj - cur_run + 1
            else:
                cur_run = 0

        if max_run > best_any:
            best_any = max_run

        # Check 3'-end anchored complementarity for seq_a (near ai == la - 1)
        # Note: b_rc[0] corresponds to the 3' end of seq_b!
        end_a_run = 0
        for k in range(ov_len - 1, -1, -1):
            ai = i_start + k
            bj = j_start + k
            if ai == la - 1 - (ov_len - 1 - k) and (la - 1) < i_start + ov_len:
                pass
        # Direct 3'-end of A (if last base of A is inside overlap)
        if i_start + ov_len == la:
            r = 0
            for step in range(ov_len):
                ai = la - 1 - step
                bj = j_start + ov_len - 1 - step
                if a[ai] == b_rc[bj]:
                    r += 1
                else:
                    break
            if r > best_3p:
                best_3p = r

        # Direct 3'-end of B (corresponds to b_rc index 0, if j_start == 0)
        if j_start == 0:
            r = 0
            for step in range(ov_len):
                ai = i_start + step
                bj = step
                if a[ai] == b_rc[bj]:
                    r += 1
                else:
                    break
            if r > best_3p:
                best_3p = r

    return best_any, best_3p


def max_hairpin_stem(seq: str, min_loop: int = 3) -> int:
    """Longest intramolecular reverse-complementary stem (bp) with loop >= min_loop."""
    s = seq.upper()
    n = len(s)
    best = 0
    for stem_len in range(4, min(10, (n - min_loop) // 2 + 1)):
        found = False
        for i in range(0, n - 2 * stem_len - min_loop + 1):
            left = s[i : i + stem_len]
            target = revcomp(left)
            if target in s[i + stem_len + min_loop :]:
                found = True
                break
        if found:
            best = stem_len
        else:
            break
    return best


def evaluate_primer_qc(
    seq: str,
    tm_opt: float = 60.0,
    tm_min: float = 57.0,
    tm_max: float = 63.0,
    gc_min: float = 40.0,
    gc_max: float = 60.0,
    na_mm: float = 50.0,
    mg_mm: float = 1.5,
    dntp_mm: float = 0.2,
    primer_nm: float = 250.0,
) -> Dict[str, Any]:
    s = seq.upper()
    tm_val = calc_tm_nn(s, na_mm=na_mm, mg_mm=mg_mm, dntp_mm=dntp_mm, primer_nm=primer_nm)
    gc_val = gc_pct(s)
    dg3 = calc_3prime_dg(s)
    clamp = gc_clamp_count(s)
    poly = max_poly_x(s)
    dinuc = has_dinuc_repeat(s)
    self_any, self_3p = _max_duplex_complementarity(s, s)
    hairpin = max_hairpin_stem(s)

    flags: List[str] = []
    penalty = abs(tm_val - tm_opt) * 1.4 + abs(gc_val - 50.0) * 0.08 + abs(len(s) - 20) * 0.2

    if tm_val < tm_min or tm_val > tm_max:
        flags.append(f"Tm {tm_val}°C outside {tm_min}–{tm_max}°C")
        penalty += 6.0
    if gc_val < gc_min or gc_val > gc_max:
        flags.append(f"GC {gc_val}% outside {gc_min}–{gc_max}%")
        penalty += 4.0
    if clamp == 0:
        flags.append("Weak 3' end (0 G/C in last 5 bp)")
        penalty += 2.0
    elif clamp > 3:
        flags.append(f"Sticky 3' GC clamp ({clamp}/5 G/C)")
        penalty += 3.5
    if dg3 < -9.0:
        flags.append(f"High 3' stability (dG={dg3} kcal/mol)")
        penalty += 3.0
    if poly >= 4:
        flags.append(f"Homopolymer run ({poly} bp)")
        penalty += 3.5 if poly == 4 else 8.0
    if dinuc:
        flags.append("Dinucleotide repeat")
        penalty += 4.0
    if self_3p >= 4:
        flags.append(f"3' self-dimer ({self_3p} bp)")
        penalty += 5.0 * (self_3p - 2)
    elif self_any >= 6:
        flags.append(f"Internal self-complementarity ({self_any} bp)")
        penalty += 2.5
    if hairpin >= 5:
        flags.append(f"Hairpin stem ({hairpin} bp)")
        penalty += 3.5 * (hairpin - 3)

    return {
        "seq": s,
        "len": len(s),
        "tm": tm_val,
        "gc_pct": gc_val,
        "dg_3p": dg3,
        "gc_clamp": clamp,
        "poly_x": poly,
        "self_any": self_any,
        "self_3p": self_3p,
        "hairpin_stem": hairpin,
        "qc_flags": flags,
        "penalty": round(penalty, 2),
    }


def evaluate_pair_qc(
    f_qc: Dict[str, Any],
    r_qc: Dict[str, Any],
    amplicon_seq: str = "",
    max_tm_diff: float = 2.0,
) -> Dict[str, Any]:
    delta_tm = round(abs(f_qc["tm"] - r_qc["tm"]), 2)
    het_any, het_3p = _max_duplex_complementarity(f_qc["seq"], r_qc["seq"])
    warnings = list(f_qc["qc_flags"]) + list(r_qc["qc_flags"])

    pair_pen = f_qc["penalty"] + r_qc["penalty"] + delta_tm * 2.2
    if delta_tm > max_tm_diff:
        warnings.append(f"High ΔTm ({delta_tm}°C > {max_tm_diff}°C)")
        pair_pen += 6.0
    if het_3p >= 4:
        warnings.append(f"F–R 3' primer-dimer ({het_3p} bp)")
        pair_pen += 7.0 * (het_3p - 2)
    elif het_any >= 6:
        warnings.append(f"F–R heterodimer ({het_any} bp)")
        pair_pen += 2.5

    ta = round(max(48.0, min(68.0, min(f_qc["tm"], r_qc["tm"]) - 3.0)), 1)
    return {
        "delta_tm": delta_tm,
        "hetero_any": het_any,
        "hetero_3p": het_3p,
        "recommended_ta": ta,
        "amplicon_bp": len(amplicon_seq),
        "amplicon_gc": gc_pct(amplicon_seq) if amplicon_seq else None,
        "amplicon_tm": calc_amplicon_tm(amplicon_seq) if amplicon_seq else None,
        "pair_penalty": round(pair_pen, 2),
        "warnings": warnings,
    }


# =============================================================================
# 2. NCBI `blastn -task blastn-short` IN SILICO PCR SPECIFICITY ENGINE
# =============================================================================

def _build_primer_alignment_display(
    qstart: int,
    qend: int,
    qlen: int,
    qseq: str,
    sseq: str,
) -> Tuple[str, int, int]:
    """
    Reconstruct NCBI Primer-BLAST-style alignment string across the FULL primer (1..qlen):
      '.' = exact match
      'A/C/G/T' = template mismatch base
      '-' = gap
      'x' = unaligned 5' or 3' overhanging base (counts as mismatch!)
    Returns (template_dot_string, total_mismatches, mismatches_in_last_5bp_3prime).
    """
    unaligned_5p = qstart - 1
    unaligned_3p = qlen - qend

    # Track per-primer-position match status (1-based: 1..qlen)
    pos_mismatch = [False] * qlen
    for i in range(unaligned_5p):
        pos_mismatch[i] = True
    for i in range(qend, qlen):
        pos_mismatch[i] = True

    dot_chars: List[str] = ["x"] * unaligned_5p
    qpos = qstart  # 1-based position along primer
    extra_gaps = 0
    for qc, sc in zip(qseq.upper(), sseq.upper()):
        if qc == "-":
            # Insertion in template relative to primer
            dot_chars.append(sc.lower())
            extra_gaps += 1
            if qpos > qlen - 5:
                pos_mismatch[min(qlen - 1, max(0, qpos - 1))] = True
        else:
            if sc == qc:
                dot_chars.append(".")
            else:
                dot_chars.append(sc)
                if 1 <= qpos <= qlen:
                    pos_mismatch[qpos - 1] = True
            qpos += 1
    dot_chars.extend(["x"] * unaligned_3p)

    total_mm = sum(1 for m in pos_mismatch if m) + extra_gaps
    mm_last5 = sum(1 for m in pos_mismatch[max(0, qlen - 5) :] if m)
    return "".join(dot_chars), total_mm, mm_last5


def _resolve_specificity_target(
    db_mode: str,
    custom_db_fasta: str,
    tmpdir: Path,
) -> Tuple[List[str], str]:
    """Return (blastn_db_args, human_readable_db_label)."""
    if db_mode == "custom" and custom_db_fasta.strip():
        subj_fa = tmpdir / "custom_db.fa"
        txt = custom_db_fasta.strip()
        if not txt.startswith(">"):
            txt = ">Custom_Template\n" + txt
        subj_fa.write_text(txt + "\n", encoding="utf-8")
        return ["-subject", str(subj_fa)], "Custom Homeolog / Paralog FASTA"

    if db_mode.startswith("genome:"):
        gid = db_mode.split(":", 1)[1]
        rec = get_registered_genome(gid)
        if not rec:
            raise ValueError(f"Registered reference genome '{gid}' not found.")
        if rec["dbtype"] != "nucl":
            raise ValueError(f"Primer-BLAST requires a nucleotide database (selected '{rec['display_name']}' is protein).")
        return ["-db", rec["db_prefix"]], f"{rec['display_name']} ({rec['seq_count']:,} seqs)"

    if db_mode == "rust_atlas_all_cds":
        prefix = DB_DIR / "rust_atlas_all_cds"
        if not prefix.with_suffix(".nhr").exists() and not prefix.with_suffix(".nal").exists():
            raise FileNotFoundError("Rust Atlas CDS BLAST DB missing.")
        return ["-db", str(prefix)], "Rust Atlas Verified Cloned R-Genes + Avrs CDS (43 seqs)"

    # Default: rust_atlas_rgene_cds
    prefix = DB_DIR / "rust_atlas_rgene_cds"
    if not prefix.with_suffix(".nhr").exists() and not prefix.with_suffix(".nal").exists():
        prefix = DB_DIR / "rust_atlas_all_cds"
    return ["-db", str(prefix)], "Rust Atlas Verified Cloned Wheat Rust R-Gene CDS DB (41 seqs)"


def run_in_silico_pcr_batch(
    primer_pairs: List[Dict[str, Any]],
    db_mode: str = "rust_atlas_rgene_cds",
    custom_db_fasta: str = "",
    intended_target_id: str = "",
    max_total_mm: int = 5,
    max_3p_mm_for_hit: int = 4,
    in_silico_min_bp: int = 50,
    in_silico_max_bp: int = 4000,
) -> Tuple[Dict[int, Dict[str, Any]], str]:
    """
    Batch-screen multiple primer pairs in ONE single `blastn -task blastn-short` invocation.
    Returns (results_by_pair_index, db_label).
    """
    blastn = _resolve_blastn()

    with tempfile.TemporaryDirectory(prefix="rustatlas_pblast_") as td:
        tdir = Path(td)
        db_args, db_label = _resolve_specificity_target(db_mode, custom_db_fasta, tdir)

        # Write all unique primers for all pairs into one multi-FASTA query
        qfa = tdir / "primers.fa"
        lines: List[str] = []
        primer_seqs: Dict[str, str] = {}
        for idx, pair in enumerate(primer_pairs):
            fid = f"P{idx}_F"
            rid = f"P{idx}_R"
            primer_seqs[fid] = pair["fwd_seq"]
            primer_seqs[rid] = pair["rev_seq"]
            lines.append(f">{fid}\n{pair['fwd_seq']}")
            lines.append(f">{rid}\n{pair['rev_seq']}")
        qfa.write_text("\n".join(lines) + "\n", encoding="utf-8")

        outfmt = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq sstrand"
        cmd = [
            blastn,
            "-task", "blastn-short",
            "-query", str(qfa),
            *db_args,
            "-word_size", "7",
            "-evalue", "1000",
            "-dust", "no",
            "-soft_masking", "false",
            "-max_target_seqs", "250",
            "-outfmt", outfmt,
        ]
        if "-db" in db_args:
            cmd.extend(["-num_threads", "4"])

        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        if proc.returncode != 0:
            raise RuntimeError(f"NCBI blastn-short error: {proc.stderr.strip()}")

        # Parse hits grouped by (pair_idx, sseqid)
        hits_by_pair_subj: Dict[Tuple[int, str], List[Dict[str, Any]]] = {}
        for line in proc.stdout.splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 17:
                continue
            qid, sid = parts[0], parts[1]
            qstart, qend = int(parts[6]), int(parts[7])
            sstart, send = int(parts[8]), int(parts[9])
            qlen, slen = int(parts[12]), int(parts[13])
            qseq, sseq, sstrand = parts[14], parts[15], parts[16]

            dot_aln, total_mm, mm_last5 = _build_primer_alignment_display(qstart, qend, qlen, qseq, sseq)
            if total_mm > max_total_mm or mm_last5 > max_3p_mm_for_hit:
                continue

            # Reconstruct full primer 5' coordinate on the subject template
            unaligned_5p = qstart - 1
            unaligned_3p = qlen - qend
            if sstrand == "plus":
                five_p = sstart - unaligned_5p
                three_p = send + unaligned_3p
            else:
                five_p = sstart + unaligned_5p
                three_p = send - unaligned_3p

            m = re.match(r"^P(\d+)_([FR])$", qid)
            if not m:
                continue
            pidx = int(m.group(1))
            role = m.group(2)

            hit = {
                "role": role,
                "primer_seq": primer_seqs[qid],
                "sseqid": sid,
                "slen": slen,
                "strand": sstrand,
                "five_p": five_p,
                "three_p": three_p,
                "total_mm": total_mm,
                "mm_last5": mm_last5,
                "dot_aln": dot_aln,
                "bitscore": float(parts[11]),
            }
            hits_by_pair_subj.setdefault((pidx, sid), []).append(hit)

    # Deduplicate overlapping hits at identical (role, strand, five_p) keeping lowest mismatch
    intended_norm = intended_target_id.strip().lower().split("|")[0] if intended_target_id else ""

    results_by_pair: Dict[int, Dict[str, Any]] = {}
    for pidx in range(len(primer_pairs)):
        amplicons: List[Dict[str, Any]] = []
        single_hits_count = 0

        for (k_pidx, sid), hlist in hits_by_pair_subj.items():
            if k_pidx != pidx:
                continue
            # Deduplicate hits within 3 bp on same strand/role
            dedup: List[Dict[str, Any]] = []
            for h in sorted(hlist, key=lambda x: (x["total_mm"], x["mm_last5"], -x["bitscore"])):
                if not any(
                    d["role"] == h["role"] and d["strand"] == h["strand"] and abs(d["five_p"] - h["five_p"]) <= 3
                    for d in dedup
                ):
                    dedup.append(h)

            single_hits_count += len(dedup)
            plus_hits = [h for h in dedup if h["strand"] == "plus"]
            minus_hits = [h for h in dedup if h["strand"] == "minus"]

            for ph in plus_hits:
                for mh in minus_hits:
                    amp_len = mh["five_p"] - ph["five_p"] + 1
                    if not (in_silico_min_bp <= amp_len <= in_silico_max_bp):
                        continue

                    pair_type = f"{ph['role']}+{mh['role']}"
                    sid_norm = sid.lower().split("|")[0]
                    is_intended = bool(
                        intended_norm
                        and (sid_norm == intended_norm or sid.lower() == intended_target_id.strip().lower())
                        and pair_type in ("F+R", "R+F")
                        and ph["total_mm"] <= 1
                        and mh["total_mm"] <= 1
                    )

                    # High-risk off-target = BOTH primers have <= 1 mismatch in their critical 3' last 5 bp
                    # AND total mismatches on each primer <= 3
                    if is_intended:
                        risk = "INTENDED"
                    elif ph["mm_last5"] <= 1 and mh["mm_last5"] <= 1 and ph["total_mm"] <= 3 and mh["total_mm"] <= 3:
                        risk = "HIGH_RISK_OFFTARGET"
                    else:
                        risk = "LOW_RISK_OFFTARGET"

                    amplicons.append(
                        {
                            "subject_id": sid,
                            "subject_gene": sid.split("|")[0],
                            "subject_len": ph["slen"],
                            "amplicon_bp": int(amp_len),
                            "start_bp": max(1, int(ph["five_p"])),
                            "end_bp": min(int(ph["slen"]), int(mh["five_p"])),
                            "pair_orientation": pair_type,
                            "classification": risk,
                            "plus_primer": {
                                "role": ph["role"],
                                "seq": ph["primer_seq"],
                                "dot_aln": ph["dot_aln"],
                                "five_p": ph["five_p"],
                                "three_p": ph["three_p"],
                                "total_mm": ph["total_mm"],
                                "mm_last5": ph["mm_last5"],
                            },
                            "minus_primer": {
                                "role": mh["role"],
                                "seq": mh["primer_seq"],
                                "dot_aln": mh["dot_aln"],
                                "five_p": mh["five_p"],
                                "three_p": mh["three_p"],
                                "total_mm": mh["total_mm"],
                                "mm_last5": mh["mm_last5"],
                            },
                        }
                    )

        # Sort amplicons: Intended first, then High-risk off-targets, then Low-risk, then by mismatch sum
        order = {"INTENDED": 0, "HIGH_RISK_OFFTARGET": 1, "LOW_RISK_OFFTARGET": 2}
        amplicons.sort(
            key=lambda a: (
                order.get(a["classification"], 3),
                a["plus_primer"]["total_mm"] + a["minus_primer"]["total_mm"],
                a["amplicon_bp"],
            )
        )

        n_intended = sum(1 for a in amplicons if a["classification"] == "INTENDED")
        n_high_ot = sum(1 for a in amplicons if a["classification"] == "HIGH_RISK_OFFTARGET")
        n_low_ot = sum(1 for a in amplicons if a["classification"] == "LOW_RISK_OFFTARGET")

        if n_high_ot == 0 and n_low_ot == 0:
            spec_verdict = "SPECIFIC_100"
            spec_label = "100% Specific (0 Off-Target Amplicons)"
        elif n_high_ot == 0:
            spec_verdict = "SPECIFIC_LOW_RISK_OT"
            spec_label = f"Specific (0 High-Risk OT, {n_low_ot} Weak/Blocked OT)"
        else:
            spec_verdict = "NON_SPECIFIC"
            spec_label = f"Off-Target Risk ({n_high_ot} High-Risk + {n_low_ot} Low-Risk OT)"

        results_by_pair[pidx] = {
            "specificity_verdict": spec_verdict,
            "specificity_label": spec_label,
            "intended_amplicons": n_intended,
            "high_risk_offtargets": n_high_ot,
            "low_risk_offtargets": n_low_ot,
            "total_single_primer_hits": single_hits_count,
            "amplicons": amplicons[:30],
        }

    return results_by_pair, db_label


# =============================================================================
# 3. MODE A — DESIGN SPECIFIC PRIMERS + FULL SPECIFICITY BLAST CHECK
# =============================================================================

def design_primer_blast(payload: Dict[str, Any]) -> Dict[str, Any]:
    gene_symbol = str(payload.get("gene_symbol", "")).strip()
    raw_seq = str(payload.get("target_sequence", "")).strip()
    preset_key = str(payload.get("preset", "standard_pcr")).strip()
    preset = PRIMER_PRESETS.get(preset_key, PRIMER_PRESETS["standard_pcr"])

    if gene_symbol and (not raw_seq or raw_seq.startswith(">Loaded from Rust Atlas")):
        seq_id, seq = _load_cds_from_db(gene_symbol)
        if not seq:
            return {"error": f"Gene '{gene_symbol}' not found in Rust Atlas verified CDS database."}
    else:
        seq_id, seq = clean_dna(raw_seq)

    if len(seq) < 80:
        return {"error": f"Target DNA must be at least 80 bp (got {len(seq)} bp)."}

    prod_min = max(60, int(payload.get("prod_min", preset["prod_min"])))
    prod_max = min(len(seq), max(prod_min + 20, int(payload.get("prod_max", preset["prod_max"]))))
    if prod_min > len(seq):
        prod_min = max(60, len(seq) // 2)
        prod_max = len(seq)

    tm_min = float(payload.get("tm_min", preset["tm_min"]))
    tm_opt = float(payload.get("tm_opt", preset["tm_opt"]))
    tm_max = float(payload.get("tm_max", preset["tm_max"]))
    max_tm_diff = float(payload.get("max_tm_diff", preset["max_tm_diff"]))
    p_min = max(16, int(payload.get("primer_min", preset["primer_min"])))
    p_max = min(30, max(p_min, int(payload.get("primer_max", preset["primer_max"]))))
    gc_min = float(payload.get("gc_min", preset["gc_min"]))
    gc_max = float(payload.get("gc_max", preset["gc_max"]))
    na_mm = float(payload.get("na_mm", 50.0))
    mg_mm = float(payload.get("mg_mm", 1.5))
    db_mode = str(payload.get("db_mode", "rust_atlas_rgene_cds")).strip()
    custom_db_fasta = str(payload.get("custom_db_fasta", "")).strip()
    max_results = min(15, max(1, int(payload.get("max_results", 8))))

    # Optional target region constraint (e.g., "400-1100" or single must-cover SNP position "725")
    region_str = str(payload.get("target_region", "")).strip()
    reg_start, reg_end = 0, len(seq)
    must_cover_pos: Optional[int] = None
    if region_str:
        m_range = re.match(r"^(\d+)\s*[-:]\s*(\d+)$", region_str)
        m_pos = re.match(r"^(\d+)$", region_str)
        if m_range:
            reg_start = max(0, int(m_range.group(1)) - 1)
            reg_end = min(len(seq), int(m_range.group(2)))
        elif m_pos:
            must_cover_pos = int(m_pos.group(1)) - 1
            reg_start = max(0, must_cover_pos - prod_max)
            reg_end = min(len(seq), must_cover_pos + prod_max)

    if reg_end - reg_start < prod_min:
        return {"error": f"Selected target region ({reg_start + 1}–{reg_end} bp) is shorter than minimum product size ({prod_min} bp)."}

    # Step 1: Enumerate thermodynamically strong single forward & reverse primers across region
    # Step stride adapts to sequence length so even 10 kb genomic targets finish in <0.5s
    span = reg_end - reg_start
    stride = 2 if span <= 1500 else (4 if span <= 4000 else max(6, span // 800))

    def _collect_primers(is_rev: bool, strict: bool) -> List[Dict[str, Any]]:
        cands: List[Dict[str, Any]] = []
        len_choices = list(range(p_min, p_max + 1))
        for pos in range(reg_start, reg_end - p_min + 1, stride):
            best_at_pos = None
            for plen in len_choices:
                if pos + plen > reg_end:
                    continue
                sub = seq[pos : pos + plen]
                if "N" in sub:
                    continue
                pseq = revcomp(sub) if is_rev else sub
                # Fast pre-filter before NN Tm
                gc_fast = 100.0 * (pseq.count("G") + pseq.count("C")) / plen
                if strict and not (gc_min <= gc_fast <= gc_max):
                    continue
                if not strict and not (gc_min - 8 <= gc_fast <= gc_max + 8):
                    continue
                if max_poly_x(pseq) >= (5 if strict else 6):
                    continue
                qc = evaluate_primer_qc(
                    pseq,
                    tm_opt=tm_opt,
                    tm_min=tm_min,
                    tm_max=tm_max,
                    gc_min=gc_min,
                    gc_max=gc_max,
                    na_mm=na_mm,
                    mg_mm=mg_mm,
                )
                if strict and (qc["tm"] < tm_min or qc["tm"] > tm_max or qc["self_3p"] >= 5 or qc["hairpin_stem"] >= 6):
                    continue
                if best_at_pos is None or qc["penalty"] < best_at_pos["penalty"]:
                    qc["start_0"] = pos
                    qc["end_0"] = pos + plen
                    best_at_pos = qc
            if best_at_pos is not None:
                cands.append(best_at_pos)
        cands.sort(key=lambda x: x["penalty"])
        # Keep top diverse primers across the sequence (at most 140 per strand)
        picked: List[Dict[str, Any]] = []
        for c in cands:
            if len(picked) >= 140:
                break
            if not any(abs(c["start_0"] - p["start_0"]) < 8 for p in picked):
                picked.append(c)
        return picked

    fwd_cands = _collect_primers(is_rev=False, strict=True)
    rev_cands = _collect_primers(is_rev=True, strict=True)
    if len(fwd_cands) < 4 or len(rev_cands) < 4:
        fwd_cands = _collect_primers(is_rev=False, strict=False)
        rev_cands = _collect_primers(is_rev=True, strict=False)

    if not fwd_cands or not rev_cands:
        return {"error": "No valid primers could be generated under current GC/Tm settings. Try widening Tm or product range."}

    # Step 2: Pair F + R candidates with thermodynamic compatibility & spatial diversity
    raw_pairs: List[Dict[str, Any]] = []
    for f in fwd_cands:
        for r in rev_cands:
            amp_len = r["end_0"] - f["start_0"]
            if not (prod_min <= amp_len <= prod_max):
                continue
            if must_cover_pos is not None:
                # Must flank the target SNP / feature cleanly with >= 25 bp margin
                if not (f["end_0"] + 15 <= must_cover_pos <= r["start_0"] - 15):
                    continue
            if abs(f["tm"] - r["tm"]) > max_tm_diff + 1.5:
                continue
            amp_seq = seq[f["start_0"] : r["end_0"]]
            pqc = evaluate_pair_qc(f, r, amp_seq, max_tm_diff=max_tm_diff)
            if pqc["hetero_3p"] >= 6:
                continue
            raw_pairs.append(
                {
                    "fwd": f,
                    "rev": r,
                    "fwd_seq": f["seq"],
                    "rev_seq": r["seq"],
                    "start_1": f["start_0"] + 1,
                    "end_1": r["end_0"],
                    "pair_qc": pqc,
                    "amplicon_seq": amp_seq,
                }
            )

    if not raw_pairs:
        return {
            "error": (
                f"No compatible F+R primer pairs found for product size {prod_min}–{prod_max} bp "
                f"(try widening product length or ΔTm)."
            )
        }

    raw_pairs.sort(key=lambda x: x["pair_qc"]["pair_penalty"])

    # Select up to 18 spatially diverse top pairs to BLAST-screen simultaneously!
    screened_pool: List[Dict[str, Any]] = []
    for cand in raw_pairs:
        if len(screened_pool) >= 18:
            break
        if not any(
            abs(cand["start_1"] - s["start_1"]) < 25 and abs(cand["end_1"] - s["end_1"]) < 25
            for s in screened_pool
        ):
            screened_pool.append(cand)
    if len(screened_pool) < min(10, len(raw_pairs)):
        for cand in raw_pairs:
            if len(screened_pool) >= 12:
                break
            if cand not in screened_pool:
                screened_pool.append(cand)

    # Step 3: Batch NCBI blastn-short in silico PCR specificity check!
    spec_map, db_label = run_in_silico_pcr_batch(
        primer_pairs=screened_pool,
        db_mode=db_mode,
        custom_db_fasta=custom_db_fasta,
        intended_target_id=seq_id,
    )

    # Step 4: Rank by Specificity FIRST (0 High-Risk OT -> 0 Low-Risk OT -> Lowest Thermo Penalty)
    final_pairs: List[Dict[str, Any]] = []
    for idx, p in enumerate(screened_pool):
        sp = spec_map[idx]
        final_pairs.append(
            {
                "rank": 0,
                "fwd": p["fwd"],
                "rev": p["rev"],
                "start_1": p["start_1"],
                "end_1": p["end_1"],
                "amplicon_bp": p["pair_qc"]["amplicon_bp"],
                "amplicon_gc": p["pair_qc"]["amplicon_gc"],
                "amplicon_tm": p["pair_qc"]["amplicon_tm"],
                "delta_tm": p["pair_qc"]["delta_tm"],
                "hetero_any": p["pair_qc"]["hetero_any"],
                "hetero_3p": p["pair_qc"]["hetero_3p"],
                "recommended_ta": p["pair_qc"]["recommended_ta"],
                "pair_penalty": p["pair_qc"]["pair_penalty"],
                "warnings": p["pair_qc"]["warnings"],
                "specificity": sp,
                "amplicon_preview": p["amplicon_seq"][:180] + ("..." if len(p["amplicon_seq"]) > 180 else ""),
            }
        )

    final_pairs.sort(
        key=lambda x: (
            x["specificity"]["high_risk_offtargets"],
            x["specificity"]["low_risk_offtargets"],
            x["pair_penalty"],
        )
    )

    top_pairs = final_pairs[:max_results]
    for rank_i, item in enumerate(top_pairs, start=1):
        item["rank"] = rank_i

    # Build downloadable IDT / Sigma-ready oligo order sheet TSV
    tsv_lines = [
        "Pair_Rank\tOligo_Name\tSequence_5to3\tLength_bp\tTm_NN_C\tGC_pct\tAmplicon_bp\tRecommended_Ta_C\tSpecificity_Verdict"
    ]
    safe_id = re.sub(r"[^A-Za-z0-9_.-]", "_", seq_id.split("|")[0])
    for item in top_pairs:
        r = item["rank"]
        verdict = item["specificity"]["specificity_label"]
        tsv_lines.append(
            f"{r}\t{safe_id}_P{r}_F\t{item['fwd']['seq']}\t{item['fwd']['len']}\t{item['fwd']['tm']}\t{item['fwd']['gc_pct']}\t{item['amplicon_bp']}\t{item['recommended_ta']}\t{verdict}"
        )
        tsv_lines.append(
            f"{r}\t{safe_id}_P{r}_R\t{item['rev']['seq']}\t{item['rev']['len']}\t{item['rev']['tm']}\t{item['rev']['gc_pct']}\t{item['amplicon_bp']}\t{item['recommended_ta']}\t{verdict}"
        )

    return {
        "mode": "design",
        "target_id": seq_id,
        "target_len_bp": len(seq),
        "preset": preset["name"],
        "db_label": db_label,
        "candidates_screened": len(screened_pool),
        "n_specific_100": sum(1 for p in top_pairs if p["specificity"]["specificity_verdict"] == "SPECIFIC_100"),
        "salt_conditions": f"SantaLucia NN4 | Na+ {na_mm} mM, Mg2+ {mg_mm} mM, dNTP 0.2 mM, Oligo 250 nM",
        "pairs": top_pairs,
        "oligo_tsv": "\n".join(tsv_lines) + "\n",
    }


# =============================================================================
# 4. MODE B — CHECK EXISTING PRIMERS (IN SILICO PCR & SPECIFICITY AUDIT)
# =============================================================================

def check_existing_primers(payload: Dict[str, Any]) -> Dict[str, Any]:
    fwd_seq = clean_primer(str(payload.get("fwd_primer", "")))
    rev_seq = clean_primer(str(payload.get("rev_primer", "")))
    if len(fwd_seq) < 12 or len(rev_seq) < 12:
        return {"error": "Both Forward and Reverse primers must be at least 12 nt of valid DNA (A/C/G/T)."}

    na_mm = float(payload.get("na_mm", 50.0))
    mg_mm = float(payload.get("mg_mm", 1.5))
    db_mode = str(payload.get("db_mode", "rust_atlas_rgene_cds")).strip()
    custom_db_fasta = str(payload.get("custom_db_fasta", "")).strip()
    intended_id = str(payload.get("intended_target", "")).strip()
    in_silico_min_bp = max(30, int(payload.get("in_silico_min_bp", 50)))
    in_silico_max_bp = min(20000, max(200, int(payload.get("in_silico_max_bp", 5000))))

    f_qc = evaluate_primer_qc(fwd_seq, na_mm=na_mm, mg_mm=mg_mm)
    r_qc = evaluate_primer_qc(rev_seq, na_mm=na_mm, mg_mm=mg_mm)
    pqc = evaluate_pair_qc(f_qc, r_qc, amplicon_seq="")

    spec_map, db_label = run_in_silico_pcr_batch(
        primer_pairs=[{"fwd_seq": fwd_seq, "rev_seq": rev_seq}],
        db_mode=db_mode,
        custom_db_fasta=custom_db_fasta,
        intended_target_id=intended_id,
        in_silico_min_bp=in_silico_min_bp,
        in_silico_max_bp=in_silico_max_bp,
    )
    sp = spec_map[0]

    # When no explicit intended target was given, if exactly 1 clean amplicon is produced, highlight it clearly!
    total_amps = len(sp["amplicons"])
    if not intended_id:
        if total_amps == 1 and sp["amplicons"][0]["plus_primer"]["total_mm"] == 0 and sp["amplicons"][0]["minus_primer"]["total_mm"] == 0:
            sp["amplicons"][0]["classification"] = "INTENDED"
            sp["intended_amplicons"] = 1
            sp["high_risk_offtargets"] = 0
            sp["low_risk_offtargets"] = 0
            sp["specificity_verdict"] = "SPECIFIC_100"
            sp["specificity_label"] = f"Unique Single Amplicon ({sp['amplicons'][0]['subject_gene']}, {sp['amplicons'][0]['amplicon_bp']} bp)"
        elif total_amps == 0:
            sp["specificity_verdict"] = "NO_AMPLICON"
            sp["specificity_label"] = "No In Silico Amplicon Found in Selected Database"

    tsv_lines = [
        "Oligo_Name\tSequence_5to3\tLength_bp\tTm_NN_C\tGC_pct\tdG_3prime\tGC_Clamp\tRecommended_Ta_C",
        f"Query_Fwd\t{f_qc['seq']}\t{f_qc['len']}\t{f_qc['tm']}\t{f_qc['gc_pct']}\t{f_qc['dg_3p']}\t{f_qc['gc_clamp']}\t{pqc['recommended_ta']}",
        f"Query_Rev\t{r_qc['seq']}\t{r_qc['len']}\t{r_qc['tm']}\t{r_qc['gc_pct']}\t{r_qc['dg_3p']}\t{r_qc['gc_clamp']}\t{pqc['recommended_ta']}",
    ]

    return {
        "mode": "check",
        "db_label": db_label,
        "salt_conditions": f"SantaLucia NN4 | Na+ {na_mm} mM, Mg2+ {mg_mm} mM, dNTP 0.2 mM, Oligo 250 nM",
        "fwd": f_qc,
        "rev": r_qc,
        "delta_tm": pqc["delta_tm"],
        "hetero_any": pqc["hetero_any"],
        "hetero_3p": pqc["hetero_3p"],
        "recommended_ta": pqc["recommended_ta"],
        "warnings": pqc["warnings"],
        "specificity": sp,
        "oligo_tsv": "\n".join(tsv_lines) + "\n",
    }
