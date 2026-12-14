"""
Rust Atlas Live NCBI BLAST+ Engine (DNA & Protein Search + Pairwise Alignment).

Wraps local NCBI BLAST+ 2.17.0+ executables (`blastn`, `blastp`, `blastx`,
`tblastn`, `tblastx`) with:
  - Automatic DNA vs. Protein sequence detection (prevents accidental blastp-on-DNA!)
  - Sensitive `-task blastn` (word size 11) for cross-species Triticeae DNA homologs
  - 6-frame `blastx` routing for divergent DNA transcripts against cloned R-gene proteins
  - Both curated Rust Atlas DB search AND arbitrary Custom Subject FASTA (`-subject`)
"""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List

from backend.genome_registry import get_registered_genome, list_registered_genomes

ROOT = Path(__file__).resolve().parent.parent
DB_DIR = ROOT / "data" / "blastdb"
CONDA_BIN = Path("/Users/apple/miniconda3/envs/wheat_pangenome/bin")

ALLOWED_PROGRAMS = {
    "auto": {"query": "auto", "db": "auto", "label": "Auto-Detect (DNA -> blastx | Protein -> blastp)"},
    "blastn": {"query": "nucl", "db": "nucl", "label": "blastn — DNA query vs DNA database (sensitive -task blastn)"},
    "blastx": {"query": "nucl", "db": "prot", "label": "blastx — 6-frame Translated DNA query vs Protein DB"},
    "blastp": {"query": "prot", "db": "prot", "label": "blastp — Protein query vs Protein database"},
    "tblastn": {"query": "prot", "db": "nucl", "label": "tblastn — Protein query vs Translated DNA DB"},
    "tblastx": {"query": "nucl", "db": "nucl", "label": "tblastx — 6-frame DNA vs 6-frame DNA"},
}


def _resolve_bin(prog: str) -> str:
    cand = CONDA_BIN / prog
    if cand.exists():
        return str(cand)
    found = shutil.which(prog)
    if found:
        return found
    raise FileNotFoundError(f"NCBI BLAST+ binary '{prog}' not found.")


def _normalize_fasta(raw: str, default_id: str = "Query_1") -> str:
    txt = raw.strip()
    if not txt:
        return ""
    if not txt.startswith(">"):
        seq_clean = "".join(ch for ch in txt if ch.isalpha() or ch in "*-")
        return f">{default_id}\n{seq_clean}\n"
    return txt + "\n"


def detect_sequence_type(fasta_text: str) -> str:
    """Detect whether a FASTA string is nucleotide ('nucl') or protein ('prot')."""
    letters: List[str] = []
    for raw in fasta_text.splitlines():
        line = raw.strip()
        if not line or line.startswith(">"):
            continue
        for ch in line.upper():
            if ch.isalpha():
                letters.append(ch)
        if len(letters) >= 1000:
            break
    if not letters:
        return "nucl"
    nucl_chars = set("ACGTUN")
    # Strict DNA/RNA check: >=90% ACGTUN and no unambiguous protein-only letters (E,F,I,L,P,Q,Z)
    nucl_frac = sum(c in nucl_chars for c in letters) / len(letters)
    prot_only = sum(c in set("EFILPQZ") for c in letters)
    return "nucl" if (nucl_frac >= 0.90 and prot_only == 0) else "prot"


def _read_first_seq_slice(fa_path: Path, prefix: str, start: int, length: int) -> str:
    if not fa_path.exists():
        return ""
    matched = False
    chunks: List[str] = []
    for raw in fa_path.read_text(encoding="utf-8").splitlines():
        if raw.startswith(">"):
            if matched:
                break
            if raw[1:].startswith(prefix):
                matched = True
        elif matched:
            chunks.append(raw.strip())
    seq = "".join(chunks)
    return seq[start : start + length]


def get_blast_info() -> Dict[str, Any]:
    manifest_path = DB_DIR / "blast_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.exists() else {"records": []}

    dna_raw = _read_first_seq_slice(DB_DIR / "rust_atlas_nucl.fa", "Lr1|", 600, 480)
    if len(dna_raw) > 200:
        dna_mut = dna_raw[:80] + ("A" if dna_raw[80] != "A" else "G") + dna_raw[81:210] + ("T" if dna_raw[210] != "T" else "C") + dna_raw[211:]
    else:
        dna_mut = dna_raw

    prot_raw = _read_first_seq_slice(DB_DIR / "rust_atlas_prot.fa", "Sr35|", 180, 260)
    if len(prot_raw) > 120:
        prot_mut = prot_raw[:45] + ("D" if prot_raw[45] != "D" else "E") + prot_raw[46:130] + ("K" if prot_raw[130] != "K" else "R") + prot_raw[131:]
    else:
        prot_mut = prot_raw

    avr_raw = _read_first_seq_slice(DB_DIR / "rust_atlas_prot.fa", "AvrSr50|", 0, 140)

    return {
        "blast_available": True,
        "programs": ALLOWED_PROGRAMS,
        "nucl_sequences": manifest.get("nucl_sequences", 0),
        "prot_sequences": manifest.get("prot_sequences", 0),
        "records": manifest.get("records", []),
        "registered_genomes": list_registered_genomes(),
        "sample_queries": {
            "dna_lr1": f">Sample_Lr1_CDS_Query (2 SNPs vs Lr1; works for blastn & blastx)\n{dna_mut}",
            "prot_sr35": f">Sample_Sr35_EMS_Mutant_Query (2 AA subs vs Sr35 NB-ARC)\n{prot_mut}",
            "prot_avrsr50": f">Sample_Pgt_AvrSr50_Query\n{avr_raw}",
        },
    }


def run_blast_search(payload: Dict[str, Any]) -> Dict[str, Any]:
    requested_program = str(payload.get("program", "auto")).strip().lower()
    if requested_program not in ALLOWED_PROGRAMS:
        raise ValueError(f"Unsupported BLAST program '{requested_program}'. Choose from: {', '.join(ALLOWED_PROGRAMS)}")

    query_fasta = _normalize_fasta(str(payload.get("query", "")), default_id="User_Query")
    if not query_fasta:
        raise ValueError("Query sequence is empty. Please paste a DNA or protein sequence.")

    target_mode_raw = str(payload.get("target_mode", "all")).strip()
    target_mode = target_mode_raw.lower()
    custom_subject = _normalize_fasta(str(payload.get("subject", "")), default_id="Custom_Subject")

    # Resolve registered custom reference genome DB if target_mode starts with "genome:"
    reg_genome = None
    if target_mode_raw.startswith("genome:"):
        reg_id = target_mode_raw[len("genome:"):]
        reg_genome = get_registered_genome(reg_id)
        if not reg_genome:
            raise ValueError(f"Registered reference genome '{reg_id}' not found.")

    detected_qtype = detect_sequence_type(query_fasta)
    detected_stype = detect_sequence_type(custom_subject) if (target_mode == "custom" and custom_subject) else None
    auto_note = ""

    # Smart program resolution & mismatch protection
    program = requested_program
    if program == "auto":
        if reg_genome is not None:
            g_dbtype = reg_genome["dbtype"]
            if detected_qtype == "nucl" and g_dbtype == "nucl":
                program = "blastn"
            elif detected_qtype == "nucl" and g_dbtype == "prot":
                program = "blastx"
            elif detected_qtype == "prot" and g_dbtype == "nucl":
                program = "tblastn"
            else:
                program = "blastp"
            auto_note = f"Auto-detected {'DNA' if detected_qtype == 'nucl' else 'Protein'} query vs {reg_genome['display_name']} ({g_dbtype}) -> running {program}."
        elif target_mode == "custom" and detected_stype:
            if detected_qtype == "nucl" and detected_stype == "nucl":
                program = "blastn"
            elif detected_qtype == "nucl" and detected_stype == "prot":
                program = "blastx"
            elif detected_qtype == "prot" and detected_stype == "nucl":
                program = "tblastn"
            else:
                program = "blastp"
            auto_note = f"Auto-detected {'DNA' if detected_qtype == 'nucl' else 'Protein'} query -> running {program}."
        else:
            # For Rust Atlas DB: DNA transcripts -> blastx (high sensitivity across distant NLRs/WTKs)
            program = "blastx" if detected_qtype == "nucl" else "blastp"
            auto_note = f"Auto-detected {'DNA' if detected_qtype == 'nucl' else 'Protein'} query -> running {program}."
    else:
        expected_q = ALLOWED_PROGRAMS[program]["query"]
        if expected_q == "prot" and detected_qtype == "nucl":
            new_prog = "blastx" if program == "blastp" else "blastn"
            auto_note = f"DNA sequence detected while '{program}' (protein-only) was selected — automatically switched to '{new_prog}'!"
            program = new_prog
        elif expected_q == "nucl" and detected_qtype == "prot":
            new_prog = "blastp" if program in ("blastx", "blastn") else "tblastn"
            auto_note = f"Protein sequence detected while '{program}' (DNA-only) was selected — automatically switched to '{new_prog}'!"
            program = new_prog
        if reg_genome is not None and ALLOWED_PROGRAMS[program]["db"] != reg_genome["dbtype"]:
            # Align program DB type to the selected reference genome DB type
            g_dbtype = reg_genome["dbtype"]
            if detected_qtype == "nucl" and g_dbtype == "nucl":
                program = "blastn"
            elif detected_qtype == "nucl" and g_dbtype == "prot":
                program = "blastx"
            elif detected_qtype == "prot" and g_dbtype == "nucl":
                program = "tblastn"
            else:
                program = "blastp"
            auto_note = f"Switched to '{program}' to match {reg_genome['display_name']} ({g_dbtype} DB)."

    evalue = float(payload.get("evalue", 1e-3))
    max_hits = max(1, min(100, int(payload.get("max_hits", 20))))
    min_pident = float(payload.get("min_pident", 0.0))

    prog_bin = _resolve_bin(program)
    db_type = ALLOWED_PROGRAMS[program]["db"]
    query_unit = "bp" if ALLOWED_PROGRAMS[program]["query"] == "nucl" else "aa"

    with tempfile.TemporaryDirectory(prefix="rustatlas_blast_") as tmpdir:
        tmp = Path(tmpdir)
        q_path = tmp / "query.fa"
        q_path.write_text(query_fasta, encoding="utf-8")

        cmd = [
            prog_bin,
            "-query", str(q_path),
            "-evalue", str(evalue),
            "-outfmt", "15",
        ]
        # Critical for plant pathology: use sensitive `-task blastn` (word size 11) instead of
        # NCBI's default `megablast` (28-bp exact seed), so divergent wheat/wild-relative DNA hits!
        if program == "blastn":
            cmd.extend(["-task", "blastn"])

        if reg_genome is not None:
            cmd.extend(["-db", str(reg_genome["db_prefix"]), "-max_target_seqs", str(max_hits)])
        elif target_mode == "custom":
            if not custom_subject:
                raise ValueError("Custom subject mode selected, but subject FASTA is empty.")
            s_path = tmp / "subject.fa"
            s_path.write_text(custom_subject, encoding="utf-8")
            cmd.extend(["-subject", str(s_path)])
        else:
            # WheatOmics-style cleanly separated CDS vs Protein vs Avr databases
            db_lookup = {
                ("rgene", "nucl"): "rust_atlas_rgene_cds",
                ("rgene", "prot"): "rust_atlas_rgene_prot",
                ("avr", "nucl"): "rust_atlas_avr_cds",
                ("avr", "prot"): "rust_atlas_avr_prot",
                ("all", "nucl"): "rust_atlas_all_cds",
                ("all", "prot"): "rust_atlas_all_prot",
                ("rust_atlas", "nucl"): "rust_atlas_all_cds",
                ("rust_atlas", "prot"): "rust_atlas_all_prot",
            }
            db_name = db_lookup.get((target_mode, db_type), "rust_atlas_all_cds" if db_type == "nucl" else "rust_atlas_all_prot")
            db_prefix = DB_DIR / db_name
            cmd.extend(["-db", str(db_prefix), "-max_target_seqs", str(max_hits)])

        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        if proc.returncode != 0:
            err_msg = (proc.stderr or proc.stdout or "BLAST execution failed").strip()
            raise RuntimeError(err_msg)

        blast_json = json.loads(proc.stdout)

    reports = blast_json.get("BlastOutput2", [])
    parsed_queries: List[Dict[str, Any]] = []
    tsv_lines = [
        "\t".join(["query_id", "subject_id", "gene_symbol", "pident", "align_len", "qcov_pct", "mismatches", "gaps", "qstart", "qend", "sstart", "send", "evalue", "bit_score"])
    ]

    for entry in reports:
        rep = entry.get("report", {})
        res = rep.get("results", {}).get("search", {}) or rep.get("results", {}).get("bl2seq", [{}])[0]
        q_id = res.get("query_title") or res.get("query_id") or "Query"
        q_len = int(res.get("query_len", 0))
        hits_out: List[Dict[str, Any]] = []

        for hit in res.get("hits", []):
            desc = hit.get("description", [{}])[0]
            raw_id = desc.get("id", "")
            title = desc.get("title", raw_id)
            s_len = int(hit.get("len", 0))

            token = title.split()[0] if title else raw_id
            parts = token.split("|")
            gene_symbol = parts[0] if len(parts) >= 4 else None
            category = parts[1].replace("_", " ") if len(parts) >= 4 else "Custom Target"
            s_class = parts[2].replace("_", " ") if len(parts) >= 4 else ""
            chrom = parts[3] if len(parts) >= 4 else ""
            acc = parts[4] if len(parts) >= 5 else ""

            hsps_out = []
            for hsp in hit.get("hsps", []):
                alen = int(hsp.get("align_len", 1))
                ident = int(hsp.get("identity", 0))
                pos = int(hsp.get("positive", ident))
                gaps = int(hsp.get("gaps", 0))
                pident = round(100.0 * ident / max(alen, 1), 2)
                ppos = round(100.0 * pos / max(alen, 1), 2)
                if pident < min_pident:
                    continue

                qfrom = int(hsp.get("query_from", 0))
                qto = int(hsp.get("query_to", 0))
                hfrom = int(hsp.get("hit_from", 0))
                hto = int(hsp.get("hit_to", 0))
                qcov = round(100.0 * (abs(qto - qfrom) + 1) / max(q_len, 1), 1)
                mismatches = max(0, alen - ident - gaps)
                bit_score = round(float(hsp.get("bit_score", 0.0)), 1)
                ev = float(hsp.get("evalue", 1.0))

                hsps_out.append(
                    {
                        "hsp_num": int(hsp.get("num", 1)),
                        "bit_score": bit_score,
                        "score": int(hsp.get("score", 0)),
                        "evalue": ev,
                        "evalue_str": f"{ev:.2e}" if ev < 0.001 and ev > 0 else ("0.0" if ev == 0 else f"{ev:.4f}"),
                        "identity": ident,
                        "positive": pos,
                        "align_len": alen,
                        "mismatches": mismatches,
                        "gaps": gaps,
                        "pident": pident,
                        "ppos": ppos,
                        "qcov_pct": qcov,
                        "query_from": qfrom,
                        "query_to": qto,
                        "query_frame": hsp.get("query_frame", 0),
                        "hit_from": hfrom,
                        "hit_to": hto,
                        "hit_frame": hsp.get("hit_frame", 0),
                        "qseq": hsp.get("qseq", ""),
                        "midline": hsp.get("midline", ""),
                        "hseq": hsp.get("hseq", ""),
                    }
                )

                tsv_lines.append(
                    "\t".join(
                        [
                            str(q_id),
                            str(token),
                            str(gene_symbol or "-"),
                            str(pident),
                            str(alen),
                            str(qcov),
                            str(mismatches),
                            str(gaps),
                            str(qfrom),
                            str(qto),
                            str(hfrom),
                            str(hto),
                            f"{ev:.2e}",
                            str(bit_score),
                        ]
                    )
                )

            if hsps_out:
                best = hsps_out[0]
                hits_out.append(
                    {
                        "hit_num": int(hit.get("num", len(hits_out) + 1)),
                        "subject_id": token,
                        "title": title,
                        "subject_len": s_len,
                        "gene_symbol": gene_symbol,
                        "category": category,
                        "structural_class": s_class,
                        "chromosome": chrom,
                        "accession": acc,
                        "best_bit_score": best["bit_score"],
                        "best_evalue_str": best["evalue_str"],
                        "best_pident": best["pident"],
                        "best_qcov_pct": best["qcov_pct"],
                        "best_align_len": best["align_len"],
                        "best_mismatches": best["mismatches"],
                        "best_gaps": best["gaps"],
                        "hsps": hsps_out,
                    }
                )

        parsed_queries.append(
            {
                "query_id": q_id,
                "query_len": q_len,
                "query_unit": query_unit,
                "n_hits": len(hits_out),
                "hits": hits_out,
            }
        )

    return {
        "program": program,
        "requested_program": requested_program,
        "detected_query_type": detected_qtype,
        "query_unit": query_unit,
        "auto_note": auto_note,
        "target_mode": target_mode,
        "database_type": db_type,
        "queries": parsed_queries,
        "tsv": "\n".join(tsv_lines) + "\n",
    }
