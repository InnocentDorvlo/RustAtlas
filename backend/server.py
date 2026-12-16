#!/usr/bin/env python3
"""
Rust Atlas REST API & Interactive Portal Server.

Zero external web-framework dependencies (stdlib ThreadingHTTPServer + sqlite3)
with native live integration into PhytoPathKit (Modules 1, 2, and 6).
"""

from __future__ import annotations

import csv
import io
import json
import mimetypes
import os
import sqlite3
import sys
import tempfile
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List
from urllib.parse import parse_qs, unquote, urlparse

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FRONTEND_DIR = ROOT / "frontend"
DB_PATH = ROOT / "data" / "rust_atlas.sqlite"

# Wire bundled PhytoPathKit (with optional local sibling fallback)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
PHYTOPATH_ROOT = Path("/Users/apple/.gemini/antigravity/scratch/PhytoPathKit")
if PHYTOPATH_ROOT.exists() and str(PHYTOPATH_ROOT) not in sys.path:
    sys.path.append(str(PHYTOPATH_ROOT))

from backend.build_db import build_database
from backend.blast_engine import get_blast_info, run_blast_search
from backend.ncbi_remote_blast import poll_ncbi_remote_blast, submit_ncbi_remote_blast
from backend.family_verifier import (
    factcheck_protein_family,
    fetch_external_protein_fasta,
    fetch_ncbi_sequence,
    get_verified_gene_sequences,
    poll_interproscan_job,
    search_external_proteins,
    search_ncbi_live,
    submit_interproscan_job,
)
from backend.primer_blast import PRIMER_PRESETS, check_existing_primers, design_primer_blast
from backend.sifi_lic_designer import LIC_VECTORS, design_vigs_sifi_lic
from backend.genome_registry import (
    UPLOAD_FASTA_DIR,
    delete_registered_genome,
    get_job_status,
    list_registered_genomes,
    start_background_indexing,
    start_uploaded_reference_indexing,
)
from backend.ml_prioritizer import load_models, score_candidates
from backend.ai_omics_suite import (
    answer_copilot_query,
    build_interaction_network,
    build_jsonld_dataset,
    build_ontology_catalog,
)
from backend.ai_agent import get_agent_capabilities, run_research_agent
from phytopath.rgene_hunt import scan_immune_receptors
from phytopath.effectorscope import profile_effectors
from phytopath.durablestack.marker_designer import design_diagnostic_markers


def _get_conn() -> sqlite3.Connection:
    if not DB_PATH.exists():
        build_database(DB_PATH)
    conn = sqlite3.connect(str(DB_PATH))
    conn.row_factory = sqlite3.Row
    return conn


def _rows_to_dicts(rows: List[sqlite3.Row]) -> List[Dict[str, Any]]:
    return [dict(r) for r in rows]


def api_overview() -> Dict[str, Any]:
    with _get_conn() as conn:
        n_genes = conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
        n_uncloned = conn.execute("SELECT COUNT(*) FROM uncloned_genes").fetchone()[0]
        n_subgenomes = conn.execute("SELECT COUNT(*) FROM assemblies").fetchone()[0]
        n_assemblies = conn.execute("SELECT COUNT(DISTINCT assembly_name) FROM assemblies").fetchone()[0]
        n_ems = conn.execute("SELECT COUNT(*) FROM ems_mutants").fetchone()[0]
        n_avr = conn.execute("SELECT COUNT(*) FROM avr_interactions").fetchone()[0]
        n_ogs = conn.execute("SELECT COUNT(DISTINCT orthogroup_id) FROM orthogroup_cnv").fetchone()[0]

        by_disease = _rows_to_dicts(
            conn.execute("SELECT disease, COUNT(*) AS count FROM genes GROUP BY disease ORDER BY count DESC").fetchall()
        )
        by_class = _rows_to_dicts(
            conn.execute("SELECT structural_class, COUNT(*) AS count FROM genes GROUP BY structural_class ORDER BY count DESC").fetchall()
        )
        by_tier = _rows_to_dicts(
            conn.execute("SELECT pangenome_tier, COUNT(*) AS count FROM genes GROUP BY pangenome_tier ORDER BY count DESC").fetchall()
        )
        by_chrom = _rows_to_dicts(
            conn.execute(
                "SELECT chrom_group, chromosome_arm, COUNT(*) AS count, GROUP_CONCAT(gene_symbol, ', ') AS genes "
                "FROM genes GROUP BY chrom_group, chromosome_arm ORDER BY chrom_group, chromosome_arm"
            ).fetchall()
        )
        by_chrom_uncloned = _rows_to_dicts(
            conn.execute(
                "SELECT chrom_group, chromosome_arm, COUNT(*) AS count, GROUP_CONCAT(gene_symbol, ', ') AS genes "
                "FROM uncloned_genes GROUP BY chrom_group, chromosome_arm ORDER BY chrom_group, chromosome_arm"
            ).fetchall()
        )
        return {
            "kpis": {
                "cloned_genes": n_genes,
                "uncloned_genes": n_uncloned,
                "assemblies": n_assemblies,
                "haploid_subgenomes": n_subgenomes,
                "orthogroup_clusters": n_ogs,
                "curated_ems_alleles": n_ems,
                "avr_structural_records": n_avr,
            },
            "by_disease": by_disease,
            "by_class": by_class,
            "by_tier": by_tier,
            "by_chrom": by_chrom,
            "by_chrom_uncloned": by_chrom_uncloned,
        }


def api_uncloned(params: Dict[str, List[str]]) -> List[Dict[str, Any]]:
    clauses: List[str] = []
    args: List[Any] = []

    q = params.get("q", [""])[0].strip()
    if q:
        like = f"%{q}%"
        clauses.append(
            "(gene_symbol LIKE ? OR linked_loci LIKE ? OR origin_taxon LIKE ? OR chromosome_arm LIKE ? "
            "OR diagnostic_markers LIKE ? OR cloning_bottleneck LIKE ? OR recommended_cloning_strategy LIKE ? OR breeding_notes LIKE ?)"
        )
        args.extend([like] * 8)

    for param_name, col in [
        ("disease", "disease"),
        ("rtype", "resistance_type"),
        ("chrom", "chrom_group"),
        ("arm", "chromosome_arm"),
        ("strategy", "recommended_cloning_strategy"),
    ]:
        val = params.get(param_name, [""])[0].strip()
        if val and val.lower() != "all":
            clauses.append(f"{col} LIKE ?")
            args.append(f"%{val}%")

    sql = "SELECT * FROM uncloned_genes"
    if clauses:
        sql += " WHERE " + " AND ".join(clauses)
    sql += " ORDER BY disease ASC, gene_symbol ASC"

    with _get_conn() as conn:
        return _rows_to_dicts(conn.execute(sql, args).fetchall())


def api_genes(params: Dict[str, List[str]]) -> List[Dict[str, Any]]:
    clauses: List[str] = []
    args: List[Any] = []

    q = params.get("q", [""])[0].strip()
    if q:
        like = f"%{q}%"
        clauses.append(
            "(gene_symbol LIKE ? OR functional_description LIKE ? OR origin_taxon LIKE ? "
            "OR cloning_method LIKE ? OR chromosome_arm LIKE ? OR cognate_avr LIKE ?)"
        )
        args.extend([like] * 6)

    for param_name, col in [
        ("disease", "disease"),
        ("class", "structural_class"),
        ("chrom", "chrom_group"),
        ("arm", "chromosome_arm"),
        ("tier", "pangenome_tier"),
        ("rtype", "resistance_type"),
    ]:
        val = params.get(param_name, [""])[0].strip()
        if val and val.lower() != "all":
            clauses.append(f"{col} LIKE ?")
            args.append(f"%{val}%")

    sql = "SELECT * FROM genes"
    if clauses:
        sql += " WHERE " + " AND ".join(clauses)
    sql += " ORDER BY field_efficacy_pct DESC, gene_symbol ASC"

    with _get_conn() as conn:
        return _rows_to_dicts(conn.execute(sql, args).fetchall())


def api_gene_detail(symbol: str) -> Dict[str, Any] | None:
    with _get_conn() as conn:
        row = conn.execute("SELECT * FROM genes WHERE gene_symbol = ?", (symbol,)).fetchone()
        if row is None:
            return None
        gene = dict(row)
        ems = _rows_to_dicts(
            conn.execute("SELECT * FROM ems_mutants WHERE gene_symbol = ? ORDER BY id", (symbol,)).fetchall()
        )
        avr = _rows_to_dicts(
            conn.execute("SELECT * FROM avr_interactions WHERE r_gene = ?", (symbol,)).fetchall()
        )
        cnv = _rows_to_dicts(
            conn.execute(
                """
                SELECT c.subgenome_id, c.copy_number, a.assembly_name, a.ploidy_level,
                       a.haploid_subgenome, a.germplasm_group
                FROM orthogroup_cnv c
                LEFT JOIN assemblies a ON c.subgenome_id = a.subgenome_id
                WHERE c.orthogroup_id = ?
                ORDER BY a.ploidy_n ASC, a.assembly_name ASC, a.haploid_subgenome ASC
                """,
                (gene["orthogroup_id"],),
            ).fetchall()
        )
        return {
            "gene": gene,
            "ems_mutants": ems,
            "avr_interactions": avr,
            "subgenome_cnv": cnv,
        }


def api_pangenome() -> Dict[str, Any]:
    with _get_conn() as conn:
        assemblies = _rows_to_dicts(
            conn.execute("SELECT * FROM assemblies ORDER BY ploidy_n ASC, germplasm_group, assembly_name, haploid_subgenome").fetchall()
        )
        rows = _rows_to_dicts(conn.execute("SELECT * FROM orthogroup_cnv").fetchall())

    sub_order = [a["subgenome_id"] for a in assemblies]
    og_map: Dict[str, Dict[str, Any]] = {}
    for r in rows:
        og = r["orthogroup_id"]
        if og not in og_map:
            og_map[og] = {
                "orthogroup_id": og,
                "locus_cluster": r["locus_cluster"],
                "structural_class": r["structural_class"],
                "regime": r["regime"],
                "counts": {},
            }
        og_map[og]["counts"][r["subgenome_id"]] = int(r["copy_number"])

    matrix = []
    for og, info in sorted(og_map.items()):
        vec = [info["counts"].get(s, 0) for s in sub_order]
        pres = sum(1 for v in vec if v > 0)
        freq = pres / max(len(vec), 1)
        tier = "Core" if freq >= 0.95 else ("Soft-core" if freq >= 0.80 else ("Shell" if freq >= 0.20 else "Cloud"))
        matrix.append(
            {
                "orthogroup_id": og,
                "locus_cluster": info["locus_cluster"],
                "structural_class": info["structural_class"],
                "tier": tier,
                "presence_pct": round(100.0 * freq, 1),
                "max_cnv": max(vec) if vec else 0,
                "values": vec,
            }
        )
    return {"subgenomes": assemblies, "orthogroups": matrix}


def api_ems(params: Dict[str, List[str]]) -> List[Dict[str, Any]]:
    q = params.get("q", [""])[0].strip()
    with _get_conn() as conn:
        if q:
            like = f"%{q}%"
            rows = conn.execute(
                "SELECT * FROM ems_mutants WHERE gene_symbol LIKE ? OR domain LIKE ? OR discovery_pipeline LIKE ? OR aa_change LIKE ? ORDER BY gene_symbol",
                (like, like, like, like),
            ).fetchall()
        else:
            rows = conn.execute("SELECT * FROM ems_mutants ORDER BY gene_symbol, id").fetchall()
        return _rows_to_dicts(rows)


def api_avr() -> List[Dict[str, Any]]:
    with _get_conn() as conn:
        return _rows_to_dicts(conn.execute("SELECT * FROM avr_interactions ORDER BY id").fetchall())


def api_live_scan(payload: Dict[str, Any]) -> Dict[str, Any]:
    fasta_text = str(payload.get("fasta", "")).strip()
    mode = str(payload.get("mode", "receptor")).lower()
    kingdom = str(payload.get("kingdom", "auto")).lower()
    if not fasta_text:
        return {"error": "Please provide one or more protein sequences in FASTA format."}
    if not fasta_text.startswith(">"):
        fasta_text = ">Query_Sequence\n" + fasta_text

    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False, encoding="utf-8") as tmp:
        tmp.write(fasta_text + "\n")
        tmp_path = Path(tmp.name)

    try:
        if mode == "effector":
            df = profile_effectors(tmp_path, kingdom=kingdom)
        else:
            df = scan_immune_receptors(tmp_path, include_non_receptors=True)
        return {"mode": mode, "n_sequences": len(df), "results": df.to_dict(orient="records")}
    finally:
        if tmp_path.exists():
            tmp_path.unlink()


def api_design_kasp(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Design FAM/HEX KASP diagnostic primers from a Rust Atlas gene's spliced CDS or user DNA."""
    gene_symbol = str(payload.get("gene_symbol", "")).strip()
    seq = str(payload.get("sequence", "")).strip().upper()
    snp_pos = int(payload.get("snp_pos", 120))
    alt_allele = str(payload.get("alt_allele", "")).strip().upper()

    if not seq and gene_symbol:
        cds_fa = ROOT / "data" / "blastdb" / "rust_atlas_all_cds.fa"
        if cds_fa.exists():
            matched = False
            chunks: List[str] = []
            for raw in cds_fa.read_text(encoding="utf-8").splitlines():
                if raw.startswith(">"):
                    if matched:
                        break
                    if raw[1:].split("|")[0].lower() == gene_symbol.lower():
                        matched = True
                elif matched:
                    chunks.append(raw.strip())
            seq = "".join(chunks).upper()

    if len(seq) < 180:
        return {"error": f"Need at least 180 bp of CDS DNA to design KASP primers (got {len(seq)} bp for '{gene_symbol or 'custom'}')."}

    snp_pos = max(35, min(len(seq) - 110, snp_pos))
    ref_allele = seq[snp_pos]
    if not alt_allele or alt_allele == ref_allele:
        alt_allele = "A" if ref_allele == "G" else ("T" if ref_allele == "C" else "G")

    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False, encoding="utf-8") as tmp:
        w = csv.DictWriter(tmp, fieldnames=["marker_name", "marker_type", "sequence", "snp_pos_0based", "ref_allele", "alt_allele", "homeolog_seq"])
        w.writeheader()
        w.writerow(
            {
                "marker_name": f"KASP_{(gene_symbol or 'Custom').replace('/', '_')}_{snp_pos + 1}",
                "marker_type": "KASP",
                "sequence": seq,
                "snp_pos_0based": snp_pos,
                "ref_allele": ref_allele,
                "alt_allele": alt_allele,
                "homeolog_seq": "",
            }
        )
        tmp_path = Path(tmp.name)

    try:
        df = design_diagnostic_markers(tmp_path)
        rec = df.to_dict(orient="records")[0]
        rec["gene_symbol"] = gene_symbol or "Custom"
        rec["cds_len_bp"] = len(seq)
        rec["snp_position_1based"] = snp_pos + 1
        rec["ref_allele"] = ref_allele
        rec["alt_allele"] = alt_allele
        return rec
    finally:
        if tmp_path.exists():
            tmp_path.unlink()


def api_simulate_stack(payload: Dict[str, Any]) -> Dict[str, Any]:
    """
    Evaluate a user-selected Rust Atlas resistance gene stack and simulate its
    multi-season field durability under dikaryotic or haploid pathogen evolution.
    """
    selected = payload.get("genes", [])
    seasons = int(payload.get("seasons", 20))
    ploidy = str(payload.get("ploidy", "dikaryon")).lower()
    if not selected:
        return {"error": "Select at least one resistance gene to evaluate a stack."}

    with _get_conn() as conn:
        placeholders = ",".join("?" for _ in selected)
        rows = _rows_to_dicts(
            conn.execute(f"SELECT * FROM genes WHERE gene_symbol IN ({placeholders})", selected).fetchall()
        )
    if not rows:
        return {"error": "None of the selected gene symbols were found in Rust Atlas."}

    # Analyze mechanistic diversity, disease coverage, APR backbone, heat resilience & linkage drag
    diseases_covered = set()
    mech_classes = set()
    major_r_classes = set()
    apr_genes = []
    high_drag_genes = []
    heat_sensitive = []
    eff_scores = []

    for g in rows:
        d = g["disease"]
        if "Leaf" in d:
            diseases_covered.add("Leaf rust (Pt)")
        if "Stripe" in d:
            diseases_covered.add("Stripe rust (Pst)")
        if "Stem" in d:
            diseases_covered.add("Stem rust (Pgt)")
        mech_classes.add(g["structural_class"])
        eff_scores.append(g["field_efficacy_pct"] / 100.0)
        if "APR" in g["resistance_type"] or "APR" in g["structural_class"]:
            apr_genes.append(g["gene_symbol"])
        else:
            major_r_classes.add(g["structural_class"])
        if "High" in str(g["linkage_drag_risk"]):
            high_drag_genes.append(g["gene_symbol"])
        if "Heat-Sensitive" in str(g["thermostability"]):
            heat_sensitive.append(g["gene_symbol"])

    n_major_classes = len(major_r_classes)
    has_apr = len(apr_genes) > 0
    mean_eff = float(np.mean(eff_scores))

    # Simulate selected stack vs. single-R baseline over `seasons`
    rng = np.random.default_rng(42)
    n_reps = 30
    loh_rate = 5e-3 if ploidy == "dikaryon" else 0.0
    mut_rate = 1e-4

    def _run_sim(n_R_eff: int, apr_on: bool, avg_eff: float) -> List[Dict[str, float]]:
        apr_sup = 0.68 if apr_on else 0.0
        sev_mat = np.zeros((n_reps, seasons))
        for rep in range(n_reps):
            if n_R_eff == 0:
                vir = 1.0
            else:
                p0 = max(0.004, (1.0 - avg_eff) * 0.25 + 0.008)
                vir = float(np.clip(rng.normal(p0 ** n_R_eff, max(1e-6, (p0 ** n_R_eff) * 0.2)), 1e-7, 0.35))
            for s in range(seasons):
                if n_R_eff > 0:
                    influx = (mut_rate + 0.15 * loh_rate) ** n_R_eff
                    apr_fac = (1.0 - apr_sup) if apr_on else 1.0
                    w_vir = max(0.25, (1.0 - 0.07 * n_R_eff) * (0.45 + 0.55 * apr_fac))
                    w_avir = 0.16 if apr_on else 0.08
                    p = min(1.0, vir + influx * rng.lognormal(0.0, 0.35))
                    w_bar = p * w_vir + (1.0 - p) * w_avir
                    step = 0.55 if apr_on else 1.0
                    vir = float(np.clip(p + step * ((p * w_vir / max(w_bar, 1e-9)) - p), 0.0, 1.0))
                max_sev = 100.0 * (1.0 - apr_sup) if apr_on else 92.0
                base = max_sev if n_R_eff == 0 else (max_sev * vir + 2.0 * (1.0 - vir))
                sev_mat[rep, s] = float(np.clip(base + rng.normal(0.0, 1.5), 0.0, 100.0))
        return [
            {
                "season": s + 1,
                "mean_severity": round(float(sev_mat[:, s].mean()), 2),
                "sd_severity": round(float(sev_mat[:, s].std()), 2),
            }
            for s in range(seasons)
        ]

    # Effective independent R mechanisms (distinct major-R classes + bonus for multiple loci)
    n_r_eff = max(n_major_classes, 1 if len(rows) > len(apr_genes) else 0)
    if len(rows) - len(apr_genes) >= 2 and n_major_classes >= 2:
        n_r_eff = min(3, n_major_classes)

    stack_traj = _run_sim(n_r_eff, has_apr, mean_eff)
    baseline_traj = _run_sim(1, False, mean_eff)

    # Compute Durability Grade (A+ to D)
    score = 0
    score += 30 if has_apr else 0
    score += min(35, n_major_classes * 18)
    score += min(20, len(diseases_covered) * 7)
    score += int(15 * mean_eff)
    score -= 10 * len(heat_sensitive)
    score -= 5 * max(0, len(high_drag_genes) - 1)
    score = max(0, min(100, score))

    grade = "A+" if score >= 88 else ("A" if score >= 76 else ("B" if score >= 60 else ("C" if score >= 42 else "D")))

    recommendations = []
    if not has_apr:
        recommendations.append("Add a broad-spectrum APR backbone (e.g., Lr34 or Lr67) to buffer selection pressure and protect major R-genes.")
    if n_major_classes < 2:
        recommendations.append("Combine at least 2 distinct structural R-gene classes (e.g., Class I CC-NLR + Class III WTK such as Yr15/Sr62).")
    if high_drag_genes:
        recommendations.append(f"High alien linkage-drag risk in {', '.join(high_drag_genes)}: apply PhytoPathKit Introgression Fitness Index (IFI) backcross shrinkage.")
    if heat_sensitive:
        recommendations.append(f"Heat sensitivity flagged in {', '.join(heat_sensitive)}: pair with thermostable/HTAP loci (Yr36/WKS1, Sr13, Lr34).")
    if not recommendations:
        recommendations.append("Optimal durable ideotype: combines multi-class major R-genes, broad-spectrum APR, and strong thermal stability.")

    return {
        "selected_genes": [g["gene_symbol"] for g in rows],
        "durability_score": score,
        "durability_grade": grade,
        "has_apr_backbone": has_apr,
        "apr_genes": apr_genes,
        "distinct_major_classes": sorted(major_r_classes),
        "diseases_covered": sorted(diseases_covered),
        "high_drag_genes": high_drag_genes,
        "heat_sensitive_genes": heat_sensitive,
        "mean_field_efficacy_pct": round(100.0 * mean_eff, 1),
        "recommendations": recommendations,
        "stack_trajectory": stack_traj,
        "single_r_baseline": baseline_traj,
    }


class RustAtlasHandler(BaseHTTPRequestHandler):
    def log_message(self, format: str, *args: Any) -> None:
        return  # Keep console logs clean

    def _send_json(self, data: Any, status: int = 200) -> None:
        raw = json.dumps(data, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.send_header("Access-Control-Allow-Origin", "*")
        self.end_headers()
        self.wfile.write(raw)

    def _send_bytes(self, content: bytes, content_type: str, filename: str | None = None) -> None:
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(content)))
        if filename:
            self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.end_headers()
        self.wfile.write(content)

    def do_OPTIONS(self) -> None:
        self.send_response(HTTPStatus.NO_CONTENT)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.end_headers()

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path
        params = parse_qs(parsed.query)

        try:
            if path == "/api/overview":
                return self._send_json(api_overview())
            if path == "/api/genes":
                return self._send_json(api_genes(params))
            if path == "/api/uncloned":
                return self._send_json(api_uncloned(params))
            if path.startswith("/api/genes/") and path.endswith("/sequence"):
                sym = unquote(path[len("/api/genes/") : -len("/sequence")])
                seq_rec = get_verified_gene_sequences(sym)
                if "error" in seq_rec:
                    return self._send_json(seq_rec, status=404)
                return self._send_json(seq_rec)
            if path.startswith("/api/genes/"):
                sym = unquote(path[len("/api/genes/"):])
                detail = api_gene_detail(sym)
                if detail is None:
                    return self._send_json({"error": f"Gene '{sym}' not found"}, status=404)
                return self._send_json(detail)
            if path == "/api/assemblies":
                with _get_conn() as conn:
                    return self._send_json(_rows_to_dicts(conn.execute("SELECT * FROM assemblies").fetchall()))
            if path == "/api/pangenome":
                return self._send_json(api_pangenome())
            if path == "/api/ems":
                return self._send_json(api_ems(params))
            if path == "/api/avr":
                return self._send_json(api_avr())
            if path == "/api/literature":
                lit_path = ROOT / "data" / "literature_catalog.json"
                items = json.loads(lit_path.read_text(encoding="utf-8")) if lit_path.exists() else []
                q = params.get("q", [""])[0].strip().lower()
                cat = params.get("category", [""])[0].strip().lower()
                if cat and cat != "all":
                    items = [x for x in items if str(x.get("category", "")).lower() == cat]
                if q:
                    items = [
                        x for x in items
                        if q in f"{x.get('genes','')} {x.get('title','')} {x.get('authors','')} {x.get('journal','')} {x.get('year','')} {x.get('doi','')}".lower()
                    ]
                return self._send_json(items)
            if path == "/api/blast/info":
                return self._send_json(get_blast_info())
            if path.startswith("/api/blast/ncbi_remote/status/"):
                rid = unquote(path[len("/api/blast/ncbi_remote/status/"):])
                return self._send_json(poll_ncbi_remote_blast(rid))
            if path == "/api/tools/sifi_vectors":
                return self._send_json(LIC_VECTORS)
            if path == "/api/tools/primer_presets":
                return self._send_json(PRIMER_PRESETS)
            if path == "/api/blast/databases":
                return self._send_json(list_registered_genomes())
            if path.startswith("/api/blast/databases/job/"):
                jid = unquote(path[len("/api/blast/databases/job/"):])
                job = get_job_status(jid)
                if job is None:
                    return self._send_json({"error": "Job not found"}, status=404)
                return self._send_json(job)
            if path == "/api/family/verify":
                q = params.get("q", [""])[0].strip()
                refresh = params.get("refresh", ["0"])[0] == "1"
                return self._send_json(factcheck_protein_family(q, force_refresh=refresh))
            if path == "/api/protein/search":
                q = params.get("q", [""])[0].strip()
                source = params.get("source", ["both"])[0].strip()
                organism = params.get("organism", ["all"])[0].strip()
                limit = int(params.get("limit", ["15"])[0])
                return self._send_json(search_external_proteins(q, source=source, organism=organism, limit=limit))
            if path == "/api/protein/fetch":
                acc = params.get("accession", params.get("id", [""]))[0].strip()
                source = params.get("source", ["auto"])[0].strip()
                res = fetch_external_protein_fasta(acc, source=source)
                if "error" in res:
                    return self._send_json(res, status=404)
                return self._send_json(res)
            if path == "/api/ncbi/search":
                q = params.get("q", [""])[0].strip()
                db = params.get("db", ["protein"])[0].strip()
                organism = params.get("organism", ["all"])[0].strip()
                limit = int(params.get("limit", ["15"])[0])
                return self._send_json(search_ncbi_live(q, db=db, organism=organism, limit=limit))
            if path == "/api/ncbi/fetch":
                acc = params.get("accession", params.get("id", [""]))[0].strip()
                db = params.get("db", ["nuccore"])[0].strip()
                cds_only = params.get("cds", ["0"])[0] == "1"
                res = fetch_ncbi_sequence(acc, db=db, cds_only=cds_only)
                if "error" in res:
                    return self._send_json(res, status=404)
                return self._send_json(res)
            if path.startswith("/api/family/interproscan/status/"):
                jid = unquote(path[len("/api/family/interproscan/status/"):])
                return self._send_json(poll_interproscan_job(jid))
            if path == "/api/export/genes.csv":
                rows = api_genes(params)
                buf = io.StringIO()
                if rows:
                    writer = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
                    writer.writeheader()
                    writer.writerows(rows)
                return self._send_bytes(buf.getvalue().encode("utf-8"), "text/csv; charset=utf-8", "rust_atlas_cloned_genes.csv")
            if path == "/api/export/uncloned.csv":
                rows = api_uncloned(params)
                buf = io.StringIO()
                if rows:
                    writer = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
                    writer.writeheader()
                    writer.writerows(rows)
                return self._send_bytes(buf.getvalue().encode("utf-8"), "text/csv; charset=utf-8", "rust_atlas_uncloned_loci.csv")
            if path == "/api/export/cloned_cds.fasta":
                fa = ROOT / "data" / "blastdb" / "rust_atlas_rgene_cds.fa"
                if not fa.exists():
                    return self._send_json({"error": "Verified CDS FASTA not found"}, status=404)
                return self._send_bytes(fa.read_bytes(), "text/plain; charset=utf-8", "RustAtlas_Verified_Cloned_RGenes_CDS.fasta")
            if path == "/api/export/cloned_prot.fasta":
                fa = ROOT / "data" / "blastdb" / "rust_atlas_rgene_prot.fa"
                if not fa.exists():
                    return self._send_json({"error": "Verified Protein FASTA not found"}, status=404)
                return self._send_bytes(fa.read_bytes(), "text/plain; charset=utf-8", "RustAtlas_Verified_Cloned_RGenes_Proteins.fasta")
            if path == "/api/ai/models":
                return self._send_json(load_models())
            if path == "/api/ai/network":
                return self._send_json(build_interaction_network())
            if path == "/api/ai/ontology":
                return self._send_json(build_ontology_catalog())
            if path == "/api/ai/agent/status":
                return self._send_json(get_agent_capabilities())
            if path == "/api/export/rustatlas_bioschemas.jsonld":
                jld = json.dumps(build_jsonld_dataset(), indent=2, ensure_ascii=False).encode("utf-8")
                return self._send_bytes(jld, "application/ld+json; charset=utf-8", "RustAtlas_Bioschemas_GO_PO.jsonld")

            # Serve static frontend assets
            rel = "index.html" if path in ("/", "") else path.lstrip("/")
            target = (FRONTEND_DIR / rel).resolve()
            if not str(target).startswith(str(FRONTEND_DIR.resolve())) or not target.is_file():
                self.send_error(HTTPStatus.NOT_FOUND, "Not found")
                return
            ctype, _ = mimetypes.guess_type(str(target))
            return self._send_bytes(target.read_bytes(), ctype or "application/octet-stream")
        except Exception as exc:
            return self._send_json({"error": str(exc)}, status=500)

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        params = parse_qs(parsed.query)
        length = int(self.headers.get("Content-Length", "0"))

        # Streaming binary FASTA upload endpoint (for si-Fi21 / BLAST / Primer-BLAST reference FASTA files up to 500 MB)
        if parsed.path == "/api/sifi/upload_reference":
            try:
                if length <= 0:
                    return self._send_json({"error": "Empty upload body — please select a FASTA (.fa/.fasta/.fa.gz) file."}, status=400)
                if length > 550 * 1024 * 1024:
                    return self._send_json(
                        {"error": "Browser upload limit is 550 MB. For multi-GB wheat genomes (e.g. 15 GB Chinese Spring), use the Local Path Reference Registry right below."},
                        status=413,
                    )
                raw_name = Path(params.get("filename", ["reference.fa"])[0]).name
                safe_name = "".join(c if c.isalnum() or c in "._-" else "_" for c in raw_name) or "reference.fa"
                UPLOAD_FASTA_DIR.mkdir(parents=True, exist_ok=True)
                dest = UPLOAD_FASTA_DIR / f"{int(np.random.default_rng().integers(10000, 99999))}_{safe_name}"
                remaining = length
                with dest.open("wb") as fh:
                    while remaining > 0:
                        chunk = self.rfile.read(min(1024 * 1024, remaining))
                        if not chunk:
                            break
                        fh.write(chunk)
                        remaining -= len(chunk)
                job = start_uploaded_reference_indexing(
                    saved_fasta_path=dest,
                    display_name=params.get("display_name", [""])[0],
                    tier=params.get("tier", ["cds"])[0],
                    species=params.get("species", ["Triticum aestivum"])[0],
                    ploidy=params.get("ploidy", ["Hexaploid (AABBDD)"])[0],
                )
                return self._send_json(job)
            except Exception as exc:
                return self._send_json({"error": str(exc)}, status=400)

        body = self.rfile.read(length).decode("utf-8") if length > 0 else "{}"
        try:
            payload = json.loads(body)
        except json.JSONDecodeError:
            return self._send_json({"error": "Invalid JSON body"}, status=400)

        try:
            if parsed.path == "/api/tools/scan":
                return self._send_json(api_live_scan(payload))
            if parsed.path == "/api/tools/simulate_stack":
                return self._send_json(api_simulate_stack(payload))
            if parsed.path == "/api/blast/run":
                return self._send_json(run_blast_search(payload))
            if parsed.path == "/api/blast/ncbi_remote/submit":
                return self._send_json(submit_ncbi_remote_blast(payload))
            if parsed.path == "/api/blast/databases/register":
                return self._send_json(start_background_indexing(payload))
            if parsed.path == "/api/blast/databases/delete":
                ok = delete_registered_genome(str(payload.get("db_id", "")))
                return self._send_json({"deleted": ok})
            if parsed.path == "/api/family/verify":
                q = str(payload.get("query", "")).strip()
                refresh = bool(payload.get("refresh", False))
                return self._send_json(factcheck_protein_family(q, force_refresh=refresh))
            if parsed.path == "/api/family/interproscan/submit":
                return self._send_json(
                    submit_interproscan_job(
                        gene_symbol=str(payload.get("gene_symbol", "")),
                        sequence=str(payload.get("sequence", "")),
                        email=str(payload.get("email", "rustatlas.portal@gmail.com")),
                        force_refresh=bool(payload.get("refresh", False)),
                        scan_mode=str(payload.get("scan_mode", "fast")),
                    )
                )
            if parsed.path == "/api/tools/design_kasp":
                return self._send_json(api_design_kasp(payload))
            if parsed.path == "/api/tools/sifi_lic":
                return self._send_json(design_vigs_sifi_lic(payload))
            if parsed.path == "/api/tools/primer_blast/design":
                return self._send_json(design_primer_blast(payload))
            if parsed.path == "/api/tools/primer_blast/check":
                return self._send_json(check_existing_primers(payload))
            if parsed.path == "/api/ai/prioritize":
                cands = payload.get("candidates")
                if not isinstance(cands, list) or not cands:
                    return self._send_json({"error": "Provide a non-empty 'candidates' list."}, status=400)
                return self._send_json(score_candidates(cands))
            if parsed.path in ("/api/ai/copilot", "/api/ai/agent"):
                q = str(payload.get("query", "")).strip()
                lang = str(payload.get("lang", "en")).strip()
                hist = payload.get("history") if isinstance(payload.get("history"), list) else []
                ctx_genes = payload.get("context_genes") if isinstance(payload.get("context_genes"), list) else []
                return self._send_json(
                    run_research_agent(q, lang=lang, simulate_stack_fn=api_simulate_stack, history=hist, context_genes=ctx_genes)
                )
            if parsed.path == "/api/submissions":
                sym = str(payload.get("symbol", "")).strip()
                if not sym:
                    return self._send_json({"error": "Gene/Locus symbol is required."}, status=400)
                with _get_conn() as conn:
                    conn.execute(
                        """
                        CREATE TABLE IF NOT EXISTS community_submissions (
                            id INTEGER PRIMARY KEY AUTOINCREMENT,
                            symbol TEXT NOT NULL,
                            status TEXT,
                            chr_arm TEXT,
                            donor TEXT,
                            accession TEXT,
                            doi TEXT,
                            notes TEXT,
                            submitted_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
                        )
                        """
                    )
                    conn.execute(
                        "INSERT INTO community_submissions (symbol, status, chr_arm, donor, accession, doi, notes) VALUES (?,?,?,?,?,?,?)",
                        (
                            sym,
                            str(payload.get("status", "Cloned")),
                            str(payload.get("chr_arm", "")),
                            str(payload.get("donor", "")),
                            str(payload.get("accession", "")),
                            str(payload.get("doi", "")),
                            str(payload.get("notes", "")),
                        ),
                    )
                    conn.commit()
                return self._send_json({"ok": True, "symbol": sym, "message": f"Submitted {sym} to RustAtlas curation queue."})
            return self._send_json({"error": f"Unknown endpoint: {parsed.path}"}, status=404)
        except Exception as exc:
            return self._send_json({"error": str(exc)}, status=500)


def run_server(host: str = "127.0.0.1", port: int = 8765) -> None:
    if not DB_PATH.exists():
        build_database(DB_PATH)
    srv = ThreadingHTTPServer((host, port), RustAtlasHandler)
    print(f"[RustAtlas] Interactive Portal & REST API running at http://{host}:{port}/", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\n[RustAtlas] Shutting down cleanly.")
    finally:
        srv.server_close()


if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else int(os.environ.get("PORT", "8765"))
    h = sys.argv[2] if len(sys.argv) > 2 else os.environ.get("HOST", "127.0.0.1")
    run_server(host=h, port=p)
