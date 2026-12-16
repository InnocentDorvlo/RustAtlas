#!/usr/bin/env python3
"""
Build the static GitHub Pages bundle (`docs/`) from RustAtlas live SQLite + frontend.
Enables 24/7 static hosting at https://innocentdorvlo.github.io/RustAtlas/ while keeping
the exact same repository ready for 1-click Docker deployment (Render / Hugging Face Spaces).
"""

from __future__ import annotations

import csv
import io
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from backend.blast_engine import get_blast_info
from backend.family_verifier import get_verified_gene_sequences
from backend.genome_registry import list_registered_genomes
from backend.ml_prioritizer import load_models
from backend.ai_omics_suite import (
    build_interaction_network,
    build_jsonld_dataset,
    build_ontology_catalog,
)
from backend.server import (
    _get_conn,
    _rows_to_dicts,
    api_avr,
    api_ems,
    api_gene_detail,
    api_genes,
    api_overview,
    api_pangenome,
    api_uncloned,
)

DOCS_DIR = ROOT / "docs"
FRONTEND_DIR = ROOT / "frontend"


def _write_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")


def build_pages() -> None:
    if DOCS_DIR.exists():
        shutil.rmtree(DOCS_DIR)
    shutil.copytree(FRONTEND_DIR, DOCS_DIR)
    (DOCS_DIR / ".nojekyll").write_text("", encoding="utf-8")

    api_dir = DOCS_DIR / "api"
    exp_dir = api_dir / "export"
    exp_dir.mkdir(parents=True, exist_ok=True)

    # 1. Core read-only API snapshots
    overview = api_overview()
    genes = api_genes({})
    uncloned = api_uncloned({})
    pangenome = api_pangenome()
    ems = api_ems({})
    avr = api_avr()
    blast_info = get_blast_info()
    genomes = list_registered_genomes()
    lit_path = ROOT / "data" / "literature_catalog.json"
    literature = json.loads(lit_path.read_text(encoding="utf-8")) if lit_path.exists() else []

    _write_json(api_dir / "overview.json", overview)
    _write_json(api_dir / "genes.json", genes)
    _write_json(api_dir / "uncloned.json", uncloned)
    _write_json(api_dir / "pangenome.json", pangenome)
    _write_json(api_dir / "ems.json", ems)
    _write_json(api_dir / "avr.json", avr)
    _write_json(api_dir / "blast" / "info.json", blast_info)
    _write_json(api_dir / "blast" / "databases.json", genomes)
    _write_json(api_dir / "literature.json", literature)
    _write_json(api_dir / "ai" / "models.json", load_models())
    _write_json(api_dir / "ai" / "network.json", build_interaction_network())
    _write_json(api_dir / "ai" / "ontology.json", build_ontology_catalog())
    (exp_dir / "rustatlas_bioschemas.jsonld").write_text(
        json.dumps(build_jsonld_dataset(), indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # 2. All 48 gene detail records + verified sequences
    details = {}
    sequences = {}
    for g in genes:
        sym = g["gene_symbol"]
        det = api_gene_detail(sym)
        if det:
            details[sym] = det
        seq = get_verified_gene_sequences(sym)
        if seq and not seq.get("error"):
            sequences[sym] = seq
    _write_json(api_dir / "gene_details.json", details)
    _write_json(api_dir / "gene_sequences.json", sequences)

    # 3. Bulk export CSV & FASTA downloads
    for rows, fname in [(genes, "genes.csv"), (uncloned, "uncloned.csv")]:
        buf = io.StringIO()
        if rows:
            w = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        (exp_dir / fname).write_text(buf.getvalue(), encoding="utf-8")

    shutil.copy2(ROOT / "data" / "blastdb" / "rust_atlas_rgene_cds.fa", exp_dir / "cloned_cds.fasta")
    shutil.copy2(ROOT / "data" / "blastdb" / "rust_atlas_rgene_prot.fa", exp_dir / "cloned_prot.fasta")

    total_kb = sum(p.stat().st_size for p in DOCS_DIR.rglob("*") if p.is_file()) // 1024
    print(
        f"[RustAtlas-Pages] Built docs/ ({total_kb} KB): "
        f"{len(genes)} cloned genes, {len(uncloned)} uncloned loci, "
        f"{len(details)} detail modals, {len(sequences)} verified sequences, "
        f"{len(literature)} literature entries + CSV/FASTA bundles."
    )


if __name__ == "__main__":
    build_pages()
