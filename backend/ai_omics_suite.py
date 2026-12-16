#!/usr/bin/env python3
"""
RustAtlas / RustOmics Atlas — Stage 2 (GO/PO Ontology, JSON-LD, MIAME/MSI QC)
& Stage 3 (Host-Pathogen Interaction Network + Grounded AI Copilot) Backend.

Implements Dorvlo, Ni & Wang (Trends in Plant Science, 2025;
doi:10.1016/j.tplants.2025.08.018).
"""

from __future__ import annotations

import json
import os
import re
import sqlite3
import urllib.request
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "data" / "rust_atlas.sqlite"
LIT_PATH = ROOT / "data" / "literature_catalog.json"

# Standardized Gene Ontology (GO) & Plant Ontology (PO) controlled vocabulary
GO_TERMS = {
    "GO:0006952": "defense response",
    "GO:0045087": "innate immune response",
    "GO:0009626": "plant-type hypersensitive response",
    "GO:0043531": "ADP binding (NB-ARC / NLR switch)",
    "GO:0004672": "protein kinase activity (WTK / RLK)",
    "GO:0003700": "DNA-binding transcription factor activity (NAM/NAC)",
    "GO:0055085": "transmembrane transport (ABCG / STP13 APR)",
    "GO:0016020": "membrane / plasma membrane localization",
    "GO:0005515": "protein binding (LRR / Ankyrin repeat)",
    "GO:0050832": "defense response to fungus",
}

PO_TERMS = {
    "PO:0009025": "vascular leaf",
    "PO:0025034": "seedling leaf (ASR phenotyping)",
    "PO:0009049": "flag leaf (APR field evaluation)",
    "PO:0009047": "stem / culm (stem rust infection)",
    "PO:0009006": "shoot system (whole-plant resistance)",
}


def _conn() -> sqlite3.Connection:
    c = sqlite3.connect(str(DB_PATH))
    c.row_factory = sqlite3.Row
    return c


def assign_gene_ontology(gene: Dict[str, Any]) -> Dict[str, Any]:
    """Assign standardized GO & PO controlled-vocabulary terms to a cloned R-gene."""
    cls = str(gene.get("structural_class", "")).lower()
    dom = str(gene.get("domain_architecture", "")).lower()
    dis = str(gene.get("disease", "")).lower()
    rtype = str(gene.get("resistance_type", "")).lower()
    sym = str(gene.get("gene_symbol", ""))

    go_ids = ["GO:0006952", "GO:0050832", "GO:0045087"]
    if "asr" in rtype:
        go_ids.append("GO:0009626")
    if "nlr" in cls or "nb-arc" in dom or "lrr" in dom:
        go_ids.extend(["GO:0043531", "GO:0005515"])
    if "wtk" in cls or "kinase" in cls or "kinase" in dom:
        go_ids.append("GO:0004672")
    if "nam" in sym.lower() or "nac" in dom or "nam" in cls:
        go_ids.append("GO:0003700")
    if "abc" in dom or "stp13" in dom or "transporter" in cls or "hexose" in dom:
        go_ids.extend(["GO:0055085", "GO:0016020"])
    if "ankyrin" in cls or "ankyrin" in dom or "tm" in dom:
        go_ids.extend(["GO:0016020", "GO:0005515"])

    po_ids = ["PO:0009025"]
    if "stem" in dis:
        po_ids.append("PO:0009047")
    if "apr" in rtype or "htap" in rtype:
        po_ids.append("PO:0009049")
    if "asr" in rtype:
        po_ids.append("PO:0025034")
    if "multi" in dis:
        po_ids.append("PO:0009006")

    # Deduplicate preserving order
    go_u = list(dict.fromkeys(go_ids))
    po_u = list(dict.fromkeys(po_ids))
    return {
        "gene_symbol": sym,
        "disease": gene.get("disease", ""),
        "structural_class": gene.get("structural_class", ""),
        "chromosome_arm": gene.get("chromosome_arm", ""),
        "ncbi_accession": gene.get("ncbi_accession", ""),
        "uniprot_accession": gene.get("uniprot_accession", ""),
        "go_terms": [{"id": gid, "label": GO_TERMS[gid]} for gid in go_u],
        "po_terms": [{"id": pid, "label": PO_TERMS[pid]} for pid in po_u],
    }


def build_ontology_catalog() -> Dict[str, Any]:
    with _conn() as conn:
        genes = [dict(r) for r in conn.execute("SELECT * FROM genes ORDER BY gene_symbol").fetchall()]
    records = [assign_gene_ontology(g) for g in genes]
    go_counts: Dict[str, int] = {}
    po_counts: Dict[str, int] = {}
    for rec in records:
        for t in rec["go_terms"]:
            go_counts[t["id"]] = go_counts.get(t["id"], 0) + 1
        for t in rec["po_terms"]:
            po_counts[t["id"]] = po_counts.get(t["id"], 0) + 1
    return {
        "standard": "GO + PO Controlled Vocabulary (Dorvlo, Ni & Wang, Trends Plant Sci. 2025)",
        "paper_doi": "10.1016/j.tplants.2025.08.018",
        "total_annotated_genes": len(records),
        "go_vocabulary": [{"id": k, "label": GO_TERMS[k], "count": go_counts.get(k, 0)} for k in GO_TERMS],
        "po_vocabulary": [{"id": k, "label": PO_TERMS[k], "count": po_counts.get(k, 0)} for k in PO_TERMS],
        "records": records,
    }


def build_jsonld_dataset() -> Dict[str, Any]:
    """Generate Bioschemas / Schema.org JSON-LD representation of RustOmics Atlas."""
    ont = build_ontology_catalog()
    return {
        "@context": "https://schema.org",
        "@type": "DataCatalog",
        "@id": "https://innocentdorvlo.github.io/RustAtlas/",
        "name": "RustAtlas / RustOmics Atlas (v2.5)",
        "description": (
            "Sequence-verified wheat rust resistance genomics, 56-subgenome super-pangenome, "
            "EMS mutational omics (MODP) ML gene prioritization, and molecular breeding portal."
        ),
        "url": "https://innocentdorvlo.github.io/RustAtlas/",
        "license": "https://creativecommons.org/licenses/by/4.0/",
        "identifier": [
            "https://doi.org/10.1016/j.tplants.2025.08.018",
            "https://doi.org/10.5281/zenodo.24669076",
        ],
        "creator": [
            {
                "@type": "Person",
                "name": "Innocent Kwaku Dorvlo",
                "affiliation": "State Key Laboratory of Wheat Improvement, College of Agronomy, Shandong Agricultural University, Tai'an, China",
            },
            {"@type": "Person", "name": "Fei Ni"},
            {"@type": "Person", "name": "Hongwei Wang"},
        ],
        "keywords": [
            "Triticum aestivum", "Wheat rust", "Puccinia triticina",
            "Puccinia striiformis", "Puccinia graminis", "EMS mutagenesis",
            "MODP", "NLR", "WTK", "Gene Ontology", "Plant Ontology", "Machine Learning",
        ],
        "dataset": [
            {
                "@type": "Dataset",
                "name": f"Cloned Wheat Rust R-Genes ({ont['total_annotated_genes']} loci, GO/PO standardized)",
                "encodingFormat": ["application/ld+json", "text/csv", "text/x-fasta"],
                "variableMeasured": ["Gene Ontology (GO)", "Plant Ontology (PO)", "EMS Loss-of-Function", "56-Subgenome CNV"],
                "hasPart": [
                    {
                        "@type": "Gene",
                        "identifier": r["gene_symbol"],
                        "name": r["gene_symbol"],
                        "sameAs": (
                            f"https://www.ncbi.nlm.nih.gov/nuccore/{r['ncbi_accession']}"
                            if r["ncbi_accession"] else ""
                        ),
                        "additionalProperty": [
                            {"@type": "PropertyValue", "name": "chromosome_arm", "value": r["chromosome_arm"]},
                            {"@type": "PropertyValue", "name": "structural_class", "value": r["structural_class"]},
                            {"@type": "PropertyValue", "name": "GO", "value": [t["id"] for t in r["go_terms"]]},
                            {"@type": "PropertyValue", "name": "PO", "value": [t["id"] for t in r["po_terms"]]},
                        ],
                    }
                    for r in ont["records"]
                ],
            }
        ],
    }


def build_interaction_network() -> Dict[str, Any]:
    """Build structured multi-layer Host-Pathogen Interaction & Immunity Network."""
    with _conn() as conn:
        genes = [dict(r) for r in conn.execute("SELECT * FROM genes ORDER BY gene_symbol").fetchall()]
        avrs = [dict(r) for r in conn.execute("SELECT * FROM avr_interactions").fetchall()]
        ems = [dict(r) for r in conn.execute("SELECT * FROM ems_mutants").fetchall()]

    ems_by_gene: Dict[str, int] = {}
    for e in ems:
        g = e.get("gene_symbol", "")
        ems_by_gene[g] = ems_by_gene.get(g, 0) + 1

    nodes: List[Dict[str, Any]] = []
    edges: List[Dict[str, Any]] = []
    node_ids = set()

    def add_node(nid: str, label: str, layer: str, group: str, meta: Dict[str, Any]) -> None:
        if nid not in node_ids:
            node_ids.add(nid)
            nodes.append({"id": nid, "label": label, "layer": layer, "group": group, "meta": meta})

    # Layer 0: Rust Pathogens & Representative Virulent Races
    pathogen_nodes = [
        ("path:Pgt", "P. graminis (Stem Rust · Ug99 TTKSK)", "pathogen", "Stem_rust",
         {"races": "TTKSK, TTKST, TTKTT, QFCSC, RKQQC", "target": "Stem / Leaf Sheath (PO:0009047)"}),
        ("path:Pt", "P. triticina (Leaf Rust · BBBD/TNRJ)", "pathogen", "Leaf_rust",
         {"races": "BBBD, TNRJ, THBJ, PBJJG, THTT", "target": "Leaf Blade (PO:0009025)"}),
        ("path:Pst", "P. striiformis (Stripe Rust · CYR34)", "pathogen", "Stripe_rust",
         {"races": "CYR32, CYR34, PSTv-37, PSTv-52", "target": "Leaf Blade Stripes (PO:0009025)"}),
    ]
    for nid, lbl, lyr, grp, meta in pathogen_nodes:
        add_node(nid, lbl, lyr, grp, meta)

    # Layer 1: Cognate Avr Effectors (verified from avr_interactions)
    avr_r_map: Dict[str, List[str]] = {}
    for a in avrs:
        aid = f"avr:{a['avr_gene']}"
        p_txt = str(a.get("pathogen", "")).lower()
        p_id = "path:Pgt" if "graminis" in p_txt or "stem" in p_txt else ("path:Pst" if "striiformis" in p_txt else "path:Pt")
        grp = "Stem_rust" if p_id == "path:Pgt" else ("Stripe_rust" if p_id == "path:Pst" else "Leaf_rust")
        add_node(aid, a["avr_gene"], "effector", grp, {
            "accession": a.get("avr_accession", ""),
            "pdb_id": a.get("pdb_id", ""),
            "interaction_mode": a.get("interaction_mode", ""),
            "escape": a.get("escape_mechanism", ""),
            "note": a.get("structural_note", ""),
        })
        edges.append({"source": p_id, "target": aid, "type": "secretes_effector", "label": "secretes"})
        avr_r_map.setdefault(a["r_gene"], []).append(aid)

    # Layer 3: Immunity Mechanisms / GO Pathways
    mech_map = {
        "mech:CC-NLR": ("CC-NLR Resistosome (GO:0043531)", "NLR pentameric Ca2+ channel & HR"),
        "mech:NLR-ID": ("NLR-ID Integrated Decoy", "BED / WRKY / Kinase decoy sensing"),
        "mech:WTK": ("Wheat Tandem Kinase (GO:0004672)", "Pseudokinase-kinase immune signaling"),
        "mech:APR": ("Broad-Spectrum APR (GO:0055085)", "ABCG / STP13 sugar & ABA transport"),
        "mech:ATYPICAL": ("Atypical Defense (NAM/Ankyrin-TM)", "YrNAM transcription / Lr14a membrane"),
    }
    for mid, (mlbl, mdesc) in mech_map.items():
        add_node(mid, mlbl, "pathway", "Pathway", {"description": mdesc})

    # Layer 2: Cloned Host R-Genes (prioritize Avr-paired + landmark representative genes across all 3 rusts)
    featured_genes = []
    for g in genes:
        sym = g["gene_symbol"]
        if sym in avr_r_map or sym in {
            "Lr1", "Lr9/WTK6-vWA", "Lr14a", "Lr21", "Lr34", "Lr42", "Lr47", "Lr67",
            "Sr22", "Sr27", "Sr33", "Sr35", "Sr43", "Sr50", "Sr60", "Sr62/WTK5",
            "Yr5a", "Yr10", "Yr15/WTK1", "Yr27", "Yr36/WKS1", "YrNAM",
        }:
            featured_genes.append(g)

    for g in featured_genes:
        sym = g["gene_symbol"]
        rid = f"gene:{sym}"
        dis = str(g.get("disease", ""))
        cls = str(g.get("structural_class", "")).lower()
        ont = assign_gene_ontology(g)
        add_node(rid, sym, "rgene", dis, {
            "disease": dis,
            "chromosome_arm": g.get("chromosome_arm", ""),
            "structural_class": g.get("structural_class", ""),
            "resistance_type": g.get("resistance_type", ""),
            "pdb_id": g.get("pdb_id", ""),
            "ems_count": max(int(g.get("ems_mutants_validated") or 0), ems_by_gene.get(sym, 0)),
            "go_ids": [t["id"] for t in ont["go_terms"]],
            "po_ids": [t["id"] for t in ont["po_terms"]],
            "marker": g.get("diagnostic_marker", ""),
        })

        # Connect Effector -> R-gene (direct recognition) or Pathogen -> R-gene (resistance spectrum)
        if sym in avr_r_map:
            for aid in avr_r_map[sym]:
                edges.append({"source": aid, "target": rid, "type": "recognized_by", "label": "Avr–R recognition"})
        else:
            dl = dis.lower()
            if "multi" in dl:
                for p_id in ("path:Pt", "path:Pst", "path:Pgt"):
                    edges.append({"source": p_id, "target": rid, "type": "resists", "label": "broad APR"})
            elif "stem" in dl:
                edges.append({"source": "path:Pgt", "target": rid, "type": "resists", "label": "resists"})
            elif "stripe" in dl:
                edges.append({"source": "path:Pst", "target": rid, "type": "resists", "label": "resists"})
            else:
                edges.append({"source": "path:Pt", "target": rid, "type": "resists", "label": "resists"})

        # Connect R-gene -> Pathway / Mechanism
        if "wtk" in cls or "tandem" in cls:
            mid = "mech:WTK"
        elif "nlr-id" in cls or "bed" in cls or "integrated" in cls:
            mid = "mech:NLR-ID"
        elif "apr" in cls or "transporter" in cls or sym in ("Lr34", "Lr67"):
            mid = "mech:APR"
        elif "cc-nlr" in cls or "nlr" in cls:
            mid = "mech:CC-NLR"
        else:
            mid = "mech:ATYPICAL"
        edges.append({"source": rid, "target": mid, "type": "activates_pathway", "label": "signals via"})

    # Compute degree centrality for every node
    deg: Dict[str, int] = {n["id"]: 0 for n in nodes}
    for e in edges:
        deg[e["source"]] = deg.get(e["source"], 0) + 1
        deg[e["target"]] = deg.get(e["target"], 0) + 1
    max_deg = max(deg.values()) if deg else 1
    for n in nodes:
        n["degree"] = deg.get(n["id"], 0)
        n["hub_score"] = round(n["degree"] / max(1, max_deg), 3)

    return {
        "paper_doi": "10.1016/j.tplants.2025.08.018",
        "summary": {
            "total_nodes": len(nodes),
            "total_edges": len(edges),
            "pathogen_nodes": sum(1 for n in nodes if n["layer"] == "pathogen"),
            "effector_nodes": sum(1 for n in nodes if n["layer"] == "effector"),
            "rgene_nodes": sum(1 for n in nodes if n["layer"] == "rgene"),
            "pathway_nodes": sum(1 for n in nodes if n["layer"] == "pathway"),
        },
        "nodes": nodes,
        "edges": edges,
    }


def _call_optional_llm(query: str, grounded_context: str, lang: str) -> str | None:
    """Optional free-tier LLM synthesis strictly grounded in retrieved SQLite context."""
    gem_key = os.environ.get("GEMINI_API_KEY", "").strip()
    if not gem_key:
        return None
    sys_inst = (
        "You are RustAtlas AI Copilot, a wheat rust resistance genomics & breeding specialist "
        "grounded strictly in the verified RustAtlas / RustOmics Atlas SQLite database "
        "(Dorvlo, Ni & Wang, Trends in Plant Science 2025, doi:10.1016/j.tplants.2025.08.018). "
        "NEVER invent gene accessions, DOIs, or markers not present in the provided CONTEXT. "
        f"Respond concisely and scientifically in {'Simplified Chinese (keeping technical identifiers/symbols in English)' if lang == 'zh' else 'English'}."
    )
    body = {
        "system_instruction": {"parts": [{"text": sys_inst}]},
        "contents": [{"role": "user", "parts": [{"text": f"VERIFIED RUSTATLAS CONTEXT:\n{grounded_context}\n\nUSER QUESTION:\n{query}"}]}],
        "generationConfig": {"temperature": 0.2, "maxOutputTokens": 650},
    }
    url = f"https://generativelanguage.googleapis.com/v1beta/models/gemini-2.5-flash:generateContent?key={gem_key}"
    req = urllib.request.Request(
        url,
        data=json.dumps(body).encode("utf-8"),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=18) as r:
            res = json.loads(r.read().decode("utf-8"))
        return res["candidates"][0]["content"]["parts"][0]["text"]
    except Exception:
        return None


def answer_copilot_query(query: str, lang: str = "en") -> Dict[str, Any]:
    """Hybrid Grounded RAG + Tool-Routing Copilot (deterministic local core + optional LLM)."""
    q = (query or "").strip()
    ql = q.lower()
    if not q:
        return {"error": "Please enter a wheat rust genomics or breeding question."}

    with _conn() as conn:
        genes = [dict(r) for r in conn.execute("SELECT * FROM genes").fetchall()]
        uncloned = [dict(r) for r in conn.execute("SELECT * FROM uncloned_genes").fetchall()]
        ems = [dict(r) for r in conn.execute("SELECT * FROM ems_mutants").fetchall()]
        avrs = [dict(r) for r in conn.execute("SELECT * FROM avr_interactions").fetchall()]
    lit = json.loads(LIT_PATH.read_text(encoding="utf-8")) if LIT_PATH.exists() else []

    tokens = [t for t in re.findall(r"[a-z0-9_/-]+|[\u4e00-\u9fff]{2,}", ql) if len(t) >= 2]
    matched_genes = []
    for g in genes:
        sym_l = g["gene_symbol"].lower()
        base_sym = sym_l.split("/")[0]
        blob = " ".join(str(g.get(k, "") or "") for k in ("gene_symbol", "disease", "structural_class", "chromosome_arm", "origin_taxon", "cloning_method", "diagnostic_marker", "domain_architecture")).lower()
        score = 0
        if re.search(rf"\b{re.escape(base_sym)}\b", ql) or base_sym in ql:
            score += 10
        for t in tokens:
            if t in blob:
                score += 1
        if score > 0:
            matched_genes.append((score, g))
    matched_genes.sort(key=lambda x: x[0], reverse=True)
    top_genes = [g for _, g in matched_genes[:6]]

    matched_uncloned = []
    for u in uncloned:
        sym = str(u.get("gene_symbol") or u.get("locus_symbol") or "")
        sym_l = sym.lower()
        blob = " ".join(str(u.get(k, "") or "") for k in ("gene_symbol", "disease", "chromosome_arm", "origin_taxon", "diagnostic_markers", "recommended_cloning_strategy", "cloning_bottleneck")).lower()
        score = 10 if (sym_l and sym_l in ql) else sum(1 for t in tokens if t in blob)
        if score > 0:
            matched_uncloned.append((score, u))
    matched_uncloned.sort(key=lambda x: x[0], reverse=True)
    top_uncloned = [u for _, u in matched_uncloned[:4]]

    matched_lit = []
    for p in lit:
        blob = f"{p.get('title','')} {p.get('authors','')} {p.get('genes','')} {p.get('journal','')} {p.get('year','')}".lower()
        score = sum(2 if t in str(p.get("genes", "")).lower() else (1 if t in blob else 0) for t in tokens)
        if score > 0:
            matched_lit.append((score, p))
    matched_lit.sort(key=lambda x: x[0], reverse=True)
    top_lit = [p for _, p in matched_lit[:4]]

    # Tool-action suggestions aligned with query intent
    actions: List[Dict[str, str]] = []
    if any(k in ql for k in ("vigs", "sifi", "si-fi", "沉默", "bsmv")):
        actions.append({"label": "Open si-Fi21 VIGS Designer", "label_zh": "打开 si-Fi21 VIGS 设计器", "group": "tools", "sub": "vigs"})
    if any(k in ql for k in ("primer", "kasp", "pcr", "引物", "标记")):
        actions.append({"label": "Open Primer-BLAST & KASP", "label_zh": "打开 Primer-BLAST 与 KASP", "group": "tools", "sub": "primerblast"})
    if any(k in ql for k in ("pyramid", "stack", "durable", "聚合", "持久", "2bs", "conflict")):
        actions.append({"label": "Launch Pyramiding & 20-Season Simulator", "label_zh": "启动基因聚合与 20 季模拟器", "group": "breeding", "sub": "pyramid"})
    if any(k in ql for k in ("ems", "mutrenseq", "mutchromseq", "stam", "priorit", "random forest", "neural", "诱变", "排序", "候选")):
        actions.append({"label": "Open AI Gene Prioritizer (RF + NN)", "label_zh": "打开 AI 候选基因排序 (RF + NN)", "group": "tools", "sub": "aiprioritize"})
    if any(k in ql for k in ("avr", "network", "pdb", "resistosome", "互作", "网络", "抗病小体")):
        actions.append({"label": "Open Host–Pathogen AI Network", "label_zh": "打开寄主–病原互作网络", "group": "tools", "sub": "network"})
    if any(k in ql for k in ("blast", "比对", "sequence")):
        actions.append({"label": "Open NCBI BLAST+", "label_zh": "打开 NCBI BLAST+", "group": "tools", "sub": "blast"})

    # Construct grounded context string for optional LLM or deterministic response
    ctx_lines = []
    for g in top_genes[:4]:
        ont = assign_gene_ontology(g)
        ctx_lines.append(
            f"[Cloned] {g['gene_symbol']} | {g['disease']} ({g['resistance_type']}) | {g['structural_class']} | "
            f"Chr {g['chromosome_arm']} | Donor: {g['origin_taxon']} | NCBI: {g['ncbi_accession']} / {g['ncbi_protein_accession']} | "
            f"Marker: {g['diagnostic_marker']} | Cloning: {g['cloning_method']} | GO: {','.join(t['id'] for t in ont['go_terms'][:3])}"
        )
    for u in top_uncloned[:3]:
        ctx_lines.append(
            f"[Uncloned] {u.get('gene_symbol','')} | {u.get('disease','')} ({u.get('resistance_type','')}) | Chr {u.get('chromosome_arm','')} | "
            f"Donor: {u.get('origin_taxon','')} | Markers: {u.get('diagnostic_markers','')} | Pipeline: {u.get('recommended_cloning_strategy','')}"
        )
    for p in top_lit[:3]:
        ctx_lines.append(f"[Paper] {p.get('authors')} ({p.get('year')}) {p.get('title')} — {p.get('journal')} (doi:{p.get('doi')})")

    grounded_ctx = "\n".join(ctx_lines) or "RustAtlas contains 48 cloned wheat rust R-genes, 34 separated uncloned loci, 56 Triticeae subgenomes, and 62 verified publications."
    llm_reply = _call_optional_llm(q, grounded_ctx, lang)

    if llm_reply:
        mode = "Grounded Gemini 2.5 Flash + RustAtlas SQLite RAG"
        answer = llm_reply
    else:
        mode = "Deterministic RustAtlas Grounded RAG (Zero-Hallucination Local Engine)"
        parts = []
        if top_genes:
            parts.append(
                ("已从 RustAtlas 核验数据库匹配到以下已克隆抗病基因：" if lang == "zh" else "Verified Cloned R-Genes Retrieved from RustAtlas SQLite:")
            )
            for g in top_genes[:4]:
                ont = assign_gene_ontology(g)
                parts.append(
                    f"• {g['gene_symbol']} ({g['disease']}, {g['resistance_type']}, Chr {g['chromosome_arm']}): "
                    f"{g['structural_class']} | NCBI {g['ncbi_accession'] or 'N/A'} | Marker: {g['diagnostic_marker'] or 'See registry'} | "
                    f"GO: {', '.join(t['id'] for t in ont['go_terms'][:3])}."
                )
        if top_uncloned:
            parts.append(
                ("\n严格分离的已定位未克隆位点：" if lang == "zh" else "\nStrictly Separated Uncloned Mapped Loci:")
            )
            for u in top_uncloned[:3]:
                parts.append(
                    f"• {u.get('gene_symbol','')} ({u.get('disease','')}, {u.get('resistance_type','')}, Chr {u.get('chromosome_arm','')}): "
                    f"Markers: {u.get('diagnostic_markers','')} | Recommended cloning pipeline: {u.get('recommended_cloning_strategy','')}."
                )
        if any(k in ql for k in ("pyramid", "stack", "durable", "聚合", "持久")):
            parts.append(
                "\n推荐三锈广谱持久聚合策略：结合成株期广谱骨架基因 Lr34 (7DS, ABCG) 或 Lr67 (4DL, STP13) + 正交机制主效受体 Yr15/WTK1 (1BS) + Sr62/WTK5 (1DS) + Lr21 (1DS)，避免 2BS 上的 Yr27/Lr13 等位冲突。"
                if lang == "zh" else
                "\nRecommended 3-Rust Durable Pyramid: Combine a broad-spectrum APR backbone (Lr34 on 7DS or Lr67 on 4DL) with mechanistically orthogonal ASR receptors (Yr15/WTK1 on 1BS + Sr62/WTK5 on 1DS + Lr21 on 1DS), avoiding 2BS Yr27/Lr13 allelism."
            )
        if top_lit:
            parts.append(
                ("\n核验相关文献：" if lang == "zh" else "\nVerified Supporting Publications:")
            )
            for p in top_lit[:3]:
                parts.append(f"• {p.get('authors')} ({p.get('year')}) {p.get('title')} ({p.get('journal')}, doi:{p.get('doi')})")
        if not parts:
            parts.append(
                "未直接匹配到特定基因符号。请尝试询问具体基因（如 YrNAM、Lr47、Lr28、Sr35）、三锈基因聚合方案、EMS 候选基因排序或 VIGS 引物设计。"
                if lang == "zh" else
                "No direct gene symbol matched. Try asking about a specific gene (e.g., YrNAM, Lr47, Lr28, Sr35), durable 3-rust gene pyramiding, MODP EMS candidate prioritization, or VIGS/KASP marker design."
            )
        answer = "\n".join(parts)

    return {
        "mode": mode,
        "query": q,
        "answer": answer,
        "matched_genes": [{"gene_symbol": g["gene_symbol"], "disease": g["disease"], "chromosome_arm": g["chromosome_arm"], "ncbi_accession": g["ncbi_accession"]} for g in top_genes[:4]],
        "matched_uncloned": [{"locus_symbol": u.get("gene_symbol", ""), "disease": u.get("disease", ""), "chromosome_arm": u.get("chromosome_arm", "")} for u in top_uncloned[:3]],
        "citations": [{"authors": p.get("authors"), "year": p.get("year"), "title": p.get("title"), "doi": p.get("doi")} for p in top_lit[:4]],
        "actions": actions[:3],
    }
