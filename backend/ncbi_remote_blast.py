"""
Live Remote NCBI BLAST Engine (In-Portal — Dual Fast EBI-NCBI BLAST+ & Direct NCBI `-remote`).

Runs official NCBI BLAST+ remotely and renders graphic hit coverage SVG, summary
table, and red/gold pairwise alignments natively inside RustAtlas without leaving
the portal:
  - Fast Cloud Track (EMBL-EBI hosted NCBI BLAST+ 2.16.0+ on 32-core cluster, ~6–20s):
      * ebi:uniprotkb_viridiplantae  — All Plant / Wheat / Triticeae Proteins
      * ebi:uniprotkb_fungi          — All Fungal / Puccinia Rust Proteins
      * ebi:uniprotkb_swissprot      — Curated UniProtKB / Swiss-Prot
      * ebi:pdb                      — 3D Experimental Protein Structures (PDBe)
      * ebi:uniprotkb                — Full UniProtKB (Swiss-Prot + TrEMBL)
  - Direct NCBI Track (native NCBI BLAST+ 2.17 `-remote` via dispd.cgi, ~1–4 min):
      * refseq_protein               — NCBI RefSeq Protein
      * nr                           — NCBI Non-Redundant Proteins (nr)
      * refseq_rna                   — NCBI RefSeq RNA / Transcripts (DNA)
      * core_nt                      — NCBI Core Nucleotide Collection (DNA)
      * nt                           — NCBI Full Nucleotide Collection (DNA)
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
import threading
import time
import urllib.parse
import urllib.request
import uuid
from pathlib import Path
from typing import Any, Dict, List

CONDA_BIN = Path("/Users/apple/miniconda3/envs/wheat_pangenome/bin")
EBI_BLAST_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"
USER_AGENT = "RustAtlas-NCBI-BLAST-Client/2.5 (mailto:rustatlas.portal@gmail.com)"

REMOTE_JOBS: Dict[str, Dict[str, Any]] = {}

NCBI_REMOTE_DATABASES: Dict[str, Dict[str, str]] = {
    # Fast EMBL-EBI NCBI BLAST+ 2.16.0+ (32-core cluster, ~6-20s)
    "ebi:uniprotkb_viridiplantae": {"label": "All Plant & Wheat Proteins (NCBI BLAST+ @ EBI — Fast)", "dbtype": "prot", "backend": "ebi", "ebi_db": "uniprotkb_viridiplantae"},
    "ebi:uniprotkb_fungi": {"label": "All Fungal & Rust Pathogen Proteins (NCBI BLAST+ @ EBI — Fast)", "dbtype": "prot", "backend": "ebi", "ebi_db": "uniprotkb_fungi"},
    "ebi:uniprotkb_swissprot": {"label": "Curated UniProtKB / Swiss-Prot (NCBI BLAST+ @ EBI — ~6s)", "dbtype": "prot", "backend": "ebi", "ebi_db": "uniprotkb_swissprot"},
    "ebi:pdb": {"label": "PDB 3D Experimental Structures (NCBI BLAST+ @ EBI — ~6s)", "dbtype": "prot", "backend": "ebi", "ebi_db": "pdb"},
    "ebi:uniprotkb": {"label": "Full UniProtKB Swiss-Prot + TrEMBL (NCBI BLAST+ @ EBI)", "dbtype": "prot", "backend": "ebi", "ebi_db": "uniprotkb"},
    # Direct NCBI Hosted Servers via native `blast+ -remote`
    "refseq_protein": {"label": "NCBI RefSeq Protein (Direct NCBI Server)", "dbtype": "prot", "backend": "ncbi_cli"},
    "nr": {"label": "NCBI nr — All Non-Redundant Proteins (Direct NCBI Server)", "dbtype": "prot", "backend": "ncbi_cli"},
    "refseq_rna": {"label": "NCBI RefSeq RNA / mRNA Transcripts (Direct NCBI DNA)", "dbtype": "nucl", "backend": "ncbi_cli"},
    "core_nt": {"label": "NCBI core_nt — Core Nucleotide Collection (Direct NCBI DNA)", "dbtype": "nucl", "backend": "ncbi_cli"},
    "nt": {"label": "NCBI nt — Full Nucleotide Collection (Direct NCBI DNA)", "dbtype": "nucl", "backend": "ncbi_cli"},
}

NCBI_ENTREZ_ORGS: Dict[str, str] = {
    "wheat": "txid4565[ORGN]",
    "triticeae": "txid147389[ORGN]",
    "puccinia": "txid5296[ORGN]",
    "plants": "txid33090[ORGN]",
    "all": "",
}


def _resolve_bin(program: str) -> str:
    cand = CONDA_BIN / program
    if cand.exists():
        return str(cand)
    found = shutil.which(program)
    if found:
        return found
    raise FileNotFoundError(f"NCBI BLAST+ binary '{program}' not found.")


def _normalize_fasta(raw: str, default_prefix: str = "Query") -> str:
    txt = raw.strip()
    if not txt:
        return ""
    if not txt.startswith(">"):
        clean = re.sub(r"[^A-Za-z*]", "", txt).upper()
        return f">{default_prefix}\n" + "\n".join(clean[i : i + 80] for i in range(0, len(clean), 80))
    return txt


def _detect_seq_type(fasta: str) -> str:
    seq = "".join(ln.strip() for ln in fasta.splitlines() if ln.strip() and not ln.startswith(">")).upper()
    letters = re.sub(r"[^A-Z]", "", seq)
    if not letters:
        return "nucl"
    dna_chars = sum(1 for c in letters if c in "ACGTUN")
    return "nucl" if (dna_chars / len(letters)) >= 0.85 else "prot"


def _resolve_program_and_db(program: str, database: str, query_fasta: str) -> tuple[str, str, str]:
    qtype = _detect_seq_type(query_fasta)  # "nucl" or "prot"
    prog = (program or "auto").strip().lower()
    db = (database or "ebi:uniprotkb_viridiplantae").strip().lower()
    if db not in NCBI_REMOTE_DATABASES:
        db = "ebi:uniprotkb_viridiplantae" if qtype == "prot" else "refseq_rna"
    dbtype = NCBI_REMOTE_DATABASES[db]["dbtype"]
    note = ""

    if prog == "auto":
        if qtype == "prot" and dbtype == "prot":
            prog = "blastp"
        elif qtype == "nucl" and dbtype == "prot":
            prog = "blastx"
        elif qtype == "nucl" and dbtype == "nucl":
            prog = "blastn"
        else:
            prog = "tblastn"
        note = f"Auto-detected {'DNA' if qtype == 'nucl' else 'Protein'} query against '{NCBI_REMOTE_DATABASES[db]['label']}' → running {prog}."
    else:
        prog_specs = {
            "blastn": ("nucl", "nucl"),
            "blastp": ("prot", "prot"),
            "blastx": ("nucl", "prot"),
            "tblastn": ("prot", "nucl"),
            "tblastx": ("nucl", "nucl"),
        }
        exp_q, exp_d = prog_specs.get(prog, ("prot", "prot"))
        if exp_q != qtype or exp_d != dbtype:
            if qtype == "prot" and dbtype == "prot":
                new_p = "blastp"
            elif qtype == "nucl" and dbtype == "prot":
                new_p = "blastx"
            elif qtype == "nucl" and dbtype == "nucl":
                new_p = "blastn"
            else:
                new_p = "tblastn"
            note = f"Adjusted program from '{prog}' to '{new_p}' to match {'DNA' if qtype == 'nucl' else 'Protein'} query and {dbtype} database."
            prog = new_p

    return prog, db, note


def _parse_ebi_blast_json(d: Dict[str, Any], meta: Dict[str, Any]) -> Dict[str, Any]:
    """Parse EMBL-EBI `ncbiblast` JSON output into RustAtlas's unified BLAST response schema."""
    q_id = str(d.get("query_def") or "Query")
    q_len = int(d.get("query_len") or 0)
    program = str(d.get("program") or meta.get("program", "blastp"))
    query_unit = meta.get("query_unit", "aa")
    dbtype = meta.get("dbtype", "prot")
    is_pdb = meta.get("database") == "ebi:pdb"

    tsv_lines = [
        "\t".join([
            "query_id", "accession", "title", "pident", "align_len", "qcov_pct",
            "mismatches", "gaps", "qstart", "qend", "sstart", "send", "evalue", "bit_score",
        ])
    ]
    hits_out: List[Dict[str, Any]] = []

    for hit in d.get("hits") or []:
        acc = str(hit.get("hit_acc") or hit.get("hit_id") or "")
        desc = str(hit.get("hit_desc") or hit.get("hit_def") or acc)
        org = str(hit.get("hit_os") or hit.get("hit_uni_os") or "UniProtKB")
        s_len = int(hit.get("hit_len") or 0)
        ext_url = str(hit.get("hit_url") or "")
        if not ext_url:
            ext_url = (
                f"https://www.rcsb.org/structure/{acc.split('_')[0]}"
                if is_pdb
                else f"https://www.uniprot.org/uniprotkb/{urllib.parse.quote(acc)}"
            )

        hsps_out: List[Dict[str, Any]] = []
        for hsp in hit.get("hit_hsps") or []:
            alen = max(1, int(hsp.get("hsp_align_len") or 1))
            pident = round(float(hsp.get("hsp_identity") or 0.0), 2)
            ppos = round(float(hsp.get("hsp_positive") or pident), 2)
            ident = int(round(pident * alen / 100.0))
            pos = int(round(ppos * alen / 100.0))
            gaps = int(hsp.get("hsp_gaps") or 0)
            mismatches = max(0, alen - ident - gaps)
            qfrom = int(hsp.get("hsp_query_from") or 0)
            qto = int(hsp.get("hsp_query_to") or 0)
            hfrom = int(hsp.get("hsp_hit_from") or 0)
            hto = int(hsp.get("hsp_hit_to") or 0)
            qcov = round(100.0 * (abs(qto - qfrom) + 1) / max(q_len, 1), 1)
            bit_score = round(float(hsp.get("hsp_bit_score") or 0.0), 1)
            ev = float(hsp.get("hsp_expect") or 1.0)

            hsps_out.append(
                {
                    "hsp_num": int(hsp.get("hsp_num") or 1),
                    "bit_score": bit_score,
                    "evalue": f"{ev:.2e}" if ev > 0 else "0.0",
                    "identity": ident,
                    "positive": pos,
                    "align_len": alen,
                    "pident": pident,
                    "ppos": ppos,
                    "mismatches": mismatches,
                    "gaps": gaps,
                    "qstart": qfrom,
                    "qend": qto,
                    "sstart": hfrom,
                    "send": hto,
                    "qcov": qcov,
                    "qseq": str(hsp.get("hsp_qseq") or ""),
                    "midline": str(hsp.get("hsp_mseq") or ""),
                    "hseq": str(hsp.get("hsp_hseq") or ""),
                }
            )

        if not hsps_out:
            continue
        best = hsps_out[0]
        hits_out.append(
            {
                "gene_symbol": acc,
                "accession": acc,
                "title": f"{acc} {desc}",
                "category": org,
                "structural_class": "",
                "chromosome_arm": "",
                "subject_len": s_len,
                "best_bit_score": best["bit_score"],
                "best_evalue": best["evalue"],
                "best_pident": best["pident"],
                "best_qcov": best["qcov"],
                "best_mismatches": best["mismatches"],
                "ncbi_url": ext_url,
                "remote_dbtype": "uniprot" if not is_pdb else "prot",
                "hsps": hsps_out,
            }
        )
        tsv_lines.append(
            "\t".join([
                q_id, acc, desc.replace("\t", " "), str(best["pident"]), str(best["align_len"]),
                str(best["qcov"]), str(best["mismatches"]), str(best["gaps"]),
                str(best["qstart"]), str(best["qend"]), str(best["sstart"]), str(best["send"]),
                str(best["evalue"]), str(best["bit_score"]),
            ])
        )

    return {
        "engine": "ncbi_remote",
        "rid": meta.get("rid", ""),
        "program": program,
        "database": meta.get("database", ""),
        "database_label": meta.get("database_label", ""),
        "query_unit": query_unit,
        "auto_note": meta.get("auto_note", ""),
        "queries": [{"query_id": q_id, "query_len": q_len, "n_hits": len(hits_out), "hits": hits_out}],
        "tsv": "\n".join(tsv_lines) + "\n",
    }


def _parse_blastoutput2_json(raw_json: Dict[str, Any], meta: Dict[str, Any]) -> Dict[str, Any]:
    """Parse native NCBI BLAST+ `-outfmt 15` (BlastOutput2 JSON) into RustAtlas's unified schema."""
    reports = raw_json.get("BlastOutput2", [])
    program = meta.get("program", "blastp")
    query_unit = meta.get("query_unit", "aa")
    dbtype = meta.get("dbtype", "prot")
    web_db = "protein" if dbtype == "prot" else "nuccore"

    tsv_lines = [
        "\t".join([
            "query_id", "accession", "title", "pident", "align_len", "qcov_pct",
            "mismatches", "gaps", "qstart", "qend", "sstart", "send", "evalue", "bit_score",
        ])
    ]
    parsed_queries: List[Dict[str, Any]] = []

    for entry in reports:
        rep = entry.get("report", {})
        res = rep.get("results", {}).get("search", {})
        q_id = res.get("query_title") or res.get("query_id") or "Query"
        q_len = int(res.get("query_len", 0))
        hits_out: List[Dict[str, Any]] = []

        for hit in res.get("hits", []):
            desc = (hit.get("description") or [{}])[0]
            acc = str(desc.get("accession") or desc.get("id") or "")
            title = str(desc.get("title") or acc)
            org = str(desc.get("sciname") or "")
            if not org:
                m_org = re.search(r"\[([^\]]+)\]", title)
                org = m_org.group(1) if m_org else "NCBI"
            s_len = int(hit.get("len", 0))

            hsps_out: List[Dict[str, Any]] = []
            for hsp in hit.get("hsps", []):
                alen = max(1, int(hsp.get("align_len", 1)))
                ident = int(hsp.get("identity", 0))
                pos = int(hsp.get("positive", ident))
                gaps = int(hsp.get("gaps", 0))
                pident = round(100.0 * ident / alen, 2)
                ppos = round(100.0 * pos / alen, 2)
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
                        "evalue": f"{ev:.2e}" if ev > 0 else "0.0",
                        "identity": ident,
                        "positive": pos,
                        "align_len": alen,
                        "pident": pident,
                        "ppos": ppos,
                        "mismatches": mismatches,
                        "gaps": gaps,
                        "qstart": qfrom,
                        "qend": qto,
                        "sstart": hfrom,
                        "send": hto,
                        "qcov": qcov,
                        "qseq": hsp.get("qseq", ""),
                        "midline": hsp.get("midline", ""),
                        "hseq": hsp.get("hseq", ""),
                    }
                )

            if not hsps_out:
                continue

            best = hsps_out[0]
            hits_out.append(
                {
                    "gene_symbol": acc,
                    "accession": acc,
                    "title": f"{acc} {title}",
                    "category": org,
                    "structural_class": "",
                    "chromosome_arm": "",
                    "subject_len": s_len,
                    "best_bit_score": best["bit_score"],
                    "best_evalue": best["evalue"],
                    "best_pident": best["pident"],
                    "best_qcov": best["qcov"],
                    "best_mismatches": best["mismatches"],
                    "ncbi_url": f"https://www.ncbi.nlm.nih.gov/{web_db}/{urllib.parse.quote(acc)}",
                    "remote_dbtype": dbtype,
                    "hsps": hsps_out,
                }
            )
            tsv_lines.append(
                "\t".join([
                    q_id, acc, title.replace("\t", " "), str(best["pident"]), str(best["align_len"]),
                    str(best["qcov"]), str(best["mismatches"]), str(best["gaps"]),
                    str(best["qstart"]), str(best["qend"]), str(best["sstart"]), str(best["send"]),
                    str(best["evalue"]), str(best["bit_score"]),
                ])
            )

        parsed_queries.append({"query_id": q_id, "query_len": q_len, "n_hits": len(hits_out), "hits": hits_out})

    return {
        "engine": "ncbi_remote",
        "rid": meta.get("rid", ""),
        "program": program,
        "database": meta.get("database", ""),
        "database_label": meta.get("database_label", ""),
        "query_unit": query_unit,
        "auto_note": meta.get("auto_note", ""),
        "queries": parsed_queries,
        "tsv": "\n".join(tsv_lines) + "\n",
    }


def _worker_run_ncbi_cli(rid: str, cmd: List[str], tmp_dir: str) -> None:
    meta = REMOTE_JOBS[rid]
    try:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        meta["_proc"] = proc
        out_txt, err_txt = proc.communicate(timeout=420)
        if proc.returncode != 0:
            meta["status"] = "FAILED"
            meta["error"] = (err_txt or out_txt or f"NCBI remote BLAST exited with code {proc.returncode}").strip()
            return
        raw_json = json.loads(out_txt)
        meta["result"] = _parse_blastoutput2_json(raw_json, meta)
        meta["status"] = "READY"
    except subprocess.TimeoutExpired:
        if meta.get("_proc"):
            meta["_proc"].kill()
        meta["status"] = "FAILED"
        meta["error"] = "Direct NCBI server timed out. For 10x faster results (~10s), select 'All Plant & Wheat Proteins (NCBI BLAST+ @ EBI — Fast)'."
    except Exception as exc:
        meta["status"] = "FAILED"
        meta["error"] = str(exc)
    finally:
        meta.pop("_proc", None)
        shutil.rmtree(tmp_dir, ignore_errors=True)


def submit_ncbi_remote_blast(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Submit an in-portal remote NCBI BLAST job (Fast EBI-NCBI BLAST+ or Direct NCBI -remote)."""
    raw_q = str(payload.get("query", "")).strip()
    if not raw_q:
        raise ValueError("Query sequence is empty.")

    query_fasta = _normalize_fasta(raw_q, default_prefix="Query")
    if len(query_fasta) > 40000:
        raise ValueError("Remote BLAST query is too large (>40 kb). Submit a single gene/protein sequence (<40 kb).")

    prog, db, auto_note = _resolve_program_and_db(
        str(payload.get("program", "auto")),
        str(payload.get("database", "ebi:uniprotkb_viridiplantae")),
        query_fasta,
    )
    db_info = NCBI_REMOTE_DATABASES[db]
    evalue = str(payload.get("evalue", "1e-3"))
    max_hits = max(5, min(50, int(payload.get("max_hits", 15))))
    org_key = str(payload.get("organism", "triticeae")).strip().lower()
    query_unit = "bp" if prog in ("blastn", "blastx", "tblastx") else "aa"

    # Track 1: Ultra-Fast EMBL-EBI hosted NCBI BLAST+ 2.16.0+ (~6–20s!)
    if db_info["backend"] == "ebi":
        stype = "dna" if query_unit == "bp" else "protein"
        form = urllib.parse.urlencode(
            {
                "email": "rustatlas.portal@gmail.com",
                "program": prog,
                "stype": stype,
                "database": db_info["ebi_db"],
                "exp": evalue,
                "alignments": str(max_hits),
                "scores": str(max_hits),
                "sequence": query_fasta,
            }
        ).encode("utf-8")
        req = urllib.request.Request(
            f"{EBI_BLAST_BASE}/run",
            data=form,
            headers={"User-Agent": USER_AGENT, "Content-Type": "application/x-www-form-urlencoded", "Accept": "text/plain"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=20) as resp:
            ebi_jid = resp.read().decode("utf-8").strip()

        meta: Dict[str, Any] = {
            "rid": ebi_jid,
            "backend": "ebi",
            "rtoe": 12,
            "program": prog,
            "database": db,
            "database_label": db_info["label"],
            "dbtype": db_info["dbtype"],
            "organism": org_key,
            "auto_note": auto_note,
            "query_unit": query_unit,
            "submitted_at": time.time(),
            "status": "WAITING",
            "result": None,
            "error": None,
        }
        REMOTE_JOBS[ebi_jid] = meta
        return {
            "rid": ebi_jid,
            "rtoe": 12,
            "program": prog,
            "database": db,
            "database_label": db_info["label"],
            "organism": org_key,
            "auto_note": auto_note,
            "status": "WAITING",
        }

    # Track 2: Direct NCBI Hosted Servers via native `blast+ -remote`
    entrez_q = NCBI_ENTREZ_ORGS.get(org_key, "")
    prog_bin = _resolve_bin(prog)
    tmp_dir = tempfile.mkdtemp(prefix="rustatlas_ncbiremote_")
    q_path = Path(tmp_dir) / "query.fa"
    q_path.write_text(query_fasta + "\n", encoding="utf-8")

    cmd = [
        prog_bin,
        "-remote",
        "-query", str(q_path),
        "-db", db,
        "-evalue", evalue,
        "-max_target_seqs", str(max_hits),
        "-outfmt", "15",
    ]
    if prog == "blastn":
        cmd.extend(["-task", "blastn"])
    if entrez_q:
        cmd.extend(["-entrez_query", entrez_q])

    rid = f"NCBI-{uuid.uuid4().hex[:10].upper()}"
    meta = {
        "rid": rid,
        "backend": "ncbi_cli",
        "rtoe": 60,
        "program": prog,
        "database": db,
        "database_label": db_info["label"],
        "dbtype": db_info["dbtype"],
        "organism": org_key,
        "entrez_query": entrez_q,
        "auto_note": auto_note,
        "query_unit": query_unit,
        "submitted_at": time.time(),
        "status": "WAITING",
        "result": None,
        "error": None,
    }
    REMOTE_JOBS[rid] = meta
    t = threading.Thread(target=_worker_run_ncbi_cli, args=(rid, cmd, tmp_dir), daemon=True)
    t.start()

    return {
        "rid": rid,
        "rtoe": 60,
        "program": prog,
        "database": db,
        "database_label": db_info["label"],
        "organism": org_key,
        "auto_note": auto_note,
        "status": "WAITING",
    }


def poll_ncbi_remote_blast(rid: str) -> Dict[str, Any]:
    """Poll status for either Fast EBI-NCBI BLAST+ or Direct NCBI `-remote` job."""
    clean_rid = rid.strip()
    meta = REMOTE_JOBS.get(clean_rid)
    if not meta:
        return {"rid": clean_rid, "status": "UNKNOWN", "error": f"Job '{clean_rid}' not found."}

    elapsed = round(time.time() - float(meta.get("submitted_at", time.time())), 1)

    if meta.get("backend") == "ebi":
        if meta.get("status") == "READY" and meta.get("result"):
            return {"rid": clean_rid, "status": "READY", "elapsed_s": elapsed, "result": meta["result"]}
        req = urllib.request.Request(
            f"{EBI_BLAST_BASE}/status/{urllib.parse.quote(clean_rid)}",
            headers={"User-Agent": USER_AGENT, "Accept": "text/plain"},
        )
        with urllib.request.urlopen(req, timeout=15) as resp:
            ebi_st = resp.read().decode("utf-8").strip().upper()
        if ebi_st in ("RUNNING", "QUEUED", "PENDING"):
            return {"rid": clean_rid, "status": "WAITING", "elapsed_s": elapsed, "rtoe": meta.get("rtoe", 12)}
        if ebi_st == "FINISHED":
            req_r = urllib.request.Request(
                f"{EBI_BLAST_BASE}/result/{urllib.parse.quote(clean_rid)}/json",
                headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
            )
            with urllib.request.urlopen(req_r, timeout=25) as resp_r:
                raw_j = json.loads(resp_r.read().decode("utf-8"))
            parsed = _parse_ebi_blast_json(raw_j, meta)
            meta["result"] = parsed
            meta["status"] = "READY"
            return {"rid": clean_rid, "status": "READY", "elapsed_s": elapsed, "result": parsed}
        meta["status"] = "FAILED"
        meta["error"] = f"EMBL-EBI NCBI BLAST+ returned status: {ebi_st}"
        return {"rid": clean_rid, "status": "FAILED", "elapsed_s": elapsed, "error": meta["error"]}

    # Direct NCBI `-remote` worker
    st = meta["status"]
    if st == "WAITING":
        return {"rid": clean_rid, "status": "WAITING", "elapsed_s": elapsed, "rtoe": meta.get("rtoe", 60)}
    if st == "READY":
        return {"rid": clean_rid, "status": "READY", "elapsed_s": elapsed, "result": meta["result"]}
    return {"rid": clean_rid, "status": "FAILED", "elapsed_s": elapsed, "error": meta.get("error", "Remote NCBI BLAST failed.")}
