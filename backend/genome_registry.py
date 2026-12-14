#!/usr/bin/env python3
"""
Rust Atlas Reference Genome Registry & Streaming NCBI BLAST+ Indexer.

Designed specifically for huge Triticeae genomes (e.g., 14.6 GB Chinese Spring
IWGSC RefSeq v2.1, 10+ Wheat Genomes, Zavitan wild emmer, Aegilops spp.):
  - Supports registering local `.fa` / `.fasta` / `.fna` / `.faa` AND `.gz` files
    by filesystem path (zero browser-upload bottleneck!).
  - Streams `.gz` directly into `makeblastdb` via `gzip -dc` so a 4.3 GB compressed
    wheat genome NEVER needs to be duplicated uncompressed on disk!
  - Uses `-max_file_sz 2GB` for multi-volume `.nal` indexing on >4 GB genomes.
  - Persists all registered databases in SQLite (`blast_databases`) and supports
    non-blocking background indexing jobs for the web portal UI.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import shutil
import sqlite3
import subprocess
import threading
import time
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "data" / "rust_atlas.sqlite"
USER_DB_DIR = ROOT / "data" / "blastdb" / "custom_genomes"
UPLOAD_FASTA_DIR = USER_DB_DIR / "uploaded_fastas"
CONDA_BIN = Path("/Users/apple/miniconda3/envs/wheat_pangenome/bin")

# In-memory background indexing job tracker
INDEX_JOBS: Dict[str, Dict[str, Any]] = {}


def _resolve_makeblastdb() -> str:
    cand = CONDA_BIN / "makeblastdb"
    if cand.exists():
        return str(cand)
    found = shutil.which("makeblastdb")
    if found:
        return found
    raise FileNotFoundError("NCBI BLAST+ `makeblastdb` binary not found.")


def ensure_registry_table() -> None:
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(str(DB_PATH)) as conn:
        conn.execute(
            """
            CREATE TABLE IF NOT EXISTS blast_databases (
                db_id TEXT PRIMARY KEY,
                display_name TEXT NOT NULL,
                species TEXT NOT NULL,
                ploidy TEXT DEFAULT '',
                tier TEXT NOT NULL,
                dbtype TEXT NOT NULL,
                db_prefix TEXT NOT NULL,
                source_path TEXT NOT NULL,
                file_size_mb REAL DEFAULT 0,
                seq_count INTEGER DEFAULT 0,
                status TEXT DEFAULT 'ready',
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
            """
        )
        conn.commit()


def list_registered_genomes() -> List[Dict[str, Any]]:
    ensure_registry_table()
    with sqlite3.connect(str(DB_PATH)) as conn:
        conn.row_factory = sqlite3.Row
        rows = conn.execute("SELECT * FROM blast_databases ORDER BY created_at DESC").fetchall()
        return [dict(r) for r in rows]


def get_registered_genome(db_id: str) -> Optional[Dict[str, Any]]:
    ensure_registry_table()
    with sqlite3.connect(str(DB_PATH)) as conn:
        conn.row_factory = sqlite3.Row
        row = conn.execute("SELECT * FROM blast_databases WHERE db_id = ?", (db_id,)).fetchone()
        return dict(row) if row else None


def delete_registered_genome(db_id: str) -> bool:
    ensure_registry_table()
    rec = get_registered_genome(db_id)
    if not rec:
        return False
    prefix = Path(rec["db_prefix"])
    if prefix.parent.exists() and str(USER_DB_DIR.resolve()) in str(prefix.resolve()):
        for f in prefix.parent.glob(f"{prefix.name}.*"):
            f.unlink(missing_ok=True)
    src = Path(rec["source_path"])
    if src.exists() and str(UPLOAD_FASTA_DIR.resolve()) in str(src.resolve()):
        src.unlink(missing_ok=True)
    with sqlite3.connect(str(DB_PATH)) as conn:
        conn.execute("DELETE FROM blast_databases WHERE db_id = ?", (db_id,))
        conn.commit()
    return True


def _sanitize_id(raw_id: str) -> str:
    clean = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_id.strip()).strip("_")
    if not clean:
        clean = f"genome_{uuid.uuid4().hex[:8]}"
    return clean


def _get_blastdb_seq_count(out_prefix: Path, combined_log: str) -> int:
    m = re.search(r"Added\s+([\d,]+)\s+sequences", combined_log)
    if m:
        return int(m.group(1).replace(",", ""))
    # Fallback to `blastdbcmd -info` (100% reliable across all NCBI BLAST+ versions)
    bcmd = CONDA_BIN / "blastdbcmd"
    exe = str(bcmd) if bcmd.exists() else shutil.which("blastdbcmd")
    if exe:
        p = subprocess.run([exe, "-db", str(out_prefix), "-info"], capture_output=True, text=True)
        m2 = re.search(r"([\d,]+)\s+sequences;", p.stdout + "\n" + p.stderr)
        if m2:
            return int(m2.group(1).replace(",", ""))
    return 0


def index_reference_genome(
    db_id: str,
    display_name: str,
    fasta_path: str | Path,
    tier: str = "cds",
    species: str = "Triticum aestivum",
    ploidy: str = "Hexaploid (AABBDD)",
) -> Dict[str, Any]:
    """
    Synchronously index a local FASTA (.fa/.fasta/.fna/.faa or .gz) with NCBI
    makeblastdb and register it in Rust Atlas's SQLite `blast_databases` table.
    """
    ensure_registry_table()
    tier = tier.strip().lower()
    tier = tier.strip().lower()
    if tier in ("protein", "pep", "proteome"):
        tier = "prot"
    if tier not in ("genome", "cds", "prot"):
        raise ValueError("tier must be one of: 'genome', 'cds', 'prot'")
    dbtype = "prot" if tier == "prot" else "nucl"

    src = Path(fasta_path).expanduser().resolve()
    if not src.is_file():
        raise FileNotFoundError(f"FASTA file not found: {src}")

    safe_id = _sanitize_id(db_id)
    USER_DB_DIR.mkdir(parents=True, exist_ok=True)
    out_prefix = USER_DB_DIR / safe_id
    makeblastdb = _resolve_makeblastdb()
    size_mb = round(src.stat().st_size / (1024 * 1024), 2)

    is_gz = src.suffix.lower() == ".gz"
    cmd = [
        makeblastdb,
        "-dbtype", dbtype,
        "-out", str(out_prefix),
        "-title", display_name,
        "-max_file_sz", "2GB",
    ]

    if is_gz:
        # Stream decompressed bytes directly into makeblastdb stdin (saves 15+ GB disk!)
        cmd.extend(["-in", "-"])
        gz_proc = subprocess.Popen(["gzip", "-dc", str(src)], stdout=subprocess.PIPE)
        mb_proc = subprocess.Popen(cmd, stdin=gz_proc.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        assert gz_proc.stdout is not None
        gz_proc.stdout.close()
        out_txt, err_txt = mb_proc.communicate()
        gz_proc.wait()
        if mb_proc.returncode != 0:
            raise RuntimeError(f"makeblastdb failed: {(err_txt or out_txt).strip()}")
        combined_log = (out_txt or "") + "\n" + (err_txt or "")
    else:
        cmd.extend(["-in", str(src)])
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"makeblastdb failed: {(res.stderr or res.stdout).strip()}")
        combined_log = (res.stdout or "") + "\n" + (res.stderr or "")

    seq_count = _get_blastdb_seq_count(out_prefix, combined_log)

    with sqlite3.connect(str(DB_PATH)) as conn:
        conn.execute(
            """
            INSERT OR REPLACE INTO blast_databases
            (db_id, display_name, species, ploidy, tier, dbtype, db_prefix, source_path, file_size_mb, seq_count, status)
            VALUES (?,?,?,?,?,?,?,?,?,?,?)
            """,
            (safe_id, display_name, species, ploidy, tier, dbtype, str(out_prefix), str(src), size_mb, seq_count, "ready"),
        )
        conn.commit()

    return {
        "db_id": safe_id,
        "display_name": display_name,
        "species": species,
        "ploidy": ploidy,
        "tier": tier,
        "dbtype": dbtype,
        "db_prefix": str(out_prefix),
        "source_path": str(src),
        "file_size_mb": size_mb,
        "seq_count": seq_count,
        "status": "ready",
    }


def start_background_indexing(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Start non-blocking background indexing (ideal for multi-GB wheat reference genomes)."""
    fasta_path = str(payload.get("fasta_path", "")).strip()
    display_name = str(payload.get("display_name", "")).strip()
    tier = str(payload.get("tier", "cds")).strip().lower()
    species = str(payload.get("species", "Triticum aestivum")).strip() or "Triticum aestivum"
    ploidy = str(payload.get("ploidy", "Hexaploid (AABBDD)")).strip() or "Hexaploid (AABBDD)"
    db_id = _sanitize_id(str(payload.get("db_id") or display_name or Path(fasta_path).stem))

    if not fasta_path:
        raise ValueError("Please provide the local filesystem path to your FASTA (.fa or .fa.gz) file.")
    src = Path(fasta_path).expanduser().resolve()
    if not src.is_file():
        raise FileNotFoundError(f"File not found on this machine: {src}")
    if not display_name:
        display_name = f"{src.stem} ({tier.upper()})"

    job_id = f"idx_{uuid.uuid4().hex[:10]}"
    INDEX_JOBS[job_id] = {
        "job_id": job_id,
        "db_id": db_id,
        "display_name": display_name,
        "status": "indexing",
        "started_at": time.time(),
        "error": None,
        "record": None,
    }

    def _worker():
        try:
            rec = index_reference_genome(
                db_id=db_id,
                display_name=display_name,
                fasta_path=src,
                tier=tier,
                species=species,
                ploidy=ploidy,
            )
            INDEX_JOBS[job_id]["status"] = "done"
            INDEX_JOBS[job_id]["record"] = rec
        except Exception as exc:
            INDEX_JOBS[job_id]["status"] = "failed"
            INDEX_JOBS[job_id]["error"] = str(exc)

    threading.Thread(target=_worker, daemon=True).start()
    return INDEX_JOBS[job_id]


def get_job_status(job_id: str) -> Optional[Dict[str, Any]]:
    return INDEX_JOBS.get(job_id)


def start_uploaded_reference_indexing(
    saved_fasta_path: Path,
    display_name: str = "",
    tier: str = "cds",
    species: str = "Triticum aestivum",
    ploidy: str = "Hexaploid (AABBDD)",
) -> Dict[str, Any]:
    """Validate an uploaded FASTA (.fa/.fasta/.fna/.gz) and start background makeblastdb indexing."""
    if not saved_fasta_path.is_file() or saved_fasta_path.stat().st_size == 0:
        raise ValueError("Uploaded FASTA file is empty.")

    # Quick sanity check that file starts with FASTA '>' (supports .gz and plain text)
    is_gz = saved_fasta_path.suffix.lower() == ".gz"
    try:
        if is_gz:
            with gzip.open(saved_fasta_path, "rt", encoding="utf-8", errors="ignore") as fh:
                head = fh.read(2048).lstrip()
        else:
            with saved_fasta_path.open("r", encoding="utf-8", errors="ignore") as fh:
                head = fh.read(2048).lstrip()
    except Exception as exc:
        saved_fasta_path.unlink(missing_ok=True)
        raise ValueError(f"Could not read uploaded FASTA file: {exc}") from exc

    if not head.startswith(">"):
        saved_fasta_path.unlink(missing_ok=True)
        raise ValueError("Uploaded file does not appear to be valid FASTA format (must start with '>').")

    stem_clean = re.sub(r"\.(fa|fasta|fna|faa|pep|cds|txt)(\.gz)?$", "", saved_fasta_path.name, flags=re.IGNORECASE)
    if not display_name.strip():
        tag = "Proteome" if tier in ("prot", "protein", "pep") else "Ref FASTA"
        display_name = f"{stem_clean} ({tag})"

    return start_background_indexing(
        {
            "db_id": _sanitize_id(f"sifi_{stem_clean}_{uuid.uuid4().hex[:5]}"),
            "display_name": display_name.strip(),
            "fasta_path": str(saved_fasta_path),
            "tier": tier,
            "species": species,
            "ploidy": ploidy,
        }
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Register and BLAST-index a wheat/crop reference genome into Rust Atlas")
    parser.add_argument("--id", required=True, help="Short unique DB ID (e.g., CS_RefSeq_v2.1_CDS)")
    parser.add_argument("--name", required=True, help="Display name (e.g., 'Chinese Spring IWGSC RefSeq v2.1 (CDS)')")
    parser.add_argument("--fasta", required=True, help="Path to local FASTA or .fa.gz file")
    parser.add_argument("--tier", required=True, choices=["genome", "cds", "prot"], help="Sequence tier")
    parser.add_argument("--species", default="Triticum aestivum")
    parser.add_argument("--ploidy", default="Hexaploid (AABBDD)")
    args = parser.parse_args()

    rec = index_reference_genome(
        db_id=args.id,
        display_name=args.name,
        fasta_path=args.fasta,
        tier=args.tier,
        species=args.species,
        ploidy=args.ploidy,
    )
    print(json.dumps(rec, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
