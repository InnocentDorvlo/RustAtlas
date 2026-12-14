"""
Module 3A: AlphaFold3 & Boltz-2 Input Generator for Plant Immunity Co-Folding.

Generates ready-to-run structural prediction inputs for:
  1. High-throughput Receptor (NLR / WTK / RLK) x Effector interaction screening
  2. CNL Pentameric Resistosome (5x CNL + 5x ATP/dATP + 5x Mg2+) or TNL Tetramer modeling
  3. Paired Sensor + Helper NLR heterocomplexes
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

from ..rgene_hunt.nlr_wtk_scanner import parse_fasta


def generate_boltz2_yaml(
    chains: List[Dict[str, object]],
    out_yaml: str | Path,
) -> Path:
    """
    Write a Boltz-2 YAML specification without requiring PyYAML.

    Each item in `chains` is a dict:
      - {"type": "protein", "id": "A", "sequence": "M..."}
      - {"type": "ligand", "id": "L", "ccd": "ATP"} or {"smiles": "..."}
    """
    lines = ["version: 1", "sequences:"]
    for item in chains:
        ctype = item["type"]
        cid = item["id"]
        if ctype == "protein":
            lines.append("  - protein:")
            lines.append(f"      id: {cid}")
            lines.append(f"      sequence: {item['sequence']}")
        elif ctype == "ligand":
            lines.append("  - ligand:")
            lines.append(f"      id: {cid}")
            if "ccd" in item:
                lines.append(f"      ccd: {item['ccd']}")
            elif "smiles" in item:
                lines.append(f"      smiles: '{item['smiles']}'")
    out_path = Path(out_yaml)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def generate_af3_json(
    job_name: str,
    chains: List[Dict[str, object]],
    out_json: str | Path,
    model_seeds: List[int] | None = None,
) -> Path:
    """Write an AlphaFold 3 JSON job specification."""
    sequences = []
    for item in chains:
        if item["type"] == "protein":
            sequences.append(
                {
                    "protein": {
                        "id": item["id"],
                        "sequence": item["sequence"],
                    }
                }
            )
        elif item["type"] == "ligand":
            lig_spec: Dict[str, object] = {"id": item["id"]}
            if "ccd" in item:
                lig_spec["ccdCodes"] = [item["ccd"]]
            elif "smiles" in item:
                lig_spec["smiles"] = item["smiles"]
            sequences.append({"ligand": lig_spec})

    payload = {
        "name": job_name,
        "modelSeeds": model_seeds or [1, 2, 3],
        "sequences": sequences,
        "dialect": "alphafold3",
        "version": 1,
    }
    out_path = Path(out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return out_path


def batch_cofold_screen(
    receptors_fasta: str | Path,
    effectors_fasta: str | Path,
    out_dir: str | Path,
    include_atp: bool = True,
    oligomer_copies: int = 1,
) -> List[Dict[str, str]]:
    """
    Generate paired Boltz-2 YAML + AlphaFold3 JSON jobs for all Receptor x Effector pairs.
    Set `oligomer_copies=5` for CNL resistosome pentamers or `4` for TNL tetramers.
    """
    receptors = parse_fasta(receptors_fasta)
    effectors = parse_fasta(effectors_fasta)
    out_root = Path(out_dir)
    out_root.mkdir(parents=True, exist_ok=True)

    manifest: List[Dict[str, str]] = []
    chain_letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

    for r_id, r_seq in receptors.items():
        for e_id, e_seq in effectors.items():
            job_name = f"{r_id}__x__{e_id}"
            chains: List[Dict[str, object]] = []
            idx = 0
            for _ in range(oligomer_copies):
                chains.append({"type": "protein", "id": chain_letters[idx], "sequence": r_seq})
                idx += 1
            chains.append({"type": "protein", "id": chain_letters[idx], "sequence": e_seq})
            idx += 1
            if include_atp:
                for _ in range(oligomer_copies):
                    chains.append({"type": "ligand", "id": chain_letters[idx], "ccd": "ATP"})
                    idx += 1

            yaml_path = generate_boltz2_yaml(chains, out_root / "boltz2" / f"{job_name}.yaml")
            json_path = generate_af3_json(job_name, chains, out_root / "af3" / f"{job_name}.json")
            manifest.append(
                {
                    "job_name": job_name,
                    "receptor_id": r_id,
                    "effector_id": e_id,
                    "boltz2_yaml": str(yaml_path),
                    "af3_json": str(json_path),
                }
            )
    return manifest
