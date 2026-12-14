"""
Module 3B: 3D Receptor-Effector Interface Analyzer & Rational Engineering Hotspot Mapper.

Parses PDB coordinate files (from AlphaFold3, Boltz-2, ColabFold, or experimental
cryo-EM resistosomes), identifies heavy-atom inter-chain contacts (< cutoff Å),
maps EMS loss-of-function or natural pathogen escape mutations onto the 3D interface,
and writes a publication-ready PyMOL visualization script (.pml).
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np
import pandas as pd


def _parse_pdb_atoms(pdb_path: str | Path) -> pd.DataFrame:
    """Parse ATOM records from a PDB file into a DataFrame."""
    rows = []
    with open(pdb_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            atom_name = line[12:16].strip()
            if atom_name.startswith("H"):
                continue  # heavy atoms only
            res_name = line[17:20].strip()
            chain_id = line[21].strip() or "A"
            res_seq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfactor = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 0.0
            rows.append(
                {
                    "chain": chain_id,
                    "res_seq": res_seq,
                    "res_name": res_name,
                    "atom": atom_name,
                    "x": x,
                    "y": y,
                    "z": z,
                    "plddt": bfactor,
                }
            )
    return pd.DataFrame(rows)


def analyze_complex_interface(
    pdb_path: str | Path,
    receptor_chain: str = "A",
    effector_chain: str = "B",
    distance_cutoff: float = 4.5,
    ems_mutations: List[int] | None = None,
    escape_mutations: List[int] | None = None,
    out_csv: str | Path | None = None,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """
    Compute heavy-atom receptor-effector interface contacts and annotate
    EMS receptor mutations and pathogen escape mutations.
    """
    atoms = _parse_pdb_atoms(pdb_path)
    rec = atoms[atoms["chain"] == receptor_chain].reset_index(drop=True)
    eff = atoms[atoms["chain"] == effector_chain].reset_index(drop=True)
    if rec.empty or eff.empty:
        raise ValueError(
            f"Missing atoms for chains '{receptor_chain}' ({len(rec)}) or '{effector_chain}' ({len(eff)})."
        )

    rec_xyz = rec[["x", "y", "z"]].to_numpy()
    eff_xyz = eff[["x", "y", "z"]].to_numpy()

    # Pairwise Euclidean distance matrix
    diff = rec_xyz[:, None, :] - eff_xyz[None, :, :]
    dist_mat = np.sqrt(np.sum(diff * diff, axis=-1))

    ri, ei = np.where(dist_mat <= distance_cutoff)
    ems_set: Set[int] = set(ems_mutations or [])
    esc_set: Set[int] = set(escape_mutations or [])

    pair_best: Dict[Tuple[int, int], Dict[str, object]] = {}
    for r_idx, e_idx in zip(ri, ei):
        d = float(dist_mat[r_idx, e_idx])
        r_res = int(rec.at[r_idx, "res_seq"])
        e_res = int(eff.at[e_idx, "res_seq"])
        key = (r_res, e_res)
        if key not in pair_best or d < pair_best[key]["min_dist_angstrom"]:
            pair_best[key] = {
                "receptor_chain": receptor_chain,
                "receptor_res": r_res,
                "receptor_aa": rec.at[r_idx, "res_name"],
                "receptor_plddt": round(float(rec.at[r_idx, "plddt"]), 1),
                "effector_chain": effector_chain,
                "effector_res": e_res,
                "effector_aa": eff.at[e_idx, "res_name"],
                "effector_plddt": round(float(eff.at[e_idx, "plddt"]), 1),
                "min_dist_angstrom": round(d, 3),
                "is_ems_lof_site": r_res in ems_set,
                "is_pathogen_escape_site": e_res in esc_set,
                "engineering_priority": (
                    "CRITICAL_ESCAPE_CONTACT"
                    if e_res in esc_set
                    else ("VALIDATED_EMS_CONTACT" if r_res in ems_set else ("TIGHT_CONTACT" if d <= 3.5 else "INTERFACE"))
                ),
            }

    contacts_df = pd.DataFrame(list(pair_best.values()))
    if not contacts_df.empty:
        contacts_df = contacts_df.sort_values("min_dist_angstrom").reset_index(drop=True)

    rec_interface_res = sorted(contacts_df["receptor_res"].unique().tolist()) if not contacts_df.empty else []
    eff_interface_res = sorted(contacts_df["effector_res"].unique().tolist()) if not contacts_df.empty else []

    summary = {
        "pdb_file": str(pdb_path),
        "n_residue_pairs": len(contacts_df),
        "receptor_interface_residues": rec_interface_res,
        "effector_interface_residues": eff_interface_res,
        "mean_interface_plddt": (
            round(float(contacts_df[["receptor_plddt", "effector_plddt"]].to_numpy().mean()), 2)
            if not contacts_df.empty
            else 0.0
        ),
        "ems_sites_at_interface": sorted(set(rec_interface_res) & ems_set),
        "escape_sites_at_interface": sorted(set(eff_interface_res) & esc_set),
        "recommended_redesign_targets": (
            sorted(contacts_df[contacts_df["is_pathogen_escape_site"]]["receptor_res"].unique().tolist())
            if not contacts_df.empty
            else []
        ),
    }

    if out_csv is not None:
        out_path = Path(out_csv)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        contacts_df.to_csv(out_path, index=False)

    return contacts_df, summary


def write_pymol_highlight_script(
    pdb_path: str | Path,
    summary: Dict[str, object],
    out_pml: str | Path,
    receptor_chain: str = "A",
    effector_chain: str = "B",
) -> Path:
    """Generate a publication-grade PyMOL .pml script highlighting R-Avr contacts & hotspots."""
    rec_res = "+".join(str(r) for r in summary.get("receptor_interface_residues", []))
    eff_res = "+".join(str(r) for r in summary.get("effector_interface_residues", []))
    redesign = "+".join(str(r) for r in summary.get("recommended_redesign_targets", []))
    ems_hits = "+".join(str(r) for r in summary.get("ems_sites_at_interface", []))

    lines = [
        "reinitialize",
        f"load {Path(pdb_path).resolve()}, complex",
        "bg_color white",
        "set ray_opaque_background, 0",
        "set cartoon_fancy_helices, 1",
        "hide everything",
        "show cartoon, complex",
        f"color slate, chain {receptor_chain}",
        f"color salmon, chain {effector_chain}",
    ]
    if rec_res:
        lines.append(f"select rec_interface, chain {receptor_chain} and resi {rec_res}")
        lines.append("show sticks, rec_interface")
        lines.append("color tv_blue, rec_interface")
    if eff_res:
        lines.append(f"select eff_interface, chain {effector_chain} and resi {eff_res}")
        lines.append("show sticks, eff_interface")
        lines.append("color firebrick, eff_interface")
    if redesign:
        lines.append(f"select redesign_targets, chain {receptor_chain} and resi {redesign}")
        lines.append("show spheres, redesign_targets and name CA")
        lines.append("color gold, redesign_targets")
    if ems_hits:
        lines.append(f"select ems_lof_sites, chain {receptor_chain} and resi {ems_hits}")
        lines.append("show spheres, ems_lof_sites and name CA")
        lines.append("color magenta, ems_lof_sites")
    lines.extend(["zoom complex", "orient complex"])

    out_path = Path(out_pml)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path
