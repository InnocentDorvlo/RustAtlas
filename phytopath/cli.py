"""
PhytoPathKit Unified Command-Line Interface (`phytopath`).

Usage examples:
  python -m phytopath rgene scan --fasta proteins.fa --out receptors.csv
  python -m phytopath rgene rank-ems --variants mutants.csv --out ranked.csv
  python -m phytopath effector profile --fasta pathogen.fa --kingdom auto --out eff.csv
  python -m phytopath effector avr-gwas --geno iso_geno.csv --pheno iso_vir.csv --out avr.csv
  python -m phytopath struct cofold-prep --receptors r.fa --effectors e.fa --out jobs/
  python -m phytopath struct interface --pdb complex.pdb --out contacts.csv --pml view.pml
  python -m phytopath pan pav --matrix pav.csv --out pan_out/
  python -m phytopath pan drag --blocks blocks.csv --chrom 4AL --pos-mb 610 --out drag.csv
  python -m phytopath pheno leaf --image leaf.png --mode rust --overlay qc.png
  python -m phytopath pheno audpc --progress disease_progress.csv --out audpc.csv
  python -m phytopath pheno dual-rnaseq --host host.csv --pathogen path.csv --out edges.csv
  python -m phytopath breed stack --meta meta.csv --haps haps.csv --n-parents 4 --out stack_out/
  python -m phytopath breed durability --ploidy dikaryon --seasons 20 --out sim_out/
  python -m phytopath breed markers --targets targets.csv --out markers.csv
"""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .rgene_hunt import scan_immune_receptors, rank_ems_candidates
from .effectorscope import profile_effectors, run_avr_gwas
from .immunostruct import batch_cofold_screen, analyze_complex_interface, write_pymol_highlight_script
from .panresist import analyze_pangenome_pav, profile_introgression_drag
from .phenopath import (
    quantify_leaf_disease,
    compute_audpc,
    compute_virulence_diversity,
    analyze_heat_immunity_sensitivity,
    analyze_dual_rnaseq_crosstalk,
)
from .durablestack import (
    optimize_durable_stack,
    simulate_resistance_durability,
    design_diagnostic_markers,
)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="phytopath",
        description="PhytoPathKit: Broad-Crop Molecular Plant Pathology & Durable Resistance Toolkit",
    )
    p.add_argument("--version", action="version", version=f"PhytoPathKit {__version__}")
    sub = p.add_subparsers(dest="module", required=True)

    # --- Module 1: rgene ---
    rg = sub.add_parser("rgene", help="Module 1: Host R-Gene & Immune Receptor Discovery")
    rg_sub = rg.add_subparsers(dest="cmd", required=True)

    rg_scan = rg_sub.add_parser("scan", help="Scan FASTA for CNL/TNL/RNL/NLR-ID/WTK/RLK/RLP")
    rg_scan.add_argument("--fasta", required=True)
    rg_scan.add_argument("--out", default=None)
    rg_scan.add_argument("--all", action="store_true", help="Include non-receptors in output")

    rg_ems = rg_sub.add_parser("rank-ems", help="Rank causal R-genes from MutRNA-Seq / MutRenSeq EMS variants")
    rg_ems.add_argument("--variants", required=True)
    rg_ems.add_argument("--total-mutants", type=int, default=None)
    rg_ems.add_argument("--out", default=None)

    # --- Module 2: effector ---
    ef = sub.add_parser("effector", help="Module 2: Pathogen Effectoromics & Avr Discovery")
    ef_sub = ef.add_subparsers(dest="cmd", required=True)

    ef_prof = ef_sub.add_parser("profile", help="Profile fungal/oomycete/bacterial effectors")
    ef_prof.add_argument("--fasta", required=True)
    ef_prof.add_argument("--kingdom", default="auto", choices=["auto", "fungal", "oomycete", "bacterial"])
    ef_prof.add_argument("--out", default=None)

    ef_gwas = ef_sub.add_parser("avr-gwas", help="Dikaryon/haploid pathogen Avr-virulence association")
    ef_gwas.add_argument("--geno", required=True)
    ef_gwas.add_argument("--pheno", required=True)
    ef_gwas.add_argument("--mode", default="dikaryon_recessive_virulence", choices=["dikaryon_recessive_virulence", "haploid_binary", "additive"])
    ef_gwas.add_argument("--out", default=None)

    # --- Module 3: struct ---
    st = sub.add_parser("struct", help="Module 3: 3D Structural Immunity & R-Gene Engineering")
    st_sub = st.add_subparsers(dest="cmd", required=True)

    st_prep = st_sub.add_parser("cofold-prep", help="Generate Boltz-2 YAML + AlphaFold3 JSON batch screening jobs")
    st_prep.add_argument("--receptors", required=True)
    st_prep.add_argument("--effectors", required=True)
    st_prep.add_argument("--out", required=True)
    st_prep.add_argument("--oligomer-copies", type=int, default=1)
    st_prep.add_argument("--no-atp", action="store_true")

    st_int = st_sub.add_parser("interface", help="Analyze 3D R-Avr contacts, EMS/escape sites & emit PyMOL script")
    st_int.add_argument("--pdb", required=True)
    st_int.add_argument("--rec-chain", default="A")
    st_int.add_argument("--eff-chain", default="B")
    st_int.add_argument("--cutoff", type=float, default=4.5)
    st_int.add_argument("--ems", default="", help="Comma-separated receptor EMS residue numbers")
    st_int.add_argument("--escape", default="", help="Comma-separated effector escape residue numbers")
    st_int.add_argument("--out", default=None)
    st_int.add_argument("--pml", default=None)

    # --- Module 4: pan ---
    pn = sub.add_parser("pan", help="Module 4: Super-Pangenome PAV & Introgression Dissection")
    pn_sub = pn.add_subparsers(dest="cmd", required=True)

    pn_pav = pn_sub.add_parser("pav", help="Core/Soft-core/Shell/Cloud partitioning & Heaps' law fit")
    pn_pav.add_argument("--matrix", required=True)
    pn_pav.add_argument("--id-col", default="locus_id")
    pn_pav.add_argument("--n-boot", type=int, default=100)
    pn_pav.add_argument("--out", default=None)

    pn_drag = pn_sub.add_parser("drag", help="Alien introgression breakpoint & Introgression Fitness Index")
    pn_drag.add_argument("--blocks", required=True)
    pn_drag.add_argument("--chrom", required=True)
    pn_drag.add_argument("--pos-mb", type=float, required=True)
    pn_drag.add_argument("--out", default=None)

    # --- Module 5: pheno ---
    ph = sub.add_parser("pheno", help="Module 5: Quantitative Phenotyping, Epidemiology & Dual RNA-seq")
    ph_sub = ph.add_subparsers(dest="cmd", required=True)

    ph_leaf = ph_sub.add_parser("leaf", help="Quantify leaf disease severity & pustule count from image")
    ph_leaf.add_argument("--image", required=True)
    ph_leaf.add_argument("--mode", default="rust", choices=["rust", "mildew", "necrosis", "dab_stain", "trypan_blue"])
    ph_leaf.add_argument("--overlay", default=None)

    ph_audpc = ph_sub.add_parser("audpc", help="Compute AUDPC, rAUDPC, logistic infection rate & heat sensitivity")
    ph_audpc.add_argument("--progress", required=True)
    ph_audpc.add_argument("--out", default=None)
    ph_audpc.add_argument("--heat-stress-env", default=None)
    ph_audpc.add_argument("--control-env", default="Control_20C")

    ph_vir = ph_sub.add_parser("virulence", help="Analyze pathogen race virulence complexity & R-gene efficacy")
    ph_vir.add_argument("--differential", required=True)

    ph_dual = ph_sub.add_parser("dual-rnaseq", help="Host-pathogen Dual RNA-seq crosstalk profiler")
    ph_dual.add_argument("--host", required=True)
    ph_dual.add_argument("--pathogen", required=True)
    ph_dual.add_argument("--min-r", type=float, default=0.70)
    ph_dual.add_argument("--out", default=None)

    # --- Module 6: breed ---
    br = sub.add_parser("breed", help="Module 6: Pathogen-Informed Durable Resistance Stacking & Markers")
    br_sub = br.add_subparsers(dest="cmd", required=True)

    br_stack = br_sub.add_parser("stack", help="Optimize durable multi-class R + APR founder panel (GA)")
    br_stack.add_argument("--meta", required=True)
    br_stack.add_argument("--haps", required=True)
    br_stack.add_argument("--n-parents", type=int, default=4)
    br_stack.add_argument("--out", default=None)

    br_dur = br_sub.add_parser("durability", help="Simulate resistance durability under pathogen co-evolution")
    br_dur.add_argument("--ploidy", default="dikaryon", choices=["dikaryon", "haploid"])
    br_dur.add_argument("--seasons", type=int, default=20)
    br_dur.add_argument("--replicates", type=int, default=40)
    br_dur.add_argument("--out", default=None)

    br_mk = br_sub.add_parser("markers", help="Design polyploid-aware KASP / PAV / InDel diagnostic markers")
    br_mk.add_argument("--targets", required=True)
    br_mk.add_argument("--out", default=None)

    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.module == "rgene":
        if args.cmd == "scan":
            df = scan_immune_receptors(args.fasta, out_csv=args.out, include_non_receptors=args.all)
            print(df.to_string(index=False))
        elif args.cmd == "rank-ems":
            df = rank_ems_candidates(args.variants, total_mutants=args.total_mutants, out_csv=args.out)
            print(df.head(15).to_string(index=False))

    elif args.module == "effector":
        if args.cmd == "profile":
            df = profile_effectors(args.fasta, kingdom=args.kingdom, out_csv=args.out)
            print(df.to_string(index=False))
        elif args.cmd == "avr-gwas":
            df = run_avr_gwas(args.geno, args.pheno, ploidy_mode=args.mode, out_csv=args.out)
            print(df.head(15).to_string(index=False))

    elif args.module == "struct":
        if args.cmd == "cofold-prep":
            manifest = batch_cofold_screen(
                args.receptors,
                args.effectors,
                args.out,
                include_atp=not args.no_atp,
                oligomer_copies=args.oligomer_copies,
            )
            print(json.dumps({"jobs_created": len(manifest), "sample": manifest[:3]}, indent=2))
        elif args.cmd == "interface":
            ems = [int(x) for x in args.ems.split(",") if x.strip()]
            esc = [int(x) for x in args.escape.split(",") if x.strip()]
            _, summary = analyze_complex_interface(
                args.pdb,
                receptor_chain=args.rec_chain,
                effector_chain=args.eff_chain,
                distance_cutoff=args.cutoff,
                ems_mutations=ems,
                escape_mutations=esc,
                out_csv=args.out,
            )
            if args.pml:
                write_pymol_highlight_script(args.pdb, summary, args.pml, args.rec_chain, args.eff_chain)
            print(json.dumps(summary, indent=2))

    elif args.module == "pan":
        if args.cmd == "pav":
            _, summary = analyze_pangenome_pav(args.matrix, id_col=args.id_col, n_boot=args.n_boot, out_dir=args.out)
            print(json.dumps(summary, indent=2))
        elif args.cmd == "drag":
            df = profile_introgression_drag(args.blocks, args.chrom, args.pos_mb, out_csv=args.out)
            print(df.to_string(index=False))

    elif args.module == "pheno":
        if args.cmd == "leaf":
            res = quantify_leaf_disease(args.image, mode=args.mode, overlay_out=args.overlay)
            print(json.dumps(res, indent=2))
        elif args.cmd == "audpc":
            df = compute_audpc(args.progress, out_csv=args.out)
            print(df.to_string(index=False))
            if args.heat_stress_env:
                hs = analyze_heat_immunity_sensitivity(df, control_env=args.control_env, stress_env=args.heat_stress_env)
                print("\n--- Heat/Stress-Immunity Sensitivity ---")
                print(hs.to_string(index=False))
        elif args.cmd == "virulence":
            r_eff, summary = compute_virulence_diversity(args.differential)
            print(r_eff.to_string(index=False))
            print("\n" + json.dumps(summary, indent=2))
        elif args.cmd == "dual-rnaseq":
            edges, mods = analyze_dual_rnaseq_crosstalk(args.host, args.pathogen, min_abs_r=args.min_r, out_csv=args.out)
            print(edges.head(15).to_string(index=False))
            print("\n--- Host Module Z-Score Trajectory ---")
            print(mods.to_string(index=False))

    elif args.module == "breed":
        if args.cmd == "stack":
            _, summary = optimize_durable_stack(args.meta, args.haps, n_parents=args.n_parents, out_dir=args.out)
            print(json.dumps(summary, indent=2))
        elif args.cmd == "durability":
            _, summary_df = simulate_resistance_durability(
                n_seasons=args.seasons,
                n_replicates=args.replicates,
                pathogen_ploidy=args.ploidy,
                out_dir=args.out,
            )
            print(summary_df.to_string(index=False))
        elif args.cmd == "markers":
            df = design_diagnostic_markers(args.targets, out_csv=args.out)
            print(df.to_string(index=False))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
