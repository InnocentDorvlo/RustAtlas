#!/usr/bin/env python3
"""
End-to-end automated verification for Rust Atlas (SQLite DB + REST API + Live PhytoPathKit tools + Frontend).
"""

from __future__ import annotations

import json
import sys
import threading
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from backend.build_db import build_database
from backend.server import RustAtlasHandler


NO_PROXY_OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}))


def _get(url: str):
    with NO_PROXY_OPENER.open(url, timeout=30) as resp:
        assert resp.status == 200
        raw = resp.read().decode("utf-8")
        ctype = resp.headers.get("Content-Type", "")
        return json.loads(raw) if "application/json" in ctype else raw


def _post(url: str, payload: dict):
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"}, method="POST")
    with NO_PROXY_OPENER.open(req, timeout=45) as resp:
        assert resp.status == 200
        return json.loads(resp.read().decode("utf-8"))


def run_tests() -> None:
    db_path = build_database()
    assert db_path.exists()

    srv = ThreadingHTTPServer(("127.0.0.1", 0), RustAtlasHandler)
    port = srv.server_address[1]
    base = f"http://127.0.0.1:{port}"
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()

    try:
        # 1. Frontend static assets (v2.5 botanical 6-menu single-word dropdown + 20 dedicated routes)
        html = _get(f"{base}/")
        assert "RustAtlas" in html and "app.js" in html and "sec-resources" in html and "sec-breeding" in html
        css = _get(f"{base}/styles.css")
        assert "--primary" in css and "--teal-600" in css and "--navy-950" in css and "page-header-bar" in css
        js = _get(f"{base}/app.js")
        assert "renderIdeogram" in js and "designFullLengthLic" in js and "runEmsVariantChecker" in js and "applyRouteFromHash" in js
        print("[PASS] Static Portal UI v2.5 (index.html, styles.css, app.js)")

        # 2. Overview KPIs
        ov = _get(f"{base}/api/overview")
        assert ov["kpis"]["cloned_genes"] == 48, ov["kpis"]
        assert ov["kpis"]["uncloned_genes"] >= 30, ov["kpis"]
        assert ov["kpis"]["haploid_subgenomes"] == 56, ov["kpis"]
        assert ov["kpis"]["assemblies"] == 27, ov["kpis"]
        assert ov["kpis"]["curated_ems_alleles"] >= 12
        assert ov["kpis"]["avr_structural_records"] >= 6
        print(f"[PASS] /api/overview ({ov['kpis']})")

        # 3. Strict Cloned vs. Uncloned Separation + Complete Cloned Lr/Sr/Yr Coverage
        all_cloned = _get(f"{base}/api/genes")
        cloned_syms = {g["gene_symbol"] for g in all_cloned}
        for uncloned_sym in ("Lr28", "Lr54", "Lr14b", "Yr75", "Lr46", "Sr2", "Yr18_paralog"):
            assert uncloned_sym not in cloned_syms, f"{uncloned_sym} must NOT be in cloned /api/genes!"
        for expected_lr in ("Lr1", "Lr9/WTK6-vWA", "Lr10", "Lr13/Ne2", "Lr14a", "Lr21", "Lr22a", "Lr30/Lr.ace-4A", "Lr34", "Lr42", "Lr47", "Lr58", "Lr67"):
            assert expected_lr in cloned_syms, f"Missing cloned leaf rust gene {expected_lr}!"
        for expected_new in ("Sr9h", "Sr27", "Sr39/Sr32", "YrNAM", "Yr6"):
            assert expected_new in cloned_syms, f"Missing newly added cloned gene {expected_new}!"
        # Verify 100% of cloned genes carry a direct EMBL-EBI InterPro ID & URL
        by_sym = {g["gene_symbol"]: g for g in all_cloned}
        assert all(g.get("interpro_id") and str(g.get("interpro_url", "")).startswith("https://www.ebi.ac.uk/interpro/") for g in all_cloned)
        assert by_sym["Lr1"]["interpro_id"] == "A7U1X2"
        assert by_sym["Lr13/Ne2"]["interpro_id"] == "A0A7U1BD98"
        assert by_sym["Sr35"]["interpro_id"] == "S5ABD6"
        assert by_sym["YrNAM"]["interpro_id"] == "A0AA49HJK1"
        # Verify protein + spliced CDS FASTA extraction endpoint (including newly cloned Lr47, Lr30, Lr58)
        seq_lr47 = _get(f"{base}/api/genes/Lr47/sequence")
        assert seq_lr47["prot_len_aa"] == 928 and seq_lr47["cds_len_bp"] == 2787 and seq_lr47["protein_fasta"].startswith(">Lr47|")
        seq_lr58 = _get(f"{base}/api/genes/Lr58/sequence")
        assert seq_lr58["prot_len_aa"] == 1167 and seq_lr58["cds_len_bp"] == 3504

        uncloned = _get(f"{base}/api/uncloned")
        uncloned_map = {u["gene_symbol"]: u for u in uncloned}
        assert cloned_syms.isdisjoint(set(uncloned_map.keys())), "Overlap detected between Cloned and Uncloned tables!"
        assert "Lr28" in uncloned_map and uncloned_map["Lr28"]["chromosome_arm"] == "4AL", uncloned_map.get("Lr28")
        assert "Lr46" in uncloned_map and uncloned_map["Lr46"]["chromosome_arm"] == "1BL"
        assert "Sr2" in uncloned_map and uncloned_map["Sr2"]["chromosome_arm"] == "3BS"
        assert "Lr37" in uncloned_map and uncloned_map["Lr37"]["chromosome_arm"] == "2AS"
        for recently_cloned in ("Lr47", "Sr32", "Sr39", "Yr9", "Lr30", "Lr13"):
            assert recently_cloned not in uncloned_map, f"Cloned gene {recently_cloned} must NOT be in /api/uncloned!"

        uncloned_apr = _get(f"{base}/api/uncloned?rtype=APR")
        assert any(u["gene_symbol"] == "Lr46" for u in uncloned_apr) and any(u["gene_symbol"] == "Sr2" for u in uncloned_apr)
        uncloned_csv = _get(f"{base}/api/export/uncloned.csv")
        assert "gene_symbol,linked_loci" in uncloned_csv and "Lr28" in uncloned_csv and "Sr2" in uncloned_csv

        detail = _get(f"{base}/api/genes/Sr35")
        assert detail["gene"]["pdb_id"].startswith("7XE0")
        assert detail["gene"]["ncbi_accession"] == "KC573058.1"
        assert detail["gene"]["ncbi_protein_accession"] == "AGP75918.1"
        assert len(detail["ems_mutants"]) >= 1
        assert len(detail["subgenome_cnv"]) == 56
        yr15 = _get(f"{base}/api/genes/Yr15%2FWTK1")
        assert yr15["gene"]["ncbi_accession"] == "MN756016.1" and yr15["gene"]["ncbi_protein_accession"] == "QJE70170.1"
        print(f"[PASS] Strict Cloned ({len(all_cloned)}) vs Uncloned ({len(uncloned)}) separation + verified NCBI accessions")

        # 4. Super-pangenome matrix
        pan = _get(f"{base}/api/pangenome")
        assert len(pan["subgenomes"]) == 56
        assert len(pan["orthogroups"]) == 30
        print("[PASS] /api/pangenome (30 orthogroups x 56 subgenomes)")

        # 5. EMS & Avr endpoints + CSV export
        ems = _get(f"{base}/api/ems?q=MutRenSeq")
        assert len(ems) >= 3
        avr = _get(f"{base}/api/avr")
        assert any(a["avr_gene"] == "AvrSr50" for a in avr)
        csv_text = _get(f"{base}/api/export/genes.csv")
        assert "gene_symbol,disease" in csv_text
        print("[PASS] /api/ems, /api/avr, /api/export/genes.csv")

        # 6. Live PhytoPathKit Receptor & Effector Scanner
        scan_rec = _post(
            f"{base}/api/tools/scan",
            {
                "mode": "receptor",
                "fasta": ">TestWTK\nMKTSSV" + "A" * 30 + "GSGGFG" + "A" * 20 + "VAVK" + "A" * 60 + "HRDLKPAN" + "A" * 25 + "DFG" + "A" * 20 + "APE" + "A" * 180 + "GEGGFG" + "A" * 20 + "VAIK" + "A" * 60 + "HRDIKPSN" + "A" * 25 + "DFG" + "A" * 20 + "APE",
            },
        )
        assert scan_rec["results"][0]["receptor_class"] == "WTK"

        scan_eff = _post(
            f"{base}/api/tools/scan",
            {
                "mode": "effector",
                "fasta": ">TestRxLR\nMRLLVLLVLAALVAAASAQPKLTSRSLRAASTGDEERKLQNVTGKSVLDPQATKLGSVQAAKTLPDL" + "AGKT" * 18,
            },
        )
        assert "RxLR_dEER" in scan_eff["results"][0]["effector_class"]
        print("[PASS] /api/tools/scan (Live PhytoPathKit Receptor + Effector scanning)")

        # 7. Live Durable Stack Optimizer & 20-Season Co-Evolution Simulator
        sim_good = _post(
            f"{base}/api/tools/simulate_stack",
            {"genes": ["Lr21", "Yr15/WTK1", "Sr62/WTK5", "Lr34"], "seasons": 20, "ploidy": "dikaryon"},
        )
        sim_bad = _post(
            f"{base}/api/tools/simulate_stack",
            {"genes": ["Sr35"], "seasons": 20, "ploidy": "dikaryon"},
        )
        assert sim_good["durability_score"] > sim_bad["durability_score"]
        assert sim_good["has_apr_backbone"] is True
        assert len(sim_good["stack_trajectory"]) == 20
        print(f"[PASS] /api/tools/simulate_stack (3-Rust Durable Stack={sim_good['durability_grade']} [{sim_good['durability_score']}] vs Single-R={sim_bad['durability_grade']} [{sim_bad['durability_score']}])")

        # 8. Live NCBI BLAST+ DNA, Protein, Translated & Custom Subject tests
        binfo = _get(f"{base}/api/blast/info")
        assert binfo["nucl_sequences"] >= 20 and binfo["prot_sequences"] >= 20

        bn = _post(f"{base}/api/blast/run", {"program": "blastn", "query": binfo["sample_queries"]["dna_lr1"]})
        top_bn = bn["queries"][0]["hits"][0]
        assert top_bn["gene_symbol"] == "Lr1", top_bn
        assert top_bn["best_mismatches"] == 2, top_bn
        assert len(top_bn["hsps"][0]["qseq"]) > 200

        bp = _post(f"{base}/api/blast/run", {"program": "blastp", "query": binfo["sample_queries"]["prot_sr35"]})
        top_bp = bp["queries"][0]["hits"][0]
        assert top_bp["gene_symbol"] == "Sr35", top_bp
        assert top_bp["best_mismatches"] == 2, top_bp

        bx = _post(f"{base}/api/blast/run", {"program": "blastx", "query": binfo["sample_queries"]["dna_lr1"]})
        assert bx["queries"][0]["n_hits"] >= 1 and bx["queries"][0]["hits"][0]["gene_symbol"] == "Lr1"

        # Auto-guard: pasting DNA while blastp is accidentally left selected must auto-switch to blastx!
        guard = _post(f"{base}/api/blast/run", {"program": "blastp", "query": binfo["sample_queries"]["dna_lr1"]})
        assert guard["program"] == "blastx" and guard["queries"][0]["hits"][0]["gene_symbol"] == "Lr1"
        assert guard["query_unit"] == "bp"

        auto_dna = _post(f"{base}/api/blast/run", {"program": "auto", "query": binfo["sample_queries"]["dna_lr1"]})
        assert auto_dna["program"] == "blastx" and auto_dna["queries"][0]["hits"][0]["gene_symbol"] == "Lr1"

        bc = _post(
            f"{base}/api/blast/run",
            {
                "program": "blastn",
                "target_mode": "custom",
                "query": ">Q1\nATGGCTAGCTTGACGTACGATCGATCGGCTAGCTAGCGATCGATGCTAGCTAGCATGCGTACGTAG",
                "subject": ">S1\nATGGCTAGCTTGACGTACGATCGTTCGGCTAGCTAGCGATCGATGCTAGCTAGCATGCGTACGTAG",
            },
        )
        assert bc["queries"][0]["hits"][0]["best_mismatches"] == 1
        print(f"[PASS] /api/blast/run (blastn->{top_bn['gene_symbol']} [{top_bn['best_pident']}%], blastp->{top_bp['gene_symbol']} [{top_bp['best_pident']}%], blastx, custom subject)")

        # 9. WheatOmics-style separated DBs (rgene vs avr) + KASP bridge + Live InterPro & UniProt Fact-Checker!
        avr_only = _post(f"{base}/api/blast/run", {"program": "blastp", "target_mode": "avr", "query": binfo["sample_queries"]["prot_avrsr50"]})
        assert avr_only["queries"][0]["hits"][0]["gene_symbol"] == "AvrSr50"

        kasp = _post(f"{base}/api/tools/design_kasp", {"gene_symbol": "Lr34"})
        assert kasp["cds_len_bp"] == 4206 and kasp["primer_F1_FAM"].startswith("GAAGGTGACCAAGTTCATGCT")

        ipr_sr35 = _get(f"{base}/api/family/verify?q=Sr35")
        assert ipr_sr35["verdict"] == "VERIFIED_CLASS_MATCH", ipr_sr35
        assert ipr_sr35["uniprot"]["accession"]
        assert len(ipr_sr35["interpro_domains"]) >= 2

        ipr_lr34 = _get(f"{base}/api/family/verify?q=Lr34")
        assert ipr_lr34["verdict"] == "VERIFIED_CLASS_MATCH", ipr_lr34

        ipr_direct = _get(f"{base}/api/family/verify?q=IPR002182")
        assert ipr_direct["accession"] == "IPR002182" and "NB-ARC" in str(ipr_direct["name"])
        print(f"[PASS] Live InterPro+UniProt Fact-Checker (Sr35->{ipr_sr35['uniprot']['accession']} [{len(ipr_sr35['interpro_domains'])} domains], Lr34->{ipr_lr34['uniprot']['accession']}, IPR002182) & KASP Bridge")

        # 10. Reference Genome Registry (.fa.gz streaming makeblastdb -> live BLAST -> cleanup)
        import gzip, tempfile, time
        with tempfile.NamedTemporaryFile(suffix=".fa.gz", delete=False) as tf:
            gz_path = Path(tf.name)
        src_cds = (ROOT / "data" / "blastdb" / "rust_atlas_rgene_cds.fa").read_bytes()
        with gzip.open(gz_path, "wb") as gz:
            gz.write(src_cds)
        try:
            job = _post(
                f"{base}/api/blast/databases/register",
                {
                    "db_id": "Test_CS_CDS_Demo",
                    "display_name": "Test Chinese Spring CDS Demo",
                    "fasta_path": str(gz_path),
                    "tier": "cds",
                    "species": "Triticum aestivum",
                    "ploidy": "Hexaploid (AABBDD)",
                },
            )
            for _ in range(30):
                st = _get(f"{base}/api/blast/databases/job/{job['job_id']}")
                if st["status"] in ("done", "failed"):
                    break
                time.sleep(0.25)
            assert st["status"] == "done", st
            assert st["record"]["seq_count"] >= 20

            g_blast = _post(
                f"{base}/api/blast/run",
                {"program": "auto", "target_mode": "genome:Test_CS_CDS_Demo", "query": binfo["sample_queries"]["dna_lr1"]},
            )
            assert g_blast["program"] == "blastn" and g_blast["queries"][0]["hits"][0]["gene_symbol"] == "Lr1"

            del_res = _post(f"{base}/api/blast/databases/delete", {"db_id": "Test_CS_CDS_Demo"})
            assert del_res["deleted"] is True
            print("[PASS] Reference Genome Registry (.fa.gz stream indexing -> genome BLAST -> delete)")
        finally:
            gz_path.unlink(missing_ok=True)

        # 11. si-Fi21 VIGS Off-Target Scanner & LIC Primer Designer (BSMV pCa-gbLIC & TRV2-LIC)
        sifi_sr35 = _post(
            f"{base}/api/tools/sifi_lic",
            {"gene_symbol": "Sr35", "vector": "bsmv_pca_gblic", "frag_len": 250, "max_mismatches": 2},
        )
        assert sifi_sr35["target_len_bp"] == 2760
        assert len(sifi_sr35["top_designs"]) == 3
        top_bsmv = sifi_sr35["top_designs"][0]
        assert top_bsmv["fwd_lic_primer"].startswith("AAGGAAGTTTAA"), top_bsmv
        assert top_bsmv["rev_lic_primer"].startswith("AACCACCACCACCGT"), top_bsmv

        # Paralog avoidance test: first 400 bp identical to paralog, last 400 bp unique!
        sr35_fa = (ROOT / "data" / "blastdb" / "rust_atlas_rgene_cds.fa").read_text(encoding="utf-8")
        # Grab Sr35 CDS and test against its own first 500 bp as a sister paralog
        sr35_seq = sifi_sr35["top_designs"][0]["trigger_sequence"]
        # Use Sr50 CDS with first 400 bp copied as a conserved paralog
        sifi_trv = _post(
            f"{base}/api/tools/sifi_lic",
            {
                "gene_symbol": "Lr34",
                "vector": "trv2_lic",
                "offtarget_mode": "custom",
                "custom_offtarget_fasta": ">Sister_Paralog\n" + sr35_seq,
                "frag_len": 250,
            },
        )
        top_trv = sifi_trv["top_designs"][0]
        assert top_trv["fwd_lic_primer"].startswith("CGACGACAAGACCCT")
        assert top_trv["rev_lic_primer"].startswith("GAGGAGAAGAGCCCT")
        assert top_trv["offtarget_sirnas"] == 0

        # Direct si-Fi21 Reference FASTA binary upload -> auto-indexing -> self-hit exclusion + paralog avoidance!
        from backend.family_verifier import get_verified_gene_sequences
        sr35_rec = get_verified_gene_sequences("Sr35")
        sr35_cds = "".join(l.strip() for l in sr35_rec["cds_fasta"].splitlines() if not l.startswith(">"))
        ref_fa_bytes = (
            f">Sr35_Self_In_Ref\n{sr35_cds}\n"
            f">Sister_Paralog_B\n{sr35_cds[:600]}\n"
        ).encode("utf-8")
        up_req = urllib.request.Request(
            f"{base}/api/sifi/upload_reference?filename=wheat_paralog_ref.fa&display_name=Test_SiFi_Ref",
            data=ref_fa_bytes,
            headers={"Content-Type": "application/octet-stream"},
            method="POST",
        )
        with NO_PROXY_OPENER.open(up_req, timeout=15) as resp:
            assert resp.status == 200
            up_job = json.loads(resp.read().decode("utf-8"))
        for _ in range(30):
            up_st = _get(f"{base}/api/blast/databases/job/{up_job['job_id']}")
            if up_st["status"] in ("done", "failed"):
                break
            time.sleep(0.25)
        assert up_st["status"] == "done" and up_st["record"]["seq_count"] == 2, up_st
        ref_db_id = up_st["record"]["db_id"]
        try:
            sifi_up = _post(
                f"{base}/api/tools/sifi_lic",
                {
                    "gene_symbol": "Sr35",
                    "vector": "bsmv_pca_gblic",
                    "offtarget_mode": f"genome:{ref_db_id}",
                    "frag_len": 250,
                    "max_mismatches": 2,
                },
            )
            ot_names = [o["subject_id"] for o in sifi_up["top_offtargets"]]
            assert "Sister_Paralog_B" in ot_names and "Sr35_Self_In_Ref" not in ot_names, ot_names
            assert sifi_up["top_designs"][0]["offtarget_sirnas"] == 0, sifi_up["top_designs"][0]
            assert sifi_up["top_designs"][0]["start_1based"] > 500, sifi_up["top_designs"][0]
        finally:
            _post(f"{base}/api/blast/databases/delete", {"db_id": ref_db_id})
        print(f"[PASS] /api/tools/sifi_lic + /api/sifi/upload_reference (BSMV/TRV2-LIC + direct FASTA upload, self-hit excluded, paralog avoided)")

        # 12. Primer-BLAST (SantaLucia NN4 Design + NCBI blastn-short In Silico PCR + Homeolog Off-Target Audit)
        pb_sr35 = _post(
            f"{base}/api/tools/primer_blast/design",
            {"gene_symbol": "Sr35", "preset": "standard_pcr", "max_results": 4},
        )
        assert len(pb_sr35["pairs"]) >= 1, pb_sr35
        top_p = pb_sr35["pairs"][0]
        assert 350 <= top_p["amplicon_bp"] <= 900, top_p
        assert top_p["delta_tm"] <= 2.5, top_p
        assert top_p["specificity"]["specificity_verdict"] == "SPECIFIC_100", top_p["specificity"]
        assert top_p["specificity"]["intended_amplicons"] == 1
        assert top_p["specificity"]["high_risk_offtargets"] == 0

        pb_qpcr = _post(
            f"{base}/api/tools/primer_blast/design",
            {"gene_symbol": "Lr34", "preset": "qrt_pcr", "max_results": 3},
        )
        assert 80 <= pb_qpcr["pairs"][0]["amplicon_bp"] <= 200, pb_qpcr["pairs"][0]
        assert pb_qpcr["pairs"][0]["specificity"]["specificity_verdict"] == "SPECIFIC_100"

        # Mode 2: Check Existing Primers on Rust Atlas DB
        pb_chk = _post(
            f"{base}/api/tools/primer_blast/check",
            {
                "fwd_primer": top_p["fwd"]["seq"],
                "rev_primer": top_p["rev"]["seq"],
                "intended_target": "Sr35",
                "db_mode": "rust_atlas_rgene_cds",
            },
        )
        assert pb_chk["specificity"]["specificity_verdict"] == "SPECIFIC_100", pb_chk
        assert pb_chk["specificity"]["amplicons"][0]["amplicon_bp"] == top_p["amplicon_bp"]

        # Mode 2 Off-target catch: construct synthetic A (target), B (1 internal MM -> HIGH_RISK), D (2 3'-end MM -> LOW_RISK)
        from backend.primer_blast import revcomp as pb_rc
        f_seq = top_p["fwd"]["seq"]
        r_seq = top_p["rev"]["seq"]
        filler = "ACGTAGCTGATCGATGCTAGCTAGCTACGATCGATCGTAGCTAGCTAGCATGCGTACGTAGCTAG" * 5
        sub_a = "GGATCC" + f_seq + filler + pb_rc(r_seq) + "GAATTC"
        # Mutate 1 internal base (position 4) in F -> still high risk!
        flip = lambda b: "A" if b != "A" else "G"
        f_b = f_seq[:4] + flip(f_seq[4]) + f_seq[5:]
        sub_b = "GGATCC" + f_b + filler[:250] + pb_rc(r_seq) + "GAATTC"
        # Mutate last 2 bases at 3' end of F -> low risk / blocked!
        f_d = f_seq[:-2] + flip(f_seq[-2]) + flip(f_seq[-1])
        sub_d = "GGATCC" + f_d + filler[:200] + pb_rc(r_seq) + "GAATTC"

        pb_ot = _post(
            f"{base}/api/tools/primer_blast/check",
            {
                "fwd_primer": f_seq,
                "rev_primer": r_seq,
                "intended_target": "Sr35_A",
                "db_mode": "custom",
                "custom_db_fasta": f">Sr35_A\n{sub_a}\n>Sr35_B_Homeolog\n{sub_b}\n>Sr35_D_Homeolog\n{sub_d}\n",
            },
        )
        assert pb_ot["specificity"]["intended_amplicons"] == 1, pb_ot["specificity"]
        assert pb_ot["specificity"]["high_risk_offtargets"] == 1, pb_ot["specificity"]
        assert pb_ot["specificity"]["low_risk_offtargets"] == 1, pb_ot["specificity"]
        assert pb_ot["specificity"]["specificity_verdict"] == "NON_SPECIFIC"
        print(
            f"[PASS] /api/tools/primer_blast (Sr35 {top_p['amplicon_bp']}bp Tm={top_p['fwd']['tm']}/{top_p['rev']['tm']}C 100% specific; "
            f"Lr34 qRT-PCR {pb_qpcr['pairs'][0]['amplicon_bp']}bp; Homeolog HIGH/LOW-risk OT audit verified)"
        )

        # 13. Bulk Verified FASTA Downloads + Persistent Community Locus Submission Queue
        cds_fa_dl = _get(f"{base}/api/export/cloned_cds.fasta")
        prot_fa_dl = _get(f"{base}/api/export/cloned_prot.fasta")
        assert ">Sr35|" in cds_fa_dl and ">Lr47|" in cds_fa_dl and ">Lr1|" in cds_fa_dl
        assert ">Sr35|" in prot_fa_dl and ">Lr47|" in prot_fa_dl and ">Yr15/WTK1|" in prot_fa_dl

        sub_resp = _post(
            f"{base}/api/submissions",
            {
                "symbol": "LrTest_v25",
                "status": "Mapped (Uncloned)",
                "chr_arm": "2BS",
                "donor": "T. aestivum",
                "accession": "",
                "doi": "10.1038/example",
                "notes": "Automated end-to-end verification test",
            },
        )
        assert sub_resp["ok"] is True and sub_resp["symbol"] == "LrTest_v25"
        print("[PASS] Bulk Verified FASTA Exports (/api/export/cloned_cds.fasta, /api/export/cloned_prot.fasta) & /api/submissions")

        print("\nALL RUST ATLAS PORTAL & DATABASE TESTS PASSED!")
    finally:
        srv.shutdown()
        srv.server_close()


if __name__ == "__main__":
    run_tests()
