---
title: RustAtlas
emoji: 🌾
colorFrom: green
colorTo: yellow
sdk: docker
app_port: 7860
short_description: Wheat rust resistance genomics, super-pangenome & breeding portal
pinned: false
---

# RustAtlas (v2.5)

**Interactive Wheat Rust Resistance Genomics, 56-Subgenome Super-Pangenome, EMS Mutagenesis, Literature Library & Molecular Breeding Workbench**

Curated by **Innocent Kwaku Dorvlo** · Concept inspired by *Dorvlo, Ni & Wang (Trends in Plant Science, 2025)* · Zenodo DOI: `10.5281/zenodo.24669076`.

---

## Key Features & Dedicated Portal Pages

1. **Cloned *R*-Genes (48) & Strictly Separated Uncloned Loci (34)**
   - 43 live NCBI-verified spliced CDS & exact-translation protein records (`CDS = 3 × AA + 3`), covering all 13 cloned *Lr* genes plus *Sr* and *Yr* loci, with 34 uncloned mapped loci kept strictly separate.
   - Interactive 21-chromosome wheat ideogram (`1A`–`7D` + alien translocations) with clickable arm zoom inspector.
2. **56-Subgenome Triticeae Super-Pangenome & Expression Atlas**
   - 27 assemblies / 56 haploid subgenomes × 30 orthogroup CNV heatmap across wild diploids, tetraploids, Watkins landraces, and modern elite cultivars, plus infection-stage expression profiles.
3. **In-Portal NCBI BLAST+ (Local & Remote Live)**
   - Local NCBI BLAST+ (`blastn`, `blastx`, `blastp`, `tblastn`, `tblastx`) against RustAtlas CDS/Protein/Avr DBs + custom genome uploader.
   - In-portal Remote Live BLAST (Fast EMBL-EBI NCBI BLAST+ 2.16 for Viridiplantae/Fungi/Swiss-Prot/PDB + Direct NCBI `blast+ -remote` for `nr`/`nt`/`refseq`).
4. **Molecular Breeding & Functional Validation Tools**
   - Primer-BLAST + Virtual Agarose Gel + FAM/HEX KASP marker designer.
   - Full-Length LIC Cloning & Native **si-Fi21** VIGS 21-nt siRNA off-target scanner (`pCa-γbLIC` / `pTRV2-LIC`) + RT-qPCR external primer designer.
   - 3-Tier InterProScan 5 protein domain verifier, EMS variant/P-loop impact checker, NCBI & UniProt Live Search Hub, and embedded `PhytoPathKit` immune receptor/effector scanner & 20-season durability stack simulator.
5. **CrossRef-Verified Wheat Rust Literature Library (61 Papers, 2003–2026)**
   - Filterable by Cloning, Effectors & *Avr*, Mapping & Breeding, Methods, and Reviews, with 1-click `.bib` export.

---

## Run Locally

```bash
python backend/server.py 8765
```
Open **http://127.0.0.1:8765/**.

## Run via Docker (Hugging Face Spaces / Any Cloud VPS)

```bash
docker build -t rustatlas .
docker run -p 7860:7860 rustatlas
```
Open **http://127.0.0.1:7860/**.
