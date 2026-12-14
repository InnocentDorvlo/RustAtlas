FROM python:3.11-slim

# System tools: NCBI BLAST+ (blastn, blastp, blastx, tblastn, tblastx, makeblastdb, blastdbcmd)
RUN apt-get update && apt-get install -y --no-install-recommends \
    ncbi-blast+ \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Non-root user required by Hugging Face Spaces (UID 1000)
RUN useradd -m -u 1000 user
WORKDIR /app

# Install Python runtime dependencies
COPY requirements.txt /app/requirements.txt
RUN pip install --no-cache-dir -r /app/requirements.txt

# Copy RustAtlas application, bundled PhytoPathKit, curated SQLite DB, and BLAST FASTAs
COPY --chown=user:user . /app

# Rebuild BLAST+ indices natively for Linux container architecture
RUN set -e; \
    for db in rust_atlas_rgene_cds rust_atlas_avr_cds rust_atlas_all_cds rust_atlas_nucl; do \
      makeblastdb -in "/app/data/blastdb/${db}.fa" -dbtype nucl -out "/app/data/blastdb/${db}" -title "RustAtlas ${db}"; \
    done; \
    for db in rust_atlas_rgene_prot rust_atlas_avr_prot rust_atlas_all_prot rust_atlas_prot; do \
      makeblastdb -in "/app/data/blastdb/${db}.fa" -dbtype prot -out "/app/data/blastdb/${db}" -title "RustAtlas ${db}"; \
    done; \
    mkdir -p /app/data/blastdb/custom_genomes/uploaded_fastas && \
    chown -R user:user /app/data

USER user

ENV HOST=0.0.0.0 \
    PORT=7860 \
    PYTHONUNBUFFERED=1

EXPOSE 7860

CMD ["python", "backend/server.py"]
