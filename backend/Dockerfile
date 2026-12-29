# Full-Tools Production Backend Dockerfile — The Reading Frame V2 (Hugging Face Spaces / Linux)
# Includes all 4 tools:
#   Tool 1: Sequence Analysis & Pairwise Alignment
#   Tool 2: DNA -> Protein Translation & ORF Analysis
#   Tool 3: Protein Analysis & Homology Modeller V2 (ProMod3 + OpenStructure)
#   Tool 4: AMR Analysis (AMRFinderPlus, CARD/RGI, ResFinder/PointFinder, MEGARes + BLAST+)
FROM python:3.11-slim

WORKDIR /app

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    MAMBA_ROOT_PREFIX=/opt/mamba

# 1. System packages + native BLAST+ + runtime libs for ProMod3/OpenStructure
RUN apt-get update && apt-get install -y --no-install-recommends \
    curl \
    ca-certificates \
    bzip2 \
    unzip \
    git \
    procps \
    ncbi-blast+ \
    libgomp1 \
    libglib2.0-0 \
    && rm -rf /var/lib/apt/lists/*

# 2. Install micromamba for fast, lean bioinformatics environments (auto-detects amd64 / arm64)
RUN ARCH="$(uname -m)" \
    && case "$ARCH" in \
         x86_64) MAMBA_ARCH="linux-64" ;; \
         aarch64|arm64) MAMBA_ARCH="linux-aarch64" ;; \
         *) echo "Unsupported arch: $ARCH" >&2; exit 1 ;; \
       esac \
    && curl -fsSL "https://micro.mamba.pm/api/micromamba/${MAMBA_ARCH}/latest" \
       | tar -xvj -C /usr/local/bin --strip-components=1 bin/micromamba \
    && chmod +x /usr/local/bin/micromamba

# 3. Tool 4 — AMRFinderPlus environment & official NCBI AMR database
RUN micromamba create -y -p /opt/amr/amrfinder -c conda-forge -c bioconda ncbi-amrfinderplus \
    && micromamba clean --all --yes \
    && mkdir -p /data/amr_databases/amrfinder_db \
    && PATH="/opt/amr/amrfinder/bin:$PATH" /opt/amr/amrfinder/bin/amrfinder_update -d /data/amr_databases/amrfinder_db \
    && test -f /data/amr_databases/amrfinder_db/latest/version.txt

# 4. Tool 4 — CARD/RGI environment & official CARD database
RUN micromamba create -y -p /opt/amr/rgi --channel-priority strict -c conda-forge -c bioconda python=3.13 rgi=6.0.8 \
    && micromamba clean --all --yes \
    && mkdir -p /data/amr_databases/card \
    && curl -fsSL https://card.mcmaster.ca/latest/data -o /tmp/card.tar.bz2 \
    && tar -xjf /tmp/card.tar.bz2 -C /data/amr_databases/card \
    && rm -f /tmp/card.tar.bz2 \
    && PATH="/opt/amr/rgi/bin:$PATH" /opt/amr/rgi/bin/rgi load --card_json /data/amr_databases/card/card.json \
    && PATH="/opt/amr/rgi/bin:$PATH" /opt/amr/rgi/bin/rgi database -v

# 5. Tool 4 — ResFinder + PointFinder environment & official CGE databases
RUN micromamba create -y -p /opt/amr/resfinder --channel-priority strict -c conda-forge -c bioconda python=3.11 blast kma \
    && /opt/amr/resfinder/bin/pip install --no-cache-dir resfinder \
    && micromamba clean --all --yes \
    && git clone --depth 1 https://bitbucket.org/genomicepidemiology/resfinder_db.git /data/amr_databases/resfinder_db \
    && cd /data/amr_databases/resfinder_db \
    && PATH="/opt/amr/resfinder/bin:$PATH" /opt/amr/resfinder/bin/python INSTALL.py /opt/amr/resfinder/bin/kma non_interactive \
    && rm -rf /data/amr_databases/resfinder_db/.git \
    && git clone --depth 1 https://bitbucket.org/genomicepidemiology/pointfinder_db.git /data/amr_databases/pointfinder_db \
    && cd /data/amr_databases/pointfinder_db \
    && PATH="/opt/amr/resfinder/bin:$PATH" /opt/amr/resfinder/bin/python INSTALL.py /opt/amr/resfinder/bin/kma non_interactive \
    && rm -rf /data/amr_databases/pointfinder_db/.git

# 6. Tool 4 — MEGARes v3.00 database indexed for BLASTN
RUN mkdir -p /data/amr_databases/megares /tmp/megares_dl \
    && curl -fsSL https://www.meglab.org/downloads/megares_v3.00.zip -o /tmp/megares_dl/megares.zip \
    && unzip -q /tmp/megares_dl/megares.zip -d /tmp/megares_dl/extracted \
    && FASTA_FILE="$(find /tmp/megares_dl/extracted -type f -name '*megares_database_v3.00.fasta' | head -n 1)" \
    && ANNOT_FILE="$(find /tmp/megares_dl/extracted -type f -name '*megares_annotations_v3.00.csv' | head -n 1)" \
    && test -n "$FASTA_FILE" \
    && cp "$FASTA_FILE" /data/amr_databases/megares/megares_database_v3.00.fasta \
    && (test -z "$ANNOT_FILE" || cp "$ANNOT_FILE" /data/amr_databases/megares/megares_annotations_v3.00.csv) \
    && makeblastdb -in /data/amr_databases/megares/megares_database_v3.00.fasta -dbtype nucl -out /data/amr_databases/megares/megares_v3_db \
    && rm -rf /tmp/megares_dl

# 7. Tool 3 — ProMod3 & OpenStructure environment (Homology Modeller V2)
RUN micromamba create -y -p /opt/rf_tools/env --channel-priority strict -c conda-forge -c bioconda python=3.12 promod3=3.7.1 \
    && micromamba clean --all --yes \
    && /opt/rf_tools/env/bin/pm help > /dev/null

# 8. FastAPI backend Python dependencies & application code
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY app ./app

# 9. Non-root UID 1000 user (required by Hugging Face Spaces) and directory permissions
RUN useradd -m -u 1000 -s /bin/bash user \
    && mkdir -p /app/data /app/storage/homology_v2 \
    && chown -R 1000:1000 /app /data/amr_databases \
    && chmod -R a+rX /opt/amr /opt/rf_tools \
    && find /opt/amr/rgi -type d -name "_db" -exec chown -R 1000:1000 {} +

# 10. Runtime configuration (all overridable via Hugging Face Space Variables/Secrets)
ENV HOME=/home/user \
    APP_ENV=production \
    DEBUG=false \
    DATABASE_URL=sqlite+aiosqlite:////app/data/reading_frame.db \
    AMR_REQUIRE_AUTH_IN_PRODUCTION=false \
    AMR_MAX_CONCURRENT_SUBPROCESSES=2 \
    AMR_EXECUTION_TIMEOUT_SECONDS=180 \
    CORS_ORIGIN_REGEX="https://([a-zA-Z0-9-]+[.])+(vercel[.]app|lovable[.]app|lovableproject[.]com|hf[.]space)|https?://(localhost|127[.]0[.]0[.]1)(:[0-9]+)?" \
    AMRFINDER_BIN_PATH=/opt/amr/amrfinder/bin/amrfinder \
    AMRFINDER_DB_PATH=/data/amr_databases/amrfinder_db/latest \
    RGI_BIN_PATH=/opt/amr/rgi/bin/rgi \
    CARD_DB_PATH=/data/amr_databases/card \
    RESFINDER_BIN_PATH=/opt/amr/resfinder/bin/python \
    RESFINDER_DB_PATH=/data/amr_databases/resfinder_db \
    POINTFINDER_DB_PATH=/data/amr_databases/pointfinder_db \
    BLASTN_BIN_PATH=/usr/bin/blastn \
    MEGARES_DB_PATH=/data/amr_databases/megares/megares_v3_db \
    PROMOD3_CONDA_ENV_PATH=/opt/rf_tools/env \
    HOMOLOGY_V2_STORAGE_DIR=/app/storage/homology_v2 \
    QMEAN_CONTACT_EMAIL=thereadingframe@bioinformatics.local \
    NCBI_EMAIL=thereadingframe@bioinformatics.local

USER user

ENV PORT=7860

EXPOSE 7860

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD curl -fsS http://127.0.0.1:${PORT:-7860}/api/v1/system/health || exit 1

CMD ["sh", "-c", "exec uvicorn app.main:app --host 0.0.0.0 --port ${PORT:-7860}"]
