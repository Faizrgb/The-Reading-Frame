# The Reading Frame V2 — Backend API

**Production FastAPI & bioinformatics compute backend** powering **The Reading Frame V2** — a four-module computational biology platform for sequence analysis, six-frame translation, protein & 3D homology modelling, and multi-database antimicrobial resistance (AMR) profiling.

- **Live Web Application:** https://the-reading-frame.vercel.app/
- **Live OpenAPI / Swagger Docs:** https://reading-frame-api-faiz.eastasia.cloudapp.azure.com/api/docs
- **Health Check:** https://reading-frame-api-faiz.eastasia.cloudapp.azure.com/api/v1/system/health
- **Frontend Repository:** https://github.com/Faizrgb/the-reading-frame-frontend

---

## Analytical Capabilities

1. **Sequence Analysis & Pairwise Alignment (`/api/v1/sequences/*`)**
   - IUPAC validation, base composition, sliding-window & k-mer profiling, entropy/repeat detection, thermodynamic $T_m$ models, motif scanning, *in-silico* restriction digestion, NCBI Entrez accession fetch, and Gotoh affine-gap Needleman–Wunsch / Smith–Waterman alignment.
2. **DNA → Protein Translation (`/api/v1/translate/*`)**
   - Single- and six-frame translation, multi-genetic-code catalog, ORF discovery/ranking, circular ORF analysis, codon usage, RSCU, positional GC metrics, and comparative translation.
3. **Protein Analysis & 3D Homology Modeller V2 (`/api/v1/proteins/*`, `/api/v1/structures/*`)**
   - Physicochemical profiling, hydropathy/hydrophobic moments, batch comparison, RCSB PDB / AlphaFold DB / SWISS-MODEL retrieval, and on-demand 3D homology modelling via **ProMod3** & **OpenStructure**.
4. **Antimicrobial Resistance Analysis (`/api/v1/amr/*`)**
   - Real multi-engine orchestration across **AMRFinderPlus**, **CARD/RGI**, **ResFinder/PointFinder**, and **MEGARes v3.00** (BLAST+), with HSP chaining, confidence tiers, `RequiresSNPConfirmation` gating, canonical gene reconciliation, cross-resource concordance, multi-sample comparison, and PDF/ZIP/JSON/CSV/TSV exports.

---

## Architecture & Deployment

- **Runtime:** Python 3.11, FastAPI, Uvicorn, Pydantic v2, Async SQLAlchemy (`asyncpg` / `aiosqlite`), ReportLab, Biopython.
- **Database:** Neon Serverless PostgreSQL in production (with full SQLite compatibility for local development & isolated testing).
- **Containerization:** Multi-environment `micromamba` [Dockerfile](./Dockerfile) packaging all four AMR engines, official reference databases, and ProMod3/OpenStructure under a non-root UID 1000 user.
- **Security:** Safe argv-only subprocess execution (no shell interpolation), configurable CORS, rate limiting, input/contig bounds, and sanitized export headers.

---

## Local Setup & Testing

```bash
python -m venv .venv
pip install -r requirements.txt -r requirements-dev.txt
python -m pytest -q
uvicorn app.main:app --host 127.0.0.1 --port 8001
```

## Docker Build & Run

```bash
docker build -t the-reading-frame-backend:latest .
docker run -d --name reading-frame-backend -p 127.0.0.1:7860:7860 \
  --env-file .env.prod \
  -v $(pwd)/storage/homology_v2:/app/storage/homology_v2 \
  the-reading-frame-backend:latest
```

---

## Author

**Faiz Khan** — [GitHub (@Faizrgb)](https://github.com/Faizrgb)
