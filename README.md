# The Reading Frame

**A full-stack computational biology & bioinformatics web platform** unifying nucleotide sequence analysis, pairwise alignment, six-frame translation & ORF discovery, protein & 3D homology modelling, and multi-database antimicrobial resistance (AMR) profiling.

### Live Platform Links

- **Launch Web Application:** https://the-reading-frame.vercel.app/
- **Interactive API Documentation (OpenAPI / Swagger):** https://reading-frame-api-faiz.eastasia.cloudapp.azure.com/api/docs
- **Live System Health Endpoint:** https://reading-frame-api-faiz.eastasia.cloudapp.azure.com/api/v1/system/health

---

## Repository Structure

```text
The-Reading-Frame/
├── frontend/            # React 19, TypeScript, TanStack Start, Tailwind CSS v4 (deployed on Vercel)
├── backend/             # FastAPI, Python 3.11, Docker + Bioinformatics CLI Toolchains (deployed on Azure + Neon PostgreSQL)
└── docker-compose.yml   # Local full-stack container orchestration
```

---

## Core Bioinformatics Modules

### 1. Sequence Analysis & Pairwise Alignment
- IUPAC nucleotide validation, canonical normalization, base composition, GC/AT content and skew, and live **NCBI Entrez** accession retrieval.
- Advanced profiling: sliding-window composition, k-mer frequency distributions, Shannon entropy, low-complexity/homopolymer/repeat detection, thermodynamic melting-temperature ($T_m$) models, molecular weight, motif scanning, and *in-silico* restriction digestion.
- **Pairwise Alignment Lab:** Needleman–Wunsch (global) and Smith–Waterman (local) alignment with Gotoh affine-gap dynamic programming, column-level position maps, conserved/variable block detection, and bidirectional substitution/indel records.

### 2. DNA → Protein Translation & Six-Frame ORF Explorer
- Single-frame and full six-frame translation across standard and alternative NCBI genetic code tables.
- Deterministic ORF detection, classification, and ranking, circular-genome ORF analysis, overlapping/nested ORF spatial profiling, codon usage, RSCU, positional GC metrics (GC1/GC2/GC3/GC3s), and multi-genetic-code concordance.

### 3. Protein Analysis & 3D Structural Modelling (Homology V2)
- Physicochemical profiling: molecular weight, theoretical pI, instability index, GRAVY, aliphatic index, aromaticity, reduced/oxidized extinction coefficients, pH-dependent charge curves, multi-scale hydropathy, hydrophobic moments, and batch comparative analysis.
- Multi-tier structural evidence retrieval across **RCSB PDB** (experimental), **AlphaFold DB** (predicted), and **SWISS-MODEL** (repository homology), rendered interactively with **3Dmol.js**.
- **On-Demand 3D Homology Modelling (Homology V2):** Template-based 3D modelling powered by **ProMod3 (`3.7.1`)** & **OpenStructure (`2.12.0`)**, with stereochemical validation and downloadable PDB & structured report packages.

### 4. Antimicrobial Resistance (AMR) Analysis
- Independent multi-resource execution across four curated AMR bioinformatics engines and reference databases:
  - **NCBI AMRFinderPlus** (`4.2.x`)
  - **CARD / RGI** (`6.0.8`, Resistance Gene Identifier)
  - **ResFinder & PointFinder** (`4.7.x`, acquired genes & organism-specific chromosomal point mutations)
  - **MEGARes v3.00** (via **NCBI BLAST+**)
- Scientific post-processing & quality controls:
  - Coherent HSP chaining with separated query vs. reference coverage
  - Machine-readable confidence tiers (`TIER_A` / `TIER_B` / `TIER_C`)
  - Explicit `RequiresSNPConfirmation` gating for SNP-dependent markers
  - Canonical gene registry & locus-aware cross-resource reconciliation (preventing false cross-hits and duplicate class counts)
  - Biological role separation (acquired antibiotic resistance vs. biocide vs. heavy-metal markers)
  - Multi-sample comparative AMR matrices
- Reproducible exports: **PDF** scientific summary report, complete **ZIP** archive (manifest, provenance, per-resource raw & normalized layers, and original FASTA), **JSON**, **CSV**, and **TSV**.

---

## Production Architecture

```text
User Browser
    │  HTTPS
    ▼
Vercel Edge (https://the-reading-frame.vercel.app)
    │  React 19 + TanStack Start + TypeScript + Tailwind CSS
    │  REST / JSON / PDF / ZIP over HTTPS
    ▼
Microsoft Azure Linux VM (Caddy Auto-HTTPS + Docker)
    ├── FastAPI + Uvicorn + Async SQLAlchemy (408/408 backend tests passing)
    ├── Bioinformatics Engines: AMRFinderPlus, CARD/RGI, ResFinder, BLAST+/MEGARes, ProMod3 & OpenStructure
    └── Neon Serverless PostgreSQL (persistent analytical lineage & provenance store)
```

---

## Tech Stack

| Layer | Technologies |
|---|---|
| **Frontend** | React 19, TypeScript, TanStack Start / Router / Query, Tailwind CSS v4, Radix UI, Recharts, 3Dmol.js |
| **Backend** | Python 3.11, FastAPI, Uvicorn, Pydantic v2, Async SQLAlchemy (`asyncpg` / `aiosqlite`), ReportLab, Biopython |
| **Bioinformatics** | NCBI AMRFinderPlus, CARD/RGI, ResFinder & PointFinder, NCBI BLAST+ / MEGARes v3.00, ProMod3, OpenStructure |
| **Database & Hosting** | Neon Serverless PostgreSQL, Microsoft Azure VM (Docker + Caddy TLS), Vercel |

---

## Quick Local Setup

### Backend (`/backend`)
```bash
cd backend
python -m venv .venv
pip install -r requirements.txt -r requirements-dev.txt
python -m pytest -q
uvicorn app.main:app --host 127.0.0.1 --port 8001
```

### Frontend (`/frontend`)
```bash
cd frontend
bun install --frozen-lockfile
cp .env.example .env
# Set VITE_API_BASE_URL=http://localhost:8001 (without /api/v1)
bun run dev
```

---

## Author

**Faiz Khan** — [GitHub (@Faizrgb)](https://github.com/Faizrgb)
