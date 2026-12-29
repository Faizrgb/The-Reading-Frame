# The Reading Frame V2

**A full-stack computational biology & bioinformatics web platform** for nucleotide sequence analysis, six-frame translation and ORF discovery, protein physicochemical & 3D homology modelling, and multi-database antimicrobial resistance (AMR) profiling.

- **Live Web Application:** https://the-reading-frame.vercel.app/
- **Live API Documentation (OpenAPI / Swagger):** https://reading-frame-api-faiz.eastasia.cloudapp.azure.com/api/docs
- **Backend Repository:** https://github.com/Faizrgb/the-reading-frame-backend

---

## Core Bioinformatics Modules

### 1. Sequence Analysis & Pairwise Alignment
- IUPAC nucleotide validation, normalization, base composition, GC/AT content and skew, and NCBI Entrez accession retrieval (`GET /api/v1/sequences/ncbi/{accession}`).
- Advanced profiling: sliding-window composition, k-mer distributions, Shannon entropy, low-complexity/homopolymer/repeat scanning, thermodynamic melting-temperature ($T_m$) models, molecular weight, motif scanning, and *in-silico* restriction digestion.
- Pairwise Alignment Lab: Needleman–Wunsch (global) and Smith–Waterman (local) with Gotoh affine-gap dynamic programming, conserved/variable block mapping, and bidirectional substitution/indel reporting.

### 2. DNA → Protein Translation & Six-Frame ORF Explorer
- Single-frame and full six-frame translation across standard and alternative NCBI genetic codes.
- Deterministic ORF detection, classification, ranking, circular-genome ORF support, overlapping/nested ORF landscapes, codon usage, RSCU, positional GC composition (GC1/GC2/GC3/GC3s), and multi-genetic-code concordance.

### 3. Protein Analysis & 3D Structural Modelling (Homology V2)
- Physicochemical profiling: molecular weight, theoretical pI, instability index, GRAVY, aliphatic index, aromaticity, extinction coefficients, pH-dependent charge curves, multi-scale hydropathy, hydrophobic moments, and batch comparison.
- Multi-tier structural evidence retrieval from **RCSB PDB**, **AlphaFold DB**, and **SWISS-MODEL**, with interactive 3D structure visualization (`3Dmol.js`).
- **On-demand 3D Homology Modelling (Homology V2):** Template-based 3D modelling powered by **ProMod3** & **OpenStructure**, complete with stereochemical validation and downloadable PDB/report packages.

### 4. Antimicrobial Resistance (AMR) Analysis
- Independent multi-resource execution across four curated AMR tools and reference databases:
  - **NCBI AMRFinderPlus**
  - **CARD / RGI** (Resistance Gene Identifier)
  - **ResFinder & PointFinder** (acquired genes & organism-specific chromosomal point mutations)
  - **MEGARes v3.00** (via NCBI BLAST+)
- Scientific post-processing pipeline: HSP chaining, separated query vs. reference coverage, tiered computational confidence classification (`TIER_A` / `TIER_B` / `TIER_C`), `RequiresSNPConfirmation` gating, canonical locus reconciliation, cross-resource concordance, biological role separation (antibiotic vs. biocide vs. heavy-metal markers), and multi-sample comparison.
- Reproducible research exports: publication-ready **PDF**, complete **ZIP** evidence bundle (including manifest, provenance, and original FASTA), **JSON**, **CSV**, and **TSV**.

---

## Production Architecture

```text
Browser ──► Vercel (React 19 + TanStack Start + TypeScript + Tailwind CSS)
               │  HTTPS (REST / JSON / PDF / ZIP)
               ▼
            Azure Linux VM (Caddy Auto-HTTPS + Docker FastAPI Backend)
               ├── Bioinformatics Toolchains (AMRFinderPlus, CARD/RGI, ResFinder, BLAST+, ProMod3/OpenStructure)
               └── Neon Serverless PostgreSQL (persistent analysis & provenance store)
```

---

## Tech Stack

- **Frontend:** React 19, TypeScript, TanStack Start / Router / Query, Tailwind CSS v4, Radix UI, Recharts, 3Dmol.js
- **Backend:** Python 3.11, FastAPI, Pydantic v2, SQLAlchemy (Async), ReportLab, Biopython
- **Bioinformatics Engines:** NCBI AMRFinderPlus, CARD/RGI, ResFinder/PointFinder, NCBI BLAST+ / MEGARes v3.00, ProMod3, OpenStructure
- **Infrastructure:** Vercel (Frontend), Microsoft Azure Docker VM + Caddy TLS (Backend), Neon Serverless PostgreSQL (Database)

---

## Local Development

```bash
bun install --frozen-lockfile
cp .env.example .env
# Set VITE_API_BASE_URL in .env (e.g. http://localhost:8001 or your deployed backend URL, without /api/v1)
bun run dev
```

### Build & Tests

```bash
bun test src/lib/*.test.ts
bun run build
```

---

## Author

**Faiz Khan** — [GitHub (@Faizrgb)](https://github.com/Faizrgb)
