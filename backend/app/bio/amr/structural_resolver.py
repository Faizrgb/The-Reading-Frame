"""
Phase 7: Structural AMR Resolution Engine.
Maps protein sequences and AMR mutations to 3D macromolecular structures
following the formal 4-Tier Structural Mapping Hierarchy:
  Tier 1 (Experimental): RCSB Protein Data Bank (PDB)
  Tier 2 (Trusted Computed Model): AlphaFold Protein Structure Database (AFDB)
  Tier 3 (Trusted Homology Model): SWISS-MODEL Repository
  Tier 4 (Fallback): Graceful NO_SUITABLE_STRUCTURE state
"""

from __future__ import annotations

import re
import httpx
from typing import Dict, Any, Optional, List

from app.models_amr import AMRStructural, StructureType, AMRMutation


class AMRStructuralResolver:
    """
    Bioinformatics resolver for 3D structural mapping and mutation coordinate translation.
    Manages asynchronous REST API discovery across RCSB PDB, AlphaFold DB, and SWISS-MODEL.
    """

    RCSB_DATA_URL = "https://data.rcsb.org/rest/v1/core/entry"
    RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
    ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction"
    SWISS_MODEL_API_URL = "https://swissmodel.expasy.org/repository/uniprot"

    def __init__(self, request_timeout: float = 10.0):
        self.request_timeout = request_timeout

    async def query_rcsb_pdb(
        self,
        pdb_id: Optional[str] = None,
        gene_symbol: Optional[str] = None,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[Dict[str, Any]]:
        """
        Tier 1: Query RCSB PDB for verified experimental macromolecular structures.
        """
        async def _fetch(c: httpx.AsyncClient):
            if pdb_id:
                clean_id = pdb_id.strip().upper()
                resp = await c.get(f"{self.RCSB_DATA_URL}/{clean_id}", timeout=self.request_timeout)
                if resp.status_code == 200:
                    data = resp.json()
                    exptl = data.get("exptl", [{}])[0] if data.get("exptl") else {}
                    method = exptl.get("method", "EXPERIMENTAL")
                    resolution = None
                    if "rcsb_entry_info" in data and "resolution_combined" in data["rcsb_entry_info"]:
                        res_list = data["rcsb_entry_info"]["resolution_combined"]
                        if res_list:
                            resolution = float(res_list[0])

                    return {
                        "structure_id": clean_id,
                        "source": "rcsb_pdb",
                        "state": StructureType.EXPERIMENTAL_STRUCTURE,
                        "experimental_method": method,
                        "resolution": resolution,
                        "quality_metrics": {
                            "resolution_angstrom": resolution,
                            "experimental_method": method,
                            "deposition_date": data.get("rcsb_accession_info", {}).get("deposit_date"),
                        },
                    }
            return None

        if client:
            return await _fetch(client)
        else:
            async with httpx.AsyncClient() as c:
                return await _fetch(c)

    async def query_alphafold_db(
        self,
        uniprot_accession: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[Dict[str, Any]]:
        """
        Tier 2: Query AlphaFold DB (EBI) for trusted high-accuracy computed models.
        """
        if not uniprot_accession:
            return None

        clean_acc = uniprot_accession.strip().upper()

        async def _fetch(c: httpx.AsyncClient):
            url = f"{self.ALPHAFOLD_API_URL}/{clean_acc}"
            resp = await c.get(url, timeout=self.request_timeout)
            if resp.status_code == 200:
                data = resp.json()
                if isinstance(data, list) and len(data) > 0:
                    entry = data[0]
                    entry_id = entry.get("entryId", f"AF-{clean_acc}-F1")
                    plddt = entry.get("globalMetricValue") or entry.get("meanPlddt")
                    pdb_url = entry.get("pdbUrl")
                    cif_url = entry.get("cifUrl")

                    return {
                        "structure_id": entry_id,
                        "source": "alphafold_db",
                        "state": StructureType.TRUSTED_COMPUTED_MODEL,
                        "experimental_method": "COMPUTATIONAL ALPHAFOLD2",
                        "resolution": None,
                        "template": clean_acc,
                        "quality_metrics": {
                            "mean_plddt": float(plddt) if plddt is not None else None,
                            "pdb_url": pdb_url,
                            "cif_url": cif_url,
                        },
                    }
            return None

        if client:
            return await _fetch(client)
        else:
            async with httpx.AsyncClient() as c:
                return await _fetch(c)

    async def query_swiss_model(
        self,
        uniprot_accession: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[Dict[str, Any]]:
        """
        Tier 3: Query SWISS-MODEL Repository for trusted homology models.
        """
        if not uniprot_accession:
            return None

        clean_acc = uniprot_accession.strip().upper()

        async def _fetch(c: httpx.AsyncClient):
            url = f"{self.SWISS_MODEL_API_URL}/{clean_acc}.json"
            resp = await c.get(url, timeout=self.request_timeout)
            if resp.status_code == 200:
                data = resp.json()
                structures = data.get("result", {}).get("structures", [])
                if structures:
                    best = structures[0]
                    sm_id = best.get("coordinates", "").split("/")[-1] or f"SM-{clean_acc}"
                    qmean = best.get("qmean")
                    identity = best.get("identity")
                    coverage = best.get("coverage")
                    template = best.get("template")

                    return {
                        "structure_id": sm_id,
                        "source": "swiss_model",
                        "state": StructureType.TRUSTED_HOMOLOGY_MODEL,
                        "experimental_method": "HOMOLOGY MODELLING (SWISS-MODEL)",
                        "identity": float(identity) if identity is not None else None,
                        "coverage": float(coverage) if coverage is not None else None,
                        "template": template,
                        "quality_metrics": {
                            "qmean": float(qmean) if qmean is not None else None,
                            "seq_identity": identity,
                            "seq_coverage": coverage,
                        },
                    }
            return None

        if client:
            return await _fetch(client)
        else:
            async with httpx.AsyncClient() as c:
                return await _fetch(c)

    async def _query_rcsb_pdb(
        self,
        pdb_id: Optional[str] = None,
        gene_symbol: Optional[str] = None,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[Dict[str, Any]]:
        return await self.query_rcsb_pdb(pdb_id=pdb_id, gene_symbol=gene_symbol, client=client)

    async def _query_alphafold_db(
        self,
        uniprot_accession: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[Dict[str, Any]]:
        return await self.query_alphafold_db(uniprot_accession=uniprot_accession, client=client)

    async def _query_swiss_model(
        self,
        uniprot_accession: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[Dict[str, Any]]:
        return await self.query_swiss_model(uniprot_accession=uniprot_accession, client=client)

    def map_mutation_to_structure(
        self,
        mutation: AMRMutation,
        structure_info: Dict[str, Any],
        structural_offset: int = 0,
        chain: str = "A",
    ) -> Dict[str, Any]:
        """
        Maps sequence mutation coordinates to 3D structural residue positions.
        """
        seq_pos = mutation.protein_position
        struct_pos = (seq_pos + structural_offset) if seq_pos is not None else None

        return {
            "mutation_notation": mutation.mutation_notation,
            "target": mutation.target,
            "sequence_position": seq_pos,
            "structural_position": struct_pos,
            "mapped_residue_index": struct_pos,
            "chain": chain,
            "amino_acid_ref": mutation.amino_acid_ref,
            "amino_acid_alt": mutation.amino_acid_alt,
            "structure_id": structure_info.get("structure_id"),
            "source": structure_info.get("source"),
        }

    async def resolve_structure(
        self,
        gene_symbol: Optional[str] = None,
        uniprot_accession: Optional[str] = None,
        pdb_id: Optional[str] = None,
        mutations: Optional[List[AMRMutation]] = None,
        protein_identifier: Optional[str] = None,
        client: Optional[httpx.AsyncClient] = None,
        **kwargs,
    ) -> AMRStructural:
        """
        Resolves 3D structural model following the 4-tier hierarchy:
          Tier 1: RCSB PDB (if pdb_id or experimental match)
          Tier 2: AlphaFold DB (if uniprot_accession available)
          Tier 3: SWISS-MODEL Repository (if uniprot_accession available)
          Tier 4: NO_SUITABLE_STRUCTURE graceful fallback
        """
        # Tier 1: Experimental PDB Structure
        if pdb_id or protein_identifier or gene_symbol:
            try:
                pdb_res = await self._query_rcsb_pdb(
                    pdb_id=pdb_id or (protein_identifier if protein_identifier and len(protein_identifier) == 4 else None),
                    gene_symbol=gene_symbol or protein_identifier,
                    client=client,
                )
                if pdb_res:
                    return self._build_structural_model(pdb_res, mutations)
            except Exception:
                pass

        # Tier 2: AlphaFold DB Computed Model
        target_uniprot = uniprot_accession or (protein_identifier if protein_identifier and len(protein_identifier) == 6 else None)
        if target_uniprot:
            try:
                af_res = await self._query_alphafold_db(uniprot_accession=target_uniprot, client=client)
                if af_res:
                    return self._build_structural_model(af_res, mutations)
            except Exception:
                pass

        # Tier 3: SWISS-MODEL Homology Model
        if target_uniprot:
            try:
                sm_res = await self._query_swiss_model(uniprot_accession=target_uniprot, client=client)
                if sm_res:
                    return self._build_structural_model(sm_res, mutations)
            except Exception:
                pass

        # Tier 4: Graceful No Suitable Structure Fallback
        mutation_mappings: Dict[str, Any] = {}
        if mutations:
            for mut in mutations:
                if mut.mutation_notation:
                    mutation_mappings[mut.mutation_notation] = {
                        "mutation_notation": mut.mutation_notation,
                        "sequence_position": mut.protein_position,
                        "structural_position": None,
                        "chain": None,
                        "status": "NO_STRUCTURE_AVAILABLE",
                    }

        return AMRStructural(
            structure_id=None,
            source="none",
            state=StructureType.NO_SUITABLE_STRUCTURE,
            chain=None,
            mapping="No suitable experimental, AlphaFold, or homology structure resolved",
            coverage=None,
            identity=None,
            resolution=None,
            experimental_method=None,
            template=None,
            quality_metrics={},
            mutation_mapping=mutation_mappings,
        )

    def _build_structural_model(
        self,
        struct_data: Dict[str, Any],
        mutations: Optional[List[AMRMutation]] = None,
    ) -> AMRStructural:
        """Helper to construct and populate an AMRStructural record."""
        mutation_mappings: Dict[str, Any] = {}
        chain = struct_data.get("chain", "A")

        if mutations:
            for mut in mutations:
                if mut.mutation_notation:
                    mapping = self.map_mutation_to_structure(
                        mutation=mut,
                        structure_info=struct_data,
                        structural_offset=0,
                        chain=chain,
                    )
                    mutation_mappings[mut.mutation_notation] = mapping

        return AMRStructural(
            structure_id=struct_data.get("structure_id"),
            source=struct_data.get("source", "NOT_PROVIDED"),
            state=struct_data.get("state", StructureType.NO_SUITABLE_STRUCTURE),
            chain=chain,
            mapping=f"Mapped to {struct_data.get('structure_id')} ({struct_data.get('source')})",
            coverage=struct_data.get("coverage"),
            identity=struct_data.get("identity"),
            resolution=struct_data.get("resolution"),
            experimental_method=struct_data.get("experimental_method"),
            template=struct_data.get("template"),
            quality_metrics=struct_data.get("quality_metrics", {}),
            mutation_mapping=mutation_mappings,
        )


amr_structural_resolver = AMRStructuralResolver()
