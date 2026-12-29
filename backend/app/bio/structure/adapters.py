"""
External structural resource adapters for RCSB PDB, AlphaFold DB, and SWISS-MODEL Repository.

Provides modular, decoupled REST clients with explicit normalization, timeout controls,
and error handling.
"""

from __future__ import annotations

import asyncio
import logging
from typing import Optional, List, Dict, Any
import httpx

from app.config import get_settings
from app.http_client import get_shared_http_client, rcsb_entry_cache
from app.bio.structure.models import (
    StructuralEvidenceTier,
    StructureResource,
    StructureHit,
    StructureChainMatch,
    StructureQualityMetrics,
    DISCLAIMER_EXPERIMENTAL,
    DISCLAIMER_ALPHAFOLD,
    DISCLAIMER_HOMOLOGY_REPOSITORY,
)

logger = logging.getLogger(__name__)


def _as_int(value: Any) -> Optional[int]:
    """Coerce a JSON scalar to int, returning None for missing or non-numeric values."""
    if value is None or isinstance(value, bool):
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


class RCSBAdapter:
    """
    Tier 1 Adapter: RCSB Protein Data Bank (PDB).
    Queries experimental macromolecular structures (X-ray, Cryo-EM, NMR).
    """

    # Upper bound on per-chain instance lookups for one matching entity. Large assemblies
    # (e.g. capsids) can have dozens of copies; chains beyond this bound are still listed,
    # but without an author-chain mapping unless it is unambiguous.
    MAX_INSTANCE_LOOKUPS = 24

    def __init__(self, timeout: float = 10.0):
        self.settings = get_settings()
        self.entry_url = getattr(self.settings, "PDB_API_URL", "https://data.rcsb.org/rest/v1/core/entry")
        self.search_url = "https://search.rcsb.org/rcsbsearch/v2/query"
        self.download_base = "https://files.rcsb.org/download"
        core_base = self.entry_url.rstrip("/")
        core_base = core_base[: -len("/entry")] if core_base.endswith("/entry") else "https://data.rcsb.org/rest/v1/core"
        self.polymer_entity_url = f"{core_base}/polymer_entity"
        self.polymer_instance_url = f"{core_base}/polymer_entity_instance"
        self.timeout = timeout

    async def get_entry(
        self,
        pdb_id: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[StructureHit]:
        """
        Fetch entry metadata for an experimental PDB structure.
        """
        if not pdb_id or len(pdb_id.strip()) < 4:
            return None

        clean_id = pdb_id.strip().upper()

        async def _fetch(c: httpx.AsyncClient) -> Optional[StructureHit]:
            url = f"{self.entry_url}/{clean_id}"
            try:
                resp = await c.get(url, timeout=self.timeout)
                if resp.status_code == 200:
                    data = resp.json()
                    return self._normalize_rcsb_entry(clean_id, data)
                elif resp.status_code == 404:
                    logger.debug(f"PDB entry {clean_id} not found (404)")
                    return None
                else:
                    logger.warning(f"RCSB PDB returned HTTP {resp.status_code} for {clean_id}")
                    return None
            except Exception as e:
                logger.error(f"Error querying RCSB PDB entry {clean_id}: {e}")
                return None

        if client:
            return await _fetch(client)
        cached = rcsb_entry_cache.get(clean_id)
        if cached is not None:
            return cached
        c = await get_shared_http_client()
        result = await _fetch(c)
        if result is not None:
            rcsb_entry_cache.set(clean_id, result)
        return result

    async def search_by_sequence(
        self,
        sequence: str,
        identity_cutoff: float = 0.3,
        evalue_cutoff: float = 0.1,
        max_results: int = 5,
        client: Optional[httpx.AsyncClient] = None,
    ) -> List[StructureHit]:
        """
        Search RCSB PDB for homologous experimental structures by sequence.
        """
        if not sequence or len(sequence) < 5:
            return []

        payload = {
            "query": {
                "type": "terminal",
                "service": "sequence",
                "parameters": {
                    "evalue_cutoff": evalue_cutoff,
                    "identity_cutoff": identity_cutoff,
                    "sequence_type": "protein",
                    "value": sequence,
                },
            },
            "return_type": "polymer_entity",
            "request_options": {
                "paginate": {"start": 0, "rows": max_results},
                "scoring_strategy": "sequence",
                # Verbose results include the per-hit alignment (match_context) needed for
                # identity, coverage and aligned ranges.
                "results_verbosity": "verbose",
            },
        }
        query_length = len(sequence)

        async def _search(c: httpx.AsyncClient) -> List[StructureHit]:
            try:
                resp = await c.post(self.search_url, json=payload, timeout=self.timeout)
                if resp.status_code == 200:
                    data = resp.json()
                    result_set = data.get("result_set", [])
                    hits: List[StructureHit] = []

                    # Result order (RCSB sequence scoring) is preserved as the ranking.
                    for item in result_set:
                        identifier = str(item.get("identifier", "") or "")
                        # polymer_entity identifiers are PDBID_ENTITYID (e.g. "11SY_2").
                        # The entity ID identifies WHICH molecule matched; it is not a chain ID.
                        pdb_part, _, entity_part = identifier.partition("_")
                        pdb_id = pdb_part.strip().upper()
                        entity_id = entity_part.strip() or None
                        if not pdb_id:
                            continue

                        # Query entry details
                        entry_hit = await self.get_entry(pdb_id, client=c)
                        if entry_hit:
                            self._apply_alignment(entry_hit, self._best_match_context(item), query_length)
                            if entity_id:
                                try:
                                    await self._apply_chain_mapping(entry_hit, pdb_id, entity_id, c)
                                except Exception as e:  # never let chain mapping break the search
                                    logger.warning(f"RCSB chain mapping failed for {identifier}: {e}")
                            hits.append(entry_hit)

                    return hits
                elif resp.status_code == 204:
                    # 204 No Content -> No matches found
                    return []
                else:
                    logger.warning(f"RCSB Sequence Search returned HTTP {resp.status_code}")
                    return []
            except Exception as e:
                logger.error(f"Error performing RCSB sequence search: {e}")
                return []

        if client:
            return await _search(client)
        c = await get_shared_http_client()
        return await _search(c)

    # ── Alignment & chain-mapping helpers ────────────────────────────────────────

    async def _get_json(self, c: httpx.AsyncClient, url: str) -> Optional[Any]:
        """GET a JSON document; returns None on any transport, HTTP or decoding failure."""
        try:
            resp = await c.get(url, timeout=self.timeout)
        except Exception as e:
            logger.warning(f"RCSB request failed for {url}: {e}")
            return None
        if resp.status_code != 200:
            logger.debug(f"RCSB returned HTTP {resp.status_code} for {url}")
            return None
        try:
            return resp.json()
        except ValueError:
            return None

    @staticmethod
    def _best_match_context(item: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        """
        Return the alignment (match_context) with the highest bitscore from a verbose
        search result item, or None if the service did not return alignment details.
        """
        contexts: List[Dict[str, Any]] = []
        for service in item.get("services") or []:
            for node in (service or {}).get("nodes") or []:
                for ctx in (node or {}).get("match_context") or []:
                    if isinstance(ctx, dict):
                        contexts.append(ctx)
        if not contexts:
            return None
        return max(contexts, key=lambda ctx: float(ctx.get("bitscore") or 0.0))

    @staticmethod
    def _apply_alignment(hit: StructureHit, ctx: Optional[Dict[str, Any]], query_length: int) -> None:
        """
        Populate identity, coverage and aligned ranges from an RCSB sequence-search alignment.

        sequence_coverage_percent = (query_end - query_beg + 1) / query_length * 100
          i.e. the fraction of the SUBMITTED query spanned by the alignment.
        entity_coverage_percent   = (subject_end - subject_beg + 1) / subject_length * 100
          i.e. the fraction of the matching PDB entity's full sequence spanned by the alignment.
        Neither describes which residues are resolved in the coordinates.
        Fields are left as None when the alignment data are missing or inconsistent.
        """
        hit.query_length = query_length or None
        if not ctx:
            return

        identity = ctx.get("sequence_identity")
        if isinstance(identity, (int, float)) and not isinstance(identity, bool):
            pct = float(identity) * 100.0 if identity <= 1.0 else float(identity)
            hit.sequence_identity_percent = round(pct, 2)
            hit.quality_metrics.sequence_identity = hit.sequence_identity_percent

        hit.alignment_length = _as_int(ctx.get("alignment_length"))

        q_len = _as_int(ctx.get("query_length")) or query_length or None
        q_beg, q_end = _as_int(ctx.get("query_beg")), _as_int(ctx.get("query_end"))
        hit.query_length = q_len
        if q_len and q_beg and q_end and 1 <= q_beg <= q_end <= q_len:
            cov = round((q_end - q_beg + 1) / q_len * 100.0, 2)
            hit.sequence_coverage_percent = cov
            hit.quality_metrics.sequence_coverage = cov
            hit.target_range = f"{q_beg}-{q_end}"
            hit.coverage_definition = (
                "Query alignment coverage: (query_end - query_beg + 1) / submitted query length x 100, taken from the "
                "RCSB sequence-search alignment. It measures how much of the submitted sequence aligns to the PDB "
                "entity sequence, not how many aligned residues are resolved in the coordinates. target_range uses "
                "query numbering; template_range uses the PDB entity's sequence numbering (not author residue numbers)."
            )

        s_len = _as_int(ctx.get("subject_length"))
        s_beg, s_end = _as_int(ctx.get("subject_beg")), _as_int(ctx.get("subject_end"))
        if s_len:
            hit.entity_sequence_length = s_len
        if s_len and s_beg and s_end and 1 <= s_beg <= s_end <= s_len:
            hit.entity_coverage_percent = round((s_end - s_beg + 1) / s_len * 100.0, 2)
            hit.template_range = f"{s_beg}-{s_end}"

    @staticmethod
    def _unobserved_count(instance: Dict[str, Any]) -> Optional[int]:
        """Unobserved-residue count from an RCSB instance feature summary (None if no summary)."""
        summary = instance.get("rcsb_polymer_instance_feature_summary")
        if not isinstance(summary, list) or not summary:
            return None
        for feature in summary:
            if isinstance(feature, dict) and feature.get("type") == "UNOBSERVED_RESIDUE_XYZ":
                return _as_int(feature.get("count"))
        # Summary retrieved and it reports no unobserved-coordinate feature.
        return 0

    @staticmethod
    def _select_default_chain(chains: List[StructureChainMatch]) -> StructureChainMatch:
        """
        Pick a default matching chain: prefer chains with a known author ID, then chains with a
        known and smaller unobserved-residue count, then archive (label) order.
        """
        indexed = list(enumerate(chains))
        indexed.sort(key=lambda pair: (
            pair[1].auth_asym_id is None,
            pair[1].unobserved_residue_count is None,
            pair[1].unobserved_residue_count or 0,
            pair[0],
        ))
        return indexed[0][1]

    async def _apply_chain_mapping(
        self,
        hit: StructureHit,
        pdb_id: str,
        entity_id: str,
        c: httpx.AsyncClient,
    ) -> None:
        """
        Resolve which chains are instances of the matching polymer entity, preserving the
        label_asym_id -> auth_asym_id relationship reported by RCSB per instance.
        If the mapping cannot be established, chain fields are left as None (never guessed).
        """
        entity = await self._get_json(c, f"{self.polymer_entity_url}/{pdb_id}/{entity_id}")
        if not isinstance(entity, dict):
            return

        hit.entity_id = entity_id
        hit.entity_description = (entity.get("rcsb_polymer_entity") or {}).get("pdbx_description")
        if hit.entity_sequence_length is None:
            hit.entity_sequence_length = _as_int((entity.get("entity_poly") or {}).get("rcsb_sample_sequence_length"))
        if not hit.organism:
            organisms = entity.get("rcsb_entity_source_organism") or []
            if organisms and isinstance(organisms[0], dict):
                hit.organism = organisms[0].get("scientific_name") or hit.organism

        container = entity.get("rcsb_polymer_entity_container_identifiers") or {}
        asym_ids = [str(a) for a in (container.get("asym_ids") or []) if a]
        auth_ids = [str(a) for a in (container.get("auth_asym_ids") or []) if a]
        if not asym_ids:
            return

        # The entity-level asym_ids / auth_asym_ids lists carry no documented positional
        # correspondence, so the label -> author mapping is taken from per-instance records.
        lookup = asym_ids[: self.MAX_INSTANCE_LOOKUPS]
        instances = await asyncio.gather(
            *(self._get_json(c, f"{self.polymer_instance_url}/{pdb_id}/{asym}") for asym in lookup)
        )

        chains: List[StructureChainMatch] = []
        for idx, asym in enumerate(asym_ids):
            instance = instances[idx] if idx < len(instances) else None
            auth: Optional[str] = None
            unobserved: Optional[int] = None
            if isinstance(instance, dict):
                ids = instance.get("rcsb_polymer_entity_instance_container_identifiers") or {}
                same_asym = str(ids.get("asym_id", asym)) == asym
                same_entity = ids.get("entity_id") is None or str(ids.get("entity_id")) == str(entity_id)
                if same_asym and same_entity:
                    auth = str(ids["auth_asym_id"]) if ids.get("auth_asym_id") else None
                    unobserved = self._unobserved_count(instance)
            if auth is None and len(asym_ids) == 1 and len(auth_ids) == 1:
                # A single label chain and a single author chain: the mapping is unambiguous.
                auth = auth_ids[0]
            chains.append(StructureChainMatch(
                label_asym_id=asym,
                auth_asym_id=auth,
                entity_id=str(entity_id),
                unobserved_residue_count=unobserved,
            ))

        hit.matched_chains = chains
        default = self._select_default_chain(chains)
        hit.label_chain_id = default.label_asym_id
        hit.auth_chain_id = default.auth_asym_id
        # chain_id follows the author scheme used by PDB-format files and the 3D viewer.
        hit.chain_id = default.auth_asym_id

    def _normalize_rcsb_entry(self, pdb_id: str, data: Dict[str, Any]) -> StructureHit:
        """Transform raw RCSB REST JSON into a standardized StructureHit."""
        title = data.get("struct", {}).get("title") or f"PDB Entry {pdb_id}"

        # Experimental method
        exptl = data.get("exptl", [{}])
        method = "EXPERIMENTAL"
        if exptl and isinstance(exptl, list) and len(exptl) > 0:
            method = exptl[0].get("method", "EXPERIMENTAL")

        # Resolution
        resolution = None
        entry_info = data.get("rcsb_entry_info", {})
        if "resolution_combined" in entry_info and entry_info["resolution_combined"]:
            try:
                resolution = float(entry_info["resolution_combined"][0])
            except (ValueError, TypeError, IndexError):
                resolution = None

        # Polymer entities / chains
        polymer_count = entry_info.get("polymer_entity_count_protein", 1)

        quality = StructureQualityMetrics(
            resolution_angstrom=resolution,
            experimental_method=method,
            quality_rating="high" if (resolution is not None and resolution < 2.5) else "medium",
        )

        return StructureHit(
            structure_id=pdb_id,
            evidence_tier=StructuralEvidenceTier.TIER_1_EXPERIMENTAL,
            resource=StructureResource.RCSB_PDB,
            is_experimental=True,
            title=title,
            # Entry metadata alone does not identify which chain matches a query; the chain is
            # resolved from the matching polymer entity in _apply_chain_mapping (never assumed "A").
            chain_id=None,
            organism=data.get("rcsb_entity_source_organism", [{}])[0].get("scientific_name") if data.get("rcsb_entity_source_organism") else None,
            quality_metrics=quality,
            structure_file_url=f"{self.download_base}/{pdb_id}.pdb",
            cif_file_url=f"{self.download_base}/{pdb_id}.cif",
            disclaimer=DISCLAIMER_EXPERIMENTAL,
        )


class AlphaFoldAdapter:
    """
    Tier 2 Adapter: AlphaFold Protein Structure Database (EBI).
    Retrieves high-accuracy predicted structures for UniProt accessions.
    """

    def __init__(self, timeout: float = 10.0):
        self.settings = get_settings()
        self.api_url = getattr(self.settings, "ALPHAFOLD_API_URL", "https://alphafold.ebi.ac.uk/api/prediction")
        self.timeout = timeout

    async def get_by_uniprot(
        self,
        uniprot_accession: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> Optional[StructureHit]:
        """
        Fetch AlphaFold predicted structure for a UniProt accession.
        """
        if not uniprot_accession:
            return None

        clean_acc = uniprot_accession.strip().upper()

        async def _fetch(c: httpx.AsyncClient) -> Optional[StructureHit]:
            url = f"{self.api_url}/{clean_acc}"
            try:
                resp = await c.get(url, timeout=self.timeout)
                if resp.status_code == 200:
                    data = resp.json()
                    if isinstance(data, list) and len(data) > 0:
                        return self._normalize_alphafold_entry(clean_acc, data[0])
                    elif isinstance(data, dict) and "entryId" in data:
                        return self._normalize_alphafold_entry(clean_acc, data)
                    return None
                elif resp.status_code == 404:
                    logger.debug(f"AlphaFold entry for {clean_acc} not found (404)")
                    return None
                else:
                    logger.warning(f"AlphaFold API returned HTTP {resp.status_code} for {clean_acc}")
                    return None
            except Exception as e:
                logger.error(f"Error querying AlphaFold DB for {clean_acc}: {e}")
                return None

        if client:
            return await _fetch(client)
        c = await get_shared_http_client()
        return await _fetch(c)

    def _normalize_alphafold_entry(self, accession: str, entry: Dict[str, Any]) -> StructureHit:
        """Transform raw AlphaFold DB JSON into a normalized StructureHit."""
        entry_id = entry.get("entryId", f"AF-{accession}-F1")
        gene = entry.get("gene") or entry.get("geneSymbol")
        organism = entry.get("organismScientificName")

        # pLDDT metric
        plddt_val = entry.get("globalMetricValue")
        if plddt_val is None:
            plddt_val = entry.get("meanPlddt")

        mean_plddt = float(plddt_val) if plddt_val is not None else None

        seq_start = entry.get("uniprotStart", 1)
        seq_end = entry.get("uniprotEnd")
        target_range = f"{seq_start}-{seq_end}" if seq_end else None

        # Rating based on pLDDT standard AlphaFold thresholds
        quality_rating = "low"
        if mean_plddt is not None:
            if mean_plddt >= 90.0:
                quality_rating = "high"
            elif mean_plddt >= 70.0:
                quality_rating = "medium"
            else:
                quality_rating = "low"

        quality = StructureQualityMetrics(
            mean_plddt=mean_plddt,
            experimental_method="COMPUTATIONAL ALPHAFOLD2",
            quality_rating=quality_rating,
        )

        title = f"AlphaFold prediction for {accession}"
        if gene:
            title += f" ({gene})"

        return StructureHit(
            structure_id=entry_id,
            evidence_tier=StructuralEvidenceTier.TIER_2_PREDICTED_ALPHAFOLD,
            resource=StructureResource.ALPHAFOLD_DB,
            is_experimental=False,
            title=title,
            chain_id="A",
            organism=organism,
            target_range=target_range,
            quality_metrics=quality,
            structure_file_url=entry.get("pdbUrl"),
            cif_file_url=entry.get("cifUrl"),
            pae_image_url=entry.get("paeImageUrl"),
            pae_doc_url=entry.get("paeDocUrl"),
            disclaimer=DISCLAIMER_ALPHAFOLD,
        )


class SwissModelAdapter:
    """
    Tier 3 Adapter: SWISS-MODEL Repository (SIB).
    Retrieves pre-computed homology models based on homologous template structures.
    """

    def __init__(self, timeout: float = 10.0):
        self.settings = get_settings()
        self.api_url = getattr(self.settings, "SWISSMODEL_API_URL", "https://swissmodel.expasy.org/repository/uniprot")
        self.timeout = timeout

    async def get_by_uniprot(
        self,
        uniprot_accession: str,
        client: Optional[httpx.AsyncClient] = None,
    ) -> List[StructureHit]:
        """
        Fetch SWISS-MODEL Repository models for a UniProt accession.
        """
        if not uniprot_accession:
            return []

        clean_acc = uniprot_accession.strip().upper()

        async def _fetch(c: httpx.AsyncClient) -> List[StructureHit]:
            url = f"{self.api_url}/{clean_acc}.json"
            try:
                resp = await c.get(url, timeout=self.timeout)
                if resp.status_code == 200:
                    data = resp.json()
                    structures = data.get("result", {}).get("structures", [])
                    hits: List[StructureHit] = []

                    for s in structures:
                        hit = self._normalize_swissmodel_entry(clean_acc, s)
                        if hit:
                            hits.append(hit)

                    return hits
                elif resp.status_code == 404:
                    logger.debug(f"SWISS-MODEL repository entry for {clean_acc} not found (404)")
                    return []
                else:
                    logger.warning(f"SWISS-MODEL API returned HTTP {resp.status_code} for {clean_acc}")
                    return []
            except Exception as e:
                logger.error(f"Error querying SWISS-MODEL Repository for {clean_acc}: {e}")
                return []

        if client:
            return await _fetch(client)
        c = await get_shared_http_client()
        return await _fetch(c)

    def _normalize_swissmodel_entry(self, accession: str, entry: Dict[str, Any]) -> Optional[StructureHit]:
        """Transform a SWISS-MODEL JSON record into a normalized StructureHit."""
        coordinates_url = entry.get("coordinates")
        template = entry.get("template") or "Unknown_Template"
        model_id = coordinates_url.split("/")[-1] if coordinates_url else f"SM-{accession}-{template}"

        qmean = entry.get("qmean")
        gmean = entry.get("gmean")
        identity = entry.get("identity")
        coverage = entry.get("coverage")

        id_percent = float(identity) * 100.0 if (identity is not None and identity <= 1.0) else (float(identity) if identity is not None else None)
        cov_percent = float(coverage) * 100.0 if (coverage is not None and coverage <= 1.0) else (float(coverage) if coverage is not None else None)
        qmean_val = float(qmean) if qmean is not None else None

        # Quality rating
        quality_rating = "uncertain"
        if qmean_val is not None:
            if qmean_val > -4.0 and (id_percent is not None and id_percent >= 50.0):
                quality_rating = "high"
            elif qmean_val > -6.0 and (id_percent is not None and id_percent >= 30.0):
                quality_rating = "medium"
            else:
                quality_rating = "low"

        quality = StructureQualityMetrics(
            qmean_score=qmean_val,
            gmean_score=float(gmean) if gmean is not None else None,
            sequence_identity=id_percent,
            sequence_coverage=cov_percent,
            experimental_method="HOMOLOGY MODELLING (SWISS-MODEL)",
            quality_rating=quality_rating,
        )

        target_range = None
        from_res = entry.get("from")
        to_res = entry.get("to")
        if from_res and to_res:
            target_range = f"{from_res}-{to_res}"

        return StructureHit(
            structure_id=model_id,
            evidence_tier=StructuralEvidenceTier.TIER_3_HOMOLOGY_REPOSITORY,
            resource=StructureResource.SWISS_MODEL_REPOSITORY,
            is_experimental=False,
            title=f"SWISS-MODEL Homology Model for {accession} (Template {template})",
            chain_id="A",
            sequence_identity_percent=id_percent,
            sequence_coverage_percent=cov_percent,
            target_range=target_range,
            template_range=template,
            quality_metrics=quality,
            structure_file_url=coordinates_url,
            disclaimer=DISCLAIMER_HOMOLOGY_REPOSITORY,
        )
