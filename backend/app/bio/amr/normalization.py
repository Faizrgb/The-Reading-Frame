"""
AMR Evidence Normalization Engine.
Parses heterogeneous raw analytical engine outputs (TSV, JSON, alignment tables)
into the unified NormalizedSourceEvidence biological schema without hardcoding
biological reference dictionaries or phenotypic lookup tables.
"""

from __future__ import annotations

import re
import uuid
from typing import Dict, Any, List, Optional

from app.models_amr import (
    AMRInput,
    AMRDetection,
    AMRResistance,
    AMRMutation,
    AMRGenomicContext,
    RawSourceObservation,
    NormalizedSourceEvidence,
    SourceEvidenceStatus,
    MutationState,
)
from app.bio.amr.canonical_registry import (
    BiologicalRole,
    ResistanceCategory,
    SNPConfirmationStatus,
    chain_reference_hsps,
    classify_evidence_confidence,
    infer_role_and_category,
    intervals_covered_bp,
    lookup_canonical_entry,
    partition_normalized_classes,
)


class AMREvidenceNormalizer:
    """
    Normalizes disparate engine outputs into the unified AMR Evidence Model.
    IMPORTANT: This class strictly enforces the No Biological Hardcoding rule.
    It contains parsing logic and mapping code, but NO hardcoded biological reference dictionaries.
    """

    def normalize_all(
        self,
        raw_observations: List[RawSourceObservation],
        input_data: Optional[AMRInput] = None,
        include_non_detections: bool = True,
        contig_lengths: Optional[Dict[str, int]] = None,
        mutation_screen_status: str = "NOT_RUN",
    ) -> List[NormalizedSourceEvidence]:
        """Normalizes a collection of raw source observations with collinear HSP chaining for BLASTN/MEGARes."""
        from app.config import get_settings
        settings = get_settings()
        max_gap = int(getattr(settings, "AMR_HSP_MAX_GAP_BP", 150))
        max_ovl = int(getattr(settings, "AMR_HSP_MAX_OVERLAP_BP", 50))
        max_evalue = float(getattr(settings, "AMR_MEGARES_EVALUE_MAX", 1e-5))

        normalized: List[NormalizedSourceEvidence] = []
        megares_groups: Dict[tuple, List[RawSourceObservation]] = {}
        non_chained_obs: List[RawSourceObservation] = []

        for obs in raw_observations:
            if not include_non_detections and obs.status not in (
                SourceEvidenceStatus.REPORTED,
                SourceEvidenceStatus.NEGATIVE,
            ):
                continue
            if obs.resource.lower() == "megares" and obs.status == SourceEvidenceStatus.REPORTED:
                # DEF-009: Strictly enforce AMR_MEGARES_EVALUE_MAX in normalization even on raw/mocked inputs
                raw_ev = (obs.raw_data or {}).get("evalue")
                if raw_ev not in (None, "", "NA"):
                    try:
                        if float(raw_ev) > max_evalue:
                            continue
                    except (ValueError, TypeError):
                        pass
            if (
                obs.resource.lower() == "megares"
                and obs.status == SourceEvidenceStatus.REPORTED
                and obs.raw_data.get("sseqid")
                and obs.raw_data.get("qstart") is not None
                and obs.raw_data.get("sstart") is not None
            ):
                key = (str(obs.raw_data.get("qseqid") or ""), str(obs.raw_data.get("sseqid") or ""))
                megares_groups.setdefault(key, []).append(obs)
            else:
                non_chained_obs.append(obs)

        for obs in non_chained_obs:
            try:
                norm_ev = self.normalize(obs, input_data)
                normalized.append(norm_ev)
            except Exception:
                fallback_input = input_data or AMRInput(
                    sequence_id="unknown",
                    sequence_hash="unknown",
                    input_type="unknown",
                )
                normalized.append(
                    NormalizedSourceEvidence(
                        evidence_id=f"ev_err_{uuid.uuid4().hex[:8]}",
                        raw_observation_id=obs.observation_id,
                        input=fallback_input,
                        detection=AMRDetection(determinant_type="ERROR"),
                        resistance=AMRResistance(),
                        provenance=obs.provenance,
                        status=SourceEvidenceStatus.UNAVAILABLE,
                    )
                )

        # Process MEGARes groups with biologically collinear HSP chaining
        for _key, group_obs in megares_groups.items():
            chains = chain_reference_hsps(group_obs, max_gap_bp=max_gap, max_overlap_bp=max_ovl)
            for chain in chains:
                try:
                    if len(chain) == 1:
                        norm_ev = self.normalize_megares(chain[0], input_data)
                    else:
                        norm_ev = self.normalize_megares_chain(chain, input_data)
                    normalized.append(norm_ev)
                except Exception:
                    for obs in chain:
                        normalized.append(self.normalize_megares(obs, input_data))

        return normalized

    def normalize(
        self,
        raw_obs: RawSourceObservation,
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        """Dispatches raw source observation to the corresponding engine normalizer."""
        res_id = raw_obs.resource.lower()
        if "amrfinder" in res_id:
            return self.normalize_amrfinder(raw_obs, input_data)
        elif "card" in res_id or "rgi" in res_id:
            return self.normalize_card_rgi(raw_obs, input_data)
        elif "resfinder" in res_id or "pointfinder" in res_id:
            return self.normalize_resfinder(raw_obs, input_data)
        elif "megares" in res_id:
            return self.normalize_megares(raw_obs, input_data)
        else:
            return self._normalize_generic(raw_obs, input_data)

    # ========================================================================
    # 1. NCBI AMRFinderPlus Normalizer
    # ========================================================================

    def normalize_amrfinder(
        self,
        raw_obs: RawSourceObservation,
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        """
        Parses AMRFinderPlus TSV dictionary output into NormalizedSourceEvidence.
        Extracts gene symbol, sequence name, element type, drug class, coverage, identity,
        and contig coordinates directly from raw fields.
        """
        fallback_input = input_data or AMRInput(
            sequence_id=raw_obs.raw_data.get("Contig id", "unknown"),
            sequence_hash="unknown",
            input_type="nucleotide_fasta",
        )

        # Handle non-reported or error observation
        if raw_obs.status != SourceEvidenceStatus.REPORTED:
            return NormalizedSourceEvidence(
                evidence_id=f"ev_amrfinder_{uuid.uuid4().hex[:8]}",
                raw_observation_id=raw_obs.observation_id,
                input=fallback_input,
                detection=AMRDetection(
                    determinant_type="NOT_REPORTED" if raw_obs.status == SourceEvidenceStatus.NOT_REPORTED else "UNAVAILABLE"
                ),
                resistance=AMRResistance(),
                provenance=raw_obs.provenance,
                status=raw_obs.status,
            )

        data = raw_obs.raw_data
        gene = (
            data.get("Gene symbol")
            or data.get("gene_symbol")
            or data.get("Gene Symbol")
            or data.get("Element symbol")
            or data.get("Element Symbol")
            or data.get("element_symbol")
            or data.get("gene")
            or data.get("Gene")
            or ""
        )
        seq_name = (
            data.get("Sequence name")
            or data.get("sequence_name")
            or data.get("Sequence Name")
            or data.get("Element name")
            or data.get("Element Name")
            or data.get("element_name")
            or ""
        )
        element_type = data.get("Element type") or data.get("element_type") or data.get("Type") or "AMR"
        element_subtype = data.get("Element subtype") or data.get("element_subtype") or data.get("Subtype") or "AMR"
        element_scope = str(data.get("Scope") or data.get("scope") or "").strip()
        method = data.get("Method") or data.get("method") or ""
        amr_class = data.get("Class") or data.get("class") or ""
        subclass = data.get("Subclass") or data.get("subclass") or ""
        ref_accession = (
            data.get("Accession of closest sequence")
            or data.get("accession_of_closest_sequence")
            or data.get("Closest reference accession")
            or data.get("closest_reference_accession")
            or ""
        )
        closest_name = (
            data.get("Name of closest sequence")
            or data.get("name_of_closest_sequence")
            or data.get("Closest reference name")
            or data.get("closest_reference_name")
            or ""
        )
        hmm_id = data.get("HMM id") or data.get("hmm_id") or data.get("HMM accession") or ""

        # Numeric metrics
        def _to_float(val: Any) -> Optional[float]:
            try:
                return float(val) if val not in (None, "", "NA", "NaN") else None
            except (ValueError, TypeError):
                return None

        def _to_int(val: Any) -> Optional[int]:
            try:
                return int(val) if val not in (None, "", "NA", "NaN") else None
            except (ValueError, TypeError):
                return None

        coverage = _to_float(
            data.get("% Coverage of reference sequence")
            or data.get("% coverage of reference sequence")
            or data.get("% Coverage of reference")
            or data.get("% coverage of reference")
            or data.get("coverage")
            or data.get("Coverage")
        )
        identity = _to_float(
            data.get("% Identity to reference sequence")
            or data.get("% identity to reference sequence")
            or data.get("% Identity to reference")
            or data.get("% identity to reference")
            or data.get("identity")
            or data.get("Identity")
        )
        target_len = _to_int(data.get("Target length") or data.get("target_length"))
        ref_len = _to_int(data.get("Reference sequence length") or data.get("reference_sequence_length"))
        align_len = _to_int(data.get("Alignment length") or data.get("alignment_length"))

        # Partial vs full state
        partial_state = "PARTIAL" if "PARTIAL" in method.upper() else "FULL"

        # Coordinates & orientation
        contig = data.get("Contig id", "")
        start = _to_int(data.get("Start"))
        stop = _to_int(data.get("Stop"))
        strand = data.get("Strand", "")
        coord_str = f"{start}..{stop}" if start is not None and stop is not None else None

        classes = [c.strip() for c in re.split(r"[/,;]", amr_class) if c.strip() and c.strip() != "NA"]
        compounds = [c.strip() for c in re.split(r"[/,;]", subclass) if c.strip() and c.strip() != "NA"]
        part_cls = partition_normalized_classes(classes + compounds)
        is_pmut = "POINT" in element_subtype.upper() or "POINT" in element_type.upper()
        gene_sym = gene if gene and gene != "NA" else seq_name
        fam_sym = closest_name if closest_name and closest_name != "NA" else "NOT_PROVIDED"
        role, res_cat, _canon = infer_role_and_category(
            gene=gene_sym,
            family=fam_sym,
            mechanism=method,
            raw_classes=classes,
            is_point_mutation=is_pmut,
            source_type=element_type,
            source_subtype=element_subtype,
            source_scope=element_scope or None,
            detection_method=method,
        )
        conf = classify_evidence_confidence(
            source_resource="amrfinderplus",
            gene=gene_sym,
            identity=identity,
            reference_coverage=coverage,
            query_start=start,
            query_end=stop,
            method_or_cutoff=method,
        )
        is_primary_flag = bool(
            conf["is_primary_resistance_determinant"]
            and res_cat == ResistanceCategory.ANTIBIOTIC
            and role in (
                BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
                BiologicalRole.TARGET_MODIFICATION_OR_MUTATION,
                BiologicalRole.EFFLUX_TRANSPORTER,
            )
        )

        detection = AMRDetection(
            determinant_type=element_subtype if element_subtype and element_subtype != "NA" else element_type,
            gene=gene_sym,
            family=fam_sym,
            allele=gene if gene and gene != "NA" else "NOT_PROVIDED",
            reference_id=ref_accession if ref_accession and ref_accession != "NA" else hmm_id,
            reference_accession=ref_accession if ref_accession and ref_accession != "NA" else None,
            protein=seq_name if seq_name and seq_name != "NA" else "NOT_PROVIDED",
            query_length=target_len,
            reference_length=ref_len,
            identity=identity,
            coverage=coverage,
            reference_coverage=coverage,
            alignment_length=align_len,
            orientation=strand if strand in ("+", "-") else "NOT_ASSESSED",
            partial_full_state=partial_state,
            detection_method=method if method and method != "NA" else None,
            coordinates=coord_str,
            confidence_tier=conf["confidence_tier"],
            confidence_reason=conf["confidence_reason"],
            completeness_state=conf["completeness_state"],
            identification_level=conf["identification_level"],
            biological_role=role.value,
            resistance_category=res_cat.value,
            requires_snp_confirmation=False,
            snp_confirmation_status=conf["snp_confirmation_status"],
            is_primary_resistance_determinant=is_primary_flag,
        )

        # DEF-015: Keep AMRFinderPlus search Method (EXACTX/ALLELEX/BLASTX) in detection_method, NOT mechanism
        canon_entry = lookup_canonical_entry(gene_sym, fam_sym)
        mech_val = (
            canon_entry.mechanism
            if canon_entry and canon_entry.mechanism
            else (seq_name if seq_name and seq_name != "NA" else "NOT_PROVIDED")
        )

        resistance = AMRResistance(
            mechanism=mech_val,
            antimicrobial_class=classes,
            antibiotic_classes=part_cls["antibiotic_classes"],
            biocide_classes=part_cls["biocide_classes"],
            heavy_metal_classes=part_cls["heavy_metal_classes"],
            antimicrobial_compound=compounds,
            predicted_phenotypes=compounds,
            ontology_ids=[ref_accession] if ref_accession and ref_accession != "NA" else [],
            resistance_category=res_cat.value,
            biological_role=role.value,
        )

        context = None
        if contig or start is not None:
            context = AMRGenomicContext(
                contig=contig if contig and contig != "NA" else None,
                start=start,
                end=stop,
                strand=strand if strand in ("+", "-") else None,
            )

        # Check for point mutation in AMRFinder
        mutation = None
        if "POINT" in element_subtype.upper() or "POINT" in element_type.upper():
            # Parse gene / mutation notation if available (e.g. gyrA_S83L)
            match = re.search(r"([A-Za-z0-9_]+)[_:]([A-Za-z])(\d+)([A-Za-z])", gene)
            if match:
                tgt, aaref, pos, aaalt = match.groups()
                mutation = AMRMutation(
                    target=tgt,
                    protein_position=int(pos),
                    amino_acid_ref=aaref,
                    amino_acid_alt=aaalt,
                    mutation_notation=f"{aaref}{pos}{aaalt}",
                    mutation_type="SUBSTITUTION",
                    screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
                )

        return NormalizedSourceEvidence(
            evidence_id=f"ev_amrfinder_{uuid.uuid4().hex[:8]}",
            raw_observation_id=raw_obs.observation_id,
            input=fallback_input,
            detection=detection,
            resistance=resistance,
            mutation=mutation,
            context=context,
            provenance=raw_obs.provenance,
            status=SourceEvidenceStatus.REPORTED,
        )

    # ========================================================================
    # 2. CARD / RGI Normalizer
    # ========================================================================

    def normalize_card_rgi(
        self,
        raw_obs: RawSourceObservation,
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        """
        Parses CARD RGI JSON records (ARO annotations, best identities, drug classes,
        resistance mechanisms, and variant models) into NormalizedSourceEvidence.
        """
        fallback_input = input_data or AMRInput(
            sequence_id=raw_obs.raw_data.get("orf_id", "unknown"),
            sequence_hash="unknown",
            input_type="nucleotide_fasta",
        )

        if raw_obs.status != SourceEvidenceStatus.REPORTED:
            return NormalizedSourceEvidence(
                evidence_id=f"ev_rgi_{uuid.uuid4().hex[:8]}",
                raw_observation_id=raw_obs.observation_id,
                input=fallback_input,
                detection=AMRDetection(
                    determinant_type="NOT_REPORTED" if raw_obs.status == SourceEvidenceStatus.NOT_REPORTED else "UNAVAILABLE"
                ),
                resistance=AMRResistance(),
                provenance=raw_obs.provenance,
                status=raw_obs.status,
            )

        data = raw_obs.raw_data

        # RGI field variations across CLI and REST API versions
        aro_acc = str(data.get("aro_accession") or data.get("ARO_accession") or data.get("ARO_Accession") or "")
        aro_name = data.get("aro_name") or data.get("ARO_name") or data.get("ARO_Name") or ""
        model_name = data.get("model_name") or data.get("Model_name") or data.get("Model_Name") or ""
        model_type = data.get("model_type") or data.get("Model_type") or data.get("Model_Type") or "protein homolog model"

        # Identity and coverage
        identity_val = data.get("perc_identity") or data.get("best_identities") or data.get("Best_Identities") or data.get("identity")
        coverage_val = data.get("percentage_length") or data.get("Percentage Length") or data.get("coverage")
        bit_score_val = data.get("bit_score") or data.get("Bit_Score") or data.get("bitscore") or data.get("pass_bitscore")
        evalue_val = data.get("evalue") or data.get("E_Value") or data.get("e_value")

        def _to_float(v: Any) -> Optional[float]:
            try:
                return float(v) if v is not None and v != "" else None
            except (ValueError, TypeError):
                return None

        def _to_int(v: Any) -> Optional[int]:
            try:
                return int(v) if v is not None and v != "" else None
            except (ValueError, TypeError):
                return None

        identity = _to_float(identity_val)
        coverage = _to_float(coverage_val)
        bit_score = _to_float(bit_score_val)
        evalue = _to_float(evalue_val)

        # Extract categories from ARO_category dict if present
        aro_cat = data.get("ARO_category") or data.get("aro_category") or {}
        gene_family = ""
        classes: List[str] = []
        compounds: List[str] = []
        mech = ""

        if isinstance(aro_cat, dict):
            for cat_id, cat_info in aro_cat.items():
                if isinstance(cat_info, dict):
                    cat_class = cat_info.get("category_aro_class_name", "")
                    cat_name = cat_info.get("category_aro_name", "")
                    if cat_class == "Drug Class" and cat_name and cat_name not in classes:
                        classes.append(cat_name)
                    elif cat_class == "Resistance Mechanism" and cat_name:
                        mech = cat_name if not mech else f"{mech}, {cat_name}"
                    elif cat_class == "AMR Gene Family" and cat_name:
                        gene_family = cat_name

        if not mech:
            mech_raw = data.get("resistance_mechanism") or data.get("Resistance Mechanism") or "NOT_PROVIDED"
            if isinstance(mech_raw, dict):
                mech = ", ".join(mech_raw.keys())
            else:
                mech = str(mech_raw)

        drug_class_raw = data.get("drug_class") or data.get("Drug Class") or {}

        if isinstance(drug_class_raw, dict):
            for k, v in drug_class_raw.items():
                if k and k not in classes:
                    classes.append(str(k))
                if isinstance(v, list):
                    for comp in v:
                        if comp and comp not in compounds:
                            compounds.append(str(comp))
                elif isinstance(v, str) and v and v not in compounds:
                    compounds.append(v)
        elif isinstance(drug_class_raw, list):
            for x in drug_class_raw:
                if x and str(x) not in classes:
                    classes.append(str(x))
        elif isinstance(drug_class_raw, str) and drug_class_raw:
            for c in re.split(r"[/,;]", drug_class_raw):
                if c.strip() and c.strip() not in classes:
                    classes.append(c.strip())

        # Contig coordinates (handle RGI prodigal orf_id headers like 'AM991977.1_25 # 20587 # 21513 # -1 # ...')
        orf_from_val = data.get("orf_from")
        orf_from_int = _to_int(orf_from_val)
        start = _to_int(data.get("orf_start") or data.get("query_start") or data.get("start") or data.get("Start"))
        if start is None and orf_from_int is not None:
            start = orf_from_int
        stop = _to_int(data.get("orf_end") or data.get("query_end") or data.get("orf_to") or data.get("stop") or data.get("end") or data.get("Stop"))
        strand_raw = str(data.get("orf_strand") or data.get("strand") or "").strip()
        contig_id = str(
            data.get("contig")
            or data.get("Contig")
            or (orf_from_val if (orf_from_int is None and orf_from_val) else "")
            or ""
        ).strip()

        orf_id_str = str(data.get("orf_id") or "")
        if " # " in orf_id_str:
            orf_parts = [p.strip() for p in orf_id_str.split("#")]
            if not contig_id and orf_parts[0]:
                contig_id = orf_parts[0].rsplit("_", 1)[0]
            if start is None and len(orf_parts) >= 2:
                start = _to_int(orf_parts[1])
            if stop is None and len(orf_parts) >= 3:
                stop = _to_int(orf_parts[2])
            if not strand_raw and len(orf_parts) >= 4:
                strand_raw = orf_parts[3]

        if strand_raw in ("-1", "-", "REVERSE"):
            strand = "-"
        elif strand_raw in ("1", "+", "FORWARD"):
            strand = "+"
        else:
            strand = ""

        # Reference coverage calculation from RGI percentage_length or query/reference sequences
        ref_cov = _to_float(
            data.get("percentage_length_of_reference_sequence")
            or data.get("percentage_length")
            or data.get("Percentage Length")
            or data.get("coverage")
        )
        q_aa = str(data.get("query") or data.get("orf_prot_sequence") or "").strip()
        r_aa = str(data.get("sequence_from_db") or data.get("sequence_from_broadstreet") or "").strip()
        ref_len_aa = len(r_aa) if r_aa else None
        align_len_aa = len(q_aa) if q_aa else None
        if ref_cov is None and q_aa and r_aa and len(r_aa) > 0:
            ref_cov = round(min(100.0, (len(q_aa) / len(r_aa)) * 100.0), 2)
        if coverage is None and ref_cov is not None:
            coverage = ref_cov

        # Parse mutation FIRST so variant/overexpression models without a verified SNP are properly gated
        mutation = None
        snps = data.get("snps") or data.get("SNPs") or data.get("mutation")
        raw_snp_dict = data.get("snp") if isinstance(data.get("snp"), dict) else None
        raw_qsnp_dict = data.get("query_snp") if isinstance(data.get("query_snp"), dict) else None

        if snps:
            if isinstance(snps, list) and len(snps) > 0:
                snp_item = snps[0]
                if isinstance(snp_item, dict):
                    mutation = AMRMutation(
                        target=aro_name or model_name,
                        protein_position=_to_int(snp_item.get("position")),
                        amino_acid_ref=snp_item.get("ref_aa"),
                        amino_acid_alt=snp_item.get("alt_aa"),
                        mutation_notation=str(snp_item.get("mutation", "")),
                        mutation_type="SUBSTITUTION",
                        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
                    )
                elif isinstance(snp_item, str):
                    mutation = AMRMutation(
                        target=aro_name or model_name,
                        mutation_notation=snp_item,
                        mutation_type="SUBSTITUTION",
                        screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
                    )
            elif isinstance(snps, str):
                mutation = AMRMutation(
                    target=aro_name or model_name,
                    mutation_notation=snps,
                    mutation_type="SUBSTITUTION",
                    screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
                )
        elif raw_snp_dict:
            orig_aa = str(raw_snp_dict.get("original") or "").strip().upper()
            chg_aa = str(raw_snp_dict.get("change") or "").strip().upper()
            pos_aa = _to_int(raw_snp_dict.get("position"))
            # Guard against CARD RGI hit_start offset artifacts (e.g. wild-type E. coli EF-Tu where
            # query[qpos-1] == sequence_from_db[qpos-1], meaning no actual amino acid substitution exists).
            is_offset_artifact = False
            if raw_qsnp_dict and q_aa and r_aa:
                q_pos = _to_int(raw_qsnp_dict.get("position"))
                if q_pos is not None and 1 <= q_pos <= len(q_aa) and 1 <= q_pos <= len(r_aa):
                    if q_aa[q_pos - 1] == r_aa[q_pos - 1]:
                        is_offset_artifact = True
            if orig_aa and chg_aa and pos_aa is not None and not is_offset_artifact:
                mutation = AMRMutation(
                    target=aro_name or model_name,
                    protein_position=pos_aa,
                    amino_acid_ref=orig_aa,
                    amino_acid_alt=chg_aa,
                    mutation_notation=f"{orig_aa}{pos_aa}{chg_aa}",
                    mutation_type="SUBSTITUTION",
                    screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
                )

        from app.config import get_settings
        min_id = float(getattr(get_settings(), "AMR_MIN_IDENTITY_PERCENT", 80.0))

        gene_sym = aro_name or model_name
        fam_sym = gene_family or (model_name if model_name != aro_name else "NOT_PROVIDED")
        part_cls = partition_normalized_classes(classes + compounds)
        model_low = model_type.lower()
        is_pmut = "variant" in model_low
        is_overexpr = "overexpression" in model_low
        # Protein variant and overexpression models require a verified resistance SNP
        req_snp = bool((is_pmut or is_overexpr) and mutation is None)
        snp_confirmed = bool((is_pmut or is_overexpr) and mutation is not None)

        role, res_cat, _canon = infer_role_and_category(
            gene=gene_sym,
            family=fam_sym,
            mechanism=mech,
            raw_classes=classes,
            requires_snp=req_snp,
            is_point_mutation=(is_pmut and mutation is not None),
            model_type=model_type,
        )
        conf = classify_evidence_confidence(
            source_resource="card_rgi",
            gene=gene_sym,
            identity=identity,
            reference_coverage=ref_cov,
            query_start=start,
            query_end=stop,
            requires_snp_confirmation=req_snp,
            snp_confirmed=snp_confirmed,
            method_or_cutoff=str(data.get("type_match") or data.get("cut_off") or "Strict"),
            min_identity_tier_a=min_id,
        )
        is_primary_flag = bool(
            conf["is_primary_resistance_determinant"]
            and res_cat == ResistanceCategory.ANTIBIOTIC
            and role in (
                BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
                BiologicalRole.TARGET_MODIFICATION_OR_MUTATION,
                BiologicalRole.EFFLUX_TRANSPORTER,
            )
            and not req_snp
        )
        ref_id_str = f"ARO:{aro_acc}" if aro_acc and not aro_acc.startswith("ARO:") else (aro_acc or "NOT_PROVIDED")

        detection = AMRDetection(
            determinant_type="POINT_MUTATION" if is_pmut else "GENE",
            gene=gene_sym,
            family=fam_sym,
            allele=gene_sym,
            reference_id=ref_id_str,
            reference_accession=ref_id_str if ref_id_str != "NOT_PROVIDED" else None,
            protein=model_name or "NOT_PROVIDED",
            reference_length=ref_len_aa,
            alignment_length=align_len_aa,
            identity=identity,
            coverage=coverage,
            reference_coverage=ref_cov,
            score=bit_score,
            e_value=evalue,
            orientation=strand if strand in ("+", "-") else "NOT_ASSESSED",
            partial_full_state="FULL" if (ref_cov is None or ref_cov >= 90.0) else "PARTIAL",
            coordinates=f"{start}..{stop}" if start is not None and stop is not None else None,
            confidence_tier=conf["confidence_tier"],
            confidence_reason=conf["confidence_reason"],
            completeness_state=conf["completeness_state"],
            identification_level=conf["identification_level"],
            biological_role=role.value,
            resistance_category=res_cat.value,
            requires_snp_confirmation=req_snp,
            snp_confirmation_status=conf["snp_confirmation_status"],
            is_primary_resistance_determinant=is_primary_flag,
        )

        ontology_ids = [detection.reference_id] if detection.reference_id != "NOT_PROVIDED" else []
        resistance = AMRResistance(
            mechanism=mech,
            antimicrobial_class=classes,
            antibiotic_classes=part_cls["antibiotic_classes"],
            biocide_classes=part_cls["biocide_classes"],
            heavy_metal_classes=part_cls["heavy_metal_classes"],
            antimicrobial_compound=compounds,
            predicted_phenotypes=compounds,
            ontology_ids=ontology_ids,
            resistance_category=res_cat.value,
            biological_role=role.value,
        )

        context = None
        if contig_id or start is not None:
            context = AMRGenomicContext(
                contig=contig_id or None,
                start=start,
                end=stop,
                strand=strand if strand in ("+", "-") else None,
            )

        return NormalizedSourceEvidence(
            evidence_id=f"ev_rgi_{uuid.uuid4().hex[:8]}",
            raw_observation_id=raw_obs.observation_id,
            input=fallback_input,
            detection=detection,
            resistance=resistance,
            mutation=mutation,
            context=context,
            provenance=raw_obs.provenance,
            status=SourceEvidenceStatus.REPORTED,
        )

    # ========================================================================
    # 3. ResFinder & PointFinder Normalizer
    # ========================================================================

    def normalize_resfinder(
        self,
        raw_obs: RawSourceObservation,
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        """
        Parses ResFinder acquired genes and PointFinder chromosomal point mutations
        into NormalizedSourceEvidence.
        """
        fallback_input = input_data or AMRInput(
            sequence_id="unknown",
            sequence_hash="unknown",
            input_type="nucleotide_fasta",
        )

        if raw_obs.status != SourceEvidenceStatus.REPORTED:
            return NormalizedSourceEvidence(
                evidence_id=f"ev_resfinder_{uuid.uuid4().hex[:8]}",
                raw_observation_id=raw_obs.observation_id,
                input=fallback_input,
                detection=AMRDetection(
                    determinant_type="NOT_REPORTED" if raw_obs.status == SourceEvidenceStatus.NOT_REPORTED else "UNAVAILABLE"
                ),
                resistance=AMRResistance(),
                provenance=raw_obs.provenance,
                status=raw_obs.status,
            )

        data = raw_obs.raw_data

        def _to_float(v: Any) -> Optional[float]:
            try:
                return float(v) if v is not None and v != "" else None
            except (ValueError, TypeError):
                return None

        def _to_int(v: Any) -> Optional[int]:
            try:
                return int(v) if v is not None and v != "" else None
            except (ValueError, TypeError):
                return None

        # Check whether this is a PointFinder mutation record or Acquired Gene record
        is_point_mutation = (
            "point_gene" in data
            or "ref_aa" in data
            or "var_aa" in data
            or "Amino acid change" in data
            or "Nucleotide change" in data
            or "Mutation" in data
        )

        if is_point_mutation:
            point_gene = (
                data.get("point_gene")
                or data.get("Gene")
                or data.get("gene")
                or "UNKNOWN_GENE"
            )
            ref_aa = str(data.get("ref_aa") or "").strip().upper()
            var_aa = str(data.get("var_aa") or "").strip().upper()
            pos = _to_int(data.get("ref_start_pos") or data.get("pos") or data.get("position") or data.get("Position"))
            raw_phenos = data.get("phenotypes")
            if isinstance(raw_phenos, list) and raw_phenos:
                pheno_items = [str(p).strip() for p in raw_phenos if p and str(p).strip()]
                phenotype = ", ".join(pheno_items)
            else:
                phenotype = (
                    data.get("phenotype")
                    or data.get("Resistance")
                    or data.get("resistance")
                    or data.get("Phenotype")
                    or "NOT_PROVIDED"
                )
                pheno_items = [c.strip() for c in re.split(r"[/,;]", str(phenotype)) if c.strip() and c.strip() != "NOT_PROVIDED"]

            # Try parsing Amino acid change (e.g. "Ser -> Leu" or "p.S83L")
            aa_change = str(data.get("Amino acid change") or "")
            raw_mut_str = str(data.get("seq_var") or data.get("Mutation") or data.get("mutation") or "").strip()
            mut_str = raw_mut_str[2:] if raw_mut_str.lower().startswith("p.") else raw_mut_str

            if not ref_aa and not var_aa and aa_change:
                # e.g., "Ser -> Leu" or "S -> L"
                if "->" in aa_change:
                    parts = aa_change.split("->")
                    ref_aa = parts[0].strip()
                    var_aa = parts[1].strip()

            if not pos and mut_str:
                # e.g. "p.S83L" or "S83L" or "83"
                m = re.search(r"(\d+)", mut_str)
                if m:
                    pos = int(m.group(1))

            notation = mut_str or (f"{ref_aa}{pos}{var_aa}" if ref_aa and pos and var_aa else f"{point_gene}_MUT")
            part_cls = partition_normalized_classes(pheno_items)
            pheno_classes = part_cls["all_canonical_classes"] or pheno_items

            q_start = _to_int(data.get("query_start_pos"))
            q_end = _to_int(data.get("query_end_pos"))
            q_contig = str(data.get("query_id") or "").strip() or None
            if q_contig and " " in q_contig:
                q_contig = q_contig.split()[0]
            pf_ident = _to_float(data.get("identity"))
            pf_cov = _to_float(data.get("coverage"))
            ref_id_val = str(data.get("ref_acc") or data.get("ref_id") or data.get("accession") or data.get("PMID") or "NOT_PROVIDED")

            detection = AMRDetection(
                determinant_type="POINT_MUTATION",
                gene=point_gene,
                family=point_gene,
                allele=f"{point_gene}_{notation}",
                reference_id=ref_id_val,
                reference_accession=ref_id_val if ref_id_val != "NOT_PROVIDED" else None,
                protein=point_gene,
                identity=pf_ident,
                coverage=pf_cov,
                reference_coverage=pf_cov,
                coordinates=f"{q_start}..{q_end}" if q_start is not None and q_end is not None else None,
                confidence_tier="TIER_A",
                confidence_reason=f"PointFinder curated chromosomal resistance mutation ({point_gene} {notation}).",
                completeness_state="COMPLETE_GENE_MATCH",
                identification_level="EXACT_ALLELE",
                biological_role=BiologicalRole.TARGET_MODIFICATION_OR_MUTATION.value,
                resistance_category=ResistanceCategory.ANTIBIOTIC.value,
                requires_snp_confirmation=False,
                snp_confirmation_status=SNPConfirmationStatus.SNP_CONFIRMED.value,
                is_primary_resistance_determinant=True,
            )

            resistance = AMRResistance(
                mechanism="target_modification",
                antimicrobial_class=pheno_items,
                antibiotic_classes=part_cls["antibiotic_classes"],
                biocide_classes=part_cls["biocide_classes"],
                heavy_metal_classes=part_cls["heavy_metal_classes"],
                antimicrobial_compound=pheno_items if pheno_items else ([phenotype] if phenotype != "NOT_PROVIDED" else []),
                predicted_phenotypes=pheno_items if pheno_items else ([phenotype] if phenotype != "NOT_PROVIDED" else []),
                resistance_category=ResistanceCategory.ANTIBIOTIC.value,
                biological_role=BiologicalRole.TARGET_MODIFICATION_OR_MUTATION.value,
            )

            mutation = AMRMutation(
                target=point_gene,
                protein_position=pos,
                amino_acid_ref=ref_aa if ref_aa else None,
                amino_acid_alt=var_aa if var_aa else None,
                mutation_notation=notation,
                mutation_type="SUBSTITUTION",
                screening_state=MutationState.KNOWN_AMR_ASSOCIATED,
            )

            pf_context = None
            if q_contig or q_start is not None:
                pf_context = AMRGenomicContext(
                    contig=q_contig,
                    start=min(q_start, q_end) if (q_start is not None and q_end is not None) else q_start,
                    end=max(q_start, q_end) if (q_start is not None and q_end is not None) else q_end,
                )

            return NormalizedSourceEvidence(
                evidence_id=f"ev_resfinder_{uuid.uuid4().hex[:8]}",
                raw_observation_id=raw_obs.observation_id,
                input=fallback_input,
                detection=detection,
                resistance=resistance,
                mutation=mutation,
                context=pf_context,
                provenance=raw_obs.provenance,
                status=SourceEvidenceStatus.REPORTED,
            )

        else:
            # Acquired Gene Record
            gene_name = (
                data.get("Resistance gene")
                or data.get("name")
                or data.get("gene")
                or data.get("Gene")
                or data.get("hit")
                or "UNKNOWN_GENE"
            )
            identity = _to_float(data.get("Identity") or data.get("identity") or data.get("identity_percent"))
            coverage = _to_float(data.get("Coverage") or data.get("coverage") or data.get("coverage_percent"))
            phenotype = (
                data.get("Phenotype")
                or data.get("phenotype")
                or data.get("Resistance")
                or data.get("resistance")
                or "NOT_PROVIDED"
            )
            acc = str(data.get("Accession no.") or data.get("accession") or data.get("ref_acc") or data.get("ref_id") or "NOT_PROVIDED")
            ref_id_full = str(data.get("ref_id") or acc)

            pheno_classes = [c.strip() for c in re.split(r"[/,;]", phenotype) if c.strip() and c.strip() != "NOT_PROVIDED"]
            raw_phenos = data.get("phenotypes") or []
            if isinstance(raw_phenos, list):
                for p_item in raw_phenos:
                    if p_item and str(p_item).strip() not in pheno_classes:
                        pheno_classes.append(str(p_item).strip())

            part_cls = partition_normalized_classes(pheno_classes)
            # If ResFinder gave drug compounds in phenotypes[] (e.g. amoxicillin, ampicillin), include canonical class
            for c_abx in part_cls["antibiotic_classes"]:
                if c_abx not in pheno_classes:
                    pheno_classes.append(c_abx)

            start = _to_int(data.get("start") or data.get("Start") or data.get("query_start_pos"))
            stop = _to_int(data.get("end") or data.get("stop") or data.get("Stop") or data.get("query_end_pos"))
            pos_in_contig = str(data.get("Position in contig") or "")
            if start is None and pos_in_contig and ".." in pos_in_contig:
                pos_parts = pos_in_contig.split("..")
                start = _to_int(pos_parts[0])
                stop = _to_int(pos_parts[1])

            if start is not None and stop is not None and start > stop:
                start, stop = stop, start

            strand = str(data.get("strand") or data.get("Strand") or "")
            contig = str(data.get("Contig") or data.get("contig") or "").strip()
            if not contig and data.get("query_id"):
                contig = str(data.get("query_id")).strip().split()[0]

            ref_len = _to_int(data.get("ref_seq_length") or data.get("reference_length"))
            align_len = _to_int(data.get("alignment_length") or data.get("length"))
            if coverage is None and ref_len and ref_len > 0 and align_len:
                coverage = round(min(100.0, (align_len / ref_len) * 100.0), 2)

            canon_entry = lookup_canonical_entry(gene_name)
            notes_list = data.get("notes") if isinstance(data.get("notes"), list) else []
            note_fam = next((str(n).strip() for n in notes_list if n and str(n).strip()), "")
            fam_val = canon_entry.gene_family if canon_entry else (note_fam or "NOT_PROVIDED")

            role, res_cat, _canon = infer_role_and_category(
                gene=gene_name,
                family=fam_val,
                mechanism="acquired_resistance_gene",
                raw_classes=pheno_classes,
            )
            conf = classify_evidence_confidence(
                source_resource="resfinder",
                gene=gene_name,
                identity=identity,
                reference_coverage=coverage,
                query_start=start,
                query_end=stop,
            )

            detection = AMRDetection(
                determinant_type="GENE",
                gene=gene_name,
                family=fam_val,
                allele=gene_name,
                reference_id=acc,
                reference_accession=ref_id_full if ref_id_full != "NOT_PROVIDED" else None,
                protein=gene_name,
                reference_length=ref_len,
                alignment_length=align_len,
                identity=identity,
                coverage=coverage,
                reference_coverage=coverage,
                orientation=strand if strand in ("+", "-") else "NOT_ASSESSED",
                partial_full_state="FULL" if (coverage is None or coverage >= 90.0) else "PARTIAL",
                coordinates=f"{start}..{stop}" if start is not None and stop is not None else None,
                confidence_tier=conf["confidence_tier"],
                confidence_reason=conf["confidence_reason"],
                completeness_state=conf["completeness_state"],
                identification_level=conf["identification_level"],
                biological_role=role.value,
                resistance_category=res_cat.value,
                requires_snp_confirmation=False,
                snp_confirmation_status=conf["snp_confirmation_status"],
                is_primary_resistance_determinant=conf["is_primary_resistance_determinant"],
            )

            compounds = [str(p).strip() for p in raw_phenos if p and str(p).strip()] if isinstance(raw_phenos, list) and raw_phenos else ([phenotype] if phenotype != "NOT_PROVIDED" else [])
            resistance = AMRResistance(
                mechanism="acquired_resistance_gene",
                antimicrobial_class=pheno_classes,
                antibiotic_classes=part_cls["antibiotic_classes"],
                biocide_classes=part_cls["biocide_classes"],
                heavy_metal_classes=part_cls["heavy_metal_classes"],
                antimicrobial_compound=compounds,
                predicted_phenotypes=compounds,
                ontology_ids=[acc] if acc != "NOT_PROVIDED" else [],
                resistance_category=res_cat.value,
                biological_role=role.value,
            )

            context = None
            if contig or start is not None:
                context = AMRGenomicContext(
                    contig=contig or None,
                    start=start,
                    end=stop,
                    strand=strand if strand in ("+", "-") else None,
                )

            return NormalizedSourceEvidence(
                evidence_id=f"ev_resfinder_{uuid.uuid4().hex[:8]}",
                raw_observation_id=raw_obs.observation_id,
                input=fallback_input,
                detection=detection,
                resistance=resistance,
                mutation=None,
                context=context,
                provenance=raw_obs.provenance,
                status=SourceEvidenceStatus.REPORTED,
            )

    # ========================================================================
    # 4. MEGARes Normalizer
    # ========================================================================

    def normalize_megares(
        self,
        raw_obs: RawSourceObservation,
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        """
        Parses MEGARes alignment tables and header ontology records
        (Class|Mechanism|Group|Gene) into NormalizedSourceEvidence.
        """
        fallback_input = input_data or AMRInput(
            sequence_id=raw_obs.raw_data.get("qseqid", "unknown"),
            sequence_hash="unknown",
            input_type="nucleotide_fasta",
        )

        if raw_obs.status != SourceEvidenceStatus.REPORTED:
            return NormalizedSourceEvidence(
                evidence_id=f"ev_megares_{uuid.uuid4().hex[:8]}",
                raw_observation_id=raw_obs.observation_id,
                input=fallback_input,
                detection=AMRDetection(
                    determinant_type="NOT_REPORTED" if raw_obs.status == SourceEvidenceStatus.NOT_REPORTED else "UNAVAILABLE"
                ),
                resistance=AMRResistance(),
                provenance=raw_obs.provenance,
                status=raw_obs.status,
            )

        data = raw_obs.raw_data

        def _to_float(v: Any) -> Optional[float]:
            try:
                return float(v) if v is not None and v != "" else None
            except (ValueError, TypeError):
                return None

        def _to_int(v: Any) -> Optional[int]:
            try:
                return int(v) if v is not None and v != "" else None
            except (ValueError, TypeError):
                return None

        megares_type = data.get("megares_type", "")
        megares_class = data.get("megares_class", "")
        megares_mech = data.get("megares_mechanism", "")
        megares_grp = data.get("megares_group", "")
        megares_gene = data.get("megares_gene", "")
        sseqid = data.get("sseqid", "")

        # If header fields weren't split beforehand, extract from sseqid (pipe-delimited)
        if sseqid and (not megares_class or not megares_type):
            parts = sseqid.split("|")
            if len(parts) >= 5:
                # MEG_1|Drugs|Betalactams|Class_A_betalactamases|TEM
                megares_type = megares_type or parts[1]
                megares_class = megares_class or parts[2]
                megares_mech = megares_mech or parts[3]
                megares_grp = megares_grp or parts[4]
                megares_gene = megares_gene or parts[4]
            elif len(parts) == 4:
                # Drugs|Betalactams|Class_A_betalactamases|TEM
                megares_type = megares_type or parts[0]
                megares_class = megares_class or parts[1]
                megares_mech = megares_mech or parts[2]
                megares_grp = megares_grp or parts[3]
                megares_gene = megares_gene or parts[3]

        identity = _to_float(data.get("pident"))
        align_len = _to_int(data.get("length"))
        mismatches = _to_int(data.get("mismatch"))
        gaps = _to_int(data.get("gapopen"))
        evalue = _to_float(data.get("evalue"))
        bitscore = _to_float(data.get("bitscore"))

        qseqid = data.get("qseqid", "")
        qstart = _to_int(data.get("qstart"))
        qend = _to_int(data.get("qend"))
        sstart = _to_int(data.get("sstart"))
        send = _to_int(data.get("send"))
        qlen = _to_int(data.get("qlen"))
        slen = _to_int(data.get("slen"))
        qcovhsp = _to_float(data.get("qcovhsp"))

        # Compute actual query and reference coverage from lengths & alignment spans (never substitute identity)
        query_coverage: Optional[float] = None
        if qcovhsp is not None and 0.0 <= qcovhsp <= 100.0:
            query_coverage = round(qcovhsp, 2)
        elif qlen and qlen > 0 and qstart is not None and qend is not None:
            q_span = abs(qend - qstart) + 1
            query_coverage = round(min(100.0, (q_span / qlen) * 100.0), 2)

        reference_coverage: Optional[float] = None
        if slen and slen > 0 and sstart is not None and send is not None:
            s_span = abs(send - sstart) + 1
            reference_coverage = round(min(100.0, (s_span / slen) * 100.0), 2)

        strand = "+"
        if sstart is not None and send is not None and send < sstart:
            strand = "-"
        elif qstart is not None and qend is not None and qend < qstart:
            strand = "-"

        partial_full = "UNKNOWN"
        if reference_coverage is not None:
            from app.config import get_settings
            full_heur = float(getattr(get_settings(), "AMR_FULL_COVERAGE_HEURISTIC_PERCENT", 90.0))
            # Classification heuristic only (not a universal AMR detection threshold)
            partial_full = "FULL" if reference_coverage >= full_heur else "PARTIAL"

        ref_acc = sseqid.split("|")[0] if sseqid and "|" in sseqid else (sseqid or None)
        req_snp = bool(
            data.get("requires_snp_confirmation")
            or ("RequiresSNPConfirmation" in str(sseqid))
            or ("mutant_porin" in (megares_mech or "").lower())
        )
        gene_sym = megares_gene or megares_grp or sseqid
        fam_sym = megares_grp or "NOT_PROVIDED"
        classes = [megares_class] if megares_class else []
        part_cls = partition_normalized_classes(classes)

        from app.config import get_settings
        settings = get_settings()
        tier_a_cov = float(getattr(settings, "AMR_TIER_A_REF_COVERAGE_PERCENT", 80.0))
        tier_b_cov = float(getattr(settings, "AMR_TIER_B_REF_COVERAGE_PERCENT", 50.0))
        min_id = float(getattr(settings, "AMR_MIN_IDENTITY_PERCENT", 80.0))

        role, res_cat, _canon = infer_role_and_category(
            gene=gene_sym,
            family=fam_sym,
            mechanism=megares_mech,
            raw_classes=classes,
            requires_snp=req_snp,
            source_type=megares_type or None,
        )
        conf = classify_evidence_confidence(
            source_resource="megares",
            gene=gene_sym,
            identity=identity,
            reference_coverage=reference_coverage,
            query_coverage=query_coverage,
            query_start=min(qstart, qend) if (qstart is not None and qend is not None) else qstart,
            query_end=max(qstart, qend) if (qstart is not None and qend is not None) else qend,
            query_length=qlen,
            requires_snp_confirmation=req_snp,
            tier_a_ref_cov_min=tier_a_cov,
            tier_b_ref_cov_min=tier_b_cov,
            min_identity_tier_a=min_id,
        )
        is_primary_flag = bool(
            conf["is_primary_resistance_determinant"]
            and res_cat == ResistanceCategory.ANTIBIOTIC
            and role in (
                BiologicalRole.ACQUIRED_ANTIBIOTIC_RESISTANCE_GENE,
                BiologicalRole.TARGET_MODIFICATION_OR_MUTATION,
                BiologicalRole.EFFLUX_TRANSPORTER,
            )
        )

        hsp_rec = {
            "raw_observation_id": raw_obs.observation_id,
            "qstart": min(qstart, qend) if (qstart is not None and qend is not None) else qstart,
            "qend": max(qstart, qend) if (qstart is not None and qend is not None) else qend,
            "sstart": min(sstart, send) if (sstart is not None and send is not None) else sstart,
            "send": max(sstart, send) if (sstart is not None and send is not None) else send,
            "strand": strand,
            "pident": identity,
            "length": align_len,
            "mismatches": mismatches,
            "gaps": gaps,
            "evalue": evalue,
            "bitscore": bitscore,
        }

        detection = AMRDetection(
            determinant_type="GENE",
            gene=gene_sym,
            family=fam_sym,
            allele=megares_gene or "NOT_PROVIDED",
            reference_id=sseqid,
            reference_accession=ref_acc,
            protein=megares_gene or "NOT_PROVIDED",
            identity=identity,
            coverage=reference_coverage if reference_coverage is not None else query_coverage,
            query_coverage=query_coverage,
            reference_coverage=reference_coverage,
            query_length=qlen,
            reference_length=slen,
            alignment_length=align_len,
            mismatches=mismatches,
            gaps=gaps,
            score=bitscore,
            e_value=evalue,
            partial_full_state=partial_full,
            coordinates=f"{qstart}..{qend}" if qstart is not None and qend is not None else None,
            subject_start=hsp_rec["sstart"],
            subject_end=hsp_rec["send"],
            hsp_count=1,
            hsp_records=[hsp_rec],
            confidence_tier=conf["confidence_tier"],
            confidence_reason=conf["confidence_reason"],
            completeness_state=conf["completeness_state"],
            identification_level=conf["identification_level"],
            biological_role=role.value,
            resistance_category=res_cat.value,
            requires_snp_confirmation=req_snp,
            snp_confirmation_status=conf["snp_confirmation_status"],
            is_primary_resistance_determinant=is_primary_flag,
        )

        resistance = AMRResistance(
            mechanism=megares_mech or "NOT_PROVIDED",
            antimicrobial_class=classes,
            antibiotic_classes=part_cls["antibiotic_classes"],
            biocide_classes=part_cls["biocide_classes"],
            heavy_metal_classes=part_cls["heavy_metal_classes"],
            antimicrobial_compound=[],
            ontology_ids=[sseqid] if sseqid else [],
            resistance_category=res_cat.value,
            biological_role=role.value,
        )

        context = None
        if qseqid or qstart is not None:
            context = AMRGenomicContext(
                contig=qseqid or None,
                start=min(qstart, qend) if (qstart is not None and qend is not None) else qstart,
                end=max(qstart, qend) if (qstart is not None and qend is not None) else qend,
                strand=strand,
            )

        return NormalizedSourceEvidence(
            evidence_id=f"ev_megares_{uuid.uuid4().hex[:8]}",
            raw_observation_id=raw_obs.observation_id,
            input=fallback_input,
            detection=detection,
            resistance=resistance,
            mutation=None,
            context=context,
            provenance=raw_obs.provenance,
            status=SourceEvidenceStatus.REPORTED,
        )

    def normalize_megares_chain(
        self,
        chain: List[RawSourceObservation],
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        """
        Normalizes a collinear chain of multiple BLASTN HSPs for the same (qseqid, sseqid, strand).
        Computes interval-merged reference and query coverage (no double-counting) and
        aligned-non-gap-weighted percentage identity while retaining individual HSP records.
        """
        single_evs = [self.normalize_megares(obs, input_data) for obs in chain]
        first = single_evs[0]
        qlen = first.detection.query_length
        slen = first.detection.reference_length

        q_intervals = [
            (e.context.start, e.context.end)
            for e in single_evs
            if e.context and e.context.start is not None and e.context.end is not None
        ]
        s_intervals = [
            (e.detection.subject_start, e.detection.subject_end)
            for e in single_evs
            if e.detection.subject_start is not None and e.detection.subject_end is not None
        ]

        q_cov_bp = intervals_covered_bp(q_intervals)
        s_cov_bp = intervals_covered_bp(s_intervals)

        q_cov = round(min(100.0, (q_cov_bp / qlen) * 100.0), 2) if (qlen and qlen > 0 and q_cov_bp > 0) else first.detection.query_coverage
        r_cov = round(min(100.0, (s_cov_bp / slen) * 100.0), 2) if (slen and slen > 0 and s_cov_bp > 0) else first.detection.reference_coverage

        # Weighted identity across collinear HSPs by aligned non-gap positions
        weighted_num = 0.0
        weighted_den = 0.0
        total_align_len = 0
        total_mismatches = 0
        total_gaps = 0
        best_bitscore = None
        best_evalue = None
        hsp_records = []

        for e in single_evs:
            d = e.detection
            alen = d.alignment_length or 0
            g = d.gaps or 0
            non_gap = max(1, alen - g)
            if d.identity is not None:
                weighted_num += d.identity * non_gap
                weighted_den += non_gap
            total_align_len += alen
            total_mismatches += (d.mismatches or 0)
            total_gaps += g
            if d.score is not None and (best_bitscore is None or d.score > best_bitscore):
                best_bitscore = d.score
            if d.e_value is not None and (best_evalue is None or d.e_value < best_evalue):
                best_evalue = d.e_value
            hsp_records.extend(d.hsp_records)

        weighted_identity = round(weighted_num / weighted_den, 3) if weighted_den > 0 else first.detection.identity
        q_start = min(a for a, _ in q_intervals) if q_intervals else (first.context.start if first.context else None)
        q_end = max(b for _, b in q_intervals) if q_intervals else (first.context.end if first.context else None)
        s_start = min(a for a, _ in s_intervals) if s_intervals else first.detection.subject_start
        s_end = max(b for _, b in s_intervals) if s_intervals else first.detection.subject_end

        from app.config import get_settings
        settings = get_settings()
        full_heur = float(getattr(settings, "AMR_FULL_COVERAGE_HEURISTIC_PERCENT", 90.0))
        tier_a_cov = float(getattr(settings, "AMR_TIER_A_REF_COVERAGE_PERCENT", 80.0))
        tier_b_cov = float(getattr(settings, "AMR_TIER_B_REF_COVERAGE_PERCENT", 50.0))
        min_id = float(getattr(settings, "AMR_MIN_IDENTITY_PERCENT", 80.0))

        conf = classify_evidence_confidence(
            source_resource="megares",
            gene=first.detection.gene,
            identity=weighted_identity,
            reference_coverage=r_cov,
            query_coverage=q_cov,
            query_start=q_start,
            query_end=q_end,
            query_length=qlen,
            requires_snp_confirmation=first.detection.requires_snp_confirmation,
            tier_a_ref_cov_min=tier_a_cov,
            tier_b_ref_cov_min=tier_b_cov,
            min_identity_tier_a=min_id,
        )

        first.detection.identity = weighted_identity
        first.detection.query_coverage = q_cov
        first.detection.reference_coverage = r_cov
        first.detection.coverage = r_cov if r_cov is not None else q_cov
        first.detection.alignment_length = total_align_len
        first.detection.mismatches = total_mismatches
        first.detection.gaps = total_gaps
        first.detection.score = best_bitscore
        first.detection.e_value = best_evalue
        first.detection.partial_full_state = "FULL" if (r_cov is not None and r_cov >= full_heur) else "PARTIAL"
        first.detection.coordinates = f"{q_start}..{q_end}" if q_start is not None and q_end is not None else None
        first.detection.subject_start = s_start
        first.detection.subject_end = s_end
        first.detection.hsp_count = len(chain)
        first.detection.hsp_records = hsp_records
        first.detection.confidence_tier = conf["confidence_tier"]
        first.detection.confidence_reason = conf["confidence_reason"]
        first.detection.completeness_state = conf["completeness_state"]
        first.detection.identification_level = conf["identification_level"]
        first.detection.snp_confirmation_status = conf["snp_confirmation_status"]
        first.detection.is_primary_resistance_determinant = conf["is_primary_resistance_determinant"]

        if first.context and q_start is not None and q_end is not None:
            first.context.start = q_start
            first.context.end = q_end

        return first

    # ========================================================================
    # 5. Generic Fallback Normalizer
    # ========================================================================

    def _normalize_generic(
        self,
        raw_obs: RawSourceObservation,
        input_data: Optional[AMRInput] = None,
    ) -> NormalizedSourceEvidence:
        fallback_input = input_data or AMRInput(
            sequence_id="unknown",
            sequence_hash="unknown",
            input_type="nucleotide_fasta",
        )

        gene = raw_obs.raw_data.get("gene") or raw_obs.raw_data.get("name") or "GENERIC_DETERMINANT"
        return NormalizedSourceEvidence(
            evidence_id=f"ev_gen_{uuid.uuid4().hex[:8]}",
            raw_observation_id=raw_obs.observation_id,
            input=fallback_input,
            detection=AMRDetection(gene=str(gene), determinant_type="GENE"),
            resistance=AMRResistance(),
            provenance=raw_obs.provenance,
            status=raw_obs.status,
        )


# Global singleton instance
amr_normalizer = AMREvidenceNormalizer()
