"""
Regression tests for root-cause defects identified during the 8-sequence public AMR
validation panel and live PointFinder positive-control evaluation.
"""

from __future__ import annotations

import json
import os
from unittest.mock import AsyncMock, patch

import pytest

from app.bio.amr.adapters.base import CommandResult
from app.bio.amr.adapters.resfinder import ResFinderAdapter
from app.bio.amr.canonical_registry import (
    BiologicalRole,
    ConfidenceTier,
    ResistanceCategory,
    SNPConfirmationStatus,
)
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.orchestrator import AMROrchestrator
from app.bio.amr.reconciliation import AMRReconciliationEngine
from app.models_amr import (
    AMRInput,
    AMRProvenance,
    MutationState,
    RawSourceObservation,
    ResourceState,
    SourceEvidenceStatus,
)


def _inp(contig: str = "contig_1") -> AMRInput:
    return AMRInput(
        sequence_id=contig,
        sequence_hash="val_panel_test_hash",
        input_type="nucleotide_fasta",
        contig=contig,
    )


def _prov(resource: str) -> AMRProvenance:
    return AMRProvenance(
        source_resource=resource,
        engine="blastn" if resource == "megares" else resource,
        engine_version="1.0.0",
        database=f"{resource}_db",
        database_version="1.0",
    )


@pytest.mark.asyncio
async def test_resfinder_v4_skips_wildtype_pointfinder_regions_and_parses_dict_seq_variations():
    """
    ResFinder 4.x emits PointFinder wild-type target genes in seq_regions (phenotypes=[])
    and actual point mutations as dict values in seq_variations.
    Verify wild-type PointFinder seq_regions are NOT emitted as acquired genes,
    dict seq_variations ARE parsed with parent coordinates, and pointfinder_executed
    is True only when PointFinder actually ran in databases/outputs.
    """
    adapter = ResFinderAdapter()
    rf_json = {
        "databases": {
            "ResFinder-2.6.0": {"database_name": "ResFinder"},
            "PointFinder-4.1.1": {"database_name": "PointFinder"},
        },
        "seq_regions": {
            "gyrA;;1;;CP073768.1": {
                "name": "gyrA",
                "ref_database": ["PointFinder-4.1.1"],
                "phenotypes": [],
                "query_id": "HG941718.1",
                "query_start_pos": 2533922,
                "query_end_pos": 2536549,
                "identity": 97.34,
                "coverage": 100.0,
                "ref_acc": "CP073768.1",
            },
            "blaCMY-23;;1;;EU497344": {
                "name": "blaCMY-23",
                "ref_database": ["ResFinder-2.6.0"],
                "phenotypes": ["ceftriaxone", "cefoxitin"],
                "query_id": "HG941718.1",
                "query_start_pos": 4940404,
                "query_end_pos": 4941549,
                "identity": 100.0,
                "coverage": 100.0,
            },
        },
        "seq_variations": {
            "gyrA;;1;;CP073768.1;;83;;l": {
                "type": "seq_variation",
                "ref_database": "PointFinder-4.1.1",
                "seq_regions": ["gyrA;;1;;CP073768.1"],
                "phenotypes": ["ciprofloxacin", "nalidixic acid"],
                "seq_var": "p.S83L",
                "ref_aa": "s",
                "var_aa": "l",
                "ref_start_pos": 83,
                "substitution": True,
            },
            "gyrA;;1;;CP073768.1;;87;;n": {
                "type": "seq_variation",
                "ref_database": "PointFinder-4.1.1",
                "seq_regions": ["gyrA;;1;;CP073768.1"],
                "phenotypes": ["ciprofloxacin", "nalidixic acid"],
                "seq_var": "p.D87N",
                "ref_aa": "d",
                "var_aa": "n",
                "ref_start_pos": 87,
                "substitution": True,
            },
        },
    }

    async def fake_exec(cmd, cwd, timeout_seconds=None, **kwargs):
        out_dir = os.path.join(cwd, "resfinder_out")
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "resfinder_results.json"), "w", encoding="utf-8") as fh:
            json.dump(rf_json, fh)
        with open(os.path.join(out_dir, "PointFinder_results.txt"), "w", encoding="utf-8") as fh:
            fh.write("Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\n")
        return CommandResult(command=[], command_str="resfinder", exit_code=0, stdout="", stderr="", duration_seconds=0.05)

    with (
        patch.object(adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "4.7.2", "database_version": "2.6.0"})),
        patch.object(adapter, "execute_sandboxed_command", side_effect=fake_exec),
    ):
        obs = await adapter.analyze(
            _inp("HG941718.1"),
            parameters={"organism": "Escherichia coli"},
            sequence_content=">HG941718.1\nATGAAACGCATTAGCACCACCATTACCACC\n",
        )

    # Wild-type gyrA seq_region skipped; 1 acquired gene (blaCMY-23) + 2 PointFinder mutations
    assert len(obs) == 3
    assert all(o.provenance.parameters.get("pointfinder_executed") is True for o in obs)
    names = [o.raw_data.get("name") for o in obs if "point_gene" not in o.raw_data]
    assert names == ["blaCMY-23"]
    mut_obs = [o for o in obs if "point_gene" in o.raw_data]
    assert len(mut_obs) == 2
    assert all(m.raw_data["query_start_pos"] == 2533922 for m in mut_obs)

    # Normalize and verify exact mutations & coordinates
    norm_muts = [amr_normalizer.normalize_resfinder(m, _inp("HG941718.1")) for m in mut_obs]
    assert {e.mutation.mutation_notation for e in norm_muts} == {"S83L", "D87N"}
    assert all(e.mutation.screening_state == MutationState.KNOWN_AMR_ASSOCIATED for e in norm_muts)
    assert all(e.context and e.context.start == 2533922 for e in norm_muts)


@pytest.mark.asyncio
async def test_pointfinder_screen_run_false_when_pointfinder_db_absent_in_resfinder_output():
    """Verify pointfinder_screen_run=False if ResFinder ran without PointFinder in its executed databases."""
    orch = AMROrchestrator()
    rf_adapter = orch.get_adapter("resfinder")
    rf_json_no_pf = {
        "databases": {"ResFinder-2.6.0": {"database_name": "ResFinder"}},
        "seq_regions": {},
        "seq_variations": {},
    }

    async def fake_exec(cmd, cwd, timeout_seconds=None, **kwargs):
        out_dir = os.path.join(cwd, "resfinder_out")
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "resfinder_results.json"), "w", encoding="utf-8") as fh:
            json.dump(rf_json_no_pf, fh)
        return CommandResult(command=[], command_str="resfinder", exit_code=0, stdout="", stderr="", duration_seconds=0.02)

    with (
        patch.object(rf_adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(rf_adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "4.7.2", "database_version": "2.6.0"})),
        patch.object(rf_adapter, "execute_sandboxed_command", side_effect=fake_exec),
    ):
        res = await orch.analyze(
            input_data=_inp(),
            sequence_content=">contig_1\nATGAAACGCATTAGCACCACCATTACCACC\n",
            requested_resources=["resfinder"],
            parameters={"organism": "Escherichia coli"},
        )
    assert res["manifest"]["mutation_screen_details"]["pointfinder_screen_run"] is False


@pytest.mark.asyncio
async def test_no_organism_reports_organism_required_even_when_card_variant_detects_snp():
    """Verify mutation_screen_status stays ORGANISM_REQUIRED (not COMPLETED_NO_HITS or COMPLETED_WITH_HITS) when no organism is supplied."""
    orch = AMROrchestrator()
    rf_adapter = orch.get_adapter("resfinder")
    card_adapter = orch.get_adapter("card_rgi")
    card_obs = [
        RawSourceObservation(
            observation_id="obs_card_gyra_noorg",
            resource="card_rgi",
            raw_data={
                "ARO_name": "Escherichia coli gyrA conferring resistance to fluoroquinolones",
                "model_type": "protein variant model",
                "type_match": "Strict",
                "perc_identity": 99.66,
                "snp": {"original": "D", "change": "N", "position": 87},
                "query_snp": {"original": "D", "change": "N", "position": 5},
                "query": "AAAANAAAAA",
                "sequence_from_db": "AAAADAAAAA",
                "orf_start": 100,
                "orf_end": 2700,
                "orf_from": "contig_1",
            },
            provenance=_prov("card_rgi"),
            status=SourceEvidenceStatus.REPORTED,
        )
    ]
    rf_obs = [
        RawSourceObservation(
            observation_id="obs_rf_noorg",
            resource="resfinder",
            raw_data={"summary": "No AMR determinants reported by ResFinder."},
            provenance=AMRProvenance(
                source_resource="resfinder",
                engine="resfinder",
                engine_version="4.7.2",
                database="resfinder_db",
                database_version="2.6.0",
                parameters={"pointfinder_executed": False},
            ),
            status=SourceEvidenceStatus.NOT_REPORTED,
        )
    ]

    with (
        patch.object(rf_adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(rf_adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "4.7.2", "database_version": "2.6.0"})),
        patch.object(rf_adapter, "analyze", new=AsyncMock(return_value=rf_obs)),
        patch.object(card_adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(card_adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "6.0.8", "database_version": "4.0.2"})),
        patch.object(card_adapter, "analyze", new=AsyncMock(return_value=card_obs)),
    ):
        res = await orch.analyze(
            input_data=_inp(),
            sequence_content=">contig_1\nATGAAACGCATTAGCACCACCATTACCACC\n",
            requested_resources=["resfinder", "card_rgi"],
            parameters={},
        )
    assert res["manifest"]["mutation_screen_status"] == "ORGANISM_REQUIRED"
    assert res["manifest"]["mutation_screen_details"]["pointfinder_screen_run"] is False
    assert res["manifest"]["mutation_screen_details"]["mutations_detected_count"] == 1


def test_card_rgi_overexpression_low_identity_and_offset_snp_guards():
    """
    Verify CARD/RGI:
      1. protein overexpression model with snp=None is SNP-gated (non-primary).
      2. protein variant model <80% identity (e.g. 53.11% H. influenzae PBP3) is demoted to TIER_C.
      3. hit_start offset false-SNP artifact (query[qpos-1] == sequence_from_db[qpos-1]) is rejected.
      4. genuine protein variant SNP (gyrA D87N) reconciles with AMRFinderPlus & PointFinder into 1 gyrA locus.
    """
    inp = _inp("NC_000913.3")
    prov_card = _prov("card_rgi")

    # 1. Wild-type overexpression regulator (snp=None)
    ev_marr = amr_normalizer.normalize_card_rgi(
        RawSourceObservation(
            observation_id="obs_marr",
            resource="card_rgi",
            raw_data={
                "ARO_name": "Escherichia coli MarR with mutation associated with multidrug resistance",
                "model_type": "protein overexpression model",
                "type_match": "Strict",
                "perc_identity": 100.0,
                "orf_start": 1619120,
                "orf_end": 1619554,
                "orf_from": "NC_000913.3",
            },
            provenance=prov_card,
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    assert ev_marr.detection.requires_snp_confirmation is True
    assert ev_marr.detection.is_primary_resistance_determinant is False

    # 2. Low-identity cross-species variant model (53.11% < 80%)
    ev_pbp3 = amr_normalizer.normalize_card_rgi(
        RawSourceObservation(
            observation_id="obs_pbp3",
            resource="card_rgi",
            raw_data={
                "ARO_name": "Haemophilus influenzae PBP3 conferring resistance to beta-lactam antibiotics",
                "model_type": "protein variant model",
                "type_match": "Strict",
                "perc_identity": 53.11,
                "snp": {"original": "D", "change": "N", "position": 350},
                "orf_start": 91413,
                "orf_end": 93179,
                "orf_from": "NC_000913.3",
            },
            provenance=prov_card,
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    assert ev_pbp3.detection.confidence_tier == ConfidenceTier.TIER_C.value
    assert ev_pbp3.detection.is_primary_resistance_determinant is False

    # 3. CARD hit_start offset false-SNP artifact (query[4] == sequence_from_db[4] == 'F')
    ev_eftu = amr_normalizer.normalize_card_rgi(
        RawSourceObservation(
            observation_id="obs_eftu",
            resource="card_rgi",
            raw_data={
                "ARO_name": "Escherichia coli EF-Tu mutants conferring resistance to Pulvomycin",
                "model_type": "protein variant model",
                "type_match": "Strict",
                "perc_identity": 99.75,
                "snp": {"original": "R", "change": "F", "position": 10},
                "query_snp": {"original": "R", "change": "F", "position": 5},
                "query": "AAAAFAAAAA",
                "sequence_from_db": "VAAAFAAAAA",
                "orf_start": 3470145,
                "orf_end": 3471329,
                "orf_from": "NC_000913.3",
            },
            provenance=prov_card,
            status=SourceEvidenceStatus.REPORTED,
        ),
        inp,
    )
    assert ev_eftu.mutation is None
    assert ev_eftu.detection.requires_snp_confirmation is True
    assert ev_eftu.detection.is_primary_resistance_determinant is False

    # 4. Multi-mutation chromosomal target reconciliation (gyrA S83L + D87N across AMRFinderPlus, PointFinder, CARD)
    ev_card_gyra = amr_normalizer.normalize_card_rgi(
        RawSourceObservation(
            observation_id="obs_card_gyra",
            resource="card_rgi",
            raw_data={
                "ARO_name": "Escherichia coli gyrA conferring resistance to fluoroquinolones",
                "model_type": "protein variant model",
                "type_match": "Strict",
                "perc_identity": 99.66,
                "snp": {"original": "D", "change": "N", "position": 87},
                "query_snp": {"original": "D", "change": "N", "position": 5},
                "query": "AAAANAAAAA",
                "sequence_from_db": "AAAADAAAAA",
                "orf_start": 2533922,
                "orf_end": 2536549,
                "orf_from": "HG941718.1",
            },
            provenance=prov_card,
            status=SourceEvidenceStatus.REPORTED,
        ),
        _inp("HG941718.1"),
    )
    ev_amrf_s83l = amr_normalizer.normalize_amrfinder(
        RawSourceObservation(
            observation_id="obs_amrf_s83l",
            resource="amrfinderplus",
            raw_data={
                "Element symbol": "gyrA_S83L",
                "Type": "AMR",
                "Subtype": "POINT",
                "Scope": "core",
                "Class": "QUINOLONE",
                "Method": "POINTX",
                "Contig id": "HG941718.1",
                "Start": "2533922",
                "Stop": "2536549",
                "Strand": "-",
                "% Identity to reference": "99.7",
                "% Coverage of reference": "100.0",
            },
            provenance=_prov("amrfinderplus"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        _inp("HG941718.1"),
    )
    ev_pf_d87n = amr_normalizer.normalize_resfinder(
        RawSourceObservation(
            observation_id="obs_pf_d87n",
            resource="resfinder",
            raw_data={
                "point_gene": "gyrA",
                "seq_var": "p.D87N",
                "ref_aa": "d",
                "var_aa": "n",
                "ref_start_pos": 87,
                "phenotypes": ["ciprofloxacin"],
                "query_id": "HG941718.1",
                "query_start_pos": 2533922,
                "query_end_pos": 2536549,
                "identity": 97.34,
                "coverage": 100.0,
            },
            provenance=_prov("resfinder"),
            status=SourceEvidenceStatus.REPORTED,
        ),
        _inp("HG941718.1"),
    )

    findings = AMRReconciliationEngine().reconcile([ev_card_gyra, ev_amrf_s83l, ev_pf_d87n])
    assert len(findings) == 1
    f = findings[0]
    assert f.primary_determinant == "gyrA"
    assert f.is_primary_resistance_determinant is True
    assert set(f.supporting_resources) == {"amrfinderplus", "card_rgi", "resfinder"}
    assert {m.mutation_notation for m in f.reconciled_mutations} == {"S83L", "D87N"}


def test_amrfinder_virulence_plus_intrinsic_internal_stop_and_megares_ontology_and_aliases():
    """
    Verify:
      1. AMRFinderPlus Type=VIRULENCE (traT), Scope=plus intrinsic (blaEC), Method=INTERNAL_STOP (blaOXA-9) are non-primary.
      2. MEGARes Metals/Biocides/intrinsic Drugs/low-identity (<80%) are non-primary.
      3. Same-locus CTX+blaCTX-M-14, MCR+mcr-1.1, AAC(6')-Ib alleles, and Mrx+mrx(A) each collapse to 1 locus.
    """
    inp = _inp("c1")
    evs = [
        # Virulence gene traT
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_trat", resource="amrfinderplus",
                raw_data={"Element symbol": "traT", "Type": "VIRULENCE", "Subtype": "VIRULENCE", "Scope": "plus", "Class": "NA", "Method": "BLASTX", "Contig id": "c1", "Start": "1000", "Stop": "1700", "Strand": "+", "% Identity to reference": "91.3", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # Intrinsic Scope=plus blaEC + overlapping MEGARes BLAEC (must remain intrinsic non-primary)
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_blaec", resource="amrfinderplus",
                raw_data={"Element symbol": "blaEC", "Type": "AMR", "Subtype": "AMR", "Scope": "plus", "Class": "BETA-LACTAM", "Method": "EXACTX", "Contig id": "c1", "Start": "3000", "Stop": "4100", "Strand": "-", "% Identity to reference": "100.0", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_meg_blaec", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_1275|Drugs|betalactams|Class_C_betalactamases|BLAEC", "pident": "99.0", "length": "1100", "qstart": "3000", "qend": "4100", "sstart": "1", "send": "1100", "qlen": "50000", "slen": "1100", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # Virulence ybtQ (AMRFinderPlus Type=VIRULENCE) + overlapping MEGARes YBTQ (must remain VIRULENCE non-primary)
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_ybtq", resource="amrfinderplus",
                raw_data={"Element symbol": "ybtQ", "Type": "VIRULENCE", "Subtype": "VIRULENCE", "Scope": "plus", "Class": "NA", "Method": "EXACTX", "Contig id": "c1", "Start": "4500", "Stop": "5500", "Strand": "+", "% Identity to reference": "100.0", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_meg_ybtq", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_7812|Drugs|Multi-drug_resistance|Multi-drug_efflux_pumps|YBTQ", "pident": "99.5", "length": "1000", "qstart": "4500", "qend": "5500", "sstart": "1", "send": "1000", "qlen": "50000", "slen": "1000", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # Disrupted pseudogene blaOXA-9 (INTERNAL_STOP in AMRFinderPlus + nucleotide hit in ResFinder)
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_oxa9_amrf", resource="amrfinderplus",
                raw_data={"Element symbol": "blaOXA-9", "Type": "AMR", "Subtype": "AMR", "Scope": "core", "Class": "BETA-LACTAM", "Method": "INTERNAL_STOP", "Contig id": "c1", "Start": "6000", "Stop": "6825", "Strand": "+", "% Identity to reference": "99.6", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_resfinder(
            RawSourceObservation(
                observation_id="o_oxa9_rf", resource="resfinder",
                raw_data={"name": "blaOXA-9", "identity": 99.88, "coverage": 100.0, "query_id": "c1", "query_start_pos": 6000, "query_end_pos": 6825, "phenotypes": ["ampicillin"]},
                provenance=_prov("resfinder"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # MEGARes Metals (NHAA), Biocides (GADA), and low-identity LPTD (77.6%)
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_nhaa", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_4162|Metals|Sodium_resistance|Sodium_resistance_protein|NHAA", "pident": "100.0", "length": "1100", "qstart": "9000", "qend": "10100", "sstart": "1", "send": "1100", "qlen": "50000", "slen": "1100", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_gada", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_3076|Biocides|Acid_resistance|Acid_resistance_protein|GADA", "pident": "100.0", "length": "1400", "qstart": "12000", "qend": "13400", "sstart": "1", "send": "1400", "qlen": "50000", "slen": "1400", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_lptd", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_8232|Drugs|Multi-drug_resistance|Multi-drug_ABC_efflux_pumps|LPTD", "pident": "77.63", "length": "2300", "qstart": "15000", "qend": "17300", "sstart": "1", "send": "2300", "qlen": "50000", "slen": "2349", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # Same-locus CTX + blaCTX-M-14
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_ctxm14", resource="amrfinderplus",
                raw_data={"Element symbol": "blaCTX-M-14", "Type": "AMR", "Subtype": "AMR", "Scope": "core", "Class": "BETA-LACTAM", "Method": "ALLELEX", "Contig id": "c1", "Start": "20000", "Stop": "20876", "Strand": "+", "% Identity to reference": "100.0", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_ctx", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_2342|Drugs|betalactams|Class_A_betalactamases|CTX", "pident": "100.0", "length": "876", "qstart": "20000", "qend": "20876", "sstart": "1", "send": "876", "qlen": "50000", "slen": "876", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # Same-locus MCR + mcr-1.1
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_mcr1", resource="amrfinderplus",
                raw_data={"Element symbol": "mcr-1.1", "Type": "AMR", "Subtype": "AMR", "Scope": "core", "Class": "COLISTIN", "Method": "ALLELEX", "Contig id": "c1", "Start": "25000", "Stop": "26625", "Strand": "+", "% Identity to reference": "100.0", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_megares(
            RawSourceObservation(
                observation_id="o_mcr", resource="megares",
                raw_data={"qseqid": "c1", "sseqid": "MEG_3810|Drugs|Cationic_antimicrobial_peptides|Phosphoethanolamine_transferase|MCR", "pident": "100.0", "length": "1626", "qstart": "25000", "qend": "26625", "sstart": "1", "send": "1626", "qlen": "50000", "slen": "1626", "evalue": "0.0"},
                provenance=_prov("megares"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        # Same-locus AAC(6')-Ib10 + aac(6')-Ib-cr + aac(6')-Ib-cr5
        amr_normalizer.normalize_amrfinder(
            RawSourceObservation(
                observation_id="o_aac_amrf", resource="amrfinderplus",
                raw_data={"Element symbol": "aac(6')-Ib-cr5", "Type": "AMR", "Subtype": "AMR", "Scope": "core", "Class": "AMINOGLYCOSIDE/QUINOLONE", "Method": "ALLELEX", "Contig id": "c1", "Start": "30000", "Stop": "30550", "Strand": "-", "% Identity to reference": "100.0", "% Coverage of reference": "100.0"},
                provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_resfinder(
            RawSourceObservation(
                observation_id="o_aac_rf", resource="resfinder",
                raw_data={"name": "aac(6')-Ib-cr", "identity": 100.0, "coverage": 100.0, "query_id": "c1", "query_start_pos": 30000, "query_end_pos": 30599, "phenotypes": ["ciprofloxacin"]},
                provenance=_prov("resfinder"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
        amr_normalizer.normalize_card_rgi(
            RawSourceObservation(
                observation_id="o_aac_card", resource="card_rgi",
                raw_data={"ARO_name": "AAC(6')-Ib10", "model_type": "protein homolog model", "type_match": "Strict", "perc_identity": 97.98, "orf_start": 30000, "orf_end": 30599, "orf_from": "c1"},
                provenance=_prov("card_rgi"), status=SourceEvidenceStatus.REPORTED,
            ), inp,
        ),
    ]

    findings = AMRReconciliationEngine().reconcile(evs)
    by_det = {f.primary_determinant: f for f in findings}

    # Only the 3 real acquired antibiotic resistance genes are primary
    primaries = [f.primary_determinant for f in findings if f.is_primary_resistance_determinant]
    assert len(primaries) == 3
    assert "blaCTX-M-14" in primaries
    assert "mcr-1.1" in primaries
    assert any("aac(6')-ib" in p.lower() for p in primaries)

    # Multi-resource merges confirmed
    assert set(by_det["blaCTX-M-14"].supporting_resources) == {"amrfinderplus", "megares"}
    assert set(by_det["mcr-1.1"].supporting_resources) == {"amrfinderplus", "megares"}
    aac_f = next(f for f in findings if "aac(6')-ib" in f.primary_determinant.lower())
    assert set(aac_f.supporting_resources) == {"amrfinderplus", "card_rgi", "resfinder"}

    # Non-primary classifications verified
    assert by_det["traT"].resistance_category == ResistanceCategory.VIRULENCE.value
    assert by_det["traT"].is_primary_resistance_determinant is False
    assert by_det["ybtQ"].resistance_category == ResistanceCategory.VIRULENCE.value
    assert by_det["ybtQ"].is_primary_resistance_determinant is False
    assert by_det["blaEC"].biological_role == BiologicalRole.INTRINSIC_RESISTANCE_DETERMINANT.value
    assert by_det["blaEC"].is_primary_resistance_determinant is False
    assert by_det["blaOXA-9"].biological_role == BiologicalRole.DISRUPTED_PSEUDOGENE.value
    assert by_det["blaOXA-9"].is_primary_resistance_determinant is False
    assert by_det["NHAA"].resistance_category == ResistanceCategory.HEAVY_METAL.value
    assert by_det["GADA"].resistance_category == ResistanceCategory.BIOCIDE.value
    assert "LPTD" not in by_det  # <80% identity demoted to Tier C

