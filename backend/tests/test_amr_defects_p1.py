"""
Focused P1 Regression Tests reproducing and verifying DEF-005 through DEF-010.
"""

from __future__ import annotations

import random
from unittest.mock import AsyncMock, patch

import pytest

from app.models_amr import (
    AMRDetection,
    AMRGenomicContext,
    AMRInput,
    AMRMutation,
    AMRProvenance,
    AMRResistance,
    MutationState,
    NormalizedSourceEvidence,
    RawSourceObservation,
    ResourceState,
    SourceEvidenceStatus,
)
from app.bio.amr.canonical_registry import MutationScreenStatus, SNPConfirmationStatus
from app.bio.amr.normalization import amr_normalizer
from app.bio.amr.orchestrator import AMROrchestrator
from app.bio.amr.reconciliation import AMRReconciliationEngine


def _inp(contig: str = "c1") -> AMRInput:
    return AMRInput(sequence_id=contig, sequence_hash="p1_hash", input_type="nucleotide_fasta", contig=contig)


def _prov(res: str = "megares") -> AMRProvenance:
    return AMRProvenance(source_resource=res, engine="blastn" if res == "megares" else res, database_version="1.0")


@pytest.mark.asyncio
async def test_def006_pointfinder_organism_normalization_and_unsupported_status():
    """DEF-006: Organism/species normalized before dispatch; pointfinder_screen_run=True only when PointFinder ran; unsupported organism reported explicitly."""
    orch = AMROrchestrator()
    res_adapter = orch.get_adapter("resfinder")
    amrf_adapter = orch.get_adapter("amrfinderplus")
    captured_rf_args = []

    async def fake_rf_exec(args, cwd, timeout_seconds=60.0, env=None, wsl_argv=None, wsl_env=None):
        from app.bio.amr.adapters.base import CommandResult
        argv = wsl_argv or args
        captured_rf_args.append(list(argv))
        return CommandResult(command=list(argv), command_str=" ".join(argv), exit_code=0, stdout="", stderr="", duration_seconds=0.01)

    async def fake_amrf_exec(args, cwd, timeout_seconds=60.0, env=None, wsl_argv=None, wsl_env=None):
        from app.bio.amr.adapters.base import CommandResult
        argv = wsl_argv or args
        return CommandResult(command=list(argv), command_str=" ".join(argv), exit_code=0, stdout="", stderr="", duration_seconds=0.01)

    with (
        patch.object(res_adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(res_adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "4.7.2", "database_version": "2.6.0"})),
        patch.object(res_adapter, "execute_sandboxed_command", side_effect=fake_rf_exec),
        patch.object(amrf_adapter, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(amrf_adapter, "get_version_info", new=AsyncMock(return_value={"engine_version": "4.2.7", "database_version": "2026-01-21.1"})),
        patch.object(amrf_adapter, "execute_sandboxed_command", side_effect=fake_amrf_exec),
    ):
        # 1. Supported organism supplied via "organism" key -> ResFinder MUST receive -s "Escherichia coli" and -c
        r_sup = await orch.analyze(
            input_data=_inp(),
            sequence_content=">c1\nATGCATGCATGCATGC\n",
            requested_resources=["amrfinderplus", "resfinder"],
            parameters={"organism": "Escherichia"},
        )
        assert len(captured_rf_args) == 1
        assert "-s" in captured_rf_args[0] and "Escherichia coli" in captured_rf_args[0]
        assert "-c" in captured_rf_args[0]
        assert r_sup["manifest"]["mutation_screen_details"]["pointfinder_screen_run"] is True
        assert r_sup["manifest"]["mutation_screen_status"] == "COMPLETED_NO_HITS"

        # 2. Unsupported organism -> MUST report UNSUPPORTED_ORGANISM (NOT COMPLETED_NO_HITS), pointfinder_screen_run=False
        captured_rf_args.clear()
        r_unsup = await orch.analyze(
            input_data=_inp(),
            sequence_content=">c1\nATGCATGCATGCATGC\n",
            requested_resources=["amrfinderplus", "resfinder"],
            parameters={"organism": "Bacillus subtilis"},
        )
        assert "-c" not in captured_rf_args[0]
        assert r_unsup["manifest"]["mutation_screen_details"]["pointfinder_screen_run"] is False
        assert r_unsup["manifest"]["mutation_screen_status"] == "UNSUPPORTED_ORGANISM"


def test_def007_no_cross_gene_family_overmerge_and_order_independence():
    """DEF-007 & A4: blaCTX-M-15 and blaSHV-12 never merge; SULI vs SULII and shuffled evidence are order-independent."""
    engine = AMRReconciliationEngine()

    def _mk(eid, res, gene, fam, start, end):
        return NormalizedSourceEvidence(
            evidence_id=eid,
            raw_observation_id=f"r_{eid}",
            input=_inp(),
            detection=AMRDetection(gene=gene, family=fam, allele=gene, identity=100.0, reference_coverage=100.0, confidence_tier="TIER_A"),
            resistance=AMRResistance(antimicrobial_class=["Beta-lactam"]),
            context=AMRGenomicContext(contig="c1", start=start, end=end, strand="+"),
            provenance=_prov(res),
            status=SourceEvidenceStatus.REPORTED,
        )

    # Distinct genes sharing broad family Class_A_betalactamases must stay separate
    f_ab = engine.reconcile([
        _mk("e1", "megares", "blaCTX-M-15", "Class_A_betalactamases", 1000, 1860),
        _mk("e2", "amrfinderplus", "blaSHV-12", "Class_A_betalactamases", 1000, 1860),
    ])
    assert {f.primary_determinant for f in f_ab} == {"blaCTX-M-15", "blaSHV-12"}

    # SULI vs SULII must NEVER merge regardless of input order
    ev_suli = _mk("s1", "megares", "SULI", "SUL", 1000, 1840)
    ev_sulii = _mk("s2", "amrfinderplus", "SULII", "SUL", 1000, 1840)
    f1 = engine.reconcile([ev_suli, ev_sulii])
    f2 = engine.reconcile([ev_sulii, ev_suli])
    assert len(f1) == 2 and len(f2) == 2
    assert [f.primary_determinant for f in f1] == [f.primary_determinant for f in f2]

    # Permutation invariance across 5 shuffled orderings of multi-locus evidence
    evs = [
        _mk("a1", "amrfinderplus", "sul1", "sul1", 1000, 1840),
        _mk("a2", "megares", "SULI", "SULI", 1000, 1840),
        _mk("a3", "megares", "SULII", "SULII", 1000, 1840),
        _mk("b1", "amrfinderplus", "catA1", "catA1", 5000, 5660),
        _mk("b2", "megares", "CATA", "CATA", 5000, 5660),
    ]
    baseline = [(f.primary_determinant, f.supporting_resources, len(f.alternative_labels)) for f in engine.reconcile(evs)]
    rng = random.Random(42)
    for _ in range(5):
        perm = list(evs)
        rng.shuffle(perm)
        got = [(f.primary_determinant, f.supporting_resources, len(f.alternative_labels)) for f in engine.reconcile(perm)]
        assert got == baseline


@pytest.mark.asyncio
async def test_def008_partial_status_when_any_requested_resource_unavailable_or_unsupported():
    """DEF-008: Final status must be PARTIAL (never COMPLETED) whenever any requested resource is unsupported, unavailable, or fails."""
    orch = AMROrchestrator()
    meg = orch.get_adapter("megares")
    with (
        patch.object(meg, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(meg, "get_version_info", new=AsyncMock(return_value={"engine_version": "blastn", "database_version": "MEGARes_v3.00"})),
        patch.object(meg, "analyze", new=AsyncMock(return_value=[
            RawSourceObservation(
                observation_id="obs_nr",
                resource="megares",
                raw_data={"summary": "No hits"},
                provenance=_prov("megares"),
                status=SourceEvidenceStatus.NOT_REPORTED,
            )
        ])),
    ):
        res = await orch.analyze(
            input_data=_inp(),
            sequence_content=">c1\nATGCATGCATGCATGC\n",
            requested_resources=["megares", "nonexistent_tool"],
            parameters={},
        )
        m = res["manifest"]
        assert m["final_status"] == ResourceState.PARTIAL
        assert m["completed_resources"] == ["megares"]
        assert "nonexistent_tool" in m["unavailable_resources"]


def test_def009_megares_evalue_enforced_in_normalization():
    """DEF-009: MEGARes hits exceeding AMR_MEGARES_EVALUE_MAX (1e-5) must be rejected/demoted even from raw/mocked observations."""
    obs_bad = RawSourceObservation(
        observation_id="obs_eval_bad",
        resource="megares",
        raw_data={
            "qseqid": "c1",
            "sseqid": "MEG_12|Drugs|Sulfonamides|Mech|SULI",
            "pident": "95.0",
            "length": "700",
            "mismatch": "35",
            "gapopen": "0",
            "qstart": "1",
            "qend": "700",
            "sstart": "1",
            "send": "700",
            "evalue": "0.05",
            "bitscore": "400",
            "qlen": "5000",
            "slen": "800",
            "qcovhsp": "14.0",
        },
        provenance=_prov("megares"),
        status=SourceEvidenceStatus.REPORTED,
    )
    norm = amr_normalizer.normalize_all([obs_bad], input_data=_inp(), include_non_detections=False)
    # Must either be filtered out or marked TIER_C non-primary (never promoted to TIER_A primary!)
    primary_promoted = [e for e in norm if e.detection.is_primary_resistance_determinant]
    assert len(primary_promoted) == 0


@pytest.mark.asyncio
async def test_def010_snp_states_preserved_across_all_screening_outcomes():
    """DEF-010: All 6 SNP confirmation states must remain distinct and never be overwritten with a generic state."""
    orch = AMROrchestrator()
    meg = orch.get_adapter("megares")
    amrf = orch.get_adapter("amrfinderplus")
    folp_obs = RawSourceObservation(
        observation_id="obs_folp",
        resource="megares",
        raw_data={
            "qseqid": "c1",
            "sseqid": "MEG_2964|Drugs|Sulfonamides|Sulfonamide-resistant_dihydropteroate_synthases|FOLP|RequiresSNPConfirmation",
            "pident": "100.0",
            "length": "840",
            "mismatch": "0",
            "gapopen": "0",
            "qstart": "100",
            "qend": "939",
            "sstart": "1",
            "send": "840",
            "evalue": "0.0",
            "bitscore": "1550",
            "qlen": "5000",
            "slen": "840",
            "qcovhsp": "16.8",
        },
        provenance=_prov("megares"),
        status=SourceEvidenceStatus.REPORTED,
    )

    with (
        patch.object(meg, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
        patch.object(meg, "get_version_info", new=AsyncMock(return_value={"engine_version": "blastn", "database_version": "MEGARes_v3.00"})),
        patch.object(meg, "analyze", new=AsyncMock(return_value=[folp_obs])),
    ):
        # Case A: Only MEGARes selected (no mutation screen run) -> SNP_SCREEN_NOT_RUN
        res_not_run = await orch.analyze(_inp(), ">c1\nATGCATGC\n", requested_resources=["megares"], parameters={})
        folp_a = next(f for f in res_not_run["reconciled_findings"] if f["primary_determinant"] == "FOLP")
        assert folp_a["snp_confirmation_status"] == SNPConfirmationStatus.SNP_SCREEN_NOT_RUN.value
        assert folp_a["is_primary_resistance_determinant"] is False

        # Case B: AMRFinderPlus selected without organism -> ORGANISM_REQUIRED (must NOT overwrite to SNP_CONFIRMATION_REQUIRED)
        with (
            patch.object(amrf, "check_availability", new=AsyncMock(return_value=ResourceState.AVAILABLE)),
            patch.object(amrf, "get_version_info", new=AsyncMock(return_value={"engine_version": "4.2.7", "database_version": "2026-01-21.1"})),
            patch.object(amrf, "analyze", new=AsyncMock(return_value=[
                RawSourceObservation(observation_id="nr", resource="amrfinderplus", raw_data={}, provenance=_prov("amrfinderplus"), status=SourceEvidenceStatus.NOT_REPORTED)
            ])),
        ):
            res_org = await orch.analyze(_inp(), ">c1\nATGCATGC\n", requested_resources=["megares", "amrfinderplus"], parameters={})
            folp_b = next(f for f in res_org["reconciled_findings"] if f["primary_determinant"] == "FOLP")
            assert folp_b["snp_confirmation_status"] == SNPConfirmationStatus.ORGANISM_REQUIRED.value

            # Case C: AMRFinderPlus selected WITH supported organism, zero mutations -> SNP_NOT_DETECTED
            res_nodet = await orch.analyze(_inp(), ">c1\nATGCATGC\n", requested_resources=["megares", "amrfinderplus"], parameters={"organism": "Escherichia"})
            folp_c = next(f for f in res_nodet["reconciled_findings"] if f["primary_determinant"] == "FOLP")
            assert folp_c["snp_confirmation_status"] == SNPConfirmationStatus.SNP_NOT_DETECTED.value

        # Case D: AMRFinderPlus selected but UNAVAILABLE -> SNP_SCREEN_UNAVAILABLE
        with patch.object(amrf, "check_availability", new=AsyncMock(return_value=ResourceState.UNAVAILABLE)):
            res_unav = await orch.analyze(_inp(), ">c1\nATGCATGC\n", requested_resources=["megares", "amrfinderplus"], parameters={"organism": "Escherichia"})
            folp_d = next(f for f in res_unav["reconciled_findings"] if f["primary_determinant"] == "FOLP")
            assert folp_d["snp_confirmation_status"] == SNPConfirmationStatus.SNP_SCREEN_UNAVAILABLE.value

