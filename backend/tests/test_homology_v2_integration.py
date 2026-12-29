import pytest
import asyncio
from app.bio.structure.models import HomologyModelJobRequest, ModellingLifecycleStatus
from app.bio.structure.homology_v2.job_manager import global_homology_manager_v2
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine

@pytest.mark.asyncio
async def test_job_submission_and_lifecycle():
    engine = ProMod3Engine()
    if not engine.is_available():
        pytest.skip("ProMod3 not available in WSL2.")

    # Use a real valid PDB snippet for 1UBQ residue 1 (Methionine)
    valid_pdb = (
        "HEADER    UBIQUITIN\n"
        "ATOM      1  N   MET A   1      27.340  24.430   2.610  1.00  96.75           N\n"
        "ATOM      2  CA  MET A   1      26.260  25.430   2.840  1.00  95.04           C\n"
        "ATOM      3  C   MET A   1      26.900  26.690   3.390  1.00  93.73           C\n"
        "ATOM      4  O   MET A   1      27.990  26.680   3.940  1.00  94.13           O\n"
        "ATOM      5  CB  MET A   1      25.320  24.890   3.920  1.00  95.83           C\n"
        "TER       6      MET A   1\n"
        "END\n"
    )

    req = HomologyModelJobRequest(
        target_sequence="M",
        template_id="1UBQ_A",
        template_pdb_text=valid_pdb
    )

    resp = await global_homology_manager_v2.submit_job(req)
    assert resp.job_id is not None
    assert resp.lifecycle_status == ModellingLifecycleStatus.MODELING

    # Wait for completion (background job)
    for _ in range(25): # poll for max 25s
        job = global_homology_manager_v2.get_job(resp.job_id)
        if job and job.lifecycle_status in [ModellingLifecycleStatus.COMPLETED, ModellingLifecycleStatus.FAILED]:
            break
        await asyncio.sleep(1)

    job = global_homology_manager_v2.get_job(resp.job_id)
    assert job is not None
    assert job.lifecycle_status == ModellingLifecycleStatus.COMPLETED
    assert job.model_structure_id is not None
    assert job.model_pdb_text is not None
