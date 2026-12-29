import pytest
import os
import urllib.request
from app.bio.structure.homology_v2.promod3_engine import ProMod3Engine
from app.bio.structure.models import HomologyTemplateCandidate
from app.bio.structure.validation import validate_structure_content

# ─────────────────────────────────────────────────────────────────────────────
# UNIT TESTS (Fast, no WSL/ProMod3 required)
# ─────────────────────────────────────────────────────────────────────────────

def test_engine_initialization():
    engine = ProMod3Engine(wsl_distro="Ubuntu-24.04", conda_env_path="/home/test/env")
    assert engine.wsl_distro == "Ubuntu-24.04"
    assert engine.conda_env_path == "/home/test/env"
    assert engine.name == "promod3_v2"

def test_win_to_wsl_path_conversion():
    engine = ProMod3Engine()
    # Test path conversion logic
    wsl_p = engine._win_to_wsl_path(r"C:\Users\test\file.txt")
    assert wsl_p.startswith("/mnt/c/")
    assert "Users/test/file.txt" in wsl_p

def test_extract_chain_pdb():
    engine = ProMod3Engine()
    sample_pdb = (
        "HEADER    TEST PROTEIN\n"
        "ATOM      1  N   ALA A   1      11.100  12.200  13.300  1.00  20.00           N\n"
        "ATOM      2  CA  ALA A   1      12.100  13.200  14.300  1.00  20.00           C\n"
        "TER       3      ALA A   1\n"
        "ATOM      4  N   GLY B   1      21.100  22.200  23.300  1.00  20.00           N\n"
        "END\n"
    )
    # Extract Chain A
    chain_a_pdb = engine._extract_chain_pdb(sample_pdb, "A")
    assert "ALA A   1" in chain_a_pdb
    assert "GLY B   1" not in chain_a_pdb

    # Extract Chain B
    chain_b_pdb = engine._extract_chain_pdb(sample_pdb, "B")
    assert "GLY B   1" in chain_b_pdb
    assert "ALA A   1" not in chain_b_pdb


def test_wsl_command_invocation_without_bash_c(monkeypatch):
    """
    Verify ProMod3Engine constructs direct WSL argument vectors (`wsl.exe -d <distro> -- <pm> ...`)
    without `bash -c`, without `shell=True`, and preserves paths containing spaces as discrete arguments.
    """
    import subprocess as _subprocess

    engine = ProMod3Engine(wsl_distro="Ubuntu-24.04", conda_env_path="/home/custom_user/rf_tools/env")
    avail_cmd = engine._build_availability_command()
    assert avail_cmd == [
        "wsl.exe", "-d", "Ubuntu-24.04", "--",
        "/home/custom_user/rf_tools/env/bin/pm", "help",
    ]
    assert "bash" not in avail_cmd
    assert "-c" not in avail_cmd

    fasta_with_spaces = "/mnt/c/Users/Test User/rf homology v2/job 123/aln.fasta"
    tpl_with_spaces = "/mnt/c/Users/Test User/rf homology v2/job 123/template.pdb"
    out_with_spaces = "/mnt/c/Users/Test User/rf homology v2/job 123/model.pdb"
    build_cmd = engine._build_model_command(fasta_with_spaces, tpl_with_spaces, out_with_spaces)
    assert build_cmd == [
        "wsl.exe", "-d", "Ubuntu-24.04", "--",
        "/home/custom_user/rf_tools/env/bin/pm", "build-model",
        "-f", fasta_with_spaces,
        "-p", tpl_with_spaces,
        "-o", out_with_spaces,
    ]
    assert "bash" not in build_cmd
    assert "-c" not in build_cmd

    captured_calls = []

    def fake_run(cmd, **kwargs):
        captured_calls.append((cmd, kwargs))

        class _Res:
            returncode = 0
            stdout = "build-model help"
            stderr = ""

        return _Res()

    monkeypatch.setattr(_subprocess, "run", fake_run)
    assert engine.is_available() is True
    assert len(captured_calls) == 1
    called_cmd, called_kwargs = captured_calls[0]
    assert called_cmd == avail_cmd
    assert called_kwargs.get("shell") is False


# ─────────────────────────────────────────────────────────────────────────────
# INTEGRATION TESTS (Require WSL2 and ProMod3 installed)
# ─────────────────────────────────────────────────────────────────────────────

@pytest.fixture(scope="session")
def promod3_available():
    engine = ProMod3Engine()
    if not engine.is_available():
        pytest.skip("ProMod3 or WSL2 environment not available.")
    return engine

@pytest.fixture(scope="session")
def cached_1ubq_pdb():
    # Cache 1UBQ PDB locally for tests to avoid network calls
    cache_dir = os.path.join(os.path.expanduser("~"), ".cache", "rf_tests")
    os.makedirs(cache_dir, exist_ok=True)
    pdb_path = os.path.join(cache_dir, "1ubq.pdb")
    if not os.path.exists(pdb_path):
        url = "https://files.rcsb.org/download/1UBQ.pdb"
        urllib.request.urlretrieve(url, pdb_path)
    with open(pdb_path, "r") as f:
        return f.read()

def test_promod3_engine_availability(promod3_available):
    assert promod3_available.is_available() is True

def test_promod3_build_model_1ubq(promod3_available, cached_1ubq_pdb):
    target_seq = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
    template_seq = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"

    candidate = HomologyTemplateCandidate(
        template_id="1UBQ_A",
        pdb_id="1UBQ",
        chain_id="A",
        title="Ubiquitin",
        experimental_method="X-RAY DIFFRACTION",
        resolution_angstrom=1.8,
        sequence_identity_percent=100.0,
        sequence_similarity_percent=100.0,
        sequence_coverage_percent=100.0,
        alignment_score=100.0,
        aligned_target_sequence=target_seq,
        aligned_template_sequence=template_seq,
        alignment_match_line="|" * len(target_seq),
        target_start=1,
        target_end=len(target_seq),
        template_start=1,
        template_end=len(template_seq),
        composite_template_score=100.0
    )

    model_pdb, quality = promod3_available.build_model(target_seq, candidate, cached_1ubq_pdb)

    assert "ATOM" in model_pdb
    assert "END" in model_pdb
    assert quality.sequence_identity == 100.0
    assert quality.mean_plddt is None  # Strict adherence: no pseudo-pLDDT

    # Validate generated model structure with Reading Frame validator
    val_res = validate_structure_content(model_pdb, format_hint="pdb")
    assert val_res.is_valid is True
    assert val_res.atom_count > 0
    assert len(val_res.chains) > 0


def test_promod3_build_model_with_spaces_in_work_dir(promod3_available, cached_1ubq_pdb, tmp_path):
    """
    Verify real WSL2 ProMod3 execution succeeds when the temporary working directory
    path contains spaces, proving direct argument vector invocation handles spaces safely.
    """
    spaced_work_dir = tmp_path / "rf homology work dir with spaces"
    engine_with_spaces = ProMod3Engine(
        wsl_distro=promod3_available.wsl_distro,
        conda_env_path=promod3_available.conda_env_path,
        work_dir=str(spaced_work_dir),
        cleanup_on_success=True,
    )
    target_seq = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
    candidate = HomologyTemplateCandidate(
        template_id="1UBQ_A",
        pdb_id="1UBQ",
        chain_id="A",
        title="Ubiquitin",
        experimental_method="X-RAY DIFFRACTION",
        resolution_angstrom=1.8,
        sequence_identity_percent=100.0,
        sequence_similarity_percent=100.0,
        sequence_coverage_percent=100.0,
        alignment_score=100.0,
        aligned_target_sequence=target_seq,
        aligned_template_sequence=target_seq,
        alignment_match_line="|" * len(target_seq),
        target_start=1,
        target_end=len(target_seq),
        template_start=1,
        template_end=len(target_seq),
        composite_template_score=100.0,
    )

    model_pdb, quality = engine_with_spaces.build_model(target_seq, candidate, cached_1ubq_pdb)
    assert "ATOM" in model_pdb
    assert quality.mean_plddt is None
    val_res = validate_structure_content(model_pdb, format_hint="pdb")
    assert val_res.is_valid is True
    assert val_res.residue_count == 76
