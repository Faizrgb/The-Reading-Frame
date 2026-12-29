"""
Tests for NCBI sequence retrieval endpoint.
"""

from unittest.mock import Mock, patch

from fastapi.testclient import TestClient

from app.main import app


client = TestClient(app)


def test_ncbi_sequence_valid_accession():
    """Test fetching a valid NCBI accession."""
    mock_fasta = (
        ">NM_001234.2 Example gene\n"
        "ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC"
    )

    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_handle = Mock()
        mock_handle.read.return_value = mock_fasta
        mock_efetch.return_value = mock_handle

        response = client.get("/api/v1/sequences/ncbi/NM_001234")

        assert response.status_code == 200

        data = response.json()
        assert data["accession"] == "NM_001234"
        assert data["fasta_header"] == "NM_001234.2 Example gene"
        assert data["description"] == "Example gene"
        assert (
            "ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC"
            in data["sequence"]
        )
        assert (
            data["clean_sequence"]
            == "ATGCGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC"
        )
        assert data["source_database"] == "Nucleotide"
        assert "NCBI Entrez efetch" in data["retrieval_provenance"]


def test_ncbi_sequence_invalid_accession_format():
    """Test validation of malformed accession formats."""
    invalid_accessions = [
        "invalid",
        "NM_",              # Missing accession number
        "_12345",           # Missing prefix
        "NM-12345",         # Incorrect separator
        "NM_001234.5.6",    # Invalid version format
    ]

    for accession in invalid_accessions:
        response = client.get(
            f"/api/v1/sequences/ncbi/{accession}"
        )

        assert response.status_code == 400, (
            f"Expected HTTP 400 for malformed accession: {accession}"
        )
        assert "detail" in response.json()


def test_ncbi_sequence_not_found():
    """Test handling of an accession with no returned sequence."""
    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_handle = Mock()
        mock_handle.read.return_value = ""
        mock_efetch.return_value = mock_handle

        response = client.get(
            "/api/v1/sequences/ncbi/NM_999999"
        )

        assert response.status_code == 404
        assert "No sequence data found" in response.json()["detail"]


def test_ncbi_sequence_timeout():
    """Test handling of an NCBI timeout."""
    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_efetch.side_effect = TimeoutError("Request timed out")

        response = client.get(
            "/api/v1/sequences/ncbi/NM_001234"
        )

        assert response.status_code == 504
        assert (
            "Timeout retrieving sequence"
            in response.json()["detail"]
        )


def test_ncbi_sequence_invalid_fasta():
    """Test handling of an invalid FASTA response."""
    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_handle = Mock()
        mock_handle.read.return_value = "Invalid response from NCBI"
        mock_efetch.return_value = mock_handle

        response = client.get(
            "/api/v1/sequences/ncbi/NM_001234"
        )

        assert response.status_code == 502
        assert "Invalid FASTA response" in response.json()["detail"]


def test_ncbi_sequence_validation_failure():
    """Test handling of a retrieved sequence that fails validation."""
    mock_fasta = (
        ">NM_001234.2 Invalid sequence\n"
        "ATGCXYZTAGCTAGCTAG"
    )

    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_handle = Mock()
        mock_handle.read.return_value = mock_fasta
        mock_efetch.return_value = mock_handle

        response = client.get(
            "/api/v1/sequences/ncbi/NM_001234"
        )

        assert response.status_code == 502
        assert "failed validation" in response.json()["detail"]


def test_ncbi_sequence_accession_case_insensitive():
    """Test that accession lookup accepts lowercase and mixed case."""
    mock_fasta = (
        ">nm_001234.2 test\n"
        "ATGCATGC"
    )

    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_handle = Mock()
        mock_handle.read.return_value = mock_fasta
        mock_efetch.return_value = mock_handle

        # Lowercase accession
        response = client.get(
            "/api/v1/sequences/ncbi/nm_001234"
        )

        assert response.status_code == 200
        data = response.json()
        assert data["accession"] == "nm_001234"

        # Mixed-case accession
        response = client.get(
            "/api/v1/sequences/ncbi/Nm_001234"
        )

        assert response.status_code == 200
        data = response.json()
        assert data["accession"] == "Nm_001234"


def test_ncbi_sequence_with_whitespace():
    """Test handling of surrounding whitespace in an accession."""
    mock_fasta = (
        ">NM_001234.2 test\n"
        "ATGCATGC"
    )

    with patch("app.routers.sequences.Entrez.efetch") as mock_efetch:
        mock_handle = Mock()
        mock_handle.read.return_value = mock_fasta
        mock_efetch.return_value = mock_handle

        response = client.get(
            "/api/v1/sequences/ncbi/%20%20NM_001234%20%20"
        )

        assert response.status_code == 200
        data = response.json()
        assert data["accession"] == "  NM_001234  "