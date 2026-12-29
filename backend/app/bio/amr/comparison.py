"""
Phase 8: Multi-Sample Comparative AMR Analysis Engine.
Aggregates reconciled findings across multiple isolate samples, generating:
  - Sample x Determinant Presence/Absence matrices with concordance annotations
  - Sample x Mutation comparison matrices across targets and positions
  - Pairwise Jaccard resistome similarity and distance profiling
  - Core vs. Accessory resistome partitioning and isolate-unique determinants
  - Comparative drug class burden profiles across samples
"""

from __future__ import annotations

import uuid
from datetime import datetime, timezone
from typing import Dict, List, Any, Optional, Set

from app.models_amr import (
    ReconciledFinding,
    AMRComparisonResponse,
    ConcordanceState,
    MutationState,
)


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


class AMRMultiSampleComparator:
    """
    Bioinformatics comparator for cross-sample AMR profile alignment,
    matrix generation, Jaccard similarity scoring, and core/accessory resistome partitioning.
    """

    def compare_samples(
        self,
        sample_results: Dict[str, List[ReconciledFinding]],
        comparison_id: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Executes multi-sample comparative analysis across a dictionary of sample_id -> List[ReconciledFinding].
        Returns a structured dictionary matching AMRComparisonResponse.
        """
        cid = comparison_id or f"cmp_{uuid.uuid4().hex[:12]}"
        sample_ids = list(sample_results.keys())
        total_samples = len(sample_ids)

        if total_samples == 0:
            return {
                "comparison_id": cid,
                "sample_ids": [],
                "presence_absence_matrix": {},
                "mutation_matrix": {},
                "pairwise_similarity": {},
                "core_determinants": [],
                "accessory_determinants": [],
                "unique_determinants": {},
                "drug_class_burden": {},
                "disclaimers": [
                    "Research Use Only. Multi-sample comparative analysis represents computational genotypic profiling.",
                    "Presence of resistance determinants does not guarantee clinical expression or phenotypic resistance."
                ],
                "timestamp": _utcnow(),
            }

        # 1. Build Sample x Determinant Presence/Absence Matrix
        # Collect all determinants across all samples
        all_determinants: Dict[str, Dict[str, Any]] = {}
        sample_determinants_set: Dict[str, Set[str]] = {sid: set() for sid in sample_ids}

        for sid, findings in sample_results.items():
            for finding in findings:
                det_name = finding.primary_determinant
                sample_determinants_set[sid].add(det_name)

                if det_name not in all_determinants:
                    all_determinants[det_name] = {
                        "determinant": det_name,
                        "drug_classes": set(),
                        "mechanisms": set(),
                        "samples": {},
                    }

                # Aggregate drug classes and mechanisms
                if finding.reconciled_resistance:
                    classes = getattr(finding.reconciled_resistance, "antimicrobial_class", [])
                    if isinstance(classes, list):
                        for dc in classes:
                            all_determinants[det_name]["drug_classes"].add(dc)
                    elif isinstance(classes, str) and classes != "NOT_PROVIDED":
                        all_determinants[det_name]["drug_classes"].add(classes)

                    mech = getattr(finding.reconciled_resistance, "mechanism", None)
                    if mech and mech != "NOT_PROVIDED":
                        all_determinants[det_name]["mechanisms"].add(mech)

                all_determinants[det_name]["samples"][sid] = {
                    "present": True,
                    "concordance": finding.concordance.value if isinstance(finding.concordance, ConcordanceState) else str(finding.concordance),
                    "finding_id": finding.finding_id,
                    "gene_family": getattr(finding.reconciled_resistance, "gene_family", None) if finding.reconciled_resistance else None,
                }

        # Finalize presence/absence matrix by filling absent samples
        presence_absence_matrix: Dict[str, Dict[str, Any]] = {}
        core_determinants: List[str] = []
        accessory_determinants: List[str] = []
        unique_determinants: Dict[str, List[str]] = {sid: [] for sid in sample_ids}

        for det_name, det_data in sorted(all_determinants.items()):
            samples_status: Dict[str, Any] = {}
            present_count = 0

            for sid in sample_ids:
                if sid in det_data["samples"]:
                    samples_status[sid] = det_data["samples"][sid]
                    present_count += 1
                else:
                    samples_status[sid] = {
                        "present": False,
                        "concordance": None,
                        "finding_id": None,
                        "gene_family": None,
                    }

            freq = round(present_count / total_samples, 4) if total_samples > 0 else 0.0

            presence_absence_matrix[det_name] = {
                "determinant": det_name,
                "drug_classes": sorted(list(det_data["drug_classes"])),
                "mechanisms": sorted(list(det_data["mechanisms"])),
                "samples": samples_status,
                "total_present": present_count,
                "frequency": freq,
            }

            # Partition core vs accessory
            if present_count == total_samples and total_samples > 0:
                core_determinants.append(det_name)
            else:
                accessory_determinants.append(det_name)

            # Check if unique to exactly one sample
            if present_count == 1:
                for sid in sample_ids:
                    if samples_status[sid]["present"]:
                        unique_determinants[sid].append(det_name)

        # 2. Build Sample x Mutation Comparison Matrix
        all_mutations: Dict[str, Dict[str, Any]] = {}

        for sid, findings in sample_results.items():
            for finding in findings:
                for mut in finding.reconciled_mutations:
                    mut_key = f"{mut.target}:{mut.mutation_notation}" if mut.target != "NOT_PROVIDED" else mut.mutation_notation
                    if mut_key not in all_mutations:
                        all_mutations[mut_key] = {
                            "mutation_id": mut_key,
                            "target": mut.target,
                            "mutation_notation": mut.mutation_notation,
                            "protein_position": mut.protein_position,
                            "amino_acid_ref": mut.amino_acid_ref,
                            "amino_acid_alt": mut.amino_acid_alt,
                            "amr_association": mut.amr_association,
                            "samples": {},
                        }

                    state_val = mut.screening_state.value if isinstance(mut.screening_state, MutationState) else str(mut.screening_state)
                    all_mutations[mut_key]["samples"][sid] = {
                        "present": True,
                        "screening_state": state_val,
                        "mutation_type": mut.mutation_type,
                    }

        # Finalize mutation matrix
        mutation_matrix: Dict[str, Dict[str, Any]] = {}
        for mut_key, mut_data in sorted(all_mutations.items()):
            samples_status = {}
            present_count = 0

            for sid in sample_ids:
                if sid in mut_data["samples"]:
                    samples_status[sid] = mut_data["samples"][sid]
                    present_count += 1
                else:
                    samples_status[sid] = {
                        "present": False,
                        "screening_state": None,
                        "mutation_type": None,
                    }

            freq = round(present_count / total_samples, 4) if total_samples > 0 else 0.0

            mutation_matrix[mut_key] = {
                "mutation_id": mut_key,
                "target": mut_data["target"],
                "mutation_notation": mut_data["mutation_notation"],
                "protein_position": mut_data["protein_position"],
                "amino_acid_ref": mut_data["amino_acid_ref"],
                "amino_acid_alt": mut_data["amino_acid_alt"],
                "amr_association": mut_data["amr_association"],
                "samples": samples_status,
                "total_present": present_count,
                "frequency": freq,
            }

        # 3. Calculate Pairwise Jaccard Profile Similarity
        pairwise_similarity: Dict[str, Dict[str, float]] = {}

        for i, sid1 in enumerate(sample_ids):
            pairwise_similarity[sid1] = {}
            set1 = sample_determinants_set[sid1]

            for j, sid2 in enumerate(sample_ids):
                set2 = sample_determinants_set[sid2]
                sim = self.calculate_jaccard_similarity(set1, set2)
                pairwise_similarity[sid1][sid2] = sim

        # 4. Calculate Drug Class Burden per Sample
        drug_class_burden: Dict[str, Dict[str, int]] = {}

        for sid in sample_ids:
            drug_class_burden[sid] = {}
            for finding in sample_results.get(sid, []):
                if finding.reconciled_resistance:
                    classes = getattr(finding.reconciled_resistance, "antimicrobial_class", [])
                    if isinstance(classes, list):
                        for dc in classes:
                            if dc and dc != "NOT_PROVIDED":
                                drug_class_burden[sid][dc] = drug_class_burden[sid].get(dc, 0) + 1
                    elif isinstance(classes, str) and classes != "NOT_PROVIDED":
                        drug_class_burden[sid][classes] = drug_class_burden[sid].get(classes, 0) + 1

        return {
            "comparison_id": cid,
            "sample_ids": sample_ids,
            "presence_absence_matrix": presence_absence_matrix,
            "mutation_matrix": mutation_matrix,
            "pairwise_similarity": pairwise_similarity,
            "core_determinants": core_determinants,
            "accessory_determinants": accessory_determinants,
            "unique_determinants": unique_determinants,
            "drug_class_burden": drug_class_burden,
            "disclaimers": [
                "Research Use Only. Multi-sample comparative analysis represents computational genotypic profiling.",
                "Presence of resistance determinants does not guarantee clinical expression or phenotypic resistance."
            ],
            "timestamp": _utcnow(),
        }

    @staticmethod
    def calculate_jaccard_similarity(set1: Set[str], set2: Set[str]) -> float:
        """
        Calculates Jaccard similarity index: J(A, B) = |A ∩ B| / |A ∪ B|.
        If both sets are empty, returns 1.0 (identical empty profiles).
        """
        if not set1 and not set2:
            return 1.0

        union_len = len(set1.union(set2))
        if union_len == 0:
            return 1.0

        intersection_len = len(set1.intersection(set2))
        return round(intersection_len / union_len, 4)

    def generate_tsv_presence_absence_matrix(
        self,
        comparison_result: Dict[str, Any],
    ) -> str:
        """
        Generates standard TSV string format for presence/absence matrix export.
        """
        sample_ids = comparison_result.get("sample_ids", [])
        matrix = comparison_result.get("presence_absence_matrix", {})

        headers = ["Determinant", "Drug_Classes", "Mechanisms"] + sample_ids + ["Total_Present", "Frequency"]
        lines = ["\t".join(headers)]

        for det, row in matrix.items():
            classes_str = ";".join(row.get("drug_classes", []))
            mechs_str = ";".join(row.get("mechanisms", []))
            sample_vals = [
                "1" if row["samples"].get(sid, {}).get("present") else "0"
                for sid in sample_ids
            ]
            total_pres = str(row.get("total_present", 0))
            freq_str = str(row.get("frequency", 0.0))

            line = [det, classes_str, mechs_str] + sample_vals + [total_pres, freq_str]
            lines.append("\t".join(line))

        return "\n".join(lines)


amr_comparator = AMRMultiSampleComparator()
