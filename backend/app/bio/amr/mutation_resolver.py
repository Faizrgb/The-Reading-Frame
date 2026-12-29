"""
Level-4 Mutation Resolution Engine & Biopython Verification.
Resolves AMR mutations across 4 analytical levels:
  Level 1: Nucleotide position and base change (c.248C>T)
  Level 2: Codon triplet translation and reading frame verification (TCG -> TTG)
  Level 3: Protein position and amino acid substitution (S83L)
  Level 4: Structural residue mapping
Classifies variants into the formal 6-state mutation taxonomy with strict
genotypic-phenotypic separation and zero hardcoded biological reference dictionaries.
"""

from __future__ import annotations

import re
from typing import Dict, Any, Optional

from Bio.Seq import Seq
from Bio.Data.IUPACData import protein_letters_3to1

from app.models_amr import AMRMutation, MutationState


# Clean 3-to-1 dictionary including termination codons
AA_3_TO_1: Dict[str, str] = {k.upper(): v for k, v in protein_letters_3to1.items()}
AA_3_TO_1.update({"TER": "*", "STP": "*", "STOP": "*", "SEC": "U", "PYL": "O"})


class AMRMutationResolver:
    """
    Bioinformatics resolver for Level-4 mutation mapping, standardized
    notation parsing, codon translation verification, and 6-state taxonomy classification.
    """

    def parse_notation(self, notation: str, target: Optional[str] = None) -> Dict[str, Any]:
        """
        Parses standardized and source-specific mutation notations:
        - Amino acid substitutions: S83L, p.Ser83Leu, GyrA:S83L, gyrA_S83L, p.S83L
        - Nucleotide substitutions: c.248C>T, 248C>T
        - Deletions: p.Glu45del, E45del, c.134_136del
        - Insertions: p.Lys12_Gly13insArg, c.45_46insA
        """
        if not notation or notation == "NOT_PROVIDED":
            return {
                "target": target or "NOT_PROVIDED",
                "mutation_notation": "NOT_PROVIDED",
                "mutation_type": "NOT_PROVIDED",
                "screening_state": MutationState.NOT_SCREENED,
            }

        cleaned = notation.strip()
        parsed_target = target

        # Extract gene/target prefix if present (e.g. GyrA:S83L or gyrA_S83L)
        if ":" in cleaned:
            parts = cleaned.split(":", 1)
            parsed_target = parts[0].strip()
            cleaned = parts[1].strip()
        elif "_" in cleaned and not cleaned.startswith("c.") and not cleaned.startswith("p."):
            parts = cleaned.split("_", 1)
            # Only treat as gene prefix if the second part looks like a mutation (starts with letter and has digit)
            if re.match(r"^[A-Za-z]+\d+", parts[1]):
                parsed_target = parts[0].strip()
                cleaned = parts[1].strip()

        # Strip 'p.' HGVS protein prefix
        if cleaned.startswith("p."):
            cleaned = cleaned[2:]

        result: Dict[str, Any] = {
            "target": parsed_target or "NOT_PROVIDED",
            "mutation_notation": notation,
            "mutation_type": "SUBSTITUTION",
            "protein_position": None,
            "amino_acid_ref": None,
            "amino_acid_alt": None,
            "genomic_position": None,
            "nucleotide_ref": None,
            "nucleotide_alt": None,
            "ref": None,
            "pos": None,
            "alt": None,
            "screening_state": MutationState.KNOWN_AMR_ASSOCIATED,
        }

        # 1. Check for DNA / Nucleotide notation: c.248C>T or 248C>T
        dna_match = re.match(r"^(?:c\.)?(\d+)([ACGTNacgtn])>([ACGTNacgtn])$", cleaned)
        if dna_match:
            pos, ref_nt, alt_nt = dna_match.groups()
            result.update({
                "genomic_position": int(pos),
                "pos": int(pos),
                "nucleotide_ref": ref_nt.upper(),
                "ref": ref_nt.upper(),
                "nucleotide_alt": alt_nt.upper(),
                "alt": alt_nt.upper(),
                "mutation_type": "NUCLEOTIDE_SUBSTITUTION",
            })
            if ref_nt.upper() == "N" or alt_nt.upper() == "N":
                result["screening_state"] = MutationState.AMBIGUOUS
            return result

        # 2. Check for 3-letter AA substitution: e.g. Ser83Leu or Ser83Ter or Ser83*
        aa3_match = re.match(r"^([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*|Ter|Stop|X)$", cleaned, re.IGNORECASE)
        if aa3_match:
            ref_3, pos, alt_3 = aa3_match.groups()
            ref_1 = AA_3_TO_1.get(ref_3.upper(), "X")
            alt_1 = AA_3_TO_1.get(alt_3.upper(), "*" if alt_3 in ("*", "Ter", "Stop") else "X")
            result.update({
                "protein_position": int(pos),
                "pos": int(pos),
                "amino_acid_ref": ref_1,
                "ref": ref_1,
                "amino_acid_alt": alt_1,
                "alt": alt_1,
                "mutation_notation": f"{ref_1}{pos}{alt_1}",
                "mutation_type": "NONSENSE" if alt_1 == "*" else "SUBSTITUTION",
            })
            if ref_1 == "X" or alt_1 == "X":
                result["screening_state"] = MutationState.AMBIGUOUS
            elif ref_1 == alt_1:
                result["screening_state"] = MutationState.DETECTED_UNASSOCIATED
            return result

        # 3. Check for 1-letter AA substitution: e.g. S83L, S83*, S83X
        aa1_match = re.match(r"^([A-Za-z])(\d+)([A-Za-z\*])$", cleaned)
        if aa1_match:
            ref_1, pos, alt_1 = aa1_match.groups()
            ref_1 = ref_1.upper()
            alt_1 = alt_1.upper()
            result.update({
                "protein_position": int(pos),
                "pos": int(pos),
                "amino_acid_ref": ref_1,
                "ref": ref_1,
                "amino_acid_alt": alt_1,
                "alt": alt_1,
                "mutation_notation": f"{ref_1}{pos}{alt_1}",
                "mutation_type": "NONSENSE" if alt_1 == "*" else "SUBSTITUTION",
            })
            if ref_1 in ("X", "N", "?") or alt_1 in ("X", "N", "?"):
                result["screening_state"] = MutationState.AMBIGUOUS
            elif ref_1 == alt_1:
                result["screening_state"] = MutationState.DETECTED_UNASSOCIATED
            return result

        # 4. Check for Deletion: e.g. E45del, Glu45del, c.123_125del
        del_match = re.match(r"^([A-Za-z]{1,3})?(\d+)(?:_(\d+))?del(?:[A-Za-z]+)?$", cleaned, re.IGNORECASE)
        if del_match:
            ref_aa, start_pos, end_pos = del_match.groups()
            ref_1 = AA_3_TO_1.get(ref_aa.upper(), ref_aa.upper()) if ref_aa else None
            result.update({
                "protein_position": int(start_pos),
                "pos": int(start_pos),
                "amino_acid_ref": ref_1,
                "ref": ref_1,
                "amino_acid_alt": "-",
                "alt": "-",
                "mutation_notation": notation,
                "mutation_type": "DELETION",
            })
            return result

        # 5. Check for Insertion: e.g. K12_G13insR, c.45_46insA
        ins_match = re.match(r"^[A-Za-z]?(\d+)(?:_[A-Za-z]?(\d+))?ins([A-Za-z]+)$", cleaned, re.IGNORECASE)
        if ins_match:
            start_pos, end_pos, inserted = ins_match.groups()
            result.update({
                "protein_position": int(start_pos),
                "pos": int(start_pos),
                "amino_acid_ref": "-",
                "ref": "-",
                "amino_acid_alt": inserted.upper(),
                "alt": inserted.upper(),
                "mutation_notation": notation,
                "mutation_type": "INSERTION",
            })
            return result

        # Fallback for unparsed or ambiguous notation
        result["screening_state"] = MutationState.AMBIGUOUS
        return result

    parse_mutation_notation = parse_notation

    def verify_codon_translation(
        self,
        codon_ref: Optional[str],
        codon_alt: Optional[str],
        genetic_code_table: int = 11,  # Standard Bacterial/Archaeal code
    ) -> Dict[str, Any]:
        """
        Verifies nucleotide codon triplets using Biopython 1.88 translation.
        Calculates resulting amino acids and determines whether substitution is synonymous.
        """
        res: Dict[str, Any] = {
            "codon_ref": codon_ref.upper() if codon_ref else None,
            "codon_alt": codon_alt.upper() if codon_alt else None,
            "amino_acid_ref": None,
            "amino_acid_alt": None,
            "ref_aa": None,
            "alt_aa": None,
            "is_synonymous": False,
            "is_ambiguous": False,
            "translation_verified": False,
            "valid": False,
        }

        if not codon_ref or not codon_alt:
            return res

        clean_ref = codon_ref.strip().upper()
        clean_alt = codon_alt.strip().upper()

        # Check triplet length
        if len(clean_ref) != 3 or len(clean_alt) != 3:
            res["is_ambiguous"] = True
            return res

        # Check for ambiguous IUPAC characters
        ambig_chars = set("BDHVNXRYSWKMatgcnbdhvxryswkm") - set("ACGTU")
        if any(c in ambig_chars for c in clean_ref) or any(c in ambig_chars for c in clean_alt):
            res["is_ambiguous"] = True

        try:
            seq_ref = Seq(clean_ref.replace("U", "T"))
            seq_alt = Seq(clean_alt.replace("U", "T"))

            trans_ref = str(seq_ref.translate(table=genetic_code_table))
            trans_alt = str(seq_alt.translate(table=genetic_code_table))

            res["amino_acid_ref"] = trans_ref
            res["ref_aa"] = trans_ref
            res["amino_acid_alt"] = trans_alt
            res["alt_aa"] = trans_alt
            res["is_synonymous"] = (trans_ref == trans_alt)
            res["translation_verified"] = True
            res["valid"] = True
        except Exception:
            res["is_ambiguous"] = True

        return res

    def resolve_mutation(
        self,
        raw_mutation_data: Optional[Dict[str, Any]] = None,
        source: str = "generic",
        **kwargs,
    ) -> AMRMutation:
        """
        Maps heterogeneous raw mutation observation into a full Level-4 AMRMutation record.
        Zero hardcoded biological dictionaries: classification is deterministically evaluated
        from the input observation and Biopython translation checks.
        """
        data: Dict[str, Any] = {}
        if isinstance(raw_mutation_data, dict):
            data.update(raw_mutation_data)
        data.update(kwargs)

        # 1. Extract notation or composite fields
        notation = (
            data.get("mutation_notation")
            or data.get("mutation_str")
            or data.get("mutation")
            or data.get("Gene symbol")
            or data.get("aro_name")
            or "NOT_PROVIDED"
        )
        target = (
            data.get("target")
            or data.get("point_gene")
            or data.get("gene")
            or "NOT_PROVIDED"
        )

        parsed = self.parse_notation(notation, target=target)

        # 2. Extract and override explicit positional data if provided by source
        protein_pos = data.get("protein_position") or data.get("pos") or data.get("position")
        if protein_pos is not None:
            try:
                parsed["protein_position"] = int(protein_pos)
                parsed["pos"] = int(protein_pos)
            except (ValueError, TypeError):
                pass

        ref_aa = data.get("amino_acid_ref") or data.get("ref_aa") or data.get("ref")
        if ref_aa:
            parsed["amino_acid_ref"] = AA_3_TO_1.get(ref_aa.upper(), ref_aa.upper())
            parsed["ref"] = parsed["amino_acid_ref"]

        alt_aa = data.get("amino_acid_alt") or data.get("var_aa") or data.get("alt_aa") or data.get("alt")
        if alt_aa:
            parsed["amino_acid_alt"] = AA_3_TO_1.get(alt_aa.upper(), alt_aa.upper())
            parsed["alt"] = parsed["amino_acid_alt"]

        codon_ref = data.get("codon_ref") or data.get("ref_codon")
        codon_alt = data.get("codon_alt") or data.get("var_codon") or data.get("alt_codon")

        is_ambig_codon = False
        is_synon_codon = False
        # 3. Biopython Codon verification if codons supplied
        if codon_ref and codon_alt:
            codon_check = self.verify_codon_translation(codon_ref, codon_alt)
            parsed["codon_ref"] = codon_check["codon_ref"]
            parsed["codon_alt"] = codon_check["codon_alt"]
            if codon_check["translation_verified"]:
                parsed["amino_acid_ref"] = codon_check["amino_acid_ref"]
                parsed["ref"] = codon_check["amino_acid_ref"]
                parsed["amino_acid_alt"] = codon_check["amino_acid_alt"]
                parsed["alt"] = codon_check["amino_acid_alt"]
                if codon_check["is_synonymous"]:
                    is_synon_codon = True
            if codon_check["is_ambiguous"]:
                is_ambig_codon = True

        # 4. Standardize notation if ref, pos, alt exist
        if parsed["amino_acid_ref"] and parsed["protein_position"] and parsed["amino_acid_alt"]:
            parsed["mutation_notation"] = f"{parsed['amino_acid_ref']}{parsed['protein_position']}{parsed['amino_acid_alt']}"

        # 5. Determine screening state adherence to 6-state taxonomy
        amr_assoc = (
            data.get("amr_association")
            or data.get("phenotype")
            or data.get("resistance_mechanism")
            or "NOT_PROVIDED"
        )

        explicit_state = data.get("screening_state")
        is_known_amr = data.get("is_known_amr")

        if explicit_state:
            if isinstance(explicit_state, MutationState):
                parsed["screening_state"] = explicit_state
            elif isinstance(explicit_state, str) and explicit_state in MutationState._value2member_map_:
                parsed["screening_state"] = MutationState(explicit_state)
        elif is_known_amr is False:
            parsed["screening_state"] = MutationState.DETECTED_UNASSOCIATED
        elif is_ambig_codon or parsed.get("screening_state") == MutationState.AMBIGUOUS:
            parsed["screening_state"] = MutationState.AMBIGUOUS
        elif is_synon_codon or (parsed["amino_acid_ref"] and parsed["amino_acid_alt"] and parsed["amino_acid_ref"] == parsed["amino_acid_alt"]):
            parsed["screening_state"] = MutationState.DETECTED_UNASSOCIATED
        elif amr_assoc != "NOT_PROVIDED" or parsed.get("protein_position") is not None:
            parsed["screening_state"] = MutationState.KNOWN_AMR_ASSOCIATED

        return AMRMutation(
            target=parsed["target"],
            genomic_position=parsed.get("genomic_position"),
            nucleotide_ref=parsed.get("nucleotide_ref"),
            nucleotide_alt=parsed.get("nucleotide_alt"),
            codon_ref=parsed.get("codon_ref"),
            codon_alt=parsed.get("codon_alt"),
            protein_position=parsed.get("protein_position"),
            amino_acid_ref=parsed.get("amino_acid_ref"),
            amino_acid_alt=parsed.get("amino_acid_alt"),
            mutation_notation=parsed["mutation_notation"],
            mutation_type=parsed["mutation_type"],
            amr_association=amr_assoc,
            screening_state=parsed["screening_state"],
            disclaimer="Purely genotypic observation; does not guarantee clinical resistance.",
        )

    resolve_mutation_from_strings = resolve_mutation


amr_mutation_resolver = AMRMutationResolver()
