"""
Genomic Context & Synteny Neighborhood Engine.
Resolves contig coordinates, flanking features, and co-localization clusters
using configurable software defaults while strictly enforcing the
"No-False-Mobility-Inference" scientific integrity rule.
"""

from __future__ import annotations

import re
from typing import List, Dict, Any, Optional

from app.models_amr import AMRGenomicContext


class AMRGenomicContextResolver:
    """
    Bioinformatics resolver for genomic neighborhoods, flanking feature
    windows, spatial distances, and co-localization clustering.
    """

    def __init__(
        self,
        neighborhood_window_bp: int = 5000,
        max_flanking_features: int = 3,
        co_localization_threshold_bp: int = 10000,
    ):
        self.neighborhood_window_bp = neighborhood_window_bp
        self.max_flanking_features = max_flanking_features
        self.co_localization_threshold_bp = co_localization_threshold_bp

    def resolve_context(
        self,
        raw_context_data: Optional[Dict[str, Any]] = None,
        source: str = "generic",
        **kwargs,
    ) -> AMRGenomicContext:
        """
        Extracts start, end, strand, contig, and coordinates from heterogeneous source outputs
        without inferring unverified horizontal transfer or mobility.
        """
        data: Dict[str, Any] = {}
        if isinstance(raw_context_data, dict):
            data.update(raw_context_data)
        data.update(kwargs)

        if not data:
            return AMRGenomicContext()

        contig = (
            data.get("contig")
            or data.get("Contig id")
            or data.get("contig_id")
            or data.get("sequence_id")
            or data.get("seq_id")
        )

        # 1. Parse Start and End Coordinates
        start_raw = (
            data.get("start")
            or data.get("raw_start")
            or data.get("Start")
            or data.get("query_start")
            or data.get("q_start")
        )
        end_raw = (
            data.get("end")
            or data.get("raw_end")
            or data.get("Stop")
            or data.get("stop")
            or data.get("query_end")
            or data.get("q_end")
        )

        start_val: Optional[int] = None
        end_val: Optional[int] = None

        if start_raw is not None:
            try:
                start_val = int(start_raw)
            except (ValueError, TypeError):
                pass

        if end_raw is not None:
            try:
                end_val = int(end_raw)
            except (ValueError, TypeError):
                pass

        # If coordinates are inverted (e.g. on reverse strand), normalize so start <= end
        if start_val is not None and end_val is not None:
            if start_val > end_val:
                start_val, end_val = end_val, start_val

        # 2. Parse Strand / Orientation
        strand_raw = (
            data.get("strand")
            or data.get("raw_strand")
            or data.get("Strand")
            or data.get("orientation")
        )
        strand: Optional[str] = None
        orientation: str = "NOT_ASSESSED"

        if strand_raw is not None:
            strand_str = str(strand_raw).strip().upper()
            if strand_str in ("+", "1", "FORWARD", "PLUS", "F"):
                strand = "+"
                orientation = "FORWARD"
            elif strand_str in ("-", "-1", "REVERSE", "MINUS", "R"):
                strand = "-"
                orientation = "REVERSE"
            else:
                strand = strand_str

        # 3. Detect Verified Mobile Genetic Element (MGE) / Plasmid markers
        # Integrity rule: ONLY set to True if explicitly annotated by source
        element_type = str(data.get("Element type", "")).upper()
        element_subtype = str(data.get("Element subtype", "")).upper()
        notes = str(data.get("notes", "")).upper()
        description = str(data.get("description", "")).upper()

        supported_plasmid = False
        supported_mge = False

        mge_keywords = ("TRANSPOSON", "IS_ELEMENT", "INSERTION_SEQUENCE", "INTEGRON", "MGE", "MOBILE")
        plasmid_keywords = ("PLASMID", "INCF", "INCI", "INCH", "REPLICON", "REPA", "REPB")

        if any(k in element_type or k in element_subtype or k in notes or k in description for k in mge_keywords):
            supported_mge = True

        if any(k in element_type or k in element_subtype or k in notes or k in description for k in plasmid_keywords):
            supported_plasmid = True

        feature_id = (
            data.get("feature_id")
            or data.get("Protein identifier")
            or data.get("gene_id")
        )

        flanking_features = data.get("flanking_features") or data.get("neighboring_features") or []

        return AMRGenomicContext(
            contig=contig,
            start=start_val,
            end=end_val,
            strand=strand,
            feature_id=feature_id,
            orientation=orientation,
            neighboring_features=flanking_features if isinstance(flanking_features, list) else [],
            distances={},
            nearby_amr_determinants=[],
            supported_plasmid_context=supported_plasmid,
            supported_mobile_element_context=supported_mge,
            integrity_notice="Physical spatial proximity only; horizontal transfer is not inferred without verified MGE markers.",
        )

    def extract_flanking_features(
        self,
        target_context: AMRGenomicContext,
        all_features: List[Dict[str, Any]],
        window_bp: Optional[int] = None,
        max_features: Optional[int] = None,
    ) -> AMRGenomicContext:
        """
        Extracts upstream and downstream flanking features on the same contig within
        a configurable software coordinate window.
        """
        if not target_context.contig or target_context.start is None or target_context.end is None:
            return target_context

        win = window_bp if window_bp is not None else self.neighborhood_window_bp
        max_feats = max_features if max_features is not None else self.max_flanking_features

        window_start = max(0, target_context.start - win)
        window_end = target_context.end + win

        upstream_features: List[Dict[str, Any]] = []
        downstream_features: List[Dict[str, Any]] = []

        for feat in all_features:
            feat_contig = feat.get("contig") or feat.get("contig_id")
            if feat_contig != target_context.contig:
                continue

            f_start = feat.get("start")
            f_end = feat.get("end")
            f_id = feat.get("id") or feat.get("gene") or feat.get("feature_id")
            if f_start is None or f_end is None or not f_id:
                continue

            # Skip the target feature itself
            if f_start == target_context.start and f_end == target_context.end:
                continue

            # Check if within window
            if f_end < target_context.start and f_end >= window_start:
                # Upstream
                dist = target_context.start - f_end
                upstream_features.append({"id": str(f_id), "distance": dist, "start": f_start, "end": f_end})
            elif f_start > target_context.end and f_start <= window_end:
                # Downstream
                dist = f_start - target_context.end
                downstream_features.append({"id": str(f_id), "distance": dist, "start": f_start, "end": f_end})

        # Sort upstream by proximity (closest first) and take up to max_feats
        upstream_features.sort(key=lambda x: x["distance"])
        selected_upstream = upstream_features[:max_feats]

        # Sort downstream by proximity (closest first) and take up to max_feats
        downstream_features.sort(key=lambda x: x["distance"])
        selected_downstream = downstream_features[:max_feats]

        all_selected = selected_upstream + selected_downstream
        neighbor_ids = [feat["id"] for feat in all_selected]
        distances = {feat["id"]: feat["distance"] for feat in all_selected}

        target_context.neighboring_features = neighbor_ids
        target_context.distances = distances
        return target_context

    def cluster_co_localized_determinants(
        self,
        contexts: List[AMRGenomicContext],
        threshold_bp: Optional[int] = None,
    ) -> List[List[AMRGenomicContext]]:
        """
        Clusters resistance determinants situated on the same contig where adjacent distance <= threshold_bp.
        Populates `nearby_amr_determinants` on all co-localized contexts.
        """
        thresh = threshold_bp if threshold_bp is not None else self.co_localization_threshold_bp

        # Group contexts by contig
        by_contig: Dict[str, List[AMRGenomicContext]] = {}
        for ctx in contexts:
            if ctx.contig and ctx.start is not None and ctx.end is not None:
                by_contig.setdefault(ctx.contig, []).append(ctx)

        all_clusters: List[List[AMRGenomicContext]] = []

        for contig, ctx_list in by_contig.items():
            if not ctx_list:
                continue

            # Sort by start coordinate
            sorted_list = sorted(ctx_list, key=lambda c: c.start or 0)
            current_cluster: List[AMRGenomicContext] = [sorted_list[0]]

            for i in range(1, len(sorted_list)):
                prev_ctx = current_cluster[-1]
                curr_ctx = sorted_list[i]

                # Calculate intergenic distance between determinants
                dist = (curr_ctx.start or 0) - (prev_ctx.end or 0)
                if dist <= thresh:
                    current_cluster.append(curr_ctx)
                else:
                    all_clusters.append(current_cluster)
                    current_cluster = [curr_ctx]

            if current_cluster:
                all_clusters.append(current_cluster)

        # For clusters with >= 2 determinants, annotate nearby_amr_determinants
        for cluster in all_clusters:
            if len(cluster) > 1:
                cluster_feature_ids = [c.feature_id or f"locus_{c.start}_{c.end}" for c in cluster]
                for ctx in cluster:
                    ctx_id = ctx.feature_id or f"locus_{ctx.start}_{ctx.end}"
                    ctx.nearby_amr_determinants = [fid for fid in cluster_feature_ids if fid != ctx_id]

        return all_clusters


amr_genomic_context_resolver = AMRGenomicContextResolver()
