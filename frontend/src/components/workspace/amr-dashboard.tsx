import type { ReactNode } from "react";
import { Database, Dna, GitCompareArrows, ScanSearch } from "lucide-react";
import { AdvancedTable } from "./advanced-result-ui";
import { KeyValues, Panel, Scroller, Stat, StatGrid, Td, Th, int, num } from "./parts";
import { AbsentValue, Disclosure, ResultFooter, StatusBadge, statusFromBackend, type StatusKind } from "./status";
import { EvidenceTable } from "./amr-result-sections";
import type { AMRAnalysisResponse, AMRDetection, NormalizedSourceEvidence, ReconciledFinding } from "@/lib/api";
import { amrList, amrMutationLabel, amrText, amrWords } from "@/lib/amr-presentation";
import {
  amrDatabaseComparison,
  amrOverview,
  amrResourceLabel,
  detectionMetric,
  evidenceResourceId,
  executionText,
  findingRelationship,
  findingSupport,
  locusText,
  submittedSequenceLength,
  supportInterpretation,
  uniqueDetectionText,
  type AmrResourceComparison,
  type MetricSummary,
} from "@/lib/amr-dashboard";

const CONCORDANCE_KIND: Record<string, StatusKind> = {
  HIGH_CONCORDANCE: "success",
  MODERATE_CONCORDANCE: "warning",
  LOW_CONCORDANCE: "warning",
  CONFLICTING_EVIDENCE: "error",
};

const finalStatusKind = (status?: string): StatusKind => status === "COMPLETE" || status?.startsWith("COMPLETED") ? "success" : status === "NOT_SELECTED" || status === "NOT_APPLICABLE" ? "neutral" : statusFromBackend(status);

function Metric({ metric }: { metric: MetricSummary }) {
  return <span className="whitespace-nowrap tabular-nums" title={metric.title}>{metric.text}</span>;
}

function resourceMetric(resource: AmrResourceComparison, field: "identity" | "queryCoverage" | "referenceCoverage") {
  if (!["COMPLETED", "COMPLETED_WITH_HITS", "COMPLETED_NO_HITS"].includes(resource.execution)) return <span className="text-xs text-muted-foreground">Not available</span>;
  if (resource.rawMatches === 0) return <span className="text-xs text-muted-foreground">Not applicable</span>;
  return <Metric metric={resource[field]} />;
}

export function AmrOverviewDashboard({ data, sequence }: { data: AMRAnalysisResponse; sequence: string }) {
  const resources = amrDatabaseComparison(data);
  const overview = amrOverview(data, resources);
  const sequenceLength = data.manifest.input_sequence_length ?? submittedSequenceLength(sequence);
  return <Panel
    title="Overview dashboard"
    meta="Backend manifest counters and returned finding records"
    action={<StatusBadge kind={finalStatusKind(data.manifest.final_status)} label={amrWords(data.manifest.final_status) || "reported"} />}
  >
    <div className="space-y-5">
      <KeyValues rows={[
        ["Analysis ID", <span className="font-mono text-xs break-all">{data.analysis_id}</span>],
        ["Analysis timestamp", data.manifest.timestamp_end ?? data.manifest.timestamp_start ?? "Not reported"],
        ["Input sequence identifier", <span className="font-mono text-xs break-all">{overview.sequenceId}</span>],
        ["Contig", overview.contig ?? "Not reported"],
        ["Sequence length", sequenceLength ? `${int(sequenceLength)} nt` : "Not reported"],
      ]} />
      <StatGrid>
        <Stat label="Unique candidate determinants" value={int(overview.uniqueDeterminants)} note="backend authoritative counter" />
        <Stat label="Unique genomic loci" value={int(overview.uniqueLoci)} note="backend authoritative counter" />
        <Stat label="Returned finding records" value={int(overview.reconciledFindings)} note="not an inferred unique-locus count" />
        <Stat label="Total raw observations" value={overview.rawReferenceMatches == null ? "Not reported" : int(overview.rawReferenceMatches)} note="backend manifest counter" />
        <Stat label="Positive normalized evidence" value={int(overview.positiveNormalizedEvidence)} note="backend authoritative counter" />
        <Stat label="Resources selected" value={int(overview.selected)} note="requested for this analysis" />
        <Stat label="Databases completed" value={int(overview.completed)} note="backend execution manifest" />
        <Stat label="With detections" value={int(overview.withDetections)} note="backend completed-with-hits statuses" />
        <Stat label="Completed without detections" value={int(overview.completedWithoutDetections)} note="backend completed-no-hits statuses" />
      </StatGrid>
      <p className="text-xs leading-5 text-muted-foreground">
        Returned arrays contain {int(data.normalized_evidence.length)} normalized evidence records and {int(data.raw_observations.length)} raw observations. These array lengths are not authoritative positive-evidence or deduplicated-locus counters. Missing scientific counters are not inferred.
      </p>
      {(data.manifest.raw_observation_count != null && data.manifest.raw_observation_count !== data.raw_observations.length || data.manifest.normalized_evidence_count != null && data.manifest.normalized_evidence_count !== data.normalized_evidence.length || data.manifest.reconciled_finding_count != null && data.manifest.reconciled_finding_count !== data.reconciled_findings.length) && <AbsentValue kind="not-reported" reason="Backend manifest counters differ from the returned array lengths. Both remain unchanged; the frontend does not reconcile this discrepancy." />}
      {!data.reconciled_findings.length && <AbsentValue kind="not-reported" reason="No reconciled resistance determinant was returned by the completed resources. A completed no-hit result is not proof of biological absence or laboratory susceptibility." />}
      <ResultFooter
        method="Manifest counters and returned record counts are labeled separately. Missing authoritative counters remain unavailable. No browser-side resistance calling or cross-resource reconciliation is performed."
        interpretation="Raw matches can include many reference records for one determinant. Read unique determinants, loci and reconciled findings together with resource execution states."
        limitations="These are computational genotypic predictions, not laboratory susceptibility results. Unavailable or failed resources provide no evidence in either direction."
      />
    </div>
  </Panel>;
}

function ContributionCell({ resource }: { resource: AmrResourceComparison }) {
  if (!resource.contributions.length) {
    return <span className="text-xs text-muted-foreground">{resource.rawMatches ? "Evidence returned; no reconciled finding link reported." : "Not applicable"}</span>;
  }
  return <div className="space-y-1.5">{resource.contributions.map((contribution) => <div key={contribution.findingId} className="text-xs leading-5">
    <span className="font-mono font-semibold">{contribution.determinant}</span>
    <span className="block text-muted-foreground">{contribution.relationship ? amrWords(contribution.relationship) : "linked evidence"}</span>
  </div>)}</div>;
}

export function AmrDatabaseComparison({ data }: { data: AMRAnalysisResponse }) {
  const resources = amrDatabaseComparison(data);
  return <Panel title="Database comparison" meta="Resource execution, original source annotations and explicit finding links">
    <div className="space-y-5">
      {!(data.database_comparison ?? data.manifest.database_comparison) && <AbsentValue kind="not-reported" reason="The connected backend did not return database_comparison. The source execution and annotation records below are not an authoritative database-comparison summary; missing counts are not reconstructed." />}
      <div className="flex items-start gap-3 rounded-xl border border-border bg-muted/30 p-4">
        <Database className="mt-0.5 size-5 shrink-0 text-primary" aria-hidden="true" />
        <p className="text-xs leading-5 text-muted-foreground">Compare execution and evidence, not database rankings. More raw matches do not mean greater accuracy, and repeated references from one resource are not independent confirmation.</p>
      </div>
      {resources.length ? <Scroller label="AMR database comparison">
        <table className="w-full min-w-[1760px] border-collapse">
          <thead><tr><Th>Database</Th><Th>Execution status</Th><Th>Software version</Th><Th>Database version</Th><Th>Raw observations</Th><Th>Positive hits</Th><Th>Deduplicated loci</Th><Th>Unique determinants</Th><Th>Reported gene annotations</Th><Th>Identity</Th><Th>Query coverage</Th><Th>Reference coverage</Th><Th>Contribution to reconciled findings</Th></tr></thead>
          <tbody>{resources.map((resource) => <tr key={resource.id} className="align-top transition-colors hover:bg-muted/30">
            <Td><span className="block min-w-36 text-xs font-semibold">{resource.label}</span><span className="font-mono text-[0.68rem] text-muted-foreground">{resource.id}</span></Td>
            <Td><div className="min-w-56 space-y-2"><StatusBadge kind={finalStatusKind(resource.execution)} label={executionText(resource.execution)} /><p className="text-xs leading-5 text-muted-foreground">{resource.outcome}</p></div></Td>
            <Td><span className="block min-w-28 break-words font-mono text-xs">{resource.engineVersion ?? "Not reported"}</span></Td>
            <Td><span className="block min-w-28 break-words font-mono text-xs">{resource.databaseVersion ?? "Not reported"}</span></Td>
            <Td>{int(resource.rawMatches)}</Td>
            <Td>{int(resource.positiveHits)}</Td>
            <Td>{resource.uniqueLoci == null ? "Not available" : int(resource.uniqueLoci)}</Td>
            <Td>{resource.uniqueDeterminants == null ? "Not available" : int(resource.uniqueDeterminants)}</Td>
            <Td><span className="block min-w-36 text-xs">{resource.mainDeterminants.length ? resource.mainDeterminants.join(", ") : resource.rawMatches ? "No reconciled gene reported" : "Not applicable"}</span></Td>
            <Td>{resourceMetric(resource, "identity")}</Td>
            <Td>{resourceMetric(resource, "queryCoverage")}</Td>
            <Td>{resourceMetric(resource, "referenceCoverage")}</Td>
            <Td><div className="min-w-48"><ContributionCell resource={resource} /></div></Td>
          </tr>)}</tbody>
        </table>
      </Scroller> : <AbsentValue kind="not-reported" reason="The backend returned no selected, completed, failed or unavailable resource records for comparison." />}
      <div className="space-y-3">
        <h3 className="flex items-center gap-2 text-xs font-semibold uppercase tracking-[0.12em]"><GitCompareArrows className="size-4 text-primary" aria-hidden="true" /> Finding support interpretation</h3>
        {data.reconciled_findings.length ? data.reconciled_findings.map((finding) => {
          const support = findingSupport(data, finding);
          return <div key={finding.finding_id} className="rounded-xl border border-border bg-background p-3 text-xs leading-5">
            <span className="font-mono font-semibold">{finding.primary_determinant}</span>
            <p className="mt-1 text-muted-foreground">{supportInterpretation(support)}</p>
          </div>;
        }) : <p className="text-xs leading-5 text-muted-foreground">No reconciled finding is available for cross-resource interpretation.</p>}
      </div>
      <ResultFooter
        method="Source annotations follow explicitly linked evidence. Comparison counts and status come from the backend database_comparison records. Identity and coverage show only returned metrics, never inferred coverage."
        interpretation="Single-resource support means one selected resource contributed, regardless of its number of reference matches. Multi-resource support uses the backend's contributing-resource interpretation."
        limitations="No-hit, failed, unavailable, not selected and not applicable are different states. None should be read as a database accuracy ranking or phenotypic susceptibility result."
      />
    </div>
  </Panel>;
}

const percent = (value: number | null | undefined) => value == null ? "Not calculated" : `${num(value, 2)}%`;

function EvidenceRows({ evidence }: { evidence: NormalizedSourceEvidence[] }) {
  return <AdvancedTable
    label="Linked evidence and source references"
    heads={["Resource", "Evidence ID", "Raw observation ID", "Gene / family / allele", "Reference ID", "Identity", "Query coverage", "Reference coverage", "Legacy coverage", "Alignment length", "E-value", "Score", "Mismatches", "Gaps", "Coordinates", "Engine / database", "Record status"]}
    rows={evidence.map((item) => [
      amrResourceLabel(evidenceResourceId(item)),
      <span className="font-mono break-all">{item.evidence_id}</span>,
      item.raw_observation_id,
      [item.detection.gene, item.detection.family, item.detection.allele].map(amrText).filter((value) => value !== "—").join(" / ") || "Not reported",
      amrText(item.detection.reference_id) === "—" ? "Not reported" : item.detection.reference_id,
      percent(item.detection.identity), percent(item.detection.query_coverage), percent(item.detection.reference_coverage), percent(item.detection.coverage),
      item.detection.alignment_length ?? "Not reported", item.detection.e_value ?? "Not reported", item.detection.score ?? "Not reported", item.detection.mismatches ?? "Not reported", item.detection.gaps ?? "Not reported",
      amrText(item.detection.coordinates) === "—" ? "Not reported" : item.detection.coordinates,
      `${item.provenance.engine_version ?? "Engine not reported"} / ${item.provenance.database_version ?? "Database not reported"}`,
      amrWords(item.status),
    ])}
    empty="No linked normalized source records were returned."
  />;
}

export function AmrFindingCards({ data, research }: { data: AMRAnalysisResponse; research: boolean }) {
  if (!data.reconciled_findings.length) return <AbsentValue kind="not-reported" reason="No determinant was reported. This reflects completed resources and their backend reconciliation, not biological absence." />;
  return <div className="space-y-4">{data.reconciled_findings.map((finding) => {
    const support = findingSupport(data, finding);
    const resistance = finding.reconciled_resistance;
    const locus = finding.locus_summary;
    const family = locus?.gene_family ?? uniqueDetectionText(support.evidence, "family");
    const allele = locus ? locus.resolved_allele ?? "Not reported" : uniqueDetectionText(support.evidence, "allele");
    const statuses = [...new Set(support.evidence.map((item) => amrWords(item.status)))];
    const supportNames = support.backendResourceIds.length ? support.backendResourceIds : support.resourceIds;
    return <article key={finding.finding_id} className="overflow-hidden rounded-xl border border-border bg-card/60">
      <div className="flex flex-wrap items-start justify-between gap-3 bg-muted/20 px-4 py-4">
        <div className="min-w-0">
          <div className="flex items-center gap-2"><Dna className="size-4 shrink-0 text-primary" aria-hidden="true" /><h3 className="break-words font-mono text-sm font-semibold">{finding.primary_determinant}</h3></div>
          <p className="mt-1.5 text-xs leading-5 text-muted-foreground">{family === "Not reported" ? "Gene family not reported" : `Family: ${family}`}</p>
        </div>
        <div className="flex max-w-full flex-wrap justify-end gap-2">
          <StatusBadge kind={CONCORDANCE_KIND[finding.concordance] ?? "neutral"} label={amrWords(finding.concordance)} title="Backend-assigned concordance, not a probability or confidence score" />
          <StatusBadge kind="neutral" label={supportNames.length === 1 ? "single-resource support" : `${finding.supporting_resource_count ?? supportNames.length} resource support`} title="Multi-resource support represents computational database agreement, not a laboratory susceptibility result or probability of phenotypic resistance." />
        </div>
      </div>
      <div className="space-y-4 border-t border-border p-4">
        <KeyValues rows={[
          ["Gene", finding.primary_determinant],
          ["Family", family],
          ...(allele === "Not reported" ? [] : [["Allele", allele] as [string, ReactNode]]),
          ["Antimicrobial class", amrList(resistance.antimicrobial_class)],
          ["Resistance mechanism", amrText(resistance.mechanism)],
          ["Genomic coordinates", finding.genomic_locus ? locusText(finding.genomic_locus) : uniqueDetectionText(support.evidence, "coordinates")],
          ["Supporting resources", supportNames.length ? supportNames.map(amrResourceLabel).join(", ") : "Not reported"],
          ["Raw supporting observations", int(locus?.raw_reference_match_count)],
          ["Evidence classification", amrWords(finding.evidence_support)],
          ["Best identity", locus ? percent(locus.best_identity) : <Metric metric={detectionMetric(support.evidence, "identity")} />],
          ["Query / reference coverage", locus ? `${percent(locus.best_query_coverage)} / ${percent(locus.best_reference_coverage)}` : <span>{detectionMetric(support.evidence, "query_coverage").text} / {detectionMetric(support.evidence, "reference_coverage").text}</span>],
          ["Evidence status", statuses.length ? statuses.join(", ") : "Not reported"],
          ["Cross-resource support", supportInterpretation(support)],
          ["Exact gene-name agreement", locus?.exact_gene_agreement == null ? "Not reported by the backend" : locus.exact_gene_agreement ? "Yes — backend reported" : "No — source-specific annotations retained"],
          ["Relevant mutations", finding.reconciled_mutations?.length ? finding.reconciled_mutations.map(amrMutationLabel).join(", ") : "None linked in the returned finding"],
        ]} />
        <Disclosure summary="Evidence and source references" meta={`${support.evidence.length.toLocaleString()} linked record${support.evidence.length === 1 ? "" : "s"}; all records remain accessible through pagination`}>
          <div className="space-y-4">
            {locus && <Disclosure summary="Backend locus summary and database annotations" defaultOpen meta="Original source names, counts, accessions and alignment metrics"><pre className="max-h-96 overflow-auto whitespace-pre-wrap break-all font-mono text-xs leading-5">{JSON.stringify(locus, null, 2)}</pre></Disclosure>}
            <EvidenceRows evidence={support.evidence} />
            <Disclosure summary="Complete linked evidence objects" meta="Original returned annotations, alignment details and provenance"><pre className="max-h-96 overflow-auto whitespace-pre-wrap break-all rounded-lg bg-background p-3 font-mono text-xs leading-5">{JSON.stringify(support.evidence, null, 2)}</pre></Disclosure>
            {research && <KeyValues rows={[
              ["Finding ID", <span className="font-mono text-xs break-all">{finding.finding_id}</span>],
              ["Backend relationships", finding.relationships ? JSON.stringify(finding.relationships) : "Not reported"],
              ["Linked evidence IDs", finding.normalized_evidence_ids?.length ? <span className="font-mono text-xs break-all">{finding.normalized_evidence_ids.join(", ")}</span> : "Not reported"],
            ]} />}
          </div>
        </Disclosure>
      </div>
    </article>;
  })}</div>;
}

function evaluationFor(data: AMRAnalysisResponse, resource: AmrResourceComparison, finding: ReconciledFinding, evidence: NormalizedSourceEvidence[]): string {
  const relationship = findingRelationship(finding, resource.id);
  if (relationship === "CONFLICTING_FINDING" || finding.concordance === "CONFLICTING_EVIDENCE" && evidence.length) return "Conflicting result returned";
  if (evidence.length) return [...new Set(evidence.map((item) => amrWords(item.status)))].join(", ");
  if (findingSupport(data, finding).backendResourceIds.includes(resource.id)) return "Backend-listed contributor; linked evidence not returned";
  return resource.outcome;
}

export function AmrCrossResourceEvidence({ data }: { data: AMRAnalysisResponse }) {
  const resources = amrDatabaseComparison(data);
  return <Panel title="Cross-resource evidence" meta="How each selected resource evaluated the same backend-reconciled finding">
    {data.reconciled_findings.length ? <div className="space-y-4">{data.reconciled_findings.map((finding) => {
      const support = findingSupport(data, finding);
      return <Disclosure key={finding.finding_id} summary={finding.primary_determinant} meta={supportInterpretation(support)} defaultOpen={data.reconciled_findings.length === 1}>
        <div className="space-y-4">
          <AdvancedTable
            label={`Resource evaluation for ${finding.primary_determinant}`}
            heads={["Database", "Evaluation", "Alternative annotations", "Relationship", "Identity", "Query coverage", "Reference coverage", "Source reference IDs", "Database-specific limitation"]}
            rows={resources.map((resource) => {
              const evidence = support.evidence.filter((item) => evidenceResourceId(item) === resource.id);
              const annotation = finding.locus_summary?.database_annotations?.[resource.id];
              const annotations = annotation ? [annotation['gene_symbol'], annotation['determinant'], annotation['gene_family']].filter((value): value is string => typeof value === "string").join(" / ") : (["gene", "allele", "family"] as (keyof AMRDetection)[]).map((field) => uniqueDetectionText(evidence, field)).filter((value) => value !== "Not reported").join(" / ");
              const many = evidence.length > 1;
              return [
                resource.label,
                evaluationFor(data, resource, finding, evidence),
                annotations || "Not reported",
                amrWords(findingRelationship(finding, resource.id)) === "—" ? "Not applicable" : amrWords(findingRelationship(finding, resource.id)),
                <Metric metric={detectionMetric(evidence, "identity")} />,
                <Metric metric={detectionMetric(evidence, "query_coverage")} />,
                <Metric metric={detectionMetric(evidence, "reference_coverage")} />,
                uniqueDetectionText(evidence, "reference_id"),
                many ? `${evidence.length.toLocaleString()} reference records from one resource; not independent database confirmation.` : resource.outcome,
              ];
            })}
            empty="No selected resources were returned for comparison."
          />
          <p className="text-xs leading-5 text-muted-foreground">Only backend relationship labels and concordance states are displayed. The interface does not calculate agreement, confidence or resistance predictions.</p>
        </div>
      </Disclosure>;
    })}</div> : <AbsentValue kind="not-reported" reason="No reconciled finding is available for a same-locus resource comparison. Completed no-hit and failed resource states remain available under Database comparison." />}
    <div className="mt-5"><Disclosure summary="Search all normalized source evidence" meta="Source-attributable records, including evidence not linked to a reconciled finding"><EvidenceTable evidence={data.normalized_evidence} /></Disclosure></div>
  </Panel>;
}

export function AmrDiscrepancyMatrix({ data }: { data: AMRAnalysisResponse }) {
  const resources = amrDatabaseComparison(data);
  return <Panel title="Discrepancy matrix" meta="Backend finding links and resource outcomes, including resources with no hits">
    {data.reconciled_findings.length && resources.length ? <Scroller label="AMR discrepancy matrix"><table className="w-full min-w-[760px] border-collapse">
      <thead><tr><Th>Determinant</Th>{resources.map((resource) => <Th key={resource.id}>{resource.label}</Th>)}<Th>Backend concordance</Th></tr></thead>
      <tbody>{data.reconciled_findings.map((finding) => {
        const support = findingSupport(data, finding);
        return <tr key={finding.finding_id}><Td><span className="font-mono text-xs font-semibold">{finding.primary_determinant}</span></Td>{resources.map((resource) => {
          const linked = support.evidence.some((item) => evidenceResourceId(item) === resource.id);
          const listed = support.backendResourceIds.includes(resource.id);
          return <Td key={resource.id}>{linked ? <StatusBadge kind="success" label={amrWords(findingRelationship(finding, resource.id)) === "—" ? "linked evidence" : amrWords(findingRelationship(finding, resource.id))} /> : listed ? <StatusBadge kind="neutral" label="backend-listed contributor" /> : <span className="text-xs text-muted-foreground">{resource.rawMatches === 0 ? "No qualifying hit" : resource.rawMatches ? "Evidence not linked" : executionText(resource.execution)}</span>}</Td>;
        })}<Td><StatusBadge kind={CONCORDANCE_KIND[finding.concordance] ?? "neutral"} label={amrWords(finding.concordance)} /></Td></tr>;
      })}</tbody>
    </table></Scroller> : <AbsentValue kind="not-reported" reason="A discrepancy matrix needs at least one reconciled finding and one selected resource. No matrix is inferred from empty evidence." />}
    <ResultFooter method="Cells follow explicit backend evidence identifiers and contributing-resource fields." interpretation="No qualifying hit is distinct from failed, unavailable and not executed." limitations="A missing contribution is not biological absence and never receives a frontend concordance score." />
  </Panel>;
}

export function AmrGenomicContext({ data }: { data: AMRAnalysisResponse }) {
  const findings = data.reconciled_findings.filter((finding) => finding.genomic_locus);
  return <Panel title="Genomic context" meta="Locus information attached by the backend to reconciled findings">
    {findings.length ? <><AdvancedTable label="Returned genomic loci" heads={["Finding", "Contig", "Start", "End", "Strand", "Feature ID", "Nearby determinants", "Integrity notice"]} rows={findings.map((finding) => {
      const locus = finding.genomic_locus;
      if (!locus) return [];
      return [finding.primary_determinant, amrText(locus.contig), int(locus.start), int(locus.end), amrText(locus.strand), amrText(locus.feature_id), amrList(locus.nearby_amr_determinants), amrText(locus.integrity_notice)];
    })} empty="No genomic loci were returned." /><div className="mt-4 space-y-3">{findings.map((finding) => <Disclosure key={finding.finding_id} summary={`${finding.primary_determinant} context detail`} meta="Complete returned locus object"><pre className="max-h-72 overflow-auto whitespace-pre-wrap break-all rounded-lg bg-background p-3 font-mono text-[0.68rem] leading-5">{JSON.stringify(finding.genomic_locus, null, 2)}</pre></Disclosure>)}</div></> : <AbsentValue kind="not-reported" reason="No genomic locus information was returned for these findings. This is missing context, not a zero coordinate or evidence that no locus exists." />}
  </Panel>;
}

export function AmrStructuralMapping({ data }: { data: AMRAnalysisResponse }) {
  const findings = data.reconciled_findings.filter((finding) => finding.structural);
  return <Panel title="Structural mapping" meta="Structural associations attached by the backend; no mapping is inferred in the browser">
    {findings.length ? <><AdvancedTable label="Returned structural associations" heads={["Finding", "Structure ID", "Source", "State", "Chain", "Mapping", "Coverage", "Identity", "Resolution", "Method", "Template"]} rows={findings.map((finding) => {
      const structure = finding.structural;
      if (!structure) return [];
      return [finding.primary_determinant, amrText(structure.structure_id), amrText(structure.source), amrWords(structure.state), amrText(structure.chain), amrText(structure.mapping), structure.coverage == null ? "Not calculated" : `${num(structure.coverage)}%`, structure.identity == null ? "Not calculated" : `${num(structure.identity)}%`, structure.resolution == null ? "Not reported" : `${num(structure.resolution)} Å`, amrText(structure.experimental_method), amrText(structure.template)];
    })} empty="No structural associations were returned." /><div className="mt-4 space-y-3">{findings.map((finding) => <Disclosure key={finding.finding_id} summary={`${finding.primary_determinant} structural detail`} meta="Quality and mutation-mapping fields as returned"><pre className="max-h-72 overflow-auto whitespace-pre-wrap break-all rounded-lg bg-background p-3 font-mono text-[0.68rem] leading-5">{JSON.stringify(finding.structural, null, 2)}</pre></Disclosure>)}</div></> : <div className="space-y-3"><div className="flex items-start gap-3 rounded-xl border border-border bg-muted/20 p-4"><ScanSearch className="mt-0.5 size-4 shrink-0 text-primary" aria-hidden="true" /><p className="text-xs leading-5 text-muted-foreground">Structural mapping is only shown when the AMR backend returns an association.</p></div><AbsentValue kind="not-reported" reason="No structural association was returned. It may be unavailable or unsupported for these findings; no structure, coverage or quality value is inferred." /></div>}
  </Panel>;
}
