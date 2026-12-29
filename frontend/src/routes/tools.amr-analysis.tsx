import { createFileRoute } from "@tanstack/react-router";
import { useMutation, useQuery } from "@tanstack/react-query";
import { useMemo, useState } from "react";

import { AdvancedInterpretationPanel, AnalysisFailureNotice, MutationsPanel, PhenotypePanel, PredictionNotice, RawObservationTable, ResistomePanel } from "@/components/workspace/amr-result-sections";
import { AmrCrossResourceEvidence, AmrDatabaseComparison, AmrDiscrepancyMatrix, AmrFindingCards, AmrGenomicContext, AmrOverviewDashboard, AmrStructuralMapping } from "@/components/workspace/amr-dashboard";
import { Tool4DownloadMenu } from "@/components/workspace/tool4-downloads";
import { AmrCompleteDownload } from "@/components/workspace/amr-complete-download";
import { WorkspaceFrame } from "@/components/workspace/workspace-frame";
import {
  EmptyState, ExampleButton, Field, FileDrop, KeyValues, Notice, Panel, RunButton,
  Scroller, Td, TextArea, TextInput, Th, WorkLayout, int,
} from "@/components/workspace/parts";
import {
  AbsentValue, Disclosure, Provenance, ResearchModeToggle, ResultFooter, ResultSkeleton, StatusBadge, statusFromBackend,
} from "@/components/workspace/status";
import {
  ApiError, api, type ResourceCapability,
} from "@/lib/api";
import { amrList, amrText, amrWords } from "@/lib/amr-presentation";
import { amrDatabaseComparison, executionText } from "@/lib/amr-dashboard";
import { amrDetectionResources, amrFingerprint, currentAmrResult, validateAmrSequence, type AmrSubmission } from "@/lib/amr-request";

const EXAMPLE = ">contig_1\nATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTGTTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACGAGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAAGAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTGTTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGAGTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGTGCTGCCATAA";

const BASIC_SECTIONS = ["Overview", "Phenotype", "Resistome", "Resource status", "Database comparison", "Findings", "Cross-resource evidence", "Mutations"] as const;
const RESEARCH_SECTIONS = ["Advanced interpretation", "Discrepancy matrix", "Genomic context", "Structural mapping", "Raw evidence", "Provenance"] as const;
type Section = (typeof BASIC_SECTIONS)[number] | (typeof RESEARCH_SECTIONS)[number];

const list = amrList;
const words = amrWords;

function ResourceRow({ resource }: { resource: ResourceCapability }) {
  return (
    <tr className="align-top transition-colors hover:bg-muted/40">
      <Td>
        <span className="block text-xs font-semibold">{resource.display_name}</span>
        <span className="mt-1 block font-mono text-[0.68rem] text-muted-foreground">{resource.resource_id}</span>
      </Td>
      <Td><span className="text-xs text-muted-foreground">{words(resource.role)}</span></Td>
      <Td><div className="min-w-28"><StatusBadge kind={statusFromBackend(resource.state)} label={words(resource.state)} /></div></Td>
      <Td><span className="text-xs text-muted-foreground">{list(resource.supported_input_types)}</span></Td>
      <Td><span className="font-mono text-[0.68rem] text-muted-foreground">{amrText(resource.version_engine)}</span></Td>
      <Td><span className="font-mono text-[0.68rem] text-muted-foreground">{amrText(resource.version_database)}</span></Td>
    </tr>
  );
}

function ResourceTable({ capabilities }: { capabilities: ResourceCapability[] }) {
  return (
    <Scroller label="Resource status">
      <table className="w-full min-w-[760px] border-collapse">
        <thead><tr><Th>Resource</Th><Th>Role</Th><Th>State</Th><Th>Input types</Th><Th>Engine</Th><Th>Database</Th></tr></thead>
        <tbody>{capabilities.map((c) => <ResourceRow key={c.resource_id} resource={c} />)}</tbody>
      </table>
    </Scroller>
  );
}

function AmrWorkspace() {
  const [storedId, setStoredId] = useState("");
  const stored = useMutation({ mutationFn: api.getAmrAnalysis, onSuccess: () => { run.reset(); setSection("Overview"); } });
  const [sequence, setSequence] = useState("");
  const [contig, setContig] = useState("contig_1");
  const [selected, setSelected] = useState<string[]>([]);
  const [section, setSection] = useState<Section>("Overview");
  const [research, setResearch] = useState(false);
  const [validationError, setValidationError] = useState("");

  const status = useQuery({ queryKey: ["amr-status"], queryFn: api.amrStatus, retry: false });
  const run = useMutation({
    mutationFn: (submission: AmrSubmission) => api.runAmr({
      sequence: submission.sequence,
      input_type: "nucleotide_fasta",
      contig: submission.contig.trim() || "contig_1",
      requested_resources: submission.requestedResources.length ? submission.requestedResources : null,
    }),
    onSuccess: () => { stored.reset(); setSection("Overview"); },
  });

  const currentSubmission: AmrSubmission = { sequence, contig, requestedResources: selected };
  const isCurrent = currentAmrResult(run.data, run.variables, currentSubmission, run.isPending, run.isError);
  const data = stored.data ?? (isCurrent ? run.data : undefined);
  const manifest = data?.manifest;
  const capabilities = amrDetectionResources(status.data?.capabilities ?? []);
  const analysisResources = data ? amrDatabaseComparison(data) : [];
  const unavailable = manifest?.unavailable_resources ?? [];
  const failed = manifest?.failed_resources ?? [];
  const exportResult = useMemo(() => data && run.variables && manifest?.final_status !== "FAILED" ? {
    payload: data, sequence: run.variables.sequence, contig: run.variables.contig.trim() || "contig_1", mode: research ? "advanced" as const : "baseline" as const,
  } : undefined, [data, run.variables, manifest?.final_status, research]);
  const hasSupersededResult = Boolean(run.data && !data && !run.isPending && !run.isError);

  const sections: Section[] = research ? [...BASIC_SECTIONS, ...RESEARCH_SECTIONS] : [...BASIC_SECTIONS];
  const activeSection = sections.includes(section) ? section : "Overview";

  const toggle = (id: string) => {
    stored.reset();
    setSelected((prev) => (prev.includes(id) ? prev.filter((x) => x !== id) : [...prev, id]));
  };

  return (
    <WorkspaceFrame
      active="/tools/amr-analysis"
      index="04"
      title="AMR Analysis"
      description="Investigate antimicrobial-resistance determinants across multiple evidence resources, with source-specific records, reconciliation and full provenance."
      toolbar={<ResearchModeToggle on={research} onChange={setResearch} />}
    >
      <WorkLayout
        input={
          <div className="space-y-4">
          <Panel title="Open existing analysis">
            <form className="space-y-3" onSubmit={(event) => { event.preventDefault(); if (storedId.trim()) stored.mutate(storedId.trim()); }}>
              <Field label="Analysis ID"><TextInput aria-label="Stored analysis ID" value={storedId} onChange={(event) => setStoredId(event.target.value)} required /></Field>
              <RunButton pending={stored.isPending} disabled={!storedId.trim() || run.isPending}>Open analysis</RunButton>
              {stored.isError && <Notice tone="error" title={stored.error.message} />}
            </form>
          </Panel>
          <Panel title="AMR input">
            <form
              className="space-y-4"
              onSubmit={(event) => {
                event.preventDefault();
                const error = validateAmrSequence(sequence);
                setValidationError(error ?? "");
                if (error) return;
                const unavailableSelection = selected.filter((id) => capabilities.some((resource) => resource.resource_id === id && resource.state !== "AVAILABLE"));
                if (unavailableSelection.length) {
                  setValidationError(`Unavailable resources cannot be selected: ${unavailableSelection.join(", ")}. Clear the selection or choose available resources.`);
                  return;
                }
                stored.reset();
                run.mutate(currentSubmission);
              }}
            >
              <Field label="Nucleotide sequence" hint="Raw nucleotide sequence or FASTA. A, C, G, T and IUPAC ambiguity codes are accepted.">
                <TextArea value={sequence} onChange={(e) => { stored.reset(); setSequence(e.target.value); setValidationError(""); }} placeholder=">contig_1&#10;ATGAGT..." aria-label="Nucleotide sequence" aria-invalid={Boolean(validationError)} aria-describedby={validationError ? "amr-validation" : undefined} required />
              </Field>
              {validationError && <p id="amr-validation" role="alert" className="rounded-xl border border-destructive/40 bg-destructive/8 px-3 py-2 text-xs leading-5 text-foreground">{validationError}</p>}
              <FileDrop onText={(text) => { stored.reset(); setSequence(text); setValidationError(""); }} />
              <Field label="Contig identifier"><TextInput value={contig} onChange={(e) => { stored.reset(); setContig(e.target.value); }} /></Field>
              <Field label="Resources" hint="Leave all unchecked to let the platform select every applicable resource.">
                <div className="space-y-2">
                  {status.isLoading && <p className="text-xs text-muted-foreground">Checking resource availability…</p>}
                  {status.isError && <div className="space-y-2"><p className="text-xs text-muted-foreground">Resource availability could not be checked. The backend will choose applicable resources.</p><ExampleButton onClick={() => { void status.refetch(); }}>Retry resource status</ExampleButton></div>}
                  {capabilities.map((c) => {
                    const disabled = c.state !== "AVAILABLE";
                    return <label key={c.resource_id} className={`flex items-start gap-2.5 text-xs ${disabled ? "cursor-not-allowed opacity-70" : ""}`}>
                      <input
                        type="checkbox"
                        className="mt-0.5 size-3.5 shrink-0 accent-[var(--molecule-blue)]"
                        checked={selected.includes(c.resource_id)}
                        disabled={disabled}
                        title={disabled ? "This resource is currently unavailable" : undefined}
                        onChange={() => toggle(c.resource_id)}
                      />
                      <span className="min-w-0 break-words">
                        <span className="font-semibold">{c.display_name}</span>
                        <span className="ml-2 text-muted-foreground">{words(c.state)}</span>
                        {c.description && <span className="mt-1 block leading-5 text-muted-foreground">{c.description}</span>}
                      </span>
                    </label>;
                  })}
                </div>
              </Field>
              <div className="flex flex-wrap gap-2">
                <ExampleButton onClick={() => { stored.reset(); setSequence(EXAMPLE); setContig("contig_1"); setValidationError(""); }}>Load example</ExampleButton>
                <ExampleButton onClick={() => { stored.reset(); setSequence(""); setContig("contig_1"); setSelected([]); setValidationError(""); setSection("Overview"); run.reset(); }}>Clear</ExampleButton>
              </div>
              <RunButton pending={run.isPending} disabled={!sequence.trim()}>Run AMR analysis</RunButton>
            </form>
          </Panel>
          </div>
        }
        results={
          <>
            {run.isError && <Notice tone="error" title={(run.error as ApiError).message} />}
            {run.isPending && <ResultSkeleton label="Querying resistance resources; this can take longer than other analyses…" />}
            {hasSupersededResult && <Notice tone="info" title="The input or resource selection changed after this analysis. Run AMR analysis again to display and export a matching current result." />}
            <PredictionNotice />

            {!run.isPending && !data && !run.isError && (
              <>
                <EmptyState>No AMR analysis has been run yet. Submit a nucleotide sequence to query the configured resistance resources and review reconciled findings with their source evidence.</EmptyState>
                {status.data && (
                  <Panel title="Resource status" meta={status.data.timestamp ? `Checked ${status.data.timestamp}` : undefined}>
                    <ResourceTable capabilities={capabilities} />
                    <p className="mt-4 text-xs leading-5 text-muted-foreground">
                      An unavailable resource is not a negative result. Findings only reflect the resources that completed.
                    </p>
                  </Panel>
                )}
              </>
            )}

            {data && !run.isPending && (
              <>
                {manifest?.final_status === "FAILED" && <AnalysisFailureNotice data={data} />}
                <div className="flex flex-wrap items-center justify-between gap-3 border-b border-border pb-3">
                  <div>
                    <p className="text-xs font-semibold uppercase tracking-[0.12em] text-foreground">AMR analysis report</p>
                    <p className="mt-1 break-all font-mono text-[0.68rem] text-muted-foreground">{data.analysis_id}</p>
                  </div>
                  <Tool4DownloadMenu result={exportResult} fingerprint={`${exportResult ? amrFingerprint({ sequence: exportResult.sequence, contig: exportResult.contig, requestedResources: manifest?.selected_resources ?? [] }) : "none"}:${research}`} />
                </div>
                <AmrCompleteDownload key={data.analysis_id} analysisId={data.analysis_id} status={manifest?.final_status} />
                <nav aria-label="AMR result sections" className="-mx-4 overflow-x-auto px-4 pb-1 sm:mx-0 sm:px-0">
                  <div className="flex w-max gap-2 sm:w-auto sm:flex-wrap">
                    {sections.map((s) => (
                      <button
                        key={s}
                        type="button"
                        aria-current={activeSection === s ? "true" : undefined}
                        onClick={() => setSection(s)}
                        className={`shrink-0 rounded-full border px-3.5 py-1.5 text-[0.7rem] font-semibold uppercase tracking-[0.1em] transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
                          activeSection === s ? "border-foreground bg-foreground text-background" : "border-border text-muted-foreground hover:border-accent hover:text-foreground"
                        }`}
                      >
                        {s}
                      </button>
                    ))}
                  </div>
                </nav>

                {(unavailable.length > 0 || failed.length > 0) && (
                  <Notice
                    tone="warning"
                    title="Some resources did not contribute to this analysis — this is not evidence of absence"
                    items={[
                      ...(unavailable.length ? [`Unavailable: ${list(unavailable)}`] : []),
                      ...(failed.length ? [`Failed: ${list(failed)}`] : []),
                    ]}
                  />
                )}

                {activeSection === "Overview" && (
                  <>
                    <AmrOverviewDashboard data={data} sequence={run.variables?.sequence ?? ""} />
                    {data.disclaimers.length > 0 && (
                      <Panel title="Scientific disclaimers">
                        <ul className="space-y-1.5 text-xs leading-5 text-muted-foreground">
                          {data.disclaimers.map((d) => <li key={d}>{d}</li>)}
                        </ul>
                      </Panel>
                    )}
                  </>
                )}

                {activeSection === "Phenotype" && <PhenotypePanel data={data} />}

                {activeSection === "Resistome" && <ResistomePanel findings={data.reconciled_findings} />}

                {activeSection === "Resource status" && (
                  <Panel title="Resources in this analysis">
                    <KeyValues rows={[
                      ["Selected", list(manifest?.selected_resources)],
                      ["Applicable", list(manifest?.applicable_resources)],
                      ["Completed", list(manifest?.completed_resources)],
                      ["Unavailable", list(manifest?.unavailable_resources)],
                      ["Failed", list(manifest?.failed_resources)],
                    ]} />
                    {analysisResources.length > 0 && (
                      <div className="mt-5 border-t border-border pt-4">
                        <Scroller label="Resource execution for this analysis"><table className="w-full min-w-[640px] border-collapse">
                          <thead><tr><Th>Resource</Th><Th>Analysis execution</Th><Th>Software version</Th><Th>Database version</Th></tr></thead>
                          <tbody>{analysisResources.map((resource) => <tr key={resource.id} className="align-top">
                            <Td>{resource.label}</Td>
                            <Td><StatusBadge kind={resource.execution.startsWith("COMPLETED") ? "success" : statusFromBackend(resource.execution)} label={executionText(resource.execution)} /><p className="mt-2 text-xs text-muted-foreground">{resource.outcome}</p></Td>
                            <Td>{resource.engineVersion ?? "Not reported"}</Td>
                            <Td>{resource.databaseVersion ?? "Not reported"}</Td>
                          </tr>)}</tbody>
                        </table></Scroller>
                      </div>
                    )}
                    <ResultFooter
                      method="Resource execution and versions come from this analysis manifest, not the current deployment availability check."
                      interpretation="Only completed resources contributed evidence. Unsupported means the resource cannot accept this input type."
                      limitations="Unavailable, failed, timed-out and unsupported resources provide no evidence in either direction."
                    />
                  </Panel>
                )}

                {activeSection === "Database comparison" && <AmrDatabaseComparison data={data} />}

                {activeSection === "Findings" && (
                  <Panel title="Reconciled findings" meta="Readable finding summaries with expandable, source-linked evidence">
                    <AmrFindingCards data={data} research={research} />
                  </Panel>
                )}

                {activeSection === "Cross-resource evidence" && <AmrCrossResourceEvidence data={data} />}

                {activeSection === "Mutations" && <MutationsPanel data={data} />}

                {activeSection === "Advanced interpretation" && <AdvancedInterpretationPanel data={data} />}

                {activeSection === "Discrepancy matrix" && <AmrDiscrepancyMatrix data={data} />}

                {activeSection === "Genomic context" && <AmrGenomicContext data={data} />}

                {activeSection === "Structural mapping" && <AmrStructuralMapping data={data} />}

                {activeSection === "Raw evidence" && (
                  <Panel title="Raw resource output" meta="Unmodified observations as returned by each resource">
                    {data.raw_observations.length === 0 ? (
                      <AbsentValue kind="not-reported" reason="No raw observations were returned." />
                    ) : <RawObservationTable observations={data.raw_observations} />}
                  </Panel>
                )}

                {activeSection === "Provenance" && (
                  <>
                    <Panel
                      title="Analysis provenance"
                      action={
                        <a
                          href={api.amrExportUrl(data.analysis_id)}
                          target="_blank"
                          rel="noreferrer"
                          className="rounded-full border border-border px-3 py-1.5 text-[0.65rem] font-semibold uppercase tracking-[0.1em] text-foreground transition-colors hover:border-accent focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
                        >
                          Export from platform
                        </a>
                      }
                    >
                      <Provenance
                        rows={[
                          { label: "Analysis ID", value: <span className="font-mono text-xs">{data.analysis_id}</span> },
                          { label: "Input", value: run.variables?.contig.trim() || "contig_1" },
                          { label: "Input hash", value: manifest?.input_hash ? <span className="font-mono text-xs break-all">{manifest.input_hash}</span> : "—" },
                          { label: "Started", value: manifest?.timestamp_start ?? "—" },
                          { label: "Finished", value: manifest?.timestamp_end ?? "—" },
                          { label: "Final status", value: words(manifest?.final_status) || "—" },
                          { label: "Selected resources", value: list(manifest?.selected_resources) },
                          { label: "Completed resources", value: list(manifest?.completed_resources) },
                        ]}
                      />
                      <div className="mt-3">
                        <Provenance
                          title="Resource and database versions"
                          meta="Engine and database versions per resource, as reported"
                          rows={Object.entries(manifest?.resource_versions ?? {}).map(([k, v]) => ({
                            label: k,
                            value: <pre className="max-w-full overflow-x-auto whitespace-pre-wrap break-all font-mono text-xs">{JSON.stringify(v)}</pre>,
                          }))}
                        />
                      </div>
                      <p className="mt-3 text-xs leading-5 text-muted-foreground">
                        Returned array lengths: {data.raw_observations.length} raw observations, {data.normalized_evidence.length} normalized evidence records and {data.reconciled_findings.length} reconciled findings. Manifest counters ({int(manifest?.raw_observation_count)}, {int(manifest?.normalized_evidence_count)}, {int(manifest?.reconciled_finding_count)}) are preserved separately because the backend can report values that differ from those arrays.
                      </p>
                      <Disclosure summary="Execution parameters and engine versions" meta="Backend-reported manifest fields">
                        <pre className="max-h-72 overflow-auto rounded-lg bg-background p-3 text-[0.68rem] leading-5">{JSON.stringify({ parameters: manifest?.parameters, engine_versions: manifest?.engine_versions, active_resources: manifest?.active_resources, input_id: manifest?.input_id }, null, 2)}</pre>
                      </Disclosure>
                      <ResultFooter
                        method="Provenance is recorded by the platform during the run and reported unchanged."
                        interpretation="Database versions determine which determinants could have been found at all; record them with any result you cite."
                        limitations="Matching provenance does not guarantee identical results later, because external resources change."
                      />
                    </Panel>
                    {!research && (
                      <p className="text-xs leading-5 text-muted-foreground">
                        Turn on research mode for raw resource output, per-finding provenance and the discrepancy matrix.
                      </p>
                    )}
                  </>
                )}
              </>
            )}
          </>
        }
      />
    </WorkspaceFrame>
  );
}

export const Route = createFileRoute("/tools/amr-analysis")({
  head: () => ({ meta: [
    { title: "AMR Analysis — The Reading Frame" },
    { name: "description", content: "Investigate antimicrobial-resistance determinants across multiple evidence resources with reconciled findings and full provenance." },
    { property: "og:title", content: "AMR Analysis — The Reading Frame" },
    { property: "og:description", content: "Investigate antimicrobial-resistance determinants using multiple evidence resources." },
    { property: "og:type", content: "website" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: AmrWorkspace,
});
