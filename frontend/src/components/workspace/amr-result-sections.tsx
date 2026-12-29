import { useMemo, useState } from "react";
import { BarChart3, FlaskConical } from "lucide-react";
import { AdvancedTable } from "./advanced-result-ui";
import { KeyValues, Notice, Panel, Stat, StatGrid, TextInput, int, num } from "./parts";
import { AbsentValue, Disclosure, StatusBadge, statusFromBackend } from "./status";
import type { AMRAnalysisResponse, AMRMutation, AMRRawObservation, NormalizedSourceEvidence, ReconciledFinding } from "@/lib/api";
import { amrList, amrMutationLabel, amrResourceName, amrText, amrWords, resistomeClassCounts } from "@/lib/amr-presentation";

export function PredictionNotice() {
  return <Notice
    tone="info"
    title="Computational resistance prediction — not laboratory susceptibility testing"
    items={["Detected genes or mutations do not prove expression, functional resistance or clinical treatment failure. Phenotypic antimicrobial susceptibility testing (AST) is required to verify resistance."]}
  />;
}

export function PhenotypePanel({ data }: { data: AMRAnalysisResponse }) {
  const interpretation = data.interpretation?.simple_mode;
  if (!interpretation) return <Panel title="Genotype-to-phenotype interpretation"><AbsentValue kind="not-reported" reason="The backend returned no simple-mode interpretation for this analysis." /></Panel>;
  return <Panel title="Genotype-to-phenotype interpretation" meta="The backend's interpretation of detected genotypic evidence">
    <div className="space-y-4">
      <div className="flex items-start gap-3 rounded-xl border border-border bg-muted/30 p-4">
        <FlaskConical className="mt-0.5 size-5 shrink-0 text-primary" aria-hidden="true" />
        <div>
          <p className="text-sm font-semibold leading-6">{amrText(interpretation.headline_summary)}</p>
          <p className="mt-2 text-sm leading-6 text-muted-foreground">{amrText(interpretation.narrative)}</p>
        </div>
      </div>
      <KeyValues rows={[
        ["Reported determinants", interpretation.total_determinants == null ? "—" : int(interpretation.total_determinants)],
        ["Associated antimicrobial classes", amrList(interpretation.drug_classes_associated)],
        ["MDR note", amrText(interpretation.mdr_potential_note)],
      ]} />
      {interpretation.key_findings?.length ? <AdvancedTable
        label="Interpreted determinants"
        heads={["Determinant", "Associated classes", "Mechanism", "Concordance"]}
        rows={interpretation.key_findings.map((finding) => [amrText(finding.determinant), amrList(finding.drug_classes), amrText(finding.mechanism), amrWords(finding.concordance)])}
        empty="No key findings were returned."
      /> : <AbsentValue kind="not-reported" reason="No key-finding interpretation was returned." />}
      <p className="text-xs leading-5 text-muted-foreground">These statements describe potential phenotypes associated with genotypic findings. They are not measured MIC values or laboratory resistant/susceptible classifications.</p>
    </div>
  </Panel>;
}

export function ResistomePanel({ findings }: { findings: ReconciledFinding[] }) {
  const classes = resistomeClassCounts(findings);
  const maximum = Math.max(0, ...classes.map((entry) => entry.count));
  const mechanisms = new Set(findings.map((finding) => finding.reconciled_resistance.mechanism).filter((mechanism) => amrText(mechanism) !== "—"));
  return <Panel title="Resistome profile" meta="Reconciled determinants and their backend-reported antimicrobial class associations">
    <StatGrid cols={3}>
      <Stat label="Determinants" value={int(findings.length)} note="unique reconciled findings" />
      <Stat label="Antimicrobial classes" value={int(classes.length)} note="associated with ≥1 determinant" />
      <Stat label="Mechanisms" value={int(mechanisms.size)} note="reported mechanism labels" />
    </StatGrid>
    {findings.length === 0 ? <div className="mt-5"><AbsentValue kind="not-reported" reason="No reconciled resistance determinants were returned, so no resistome profile can be drawn." /></div> : <>
      <div className="mt-6 space-y-3" aria-label="Antimicrobial class determinant counts">
        <h3 className="flex items-center gap-2 text-xs font-semibold uppercase tracking-[0.12em]"><BarChart3 className="size-4 text-primary" aria-hidden="true" /> Class profile</h3>
        {classes.length ? classes.map((entry) => <div key={entry.name} className="grid gap-1.5 sm:grid-cols-[minmax(0,180px)_minmax(0,1fr)_auto] sm:items-center sm:gap-3">
          <span className="break-words text-xs font-semibold">{entry.name}</span>
          <div className="h-2.5 overflow-hidden rounded-full bg-muted" aria-hidden="true"><div className="h-full rounded-full bg-primary" style={{ width: `${maximum ? (entry.count / maximum) * 100 : 0}%` }} /></div>
          <span className="text-xs tabular-nums text-muted-foreground">{entry.count} determinant{entry.count === 1 ? "" : "s"}</span>
        </div>) : <AbsentValue kind="not-reported" reason="Determinants were returned without antimicrobial class associations." />}
      </div>
      <div className="mt-6"><AdvancedTable
        label="Resistome determinants"
        heads={["Determinant", "Classes", "Compounds", "Mechanism", "Concordance"]}
        rows={findings.map((finding) => [finding.primary_determinant, amrList(finding.reconciled_resistance.antimicrobial_class), amrList(finding.reconciled_resistance.antimicrobial_compound), amrText(finding.reconciled_resistance.mechanism), amrWords(finding.concordance)])}
        empty="No determinants were returned."
      /></div>
    </>}
    <p className="mt-4 text-xs leading-5 text-muted-foreground">Bars count determinant–class associations in this response, not sequencing reads, gene abundance, prevalence or phenotypic resistance. A determinant associated with several classes appears once in each relevant class.</p>
  </Panel>;
}

function mutationRows(mutations: AMRMutation[]): (string | number)[][] {
  return mutations.map((mutation) => [
    amrText(mutation.target), amrMutationLabel(mutation), int(mutation.genomic_position),
    amrText(mutation.nucleotide_ref), amrText(mutation.nucleotide_alt), amrText(mutation.codon_ref), amrText(mutation.codon_alt),
    int(mutation.protein_position), amrText(mutation.amino_acid_ref), amrText(mutation.amino_acid_alt),
    amrText(mutation.mutation_type), amrText(mutation.amr_association), amrWords(mutation.screening_state), amrText(mutation.disclaimer),
  ]);
}
const mutationHeads = ["Target", "Notation", "Genomic position", "Nt ref", "Nt alt", "Codon ref", "Codon alt", "Protein position", "AA ref", "AA alt", "Type", "AMR association", "Screening state", "Disclaimer"];

export function MutationsPanel({ data }: { data: AMRAnalysisResponse }) {
  const reconciled = data.reconciled_findings.flatMap((finding) => finding.reconciled_mutations ?? []);
  const source = data.normalized_evidence.filter((evidence) => evidence.mutation);
  return <Panel title="Mutation findings" meta="Point mutations and target alterations returned by the participating resources">
    {!reconciled.length && !source.length ? <AbsentValue kind="not-reported" reason="No mutation records were returned. This does not establish that mutations are absent; mutation calling depends on resource support, configuration and completed analyses." /> : <div className="space-y-6">
      {reconciled.length ? <AdvancedTable label="Reconciled mutations" heads={mutationHeads} rows={mutationRows(reconciled)} empty="No reconciled mutations were returned." /> : null}
      {source.length ? <AdvancedTable label="Source mutation records" heads={["Resource", "Evidence ID", ...mutationHeads]} rows={source.map((evidence) => [amrResourceName(evidence.provenance), evidence.evidence_id, ...mutationRows([evidence.mutation!])[0]!])} empty="No source mutation records were returned." /> : null}
    </div>}
    <p className="mt-4 text-xs leading-5 text-muted-foreground">A reported substitution is a genotypic observation. Its returned AMR association does not guarantee phenotypic resistance or clinical significance.</p>
  </Panel>;
}

export function EvidenceTable({ evidence }: { evidence: NormalizedSourceEvidence[] }) {
  const [query, setQuery] = useState("");
  const filtered = useMemo(() => {
    const needle = query.trim().toLowerCase();
    if (!needle) return evidence;
    return evidence.filter((item) => [amrResourceName(item.provenance), item.detection.gene, item.detection.family, item.detection.allele, item.detection.reference_id, ...(item.resistance.antimicrobial_class ?? [])].filter(Boolean).join(" ").toLowerCase().includes(needle));
  }, [evidence, query]);
  return <div className="space-y-3">
    <label className="block max-w-md text-xs font-semibold">Search returned evidence<TextInput value={query} onChange={(event) => setQuery(event.target.value)} placeholder="Gene, allele, resource or class" className="mt-2" /></label>
    <AdvancedTable label="Source-specific evidence" heads={["Resource", "Gene", "Family", "Allele", "Reference", "Identity (%)", "Coverage (%)", "Coordinates", "Class", "Status"]} rows={filtered.map((item) => [
      amrResourceName(item.provenance), amrText(item.detection.gene), amrText(item.detection.family), amrText(item.detection.allele), amrText(item.detection.reference_id),
      item.detection.identity == null ? "—" : num(item.detection.identity, 1), item.detection.coverage == null ? "—" : num(item.detection.coverage, 1), amrText(item.detection.coordinates), amrList(item.resistance.antimicrobial_class), amrWords(item.status),
    ])} empty={evidence.length ? "No returned evidence matches this search." : "No normalized evidence records were returned."} />
  </div>;
}

export function RawObservationTable({ observations }: { observations: AMRRawObservation[] }) {
  return <AdvancedTable label="Raw resource observations" heads={["Resource", "Observation ID", "Status", "Raw data", "Raw payload"]} rows={observations.map((observation) => [
    observation.resource, observation.observation_id, amrWords(observation.status), JSON.stringify(observation.raw_data), observation.raw_payload ?? "—",
  ])} empty="No raw observations were returned." />;
}

export function AdvancedInterpretationPanel({ data }: { data: AMRAnalysisResponse }) {
  const advanced = data.interpretation?.advanced_mode;
  if (!advanced) return <Panel title="Advanced interpretation"><AbsentValue kind="not-reported" reason="The backend returned no advanced-mode interpretation." /></Panel>;
  return <Panel title="Advanced interpretation" meta="Backend-reported determinant metrics and reconciliation detail">
    {advanced.determinants_breakdown?.length ? <AdvancedTable label="Determinant breakdown" heads={["Determinant", "Gene family", "Resources", "Evidence records", "Mean identity (%)", "Max identity (%)", "Minimum E-value", "Relationships"]} rows={advanced.determinants_breakdown.map((item) => [
      amrText(item.determinant), amrText(item.gene_family), amrList(item.contributing_resources), int(item.evidence_count), num(item.metrics?.mean_identity, 2), num(item.metrics?.max_identity, 2), item.metrics?.min_evalue == null ? "—" : String(item.metrics.min_evalue), item.relationships ? JSON.stringify(item.relationships) : "—",
    ])} empty="No determinant breakdown was returned." /> : <AbsentValue kind="not-reported" reason="No determinant breakdown was returned." />}
    <div className="mt-4"><Disclosure summary="Complete advanced interpretation JSON" meta="Original returned object, including fields not presented above"><pre className="max-h-96 overflow-auto whitespace-pre-wrap break-all rounded-lg bg-background p-3 font-mono text-[0.68rem] leading-5">{JSON.stringify(advanced, null, 2)}</pre></Disclosure></div>
  </Panel>;
}

export function AnalysisFailureNotice({ data }: { data: AMRAnalysisResponse }) {
  const state = data.manifest.final_status?.toUpperCase();
  if (state !== "FAILED" && state !== "PARTIAL") return null;
  return <Notice tone={state === "FAILED" ? "error" : "warning"} title={state === "FAILED" ? "The AMR analysis did not complete" : "The AMR analysis completed partially"} items={["Review resource status and raw observations for the backend-reported cause. Empty results from failed or unavailable resources are not evidence of susceptibility."]} />;
}

export function FindingStatus({ status }: { status?: string }) {
  return <StatusBadge kind={statusFromBackend(status)} label={amrWords(status)} />;
}
