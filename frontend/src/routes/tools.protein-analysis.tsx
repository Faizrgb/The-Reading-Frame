import { createFileRoute } from "@tanstack/react-router";
import { useMutation } from "@tanstack/react-query";
import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { Button } from "@/components/ui/button";
import { HomologyWorkflow } from "@/components/workspace/homology-workflow";
import { HOMOLOGY_TIER, homologySequence } from "@/lib/homology-v2";

import { WorkspaceFrame } from "@/components/workspace/workspace-frame";
import { HomologyBenchmark } from "@/components/workspace/homology-benchmark";
import type { ResidueQuality } from "@/lib/homology-benchmark";
import {
  CopyButton, EmptyState, ExampleButton, Field, FileDrop, KeyValues, ModeTabs, Notice, Panel, RunButton,
  Scroller, SequenceBlock, Stat, StatGrid, Td, TextArea, TextInput, Th, WorkLayout, handoff, int, num,
} from "@/components/workspace/parts";
import {
  AbsentValue, Disclosure, Provenance, ResearchModeToggle, ResultFooter, ResultSkeleton, StatusBadge,
} from "@/components/workspace/status";
import { StructureViewer, type StructureSource } from "@/components/workspace/structure-viewer";
import { AdvancedProteinResults } from "@/components/workspace/advanced-protein";
import { Tool3DownloadMenu } from "@/components/workspace/tool3-downloads";
import type { Tool3Export } from "@/lib/tool3-export-data";
import { ApiError, api, type HydrophobicityPoint, type HomologyV2JobStatusResponse, type StructureHit } from "@/lib/api";
import { chainMapping } from "@/lib/structure-chains";
import { isCurrentProtein, proteinFingerprint, requestProtein, type ProteinSubmission } from "@/lib/protein-request";

const EXAMPLE = ">example_protein\nMATLAELLKQAKDLAEALGKFEDLAHLEALNYREALAKG";

const MODES = ["Properties", "Structure"] as const;
type Mode = (typeof MODES)[number];

const TIERS = {
  tier1: { label: "Tier 1 — experimental structure", nature: "Experimental evidence" },
  tier2: { label: "Tier 2 — computational prediction", nature: "Predicted model (resource confidence)" },
  tier3: { label: "Tier 3 — repository homology model", nature: "Homology model from a repository" },
  tier4: HOMOLOGY_TIER,
  custom: { label: "Custom / user-provided", nature: "Source and quality not independently verified" },
} as const;
type TierKey = keyof typeof TIERS;

function HydropathyChart({ points }: { points: HydrophobicityPoint[] }) {
  if (points.length < 2) return null;
  const width = 900;
  const height = 200;
  const values = points.map((p) => p.value);
  const min = Math.min(...values, -1);
  const max = Math.max(...values, 1);
  const x = (i: number) => (i / (points.length - 1)) * width;
  const y = (v: number) => height - ((v - min) / (max - min)) * height;
  const path = points.map((p, i) => `${i === 0 ? "M" : "L"}${x(i).toFixed(2)},${y(p.value).toFixed(2)}`).join(" ");
  return (
    <figure>
      <svg viewBox={`0 0 ${width} ${height}`} className="h-[200px] w-full" role="img" aria-label={`Hydropathy profile across ${points.length} windows, values from ${num(min)} to ${num(max)}`}>
        <line x1="0" x2={width} y1={y(0)} y2={y(0)} stroke="var(--border)" strokeWidth="1" strokeDasharray="4 4" />
        <path d={path} fill="none" stroke="var(--molecule-blue)" strokeWidth="2" strokeLinejoin="round" />
      </svg>
      <figcaption className="mt-2 flex justify-between text-[0.7rem] text-muted-foreground">
        <span>Residue {points[0]?.position}</span>
        <span>Kyte–Doolittle windowed hydropathy · dashed line = 0</span>
        <span>Residue {points[points.length - 1]?.position}</span>
      </figcaption>
    </figure>
  );
}

function CompositionBars({ percentages }: { percentages: Record<string, number> }) {
  const rows = Object.entries(percentages).sort((a, b) => b[1] - a[1]);
  const max = Math.max(...rows.map(([, v]) => v), 1);
  return (
    <ul className="grid gap-1.5 sm:grid-cols-2">
      {rows.map(([aa, pct]) => (
        <li key={aa} className="flex items-center gap-3 text-xs">
          <span className="w-5 font-mono font-semibold">{aa}</span>
          <span className="h-2 flex-1 overflow-hidden rounded-full bg-muted">
            <span className="block h-full rounded-full" style={{ width: `${(pct / max) * 100}%`, background: "var(--molecule-lilac)" }} />
          </span>
          <span className="w-12 text-right tabular-nums text-muted-foreground">{num(pct, 1)}%</span>
        </li>
      ))}
    </ul>
  );
}

function quality(hit: StructureHit) {
  const q = hit.quality_metrics ?? {};
  const n = (k: string) => (typeof q[k] === "number" && Number.isFinite(q[k]) ? (q[k] as number) : null);
  return [
    n("resolution_angstrom") != null ? `${num(n("resolution_angstrom")!)} Å resolution` : null,
    q.experimental_method ? String(q.experimental_method) : null,
    n("mean_plddt") != null ? `pLDDT ${num(n("mean_plddt")!, 1)} (resource-reported)` : null,
    n("qmean_score") != null ? `QMEAN ${num(n("qmean_score")!)} (repository estimate)` : null,
    n("gmean_score") != null ? `GMQE ${num(n("gmean_score")!)}` : null,
    n("z_score") != null ? `Z-score ${num(n("z_score")!)}` : null,
    n("clash_score") != null ? `Clash score ${num(n("clash_score")!)}` : null,
    q.quality_rating ? `Rating: ${String(q.quality_rating)}` : null,
  ].filter(Boolean).join(" · ");
}

const pct = (v: number | null | undefined) => (v == null || !Number.isFinite(v) ? "—" : `${num(v, 1)}%`);

const QUERY_COV_HELP = "Query coverage: share of your query sequence's residues covered by the alignment to this entity.";
const ENTITY_COV_HELP = "Entity coverage: share of the matched entity's own sequence covered by the alignment (denominator is the entity length, not your query).";

function fileSource(hit: StructureHit, tier: TierKey): StructureSource | null {
  const url = hit.cif_file_url ?? hit.structure_file_url;
  if (!url) return null;
  return {
    id: hit.structure_id,
    url,
    format: hit.cif_file_url ? "cif" : "pdb",
    provenance: TIERS[tier].nature,
    tier: TIERS[tier].label,
    verified: tier === "tier1",
    chains: chainMapping(hit),
  };
}

function ChainCell({ hit }: { hit: StructureHit }) {
  const m = chainMapping(hit);
  if (!hit.auth_chain_id && !hit.label_chain_id && !m.copies.length) {
    return <span className="font-mono text-xs">{hit.chain_id ?? "—"}{hit.chain_id && <span className="block font-sans text-[0.62rem] text-muted-foreground">ID type not reported</span>}</span>;
  }
  return (
    <span className="block text-xs">
      <span className="block">Author <span className="font-mono font-semibold">{hit.auth_chain_id ?? "—"}</span></span>
      <span className="block text-muted-foreground">Label <span className="font-mono">{hit.label_chain_id ?? "—"}</span></span>
      {hit.entity_id && <span className="block text-[0.62rem] text-muted-foreground">Entity {hit.entity_id}</span>}
      {m.copies.length > 1 && (
        <details className="mt-1">
          <summary className="cursor-pointer text-[0.65rem] underline decoration-accent underline-offset-4">{m.copies.length} matching copies</summary>
          <ul className="mt-1 space-y-0.5 font-mono text-[0.65rem]">
            {m.copies.map((c) => <li key={`${c.auth}|${c.label}`}>auth {c.auth ?? "—"} · label {c.label ?? "—"}{c.entity ? ` · entity ${c.entity}` : ""}{c.unobserved != null ? ` · ${c.unobserved} unobserved` : ""}</li>)}
          </ul>
        </details>
      )}
    </span>
  );
}

function StructureTable({
  hits,
  tier,
  onView,
  activeId,
  onTemplate,
}: {
  hits: StructureHit[];
  tier: TierKey;
  onView: (source: StructureSource) => void;
  activeId?: string | undefined;
  onTemplate?: (hit: StructureHit) => void;
}) {
  if (!hits.length) return null;
  return (
    <div className="mt-5">
      <div className="mb-2 flex flex-wrap items-center gap-2">
        <p className="text-[0.68rem] font-semibold uppercase tracking-[0.12em]">{TIERS[tier].label}</p>
        <StatusBadge kind={tier === "tier1" ? "success" : "warning"} label={TIERS[tier].nature} />
      </div>
      <Scroller label={TIERS[tier].label}>
        <table className="w-full min-w-[920px] border-collapse">
          <thead><tr><Th>Structure</Th><Th>Resource</Th><Th>Chain</Th><Th align="right">Identity</Th><Th align="right"><span title={QUERY_COV_HELP}>Query cov.</span></Th><Th align="right"><span title={ENTITY_COV_HELP}>Entity cov.</span></Th><Th>Quality</Th><Th>Files</Th><Th>Actions</Th></tr></thead>
          <tbody>
            {hits.map((hit) => {
              const source = fileSource(hit, tier);
              const viewKey = `${hit.structure_id}:${hit.auth_chain_id ?? hit.chain_id ?? ""}`;
              const active = activeId === viewKey;
              return (
                <tr key={viewKey} className="align-top transition-colors hover:bg-muted/40">
                  <Td>
                    <div className="min-w-[200px]">
                    <span className="font-mono text-xs font-semibold">{hit.structure_id}</span>
                    <span className="mt-0.5 block text-[0.62rem] uppercase tracking-[0.08em] text-muted-foreground">{hit.evidence_tier}</span>
                    {hit.entity_description && <span className="mt-1 block max-w-[280px] text-xs font-medium">Matched: {hit.entity_description}</span>}
                    {hit.title && <span className="mt-1 block max-w-[280px] text-xs text-muted-foreground">{hit.title}</span>}
                    {hit.organism && <span className="mt-1 block text-[0.68rem] italic text-muted-foreground">{hit.organism}</span>}
                    </div>
                  </Td>
                  <Td><span className="text-xs">{hit.resource}</span></Td>
                  <Td><ChainCell hit={hit} /></Td>
                  <Td align="right">{pct(hit.sequence_identity_percent)}</Td>
                  <Td align="right"><span title={hit.coverage_definition ?? QUERY_COV_HELP}>{pct(hit.sequence_coverage_percent)}</span></Td>
                  <Td align="right">
                    <span title={hit.coverage_definition ?? ENTITY_COV_HELP}>{pct(hit.entity_coverage_percent)}</span>
                    {hit.resolved_coverage_percent != null && <span className="block text-[0.62rem] text-muted-foreground" title="Share covered by residues resolved in the coordinates">resolved {pct(hit.resolved_coverage_percent)}</span>}
                    {(hit.alignment_length != null || hit.entity_sequence_length != null) && (
                      <span className="block text-[0.62rem] text-muted-foreground">aln {hit.alignment_length ?? "—"} / entity {hit.entity_sequence_length ?? "—"}</span>
                    )}
                  </Td>
                  <Td><span className="text-xs text-muted-foreground">{quality(hit) || "—"}</span></Td>
                  <Td>
                    <span className="flex flex-col gap-1 text-xs">
                      {hit.structure_file_url && <a className="underline decoration-accent underline-offset-4" href={hit.structure_file_url} target="_blank" rel="noreferrer">PDB</a>}
                      {hit.cif_file_url && <a className="underline decoration-accent underline-offset-4" href={hit.cif_file_url} target="_blank" rel="noreferrer">mmCIF</a>}
                      {hit.pae_image_url && <a className="underline decoration-accent underline-offset-4" href={hit.pae_image_url} target="_blank" rel="noreferrer">PAE image</a>}
                      {hit.pae_doc_url && <a className="underline decoration-accent underline-offset-4" href={hit.pae_doc_url} target="_blank" rel="noreferrer">PAE data (JSON)</a>}
                      {!hit.structure_file_url && !hit.cif_file_url && !hit.pae_image_url && !hit.pae_doc_url && "—"}
                    </span>
                  </Td>
                  <Td>
                    {tier === "tier1" && onTemplate && <Button type="button" size="sm" variant="outline" className="mb-2" onClick={() => onTemplate(hit)}>Use as template</Button>}
                    {source ? (
                      <button
                        type="button"
                        onClick={() => onView({ ...source, key: viewKey })}
                        aria-pressed={active}
                        className={`rounded-full border px-2.5 py-1 text-[0.65rem] font-semibold uppercase tracking-[0.1em] transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
                          active ? "border-transparent bg-foreground text-background" : "border-border hover:border-accent"
                        }`}
                      >
                        {active ? "Viewing" : "View in 3D"}
                      </button>
                    ) : (
                      <span className="text-[0.68rem] text-muted-foreground">No coordinate file</span>
                    )}
                  </Td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </Scroller>
      {hits.some((h) => h.disclaimer) && (
        <ul className="mt-2 space-y-1 text-[0.68rem] leading-5 text-muted-foreground">
          {Array.from(new Set(hits.map((h) => h.disclaimer).filter(Boolean))).map((d) => <li key={String(d)}>{String(d)}</li>)}
        </ul>
      )}
    </div>
  );
}

function ProteinWorkspace() {
  const [mode, setMode] = useState<Mode>("Properties");
  const [research, setResearch] = useState(false);
  const [sequence, setSequence] = useState("");
  const [label, setLabel] = useState("");
  const [windowSize, setWindowSize] = useState("9");
  const [accession, setAccession] = useState("");
  const [orfId, setOrfId] = useState<string | null>(null);
  const [viewing, setViewing] = useState<StructureSource | null>(null);
  const [selectedTemplate, setSelectedTemplate] = useState<{ hit: StructureHit; sequence: string } | null>(null);
  const [modelViewing, setModelViewing] = useState<{ source: StructureSource; sequence: string } | null>(null);

  useEffect(() => {
    const incoming = handoff.take();
    if (incoming) {
      setSequence(incoming.sequence);
      if (incoming.label) setLabel(incoming.label);
      setOrfId(incoming.orfId ?? null);
    }
  }, []);

  const submission: ProteinSubmission = {
    research,
    body: {
      sequence,
      label: label.trim() || null,
      hydrophobicity_window: Number(windowSize),
      orf_candidate_id: orfId,
    },
  };
  const properties = useMutation({
    mutationFn: (sub: ProteinSubmission) => requestProtein(sub),
  });
  const structures = useMutation({
    mutationFn: (query: { sequence: string; accession: string }) => api.searchStructures({ sequence: query.sequence, uniprot_accession: query.accession.trim() || null }),
    onSuccess: () => setMode("Structure"),
  });

  const result = properties.data;
  const current = isCurrentProtein(submission, properties.variables);
  const data = current ? result?.payload : undefined;
  const s = structures.data;
  const proteinExport = useMemo<Tool3Export | undefined>(() => current && result && properties.variables
    ? { workflow: "protein", mode: result.kind, payload: result.payload as unknown as Record<string, unknown>, sequence: properties.variables.body.sequence, label: properties.variables.body.label ?? null }
    : undefined, [current, result, properties.variables]);
  const structureCurrent = !!structures.variables && structures.variables.sequence === sequence && structures.variables.accession === accession;
  const structureExport = useMemo<Tool3Export | undefined>(() => structureCurrent && s && structures.variables
    ? { workflow: "structure", mode: "baseline", payload: s as unknown as Record<string, unknown>, sequence: structures.variables.sequence }
    : undefined, [structureCurrent, s, structures.variables]);
  const clean = useMemo(() => sequence.replace(/^>.*$/gm, "").replace(/\s+/g, ""), [sequence]);
  const targetSequence = homologySequence(sequence);
  const viewerRegion = useRef<HTMLDivElement>(null);
  const [viewerReveal, setViewerReveal] = useState(0);
  const viewModel = useCallback((source: StructureSource | null, reveal = false) => {
    setModelViewing(source ? { source, sequence: targetSequence } : null);
    if (source && reveal) setViewerReveal((value) => value + 1);
  }, [targetSequence]);
  const viewEvidence = (source: StructureSource) => { setModelViewing(null); setViewing(source); };
  const [completedModelJob, setCompletedModelJob] = useState<HomologyV2JobStatusResponse | null>(null);
  const [residueQuality, setResidueQuality] = useState<ResidueQuality | null>(null);
  const baseSource = modelViewing?.sequence === targetSequence ? modelViewing.source : viewing;
  /* Residue-level quality belongs to one job and one generated structure only. */
  const displayedSource = useMemo(() => {
    if (!baseSource || !residueQuality) return baseSource;
    if (baseSource.key !== `homology:${residueQuality.jobId}` || baseSource.id !== residueQuality.structureId) return baseSource;
    return { ...baseSource, quality: residueQuality };
  }, [baseSource, residueQuality]);
  useEffect(() => {
    if (!viewerReveal || !displayedSource) return;
    const region = viewerRegion.current;
    if (!region) return;
    region.focus({ preventScroll: true });
    region.scrollIntoView({ behavior: window.matchMedia("(prefers-reduced-motion: reduce)").matches ? "instant" : "smooth", block: "start" });
  }, [viewerReveal]);

  const uploadStructure = (file: File) => {
    const url = URL.createObjectURL(file);
    setModelViewing(null);
    setViewing({
      id: file.name,
      url,
      format: /\.cif$/i.test(file.name) ? "cif" : "pdb",
      provenance: TIERS.custom.nature,
      tier: TIERS.custom.label,
      verified: false,
    });
    setMode("Structure");
  };

  return (
    <WorkspaceFrame
      active="/tools/protein-analysis"
      index="03"
      title="Protein Analysis"
      description="Characterize protein physicochemical properties, composition and hydropathy, then investigate structural evidence for the same sequence."
      modes={<ModeTabs modes={MODES} active={mode} onChange={setMode} />}
      toolbar={<ResearchModeToggle on={research} onChange={setResearch} />}
    >
      <WorkLayout
        input={
          <Panel title={mode === "Properties" ? "Protein input" : "Structural evidence input"}>
            {mode === "Properties" ? (
              <form
                className="space-y-4"
                onSubmit={(event) => {
                  event.preventDefault();
                  if (sequence.trim()) properties.mutate(submission);
                }}
              >
                {orfId && <Notice tone="info" title="Sequence received from the translation workspace; provenance is kept with the analysis." />}
                <Field label="Amino acid sequence" hint="Raw sequence or FASTA.">
                  <TextArea value={sequence} onChange={(e) => setSequence(e.target.value)} placeholder=">protein_id&#10;MATLAELL..." aria-label="Amino acid sequence" required />
                </Field>
                <FileDrop onText={setSequence} accept=".fa,.fasta,.faa,.txt,.seq" />
                <Field label="Label (optional)"><TextInput value={label} onChange={(e) => setLabel(e.target.value)} placeholder="Working name for this protein" /></Field>
                <Field label="Hydropathy window" hint="3–51 residues."><TextInput type="number" min={3} max={51} value={windowSize} onChange={(e) => setWindowSize(e.target.value)} /></Field>
                <div className="flex flex-wrap gap-2">
                  <ExampleButton onClick={() => setSequence(EXAMPLE)}>Load example</ExampleButton>
                  <ExampleButton onClick={() => { setSequence(""); setLabel(""); setOrfId(null); properties.reset(); structures.reset(); setViewing(null); }}>Clear</ExampleButton>
                </div>
                <RunButton pending={properties.isPending} disabled={!sequence.trim()}>Analyze protein</RunButton>
              </form>
            ) : (
              <div className="space-y-4">
                <p className="text-xs leading-5 text-muted-foreground">
                  Search structural resources for the same sequence. Structure is part of protein analysis, not a separate tool.
                </p>
                <Field label="Amino acid sequence" hint="The sequence used for the structural search.">
                  <TextArea value={sequence} onChange={(e) => setSequence(e.target.value)} placeholder=">protein_id&#10;MATLAELL..." aria-label="Amino acid sequence" />
                </Field>
                <Field label="UniProt accession (optional)" hint="Improves resource matching where you already know it.">
                  <TextInput value={accession} onChange={(e) => setAccession(e.target.value)} placeholder="e.g. P00533" />
                </Field>
                <form onSubmit={(event) => { event.preventDefault(); if (sequence.trim()) structures.mutate({ sequence, accession }); }}>
                  <RunButton pending={structures.isPending} disabled={!sequence.trim()}>Search structural evidence</RunButton>
                </form>

                <div className="border-t border-border pt-4">
                  <p className="text-[0.7rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">Your own structure file</p>
                  <p className="mt-2 text-xs leading-5 text-muted-foreground">
                    A file you upload is shown as Custom / user-provided. It is never labelled experimental, and its source and
                    quality are not independently verified.
                  </p>
                  <label className="mt-3 flex cursor-pointer items-center justify-center rounded-xl border border-dashed border-border px-4 py-4 text-xs text-muted-foreground transition-colors hover:border-accent focus-within:ring-2 focus-within:ring-ring">
                    <input
                      type="file"
                      accept=".pdb,.cif,.mmcif,.ent"
                      className="sr-only"
                      onChange={(e) => { const f = e.target.files?.[0]; if (f) uploadStructure(f); }}
                    />
                    Upload a PDB or mmCIF file
                  </label>
                </div>
              </div>
            )}
          </Panel>
        }
        results={
          <>
            {mode === "Properties" && (
              <>
                {properties.isError && current && <Notice tone="error" title={(properties.error as ApiError).message} />}
                {properties.isPending && current && <ResultSkeleton label={research ? "Running advanced protein analysis…" : "Calculating physicochemical properties…"} />}
                {!properties.isPending && !data && !properties.isError && (
                  <EmptyState>No protein has been characterized yet. Submit an amino acid sequence to see calculated physicochemical properties, composition, hydropathy and empirical secondary-structure propensity.</EmptyState>
                )}

                {data && !properties.isPending && (
                  <>
                    {!data.is_valid && <Notice tone="error" title="The sequence was not accepted" items={data.errors} />}
                    {data.warnings.length > 0 && <Notice tone="warning" title="Warnings reported by the platform" items={data.warnings} />}

                    <Tool3DownloadMenu result={proteinExport} fingerprint={proteinFingerprint(submission)} />
                    <Panel
                      title="Physicochemical properties"
                      meta={data.label || `Analysis ${data.analysis_id}`}
                      action={<StatusBadge kind={data.is_valid ? "success" : "error"} label={data.is_valid ? "calculated" : "not calculable"} />}
                    >
                      <StatGrid>
                        <Stat label="Length" value={int(data.length)} note="residues" />
                        <Stat label="Molecular weight" value={data.molecular_weight == null ? "—" : `${num(data.molecular_weight / 1000)} kDa`} note={data.molecular_weight_note} />
                        <Stat label="Theoretical pI" value={num(data.theoretical_pi)} note={data.pi_note ?? "calculated estimate"} />
                        <Stat label="Charge at pH 7" value={num(data.charge_at_ph7)} note={data.charge_note ?? "calculated estimate"} />
                      </StatGrid>
                      <div className="mt-4">
                        <StatGrid>
                          <Stat label="GRAVY" value={num(data.gravy, 3)} note={data.gravy_note} />
                          <Stat label="Instability index" value={num(data.instability_index)} note={data.instability_class ? `${data.instability_class}${data.instability_index_note ? ` · ${data.instability_index_note}` : ""}` : data.instability_index_note ?? "empirical index"} />
                          <Stat label="Aliphatic index" value={num(data.aliphatic_index)} note={data.aliphatic_index_note ?? "empirical index"} />
                          <Stat label="Aromaticity" value={num(data.aromaticity, 3)} note="calculated" />
                        </StatGrid>
                      </div>
                      {(data.extinction_coefficient_reduced != null || data.extinction_coefficient_oxidized != null) && (
                        <div className="mt-4">
                          <StatGrid cols={2}>
                            <Stat label="Extinction coefficient (reduced)" value={int(data.extinction_coefficient_reduced)} note={data.extinction_coefficient_note} />
                            <Stat label="Extinction coefficient (oxidized)" value={int(data.extinction_coefficient_oxidized)} note="cystines formed" />
                          </StatGrid>
                        </div>
                      )}
                      <ResultFooter
                        method="Calculated from the submitted sequence with published residue masses, pKa values and hydropathy scales."
                        interpretation="Use molecular weight and extinction coefficient for practical planning; read pI, instability and aliphatic index as orientation."
                        limitations="Modifications, processing, cofactors and oligomeric state are not modelled, and none of these values are measurements."
                      />
                    </Panel>

                    {data.secondary_structure && (
                      <Panel
                        title="Secondary-structure propensity"
                        meta={data.secondary_structure.note}
                        action={<StatusBadge kind="warning" label="empirical propensity" />}
                      >
                        <div className="flex h-3 overflow-hidden rounded-full border border-border" role="img" aria-label={`Helix ${num(data.secondary_structure.helix)}%, sheet ${num(data.secondary_structure.sheet)}%, coil ${num(data.secondary_structure.coil)}%`}>
                          <span style={{ width: `${data.secondary_structure.helix}%`, background: "var(--molecule-blue)" }} />
                          <span style={{ width: `${data.secondary_structure.sheet}%`, background: "var(--molecule-lilac)" }} />
                          <span style={{ width: `${data.secondary_structure.coil}%`, background: "var(--muted-foreground)" }} />
                        </div>
                        <StatGrid cols={3}>
                          <Stat label="Helix" value={`${num(data.secondary_structure.helix)}%`} />
                          <Stat label="Sheet" value={`${num(data.secondary_structure.sheet)}%`} />
                          <Stat label="Coil" value={`${num(data.secondary_structure.coil)}%`} />
                        </StatGrid>
                        <ResultFooter
                          method="Residue-level Chou–Fasman propensity values, tabulated from observed structures, summed over the sequence."
                          interpretation="Read it as a compositional tendency of the sequence, not as an assignment of conformation."
                          limitations="This is not a secondary-structure prediction, gives no per-residue assignment, and cannot locate a helix or a strand."
                        />
                      </Panel>
                    )}

                    {data.hydrophobicity_profile && data.hydrophobicity_profile.length > 0 && (
                      <Panel title="Hydropathy profile" meta={`Kyte–Doolittle · window ${windowSize} residues`}>
                        <HydropathyChart points={data.hydrophobicity_profile} />
                        <ResultFooter
                          method="Per-residue Kyte–Doolittle values averaged over a sliding window of the chosen size."
                          interpretation="Sustained strongly positive stretches of roughly 19–21 residues are worth investigating as candidate membrane-spanning segments."
                          limitations="A hydrophobic peak is not a transmembrane helix, a signal peptide or a binding site."
                        />
                      </Panel>
                    )}

                    {data.amino_acid_percentages && (
                      <Panel title="Amino acid composition" meta="Percentage of total residues">
                        <CompositionBars percentages={data.amino_acid_percentages} />
                        {research && data.amino_acid_counts && (
                          <div className="mt-4">
                            <Disclosure summary="Residue counts" meta="Absolute counts as returned by the platform">
                              <KeyValues rows={Object.entries(data.amino_acid_counts).map(([aa, n]) => [aa, <span className="font-mono text-xs">{int(n)}</span>] as [string, React.ReactNode])} />
                            </Disclosure>
                          </div>
                        )}
                      </Panel>
                    )}

                    <Provenance
                      rows={[
                        { label: "Method", value: "Sequence-based physicochemical characterization" },
                        { label: "Protein ID", value: <span className="font-mono text-xs">{data.protein_id}</span> },
                        { label: "Analysis ID", value: <span className="font-mono text-xs">{data.analysis_id}</span> },
                        { label: "Parent object", value: data.source_orf_id ? <span className="font-mono text-xs">ORF {data.source_orf_id}</span> : "—" },
                        { label: "Label", value: data.label ?? "—" },
                        { label: "Hydropathy window", value: `${windowSize} residues` },
                      ]}
                    />

                    {data.is_valid && (
                      <Panel title="Submitted sequence" action={<CopyButton value={clean} />}>
                        <SequenceBlock sequence={clean} />
                      </Panel>
                    )}

                    {result?.kind === "advanced" && <AdvancedProteinResults data={result.payload} />}
                  </>
                )}
              </>
            )}

            {mode === "Structure" && (
              <>
                {structures.isError && <Notice tone="error" title={(structures.error as ApiError).message} />}
                {structures.isPending && <ResultSkeleton label="Searching structural resources…" />}

                {!structures.isPending && !s && !viewing && !structures.isError && (
                  <EmptyState>No structural evidence has been retrieved yet. Search the structural resources for this sequence, or upload your own coordinate file to inspect it as a custom, user-provided structure.</EmptyState>
                )}

                {s && !structures.isPending && (
                  <>
                  <Tool3DownloadMenu result={structureExport} fingerprint={JSON.stringify([sequence, accession])} />
                  {!structureCurrent && <p className="text-xs text-muted-foreground">Export is paused: the sequence or accession changed since this search. Search again to export current results.</p>}
                  <Panel
                    title="Structural evidence"
                    meta={`Query ${int(s.query_length)} aa`}
                    action={<StatusBadge kind={s.primary_evidence_tier ? "success" : "unavailable"} label={s.primary_evidence_tier ? `highest tier ${s.primary_evidence_tier}` : "no tier"} />}
                  >
                    {s.errors.length > 0 && <Notice tone="error" title="Resource errors" items={s.errors} />}
                    {s.warnings.length > 0 && <div className="mb-3"><Notice tone="warning" title="Warnings" items={s.warnings} /></div>}

                    {!s.tier_1_experimental.length && !s.tier_2_predicted.length && !s.tier_3_homology.length && (
                      <AbsentValue kind="not-reported" reason="Tier 5 — no suitable structure was returned by the resources searched. This does not mean the protein has no structure, or that no structure exists elsewhere." />
                    )}

                    <StructureTable hits={s.tier_1_experimental} tier="tier1" onView={viewEvidence} activeId={displayedSource?.key} {...(structureCurrent ? { onTemplate: (hit: StructureHit) => setSelectedTemplate({ hit, sequence: targetSequence }) } : {})} />
                    <StructureTable hits={s.tier_2_predicted} tier="tier2" onView={viewEvidence} activeId={displayedSource?.key} />
                    <StructureTable hits={s.tier_3_homology} tier="tier3" onView={viewEvidence} activeId={displayedSource?.key} />

                    {s.disclaimers.length > 0 && (
                      <div className="mt-5 border-t border-border pt-4">
                        <p className="text-[0.68rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">Scientific disclaimers</p>
                        <ul className="mt-2 space-y-1.5 text-xs leading-5 text-muted-foreground">
                          {s.disclaimers.map((d) => <li key={d}>{d}</li>)}
                        </ul>
                      </div>
                    )}

                    <ResultFooter
                      method="Structural records are retrieved from external resources and grouped by the evidence tier they represent."
                      interpretation="Judge a record by its tier, chain, identity and coverage — not by its position in the list."
                      limitations="Sequence similarity to a structure is not proof of homology, and a predicted model is not an experimental structure."
                    />
                  </Panel>
                  </>
                )}

                {displayedSource && (
                  <div ref={viewerRegion} role="region" aria-label="3D structure viewer" tabIndex={-1} className="scroll-mt-24 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring">
                  <Panel title="3D viewer" meta="Coordinates rendered in the browser; nothing is recomputed here">
                    <StructureViewer source={displayedSource} querySequence={clean || undefined} />
                  </Panel>
                  </div>
                )}

                <HomologyWorkflow key={targetSequence} sequence={sequence} template={selectedTemplate?.sequence === targetSequence ? selectedTemplate.hit : null} onView={viewModel} onCompletedJob={setCompletedModelJob} />

                <HomologyBenchmark currentJob={completedModelJob} onResidueQuality={setResidueQuality} />

                {research && s && (
                  <Provenance
                    title="Structural search provenance"
                    rows={[
                      { label: "Method", value: "Structural resource search by sequence" },
                      { label: "Query length", value: `${int(s.query_length)} residues` },
                      { label: "Search status", value: s.status ?? "—" },
                      { label: "Highest tier returned", value: s.primary_evidence_tier ?? "—" },
                      { label: "UniProt accession supplied", value: accession.trim() || "—" },
                      { label: "Best match", value: s.best_match ? <span className="font-mono text-xs">{s.best_match.structure_id}</span> : "—" },
                    ]}
                  />
                )}
              </>
            )}
          </>
        }
      />
    </WorkspaceFrame>
  );
}

export const Route = createFileRoute("/tools/protein-analysis")({
  head: () => ({ meta: [
    { title: "Protein Analysis — The Reading Frame" },
    { name: "description", content: "Characterize protein physicochemical properties, composition, hydropathy and structural evidence in The Reading Frame." },
    { property: "og:title", content: "Protein Analysis — The Reading Frame" },
    { property: "og:description", content: "Characterize protein physicochemical properties and investigate structure." },
    { property: "og:type", content: "website" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: ProteinWorkspace,
});
