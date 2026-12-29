import { Link, createFileRoute } from "@tanstack/react-router";
import { useMutation } from "@tanstack/react-query";
import { useEffect, useMemo, useState } from "react";
import { Loader2 } from "lucide-react";

import { Button } from "@/components/ui/button";

import { WorkspaceFrame } from "@/components/workspace/workspace-frame";
import {
  CopyButton, EmptyState, ExampleButton, Field, FileDrop, KeyValues, ModeTabs, Notice, Panel, RunButton,
  Scroller, SelectInput, SequenceBlock, Stat, StatGrid, Tag, Td, TextArea, TextInput, Th, WorkLayout,
  int, nucleotideHandoff, num,
} from "@/components/workspace/parts";
import {
  Provenance, ResearchModeToggle, ResultFooter, ResultSkeleton, StatusBadge,
} from "@/components/workspace/status";
import { ApiError, api, type NCBIRetrievalResponse, type PairwiseAlignmentResponse, type SequenceAnalyzeResponse } from "@/lib/api";
import { AlignmentResearchDetails } from "@/components/workspace/alignment-research";
import { AdvancedSequenceResults } from "@/components/workspace/advanced-sequence";
import { Tool1CompleteDownload, Tool1DownloadMenu } from "@/components/workspace/tool1-downloads";
import { isCurrentResult, type ExportPackage, type ExportResult } from "@/lib/tool1-export-data";

const EXAMPLE_DNA = ">example_cds\nATGGCGACCTTAGCAGAATTGCTGAAGCAAGCCAAAGATTTAGCCGAAGCGTTAGGTAAA\nTTTGAAGATTTAGCGCATTTAGAAGCGCTGAATTATCGCGAAGCGTTAGCGAAATAA";
const EXAMPLE_B = ">variant\nATGGCGACCTTAGCAGAATTGCTGAAGCAAGCCAAAGATTTAGCCGAAGCGTTAGGCAAA\nTTTGAAGATTTAGCGCATTTAGAAGCGCTGAACTATCGCGAAGCGTTAGCGAAATAA";

function AnalyzeMode({ research, onExport }: { research: boolean; onExport: (result: ExportResult | undefined) => void }) {
  const [text, setText] = useState("");
  const [inputType, setInputType] = useState("auto");
  const [motifs, setMotifs] = useState("");
  const [enzymes, setEnzymes] = useState("");
  const [accession, setAccession] = useState("");
  const [retrieval, setRetrieval] = useState<NCBIRetrievalResponse | null>(null);
  const fetchNcbi = useMutation({
    mutationFn: () => api.fetchNcbiAccession(accession.trim()),
    onSuccess: (record) => {
      setRetrieval(record);
      if (record.clean_sequence) setText(record.clean_sequence);
    },
  });
  const splitList = (value: string) => value.split(/[\s,]+/).map((s) => s.trim()).filter(Boolean);
  const run = useMutation({
    mutationFn: (_requestKey: string) => api.analyzeSequence({ sequence_text: text, input_type: inputType === "auto" ? null : inputType }),
  });
  const advanced = useMutation({
    mutationFn: (_requestKey: string) => {
      const m = splitList(motifs);
      const e = splitList(enzymes);
      return api.analyzeSequenceAdvanced({
        sequence_text: text,
        input_type: inputType === "auto" ? null : inputType,
        ...(m.length ? { motifs: m } : {}),
        ...(e.length ? { restriction_enzymes: e } : {}),
      });
    },
  });
  const data: SequenceAnalyzeResponse | undefined = run.data;
  const composition = data?.composition;
  const requestKey = JSON.stringify([text, inputType, research, research ? motifs : null, research ? enzymes : null]);
  const exportResult = useMemo<ExportResult | undefined>(() => {
    const baseline = data?.is_valid && isCurrentResult(requestKey, run.variables, run.isPending, run.isError) ? data : undefined;
    const advancedResult = research && advanced.data?.is_valid && isCurrentResult(requestKey, advanced.variables, advanced.isPending, advanced.isError) ? advanced.data : undefined;
    if (!baseline && !advancedResult) return undefined;
    if (run.isPending || advanced.isPending) return undefined;
    return { kind: "sequence_analysis", payload: { ...(baseline ? { baseline } : {}), ...(advancedResult ? { advanced: advancedResult } : {}) } };
  }, [data, requestKey, run.variables, run.isPending, run.isError, advanced.data, advanced.variables, advanced.isPending, advanced.isError, research]);
  useEffect(() => { onExport(exportResult); }, [exportResult, onExport]);

  return (
    <WorkLayout
      input={
        <Panel title="Input sequence">
          <form
            className="space-y-4"
            onSubmit={(event) => {
              event.preventDefault();
              if (text.trim()) {
                run.mutate(requestKey);
                if (research) advanced.mutate(requestKey);
                else advanced.reset();
              }
            }}
          >
            <Field label="Nucleotide sequence" hint="Raw sequence or FASTA. Input is validated and normalised by the platform.">
              <TextArea value={text} onChange={(e) => setText(e.target.value)} placeholder=">sequence_id&#10;ATGCGT..." aria-label="Nucleotide sequence" required />
            </Field>
            <FileDrop onText={setText} />
            <div className="space-y-3 rounded-xl border border-border bg-muted/30 p-3">
              <Field label="Fetch from NCBI" hint="Enter a nucleotide accession (for example NC_001807). The record is retrieved and placed into the sequence field above; run Analyze separately.">
                <div className="flex flex-wrap gap-2">
                  <TextInput
                    value={accession}
                    onChange={(e) => setAccession(e.target.value)}
                    placeholder="NC_001807"
                    aria-label="NCBI accession"
                    className="min-w-[9rem] flex-1 basis-[9rem]"
                  />
                  <Button
                    type="button"
                    variant="frame"
                    size="lg"
                    disabled={fetchNcbi.isPending || !accession.trim()}
                    onClick={() => fetchNcbi.mutate()}
                  >
                    {fetchNcbi.isPending ? (
                      <>
                        <Loader2 className="animate-spin" aria-hidden="true" /> Fetching
                      </>
                    ) : (
                      "Fetch from NCBI"
                    )}
                  </Button>
                </div>
              </Field>
              {fetchNcbi.isError && (
                <Notice tone="error" title="NCBI retrieval failed" items={[(fetchNcbi.error as ApiError).message]} />
              )}
              {fetchNcbi.isSuccess && (
                <Notice
                  tone={retrieval?.errors?.length ? "warning" : "info"}
                  title={`Retrieved ${retrieval?.accession ?? accession.trim()}`}
                  items={retrieval?.errors ?? []}
                />
              )}
            </div>
            <Field label="Input type">
              <SelectInput value={inputType} onChange={(e) => setInputType(e.target.value)}>
                <option value="auto">Auto-detect</option>
                <option value="fasta">FASTA</option>
                <option value="raw">Raw</option>
              </SelectInput>
            </Field>
            {research && (
              <>
                <Field label="Motifs (optional)" hint="Exact or IUPAC motifs, separated by commas or spaces. Used by the advanced analysis.">
                  <TextInput value={motifs} onChange={(e) => setMotifs(e.target.value)} placeholder="GAATTC, TATAWAW" />
                </Field>
                <Field label="Restriction enzymes (optional)" hint="Enzyme names from the platform catalogue, e.g. EcoRI, BamHI.">
                  <TextInput value={enzymes} onChange={(e) => setEnzymes(e.target.value)} placeholder="EcoRI, BamHI" />
                </Field>
              </>
            )}
            <div className="flex flex-wrap gap-2">
              <ExampleButton onClick={() => setText(EXAMPLE_DNA)}>Load example</ExampleButton>
              <ExampleButton onClick={() => { setText(""); run.reset(); advanced.reset(); }}>Clear</ExampleButton>
            </div>
            <RunButton pending={run.isPending} disabled={!text.trim()}>Analyze sequence</RunButton>
          </form>
        </Panel>
      }
      results={
        <>
          <Tool1DownloadMenu result={exportResult} />
          {retrieval && (
            <Panel
              title="NCBI record"
              meta={retrieval.source_database ? `Source: ${retrieval.source_database}` : undefined}
              action={<StatusBadge kind="success" label="retrieved" />}
            >
              <KeyValues
                rows={[
                  ["Accession", <span className="font-mono text-xs">{retrieval.accession}</span>],
                  ["FASTA header", retrieval.fasta_header ?? "Not supplied"],
                  ["Description", retrieval.description ?? "Not supplied"],
                  ["Sequence length", retrieval.sequence_length != null ? `${int(retrieval.sequence_length)} nucleotides` : "Not supplied"],
                  ["GC content", retrieval.gc_percent != null ? `${num(retrieval.gc_percent)}%` : "Not supplied"],
                  ["AT content", retrieval.at_percent != null ? `${num(retrieval.at_percent)}%` : "Not supplied"],
                  ["Source database", retrieval.source_database ?? "Not supplied"],
                ]}
              />
              {(retrieval.validation_messages?.length || retrieval.warnings?.length || retrieval.errors?.length) && (
                <Notice
                  tone={retrieval.errors?.length ? "error" : retrieval.warnings?.length ? "warning" : "info"}
                  title="Validation messages"
                  items={[...(retrieval.validation_messages ?? []), ...(retrieval.warnings ?? []), ...(retrieval.errors ?? [])]}
                />
              )}
              {retrieval.provenance && Object.keys(retrieval.provenance).length > 0 && (
                <Provenance
                  rows={Object.entries(retrieval.provenance).map(([k, v]) => ({ label: k.replace(/_/g, " "), value: String(v) }))}
                />
              )}
              <ResultFooter
                method="The record was retrieved from NCBI by the platform using the supplied accession."
                interpretation="The retrieved sequence has been placed in the input field. Run Analyze sequence to validate it and compute composition."
                limitations="Retrieval only fetches the record; no analysis is performed until you run the analysis action."
              />
            </Panel>
          )}
          {run.isError && <Notice tone="error" title={(run.error as ApiError).message} />}
          {run.isPending && <ResultSkeleton label="Analyzing sequence composition…" />}
          {!run.isPending && !data && !run.isError && (
            <EmptyState>No analysis has been run yet. Paste or upload a nucleotide sequence to see its validated composition, ambiguity profile and normalisation record.</EmptyState>
          )}
          {data && !run.isPending && (
            <>
              {!data.is_valid && <Notice tone="error" title="The sequence was not accepted" items={data.errors} />}
              {data.warnings.length > 0 && <Notice tone="warning" title="Warnings reported by the platform" items={data.warnings} />}
              {data.composition_warning && <Notice tone="warning" title={data.composition_warning} />}

              <Panel
                title="Composition"
                meta={`Analysis ${data.analysis_id}`}
                action={<StatusBadge kind={data.is_valid ? "success" : "error"} label={data.is_valid ? "validated" : "not accepted"} />}
              >
                <StatGrid>
                  <Stat label="Length" value={int(data.length)} note="nucleotides" />
                  <Stat label="GC content" value={`${num(composition?.gc_pct)}%`} note={composition ? `${int(composition.gc_count)} bases` : null} />
                  <Stat label="AT content" value={`${num(composition?.at_pct)}%`} note={composition ? `${int(composition.at_count)} bases` : null} />
                  <Stat label="Ambiguous bases" value={int(data.ambiguous_count)} note={data.has_ambiguous ? "present" : "none detected"} />
                </StatGrid>
                {composition && (
                  <div className="mt-5">
                    <div className="flex h-3 overflow-hidden rounded-full border border-border" role="img" aria-label={`Base distribution: A ${num(composition.a_pct)}%, T ${num(composition.t_pct)}%, G ${num(composition.g_pct)}%, C ${num(composition.c_pct)}%`}>
                      {([["A", composition.a_pct, "var(--molecule-blue)"], ["T", composition.t_pct, "var(--molecule-lilac)"], ["G", composition.g_pct, "var(--molecule-ink)"], ["C", composition.c_pct, "var(--accent)"]] as const).map(([base, pct, color]) => (
                        <span key={base} style={{ width: `${pct}%`, background: color }} />
                      ))}
                    </div>
                    <StatGrid>
                      <Stat label="A" value={`${num(composition.a_pct)}%`} note={`${int(composition.a)} bases`} />
                      <Stat label="T" value={`${num(composition.t_pct)}%`} note={`${int(composition.t)} bases`} />
                      <Stat label="G" value={`${num(composition.g_pct)}%`} note={`${int(composition.g)} bases`} />
                      <Stat label="C" value={`${num(composition.c_pct)}%`} note={`${int(composition.c)} bases`} />
                    </StatGrid>
                  </div>
                )}
                <ResultFooter
                  method="Counted directly from the normalised sequence after validation; percentages are of total length."
                  interpretation="Read validation warnings before the numbers. Ambiguous bases are counted separately and affect composition percentages."
                  limitations="Composition is descriptive. It does not identify genes, coding potential or organism."
                />
                {data.is_valid && data.clean_sequence && (
                  <div className="mt-4 flex flex-wrap gap-2 border-t border-border pt-4">
                    <Link
                      to="/tools/translation"
                      onClick={() => nucleotideHandoff.set({ sequence: data.clean_sequence!, ...(data.fasta_id ? { label: data.fasta_id } : {}) })}
                      className="rounded-full border border-border px-3.5 py-1.5 text-[0.68rem] font-semibold uppercase tracking-[0.1em] text-foreground transition-colors hover:border-accent focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
                    >
                      Translate this sequence
                    </Link>
                    <span className="self-center text-[0.68rem] text-muted-foreground">Optional — opens the translation workspace with this sequence.</span>
                  </div>
                )}
              </Panel>

              <Panel title="Sequence record">
                <KeyValues
                  rows={[
                    ["Sequence ID", <span className="font-mono text-xs">{data.sequence_id}</span>],
                    ["FASTA header", data.fasta_header ?? "Not supplied"],
                    ["FASTA ID", data.fasta_id ?? "Not supplied"],
                    ["Input type", <Tag tone="accent">{data.input_type}</Tag>],
                    ["Normalisation notes", data.normalization_notes.length ? data.normalization_notes.join(" · ") : "None"],
                    ["Ambiguity breakdown", data.ambiguous_breakdown && Object.keys(data.ambiguous_breakdown).length
                      ? Object.entries(data.ambiguous_breakdown).map(([k, v]) => `${k}: ${v}`).join(" · ") : "None"],
                    ["Invalid characters", Object.keys(data.invalid_characters).length
                      ? Object.entries(data.invalid_characters).map(([k, v]) => `${k}: ${v}`).join(" · ") : "None"],
                  ]}
                />
              </Panel>

              <Provenance
                rows={[
                  { label: "Method", value: "Sequence validation, normalisation and composition counting" },
                  { label: "Input", value: data.fasta_header ?? data.input_type },
                  { label: "Analysis ID", value: <span className="font-mono text-xs">{data.analysis_id}</span> },
                  { label: "Sequence ID", value: <span className="font-mono text-xs">{data.sequence_id}</span> },
                  { label: "Sequence hash", value: data.sequence_hash ? <span className="font-mono text-xs break-all">{data.sequence_hash}</span> : "—" },
                  { label: "Input type", value: data.input_type },
                ]}
              />

              {data.clean_sequence && (
                <Panel title="Normalised sequence" action={<CopyButton value={data.clean_sequence} />}>
                  <SequenceBlock sequence={data.clean_sequence} />
                </Panel>
              )}
            </>
          )}
          {research && advanced.isPending && <ResultSkeleton label="Running advanced sequence analysis…" />}
          {research && advanced.isError && (
            <Notice tone="error" title={`Advanced analysis failed: ${(advanced.error as ApiError).message}`} />
          )}
          {research && advanced.data && !advanced.isPending && <AdvancedSequenceResults data={advanced.data} />}
        </>
      }
    />
  );
}

function AlignMode({ research, onExport }: { research: boolean; onExport: (result: ExportResult | undefined) => void }) {
  const [a, setA] = useState("");
  const [b, setB] = useState("");
  const [type, setType] = useState("global");
  const [match, setMatch] = useState("2");
  const [mismatch, setMismatch] = useState("-1");
  const [gapOpen, setGapOpen] = useState("-5");
  const [gapExtend, setGapExtend] = useState("-1");
  const [tryRc, setTryRc] = useState(false);

  const run = useMutation({
    mutationFn: (_requestKey: string) =>
      api.alignSequences({
        sequence_a_text: a,
        sequence_b_text: b,
        alignment_type: type,
        match_score: Number(match),
        mismatch_penalty: Number(mismatch),
        gap_open_penalty: Number(gapOpen),
        gap_extend_penalty: Number(gapExtend),
        align_reverse_complement_b: tryRc,
      }),
  });
  const data: PairwiseAlignmentResponse | undefined = run.data;
  const requestKey = JSON.stringify([a, b, type, match, mismatch, gapOpen, gapExtend, tryRc]);
  const exportResult = useMemo<ExportResult | undefined>(() => data && isCurrentResult(requestKey, run.variables, run.isPending, run.isError) ? { kind: "alignment", payload: data } : undefined, [data, requestKey, run.variables, run.isPending, run.isError]);
  useEffect(() => { onExport(exportResult); }, [exportResult, onExport]);

  return (
    <WorkLayout
      input={
        <Panel title="Pairwise alignment input">
          <form
            className="space-y-4"
            onSubmit={(event) => {
              event.preventDefault();
              if (a.trim() && b.trim()) run.mutate(requestKey);
            }}
          >
            <Field label="Sequence A (target)">
              <TextArea value={a} onChange={(e) => setA(e.target.value)} aria-label="Sequence A" required />
            </Field>
            <Field label="Sequence B (query)">
              <TextArea value={b} onChange={(e) => setB(e.target.value)} aria-label="Sequence B" required />
            </Field>
            <Field label="Algorithm" hint="Global uses Needleman–Wunsch; local uses Smith–Waterman.">
              <SelectInput value={type} onChange={(e) => setType(e.target.value)}>
                <option value="global">Global (Needleman–Wunsch)</option>
                <option value="local">Local (Smith–Waterman)</option>
              </SelectInput>
            </Field>
            <div className="grid grid-cols-2 gap-3">
              <Field label="Match"><TextInput type="number" step="0.5" value={match} onChange={(e) => setMatch(e.target.value)} /></Field>
              <Field label="Mismatch"><TextInput type="number" step="0.5" value={mismatch} onChange={(e) => setMismatch(e.target.value)} /></Field>
              <Field label="Gap open"><TextInput type="number" step="0.5" value={gapOpen} onChange={(e) => setGapOpen(e.target.value)} /></Field>
              <Field label="Gap extend"><TextInput type="number" step="0.5" value={gapExtend} onChange={(e) => setGapExtend(e.target.value)} /></Field>
            </div>
            <label className="flex items-center gap-2 text-sm text-muted-foreground">
              <input type="checkbox" checked={tryRc} onChange={(e) => setTryRc(e.target.checked)} className="size-4 rounded border-input" />
              Also compare the reverse complement of B
            </label>
            <div className="flex flex-wrap gap-2">
              <ExampleButton onClick={() => { setA(EXAMPLE_DNA); setB(EXAMPLE_B); }}>Load example pair</ExampleButton>
              <ExampleButton onClick={() => { setA(""); setB(""); run.reset(); }}>Clear</ExampleButton>
            </div>
            <RunButton pending={run.isPending} disabled={!a.trim() || !b.trim()}>Align sequences</RunButton>
          </form>
        </Panel>
      }
      results={
        <>
          <Tool1DownloadMenu result={exportResult} />
          {run.isError && <Notice tone="error" title={(run.error as ApiError).message} />}
          {run.isPending && <ResultSkeleton label="Computing pairwise alignment…" />}
          {!run.isPending && !data && !run.isError && (
            <EmptyState>Provide two sequences to compute a pairwise alignment. Identity, coverage, gap structure and the aligned strings are reported exactly as the platform computes them.</EmptyState>
          )}
          {data && !run.isPending && (
            <>
              <Panel
                title="Alignment summary"
                meta={`${data.algorithm} · orientation ${data.orientation}`}
                action={<StatusBadge kind="success" label="calculated" />}
              >
                <StatGrid>
                  <Stat label="Identity" value={`${num(data.identity_percent)}%`} note={`${int(data.matches)} matches`} />
                  <Stat label="Similarity" value={`${num(data.similarity_percent)}%`} />
                  <Stat label="Gaps" value={`${num(data.gap_percent)}%`} note={`${int(data.gaps)} gap positions`} />
                  <Stat label="Score" value={num(data.score, 1)} note={`length ${int(data.alignment_length)}`} />
                </StatGrid>
                <div className="mt-4">
                  <StatGrid cols={4}>
                    <Stat label="Mismatches" value={int(data.mismatches)} />
                    <Stat label="Gap openings" value={int(data.gap_openings)} />
                    <Stat label="Coverage A" value={`${num(data.coverage_a_percent)}%`} note={`${int(data.sequence_a_start)}–${int(data.sequence_a_end)}`} />
                    <Stat label="Coverage B" value={`${num(data.coverage_b_percent)}%`} note={`${int(data.sequence_b_start)}–${int(data.sequence_b_end)}`} />
                  </StatGrid>
                </div>
                <ResultFooter
                  method={`Pairwise ${data.alignment_type} alignment computed by the platform using ${data.algorithm} with the scoring parameters shown below.`}
                  interpretation="Read identity together with coverage; a high identity over a short aligned region says little about the whole sequence."
                  limitations="This is a pairwise alignment, not a database search. No E-value or statistical significance is calculated."
                />
              </Panel>

              <Panel title="Aligned sequences" action={<CopyButton value={`${data.aligned_sequence_a}\n${data.aligned_sequence_b}`} label="Copy alignment" />}>
                <AlignmentView a={data.aligned_sequence_a} b={data.aligned_sequence_b} />
              </Panel>

              {(data.conserved_regions.length > 0 || data.variable_regions.length > 0) && (
                <Panel title="Regions" meta={`${data.conserved_regions.length} conserved · ${data.variable_regions.length} variable`}>
                  <Scroller label="Alignment regions">
                    <table className="w-full min-w-[520px] border-collapse">
                      <thead><tr><Th>Type</Th><Th align="right">Start</Th><Th align="right">End</Th><Th align="right">Length</Th></tr></thead>
                      <tbody>
                        {[...data.conserved_regions.map((r) => ["Conserved", r] as const), ...data.variable_regions.map((r) => ["Variable", r] as const)].map(([kind, region], i) => (
                          <tr key={`${kind}-${i}`}>
                            <Td><Tag tone={kind === "Conserved" ? "good" : "warn"}>{kind}</Tag></Td>
                            <Td align="right">{int(region['start'] as number)}</Td>
                            <Td align="right">{int(region['end'] as number)}</Td>
                            <Td align="right">{int(region['length'] as number)}</Td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </Scroller>
                </Panel>
              )}

              <Panel title="Parameters used">
                <KeyValues rows={Object.entries(data.scoring_parameters).map(([k, v]) => [k.replace(/_/g, " "), String(v)] as [string, string])} />
              </Panel>

              <Provenance
                rows={[
                  { label: "Method", value: `${data.algorithm} (${data.alignment_type})` },
                  { label: "Alignment ID", value: <span className="font-mono text-xs">{data.alignment_id}</span> },
                  { label: "Orientation", value: data.orientation },
                  { label: "Alignment length", value: int(data.alignment_length) },
                  { label: "Software version", value: data.software_version },
                  { label: "Created", value: data.created_at ?? "—" },
                ]}
              />

              {research && (
                <Panel title="Aligned strings" meta="Raw aligned sequences as returned by the platform">
                  <Scroller label="Raw aligned strings">
                    <pre className="max-h-72 overflow-auto rounded-lg bg-background p-3 text-[0.68rem] leading-5">{`A: ${data.aligned_sequence_a}\nB: ${data.aligned_sequence_b}`}</pre>
                  </Scroller>
                </Panel>
              )}
              {research && <AlignmentResearchDetails data={data} />}
            </>
          )}
        </>
      }
    />
  );
}

function AlignmentView({ a, b }: { a: string; b: string }) {
  const perLine = 60;
  const blocks: number[] = [];
  for (let i = 0; i < a.length; i += perLine) blocks.push(i);
  return (
    <div className="max-h-[420px] overflow-auto rounded-xl border border-border bg-muted/40 p-3 font-mono text-[0.72rem] leading-5">
      {blocks.map((start) => {
        const sliceA = a.slice(start, start + perLine);
        const sliceB = b.slice(start, start + perLine);
        const marks = sliceA.split("").map((ch, i) => (ch === sliceB[i] ? "|" : ch === "-" || sliceB[i] === "-" ? " " : ".")).join("");
        return (
          <div key={start} className="mb-3 whitespace-pre">
            <div className="flex gap-3"><span className="w-12 shrink-0 text-right text-muted-foreground">{start + 1}</span><span>{sliceA}</span></div>
            <div className="flex gap-3"><span className="w-12 shrink-0" /><span className="text-accent-foreground/60">{marks}</span></div>
            <div className="flex gap-3"><span className="w-12 shrink-0 text-right text-muted-foreground">{start + 1}</span><span>{sliceB}</span></div>
          </div>
        );
      })}
    </div>
  );
}

const MODES = ["Composition", "Alignment"] as const;
type Mode = (typeof MODES)[number];

function SequenceWorkspace() {
  const [mode, setMode] = useState<Mode>("Composition");
  const [research, setResearch] = useState(false);
  const [sequenceExport, setSequenceExport] = useState<ExportResult | undefined>();
  const [alignmentExport, setAlignmentExport] = useState<ExportResult | undefined>();
  const exports = useMemo<ExportPackage>(() => ({ ...(sequenceExport ? { sequence: sequenceExport } : {}), ...(alignmentExport ? { alignment: alignmentExport } : {}) }), [sequenceExport, alignmentExport]);
  return (
    <WorkspaceFrame
      active="/tools/sequence-analysis"
      index="01"
      title="Sequence Analysis & Alignment"
      description="Explore sequence composition, patterns, complexity and pairwise alignment using the platform's validated sequence services."
      modes={<ModeTabs modes={MODES} active={mode} onChange={setMode} />}
      toolbar={<div className="flex max-w-full flex-wrap items-center gap-3"><ResearchModeToggle on={research} onChange={setResearch} /><Tool1CompleteDownload results={exports} /></div>}
    >
      <div hidden={mode !== "Composition"}><AnalyzeMode research={research} onExport={setSequenceExport} /></div>
      <div hidden={mode !== "Alignment"}><AlignMode research={research} onExport={setAlignmentExport} /></div>
    </WorkspaceFrame>
  );
}

export const Route = createFileRoute("/tools/sequence-analysis")({
  head: () => ({ meta: [
    { title: "Sequence Analysis & Alignment — The Reading Frame" },
    { name: "description", content: "Validate nucleotide sequences, inspect composition and compute pairwise alignments in The Reading Frame." },
    { property: "og:title", content: "Sequence Analysis & Alignment — The Reading Frame" },
    { property: "og:description", content: "Validate nucleotide sequences, inspect composition and compute pairwise alignments." },
    { property: "og:type", content: "website" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: SequenceWorkspace,
});
