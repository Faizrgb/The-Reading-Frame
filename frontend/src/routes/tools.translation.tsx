import { createFileRoute, useNavigate } from "@tanstack/react-router";
import { useMutation, useQuery } from "@tanstack/react-query";
import { useEffect, useState } from "react";
import { ArrowUpRight } from "lucide-react";

import { WorkspaceFrame } from "@/components/workspace/workspace-frame";
import { Accordion } from "@/components/ui/accordion";
import { Button } from "@/components/ui/button";
import { AdvancedDetail } from "@/components/workspace/advanced-result-ui";
import { Tool2DownloadMenu } from "@/components/workspace/tool2-downloads";
import { Dna, Layers } from "lucide-react";
import { AdvancedTranslationResults } from "@/components/workspace/advanced-translation";
import {
  CopyButton, EmptyState, ExampleButton, Field, FileDrop, Notice, Panel, RunButton,
  Scroller, SelectInput, SequenceBlock, Stat, StatGrid, Tag, Td, TextArea, TextInput, Th, WorkLayout,
  handoff, int, nucleotideHandoff,
} from "@/components/workspace/parts";
import {
  AbsentValue, Disclosure, Provenance, ResearchModeToggle, ResultFooter, ResultSkeleton, StatusBadge,
} from "@/components/workspace/status";
import { ApiError, api, type ORFResult } from "@/lib/api";
import { isCurrentTranslation, requestTranslation, translationFingerprint, type TranslationSubmission } from "@/lib/translation-request";

const EXAMPLE = ">example_cds\nATGGCGACCTTAGCAGAATTGCTGAAGCAAGCCAAAGATTTAGCCGAAGCGTTAGGTAAA\nTTTGAAGATTTAGCGCATTTAGAAGCGCTGAATTATCGCGAAGCGTTAGCGAAAGGTTAA";

function TranslationWorkspace() {
  const navigate = useNavigate();
  const [text, setText] = useState("");
  const [code, setCode] = useState("1");
  const [minOrf, setMinOrf] = useState("30");
  const [openFrame, setOpenFrame] = useState<number | null>(null);
  const [openSections, setOpenSections] = useState<string[]>([]);
  const [research, setResearch] = useState(false);

  useEffect(() => {
    const incoming = nucleotideHandoff.take();
    if (incoming) setText(incoming.sequence);
  }, []);

  const codes = useQuery({ queryKey: ["genetic-codes"], queryFn: api.geneticCodes, staleTime: Infinity, retry: false });
  const submission: TranslationSubmission = {
    body: { sequence_text: text, genetic_code_id: Number(code), min_orf_length_aa: Number(minOrf) },
    research,
  };
  const run = useMutation({
    mutationFn: (submitted: TranslationSubmission) => requestTranslation(submitted),
  });
  const current = isCurrentTranslation(submission, run.variables);
  const result = current && run.isSuccess ? run.data : undefined;
  const data = result?.kind === "baseline" ? result.payload : undefined;
  const pending = current && run.isPending;
  const failed = current && run.isError;

  const sendToProtein = (orf: ORFResult) => {
    handoff.set({ sequence: orf.protein_sequence, label: `ORF ${orf.orf_id.slice(0, 8)} (frame ${orf.frame})`, orfId: orf.orf_id });
    navigate({ to: "/tools/protein-analysis" });
  };

  return (
    <WorkspaceFrame
      active="/tools/translation"
      index="02"
      title="DNA → Protein Translation"
      description="Translate coding sequences across all six reading frames, inspect frame-level output and investigate open reading frames."
      toolbar={<ResearchModeToggle on={research} onChange={setResearch} />}
    >
      <WorkLayout
        input={
          <Panel title="Translation input">
            <form
              className="space-y-4"
              onSubmit={(event) => {
                event.preventDefault();
                if (text.trim()) { setOpenFrame(null); setOpenSections([]); run.mutate(submission); }
              }}
            >
              <Field label="Nucleotide sequence" hint="Raw sequence or FASTA.">
                <TextArea value={text} onChange={(e) => setText(e.target.value)} placeholder=">sequence_id&#10;ATGCGT..." aria-label="Nucleotide sequence" required />
              </Field>
              <FileDrop onText={setText} />
              <Field label="Genetic code" hint={codes.isError ? "Code list unavailable; the platform default (table 1) is used." : "NCBI translation tables provided by the platform."}>
                <SelectInput value={code} onChange={(e) => setCode(e.target.value)} disabled={codes.isLoading}>
                  {codes.data?.length
                    ? codes.data.map((c, i) => {
                        const id = String(c['id'] ?? c['code_id'] ?? c['table_id'] ?? i + 1);
                        const name = String(c['name'] ?? c['display_name'] ?? `Table ${id}`);
                        return <option key={`${id}-${i}`} value={id}>{id} — {name}</option>;
                      })
                    : <option value="1">1 — Standard</option>}
                </SelectInput>
              </Field>
              <Field label="Minimum ORF length (aa)">
                <TextInput type="number" min={1} max={10000} value={minOrf} onChange={(e) => setMinOrf(e.target.value)} />
              </Field>
              <div className="flex flex-wrap gap-2">
                <ExampleButton onClick={() => setText(EXAMPLE)}>Load example</ExampleButton>
                <ExampleButton onClick={() => { setText(""); run.reset(); }}>Clear</ExampleButton>
              </div>
              <RunButton pending={pending} disabled={!text.trim() || run.isPending}>Translate sequence</RunButton>
            </form>
          </Panel>
        }
        results={
          <>
            <Tool2DownloadMenu result={result} fingerprint={translationFingerprint(submission)} />
            {failed && <Notice tone="error" title={(run.error as ApiError).message} />}
            {pending && <ResultSkeleton label={research ? "Running advanced translation…" : "Translating all six reading frames…"} />}
            {!pending && !result && !failed && (
              <EmptyState>No translation has been run yet. Submit a nucleotide sequence to see six-frame translation and the open reading frames the platform identifies.</EmptyState>
            )}
            {result?.kind === "advanced" && (
              <AdvancedTranslationResults key={translationFingerprint(submission)} data={result.payload} />
            )}
            {data && (
              <>
                <Panel
                  title="Translation summary"
                  meta={`${data.genetic_code_name} · translation ${data.translation_id}`}
                  action={<StatusBadge kind="success" label="calculated" />}
                >
                  <StatGrid>
                    <Stat label="Sequence length" value={int(data.sequence_length)} note="nucleotides" />
                    <Stat label="Frames translated" value={int(data.frames.length)} note="three forward, three reverse" />
                    <Stat label="ORFs found" value={int(data.orf_count)} note={`≥ ${data.min_orf_length_aa} aa`} />
                    <Stat label="Genetic code" value={data.genetic_code_id} note={data.genetic_code_name} />
                  </StatGrid>
                  <ResultFooter
                    method="Deterministic codon-by-codon translation of all six frames using the selected NCBI translation table; ORFs are start-to-stop candidates above the length threshold."
                    interpretation="Read frames for raw translation and ORFs for coding candidates. The genetic code you choose changes both."
                    limitations="No splicing, frameshift or RNA-editing model is applied, and an ORF is a calculated candidate, not a gene."
                  />
                </Panel>
                <Accordion type="multiple" value={openSections} onValueChange={setOpenSections} className="space-y-3">
                <div id="translation-frames" className="scroll-mt-28">
                <AdvancedDetail title="Reading Frames" icon={Layers} summary="Three forward, three reverse">
                  <div className="space-y-3">
                    {data.frames.map((frame) => {
                      const open = openFrame === frame.frame;
                      return (
                        <div key={`${frame.strand}-${frame.frame}`} className="rounded-xl border border-border bg-card/60">
                          <Button
                            variant="ghost"
                            type="button"
                            aria-expanded={open}
                            onClick={() => setOpenFrame(open ? null : frame.frame)}
                            className="flex h-auto w-full flex-wrap items-center justify-between gap-3 whitespace-normal px-4 py-3 text-left focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
                          >
                            <span className="flex items-center gap-3">
                              <Tag tone={frame.strand === "+" || frame.strand.toLowerCase().startsWith("f") ? "accent" : "neutral"}>
                                Frame {frame.frame}
                              </Tag>
                              <span className="text-xs text-muted-foreground">strand {frame.strand} · offset {frame.frame_offset}</span>
                            </span>
                            <span className="text-xs text-muted-foreground tabular-nums">
                              {int(frame.length_aa)} aa · {int(frame.stop_codon_count)} stop codons
                            </span>
                          </Button>
                          {open && (
                            <div className="border-t border-border p-4">
                              <div className="mb-3 flex justify-end"><CopyButton value={frame.protein_sequence} label="Copy protein" /></div>
                              <SequenceBlock sequence={frame.protein_sequence} />
                            </div>
                          )}
                        </div>
                      );
                    })}
                  </div>
                  <ResultFooter
                    method="Each frame is translated from its own offset; stop codons are counted from the selected translation table."
                    interpretation="A frame crowded with stop codons is unlikely to be coding across its length."
                    limitations="Frame translation says nothing about which frame is actually used biologically."
                  />
                </AdvancedDetail>
                </div>
                <div id="translation-orfs" className="scroll-mt-28">
                <AdvancedDetail title="ORF Analysis" icon={Dna} summary={`${data.orf_count} candidate${data.orf_count === 1 ? "" : "s"} at ≥ ${data.min_orf_length_aa} aa`}>
                  {data.orfs.length === 0 ? (
                    <AbsentValue kind="not-reported" reason={`No open reading frame met the ${data.min_orf_length_aa} aa minimum. Lower the threshold to widen the search.`} />
                  ) : (
                    <Scroller label="Open reading frames">
                      <table className="w-full min-w-[760px] border-collapse">
                        <thead>
                          <tr><Th>Frame</Th><Th>Strand</Th><Th align="right">Start</Th><Th align="right">End</Th><Th align="right">Length (nt)</Th><Th align="right">Length (aa)</Th><Th>Start codon</Th><Th>Stop</Th><Th>Protein</Th></tr>
                        </thead>
                        <tbody>
                          {data.orfs.map((orf) => (
                            <tr key={orf.orf_id} className="hover:bg-muted/40">
                              <Td>{orf.frame}</Td>
                              <Td>{orf.strand}</Td>
                              <Td align="right">{int(orf.nt_start)}</Td>
                              <Td align="right">{int(orf.nt_end)}</Td>
                              <Td align="right">{int(orf.nt_length)}</Td>
                              <Td align="right">{int(orf.aa_length)}</Td>
                              <Td><span className="font-mono text-xs">{orf.start_codon ?? "—"}</span></Td>
                              <Td>{orf.has_stop ? <span className="font-mono text-xs">{orf.stop_codon ?? "yes"}</span> : <Tag tone="warn">none</Tag>}</Td>
                              <Td>
                                <Button
                                  variant="link"
                                  type="button"
                                  onClick={() => sendToProtein(orf)}
                                  className="inline-flex h-auto items-center gap-1 p-0 text-xs font-semibold uppercase tracking-[0.1em] text-foreground underline decoration-accent decoration-2 underline-offset-4 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
                                >
                                  Characterize <ArrowUpRight className="size-3" aria-hidden="true" />
                                </Button>
                              </Td>
                            </tr>
                          ))}
                        </tbody>
                      </table>
                    </Scroller>
                  )}
                  <ResultFooter
                    method="Start-to-stop candidates enumerated per frame and filtered by the minimum amino acid length you set."
                    interpretation="Characterize sends an ORF translation to the protein workspace; this is optional and under your control."
                    limitations="An ORF is not a gene, carries no statistical support, and a candidate without a stop may be truncated by the sequence end."
                  />
                </AdvancedDetail>
                </div>
                </Accordion>

                <Disclosure summary="Reverse complement">
                  <div className="mb-3 flex justify-end"><CopyButton value={data.reverse_complement} /></div>
                  <SequenceBlock sequence={data.reverse_complement} />
                </Disclosure>
                <Disclosure summary="Raw API Response"><pre tabIndex={0} aria-label="Baseline translation JSON" className="max-h-96 max-w-full overflow-auto whitespace-pre-wrap break-words rounded-lg bg-background p-3 font-mono text-xs leading-5">{JSON.stringify(data, null, 2)}</pre></Disclosure>

                <Provenance
                  rows={[
                    { label: "Method", value: "Six-frame translation and ORF candidate detection" },
                    { label: "Translation ID", value: <span className="font-mono text-xs">{data.translation_id}</span> },
                    { label: "Sequence ID", value: <span className="font-mono text-xs">{data.sequence_id}</span> },
                    { label: "Genetic code", value: `${data.genetic_code_id} — ${data.genetic_code_name}` },
                    { label: "Minimum ORF length", value: `${data.min_orf_length_aa} aa` },
                    { label: "Sequence length", value: `${int(data.sequence_length)} nt` },
                  ]}
                />

              </>
            )}
          </>
        }
      />
    </WorkspaceFrame>
  );
}

export const Route = createFileRoute("/tools/translation")({
  head: () => ({ meta: [
    { title: "DNA to Protein Translation — The Reading Frame" },
    { name: "description", content: "Translate coding sequences, inspect all six reading frames and investigate ORFs in The Reading Frame." },
    { property: "og:title", content: "DNA to Protein Translation — The Reading Frame" },
    { property: "og:description", content: "Translate coding sequences, inspect reading frames and investigate ORFs." },
    { property: "og:type", content: "website" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: TranslationWorkspace,
});
