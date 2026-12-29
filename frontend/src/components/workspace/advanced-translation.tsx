import { useState } from "react";
import { Activity, Dna, GitCompareArrows, Layers, Map, Network, Search, TableProperties } from "lucide-react";
import { Accordion } from "@/components/ui/accordion";
import { AdvancedDetail, AdvancedTable } from "@/components/workspace/advanced-result-ui";
import { Panel, Stat, StatGrid, TextInput } from "@/components/workspace/parts";
import { Disclosure } from "@/components/workspace/status";
import { hasComparison, isResultObject, resultColumns, resultLabel, resultRows, searchCodons } from "@/lib/translation-presentation";
import type { AdvancedTranslateResponse } from "@/lib/api";

/** Keep every returned field accessible; labels do not imply a guaranteed API schema. */
function Value({ value }: { value: unknown }) {
  if (value === null || value === undefined) return <span className="text-muted-foreground">Not reported</span>;
  if (typeof value === "boolean") return <span>{value ? "Yes" : "No"}</span>;
  if (Array.isArray(value) || isResultObject(value)) return <Disclosure summary="Details"><ReturnedData value={value} label="Returned details" /></Disclosure>;
  return <span className="whitespace-pre-wrap break-words">{String(value)}</span>;
}

function DataTable({ value, label, searchable = false }: { value: unknown; label: string; searchable?: boolean }) {
  const [query, setQuery] = useState("");
  const source = resultRows(value);
  const allColumns = resultColumns(source);
  const preferred = label === "ORFs" || label === "All ORFs" ? ["orf_id", "status", "frame", "strand", "nt_start", "nt_end", "nt_length", "aa_length", "molecular_weight_da", "isoelectric_point_pi", "gc_percent", "gc1_percent", "gc2_percent", "gc3_percent", "ambiguous_codon_count", "internal_stop_count"] : [];
  const columns = [...preferred.filter((key) => allColumns.includes(key)), ...allColumns.filter((key) => !preferred.includes(key))];
  const rows = searchable ? searchCodons(source, query) : source;
  return <div className="min-w-0 space-y-3">
    {searchable && <label className="relative block max-w-sm">
      <Search className="pointer-events-none absolute left-3 top-3 size-4 text-muted-foreground" aria-hidden="true" />
      <TextInput type="search" aria-label="Search codon usage" placeholder="Codon or amino acid" value={query} onChange={(e) => setQuery(e.target.value)} className="pl-9" />
    </label>}
    <AdvancedTable key={query} label={label} heads={columns.map(resultLabel)}
      rows={rows.map((row) => columns.map((column) => <Value value={row[column]} />))}
      empty={Array.isArray(value) ? (source.length ? "No matching codons." : "No records returned.") : "Not reported."} />
  </div>;
}

function ReturnedData({ value, label }: { value: unknown; label: string }) {
  if (Array.isArray(value)) return <DataTable value={value} label={label} />;
  if (!isResultObject(value)) return <Value value={value} />;
  return <dl className="min-w-0 divide-y divide-border">
    {Object.entries(value).map(([key, entry]) => <div key={key} className="min-w-0 py-2">
      {Array.isArray(entry) || isResultObject(entry) ? <Disclosure summary={resultLabel(key)}><ReturnedData value={entry} label={resultLabel(key)} /></Disclosure> :
        <div className="grid gap-1 sm:grid-cols-[minmax(0,180px)_minmax(0,1fr)]"><dt className="text-xs text-muted-foreground">{resultLabel(key)}</dt><dd className="min-w-0 break-words text-sm"><Value value={entry} /></dd></div>}
    </div>)}
  </dl>;
}

function FrameGroups({ value, label }: { value: unknown; label: string }) {
  if (Array.isArray(value)) return <div className="space-y-2">{value.map((entry, index) =>
    <Disclosure key={index} summary={isResultObject(entry) ? `Frame ${String(entry['frame'] ?? 'not reported')} · strand ${String(entry['strand'] ?? 'not reported')}` : `Record ${index + 1}`}>
      <ReturnedData value={entry} label={label} />
    </Disclosure>)}{!value.length && <p className="text-sm text-muted-foreground">No records returned.</p>}</div>;
  if (isResultObject(value)) return <div className="space-y-2">{Object.entries(value).map(([frame, entries]) =>
    <Disclosure key={frame} summary={`Frame ${frame}`}><ReturnedData value={entries} label={`${label} · frame ${frame}`} /></Disclosure>)}</div>;
  return <Value value={value} />;
}

export function AdvancedTranslationResults({ data }: { data: AdvancedTranslateResponse }) {
  const [openSections, setOpenSections] = useState<string[]>([]);
  const fields = ["orf_count", "complete_orf_count", "longest_orf_aa", "mean_orf_aa_length"];
  const usageKeys = ["codon_usage", "codon_usage_analysis"].filter((key) => key in data);
  const visibleSources = (keys: string[]) => keys.filter((key) => key in data);
  const comparison = visibleSources(["multi_code_comparison", "genetic_code_comparison"]).some((key) => hasComparison(data[key]));
  const sections = [
    { title: "Reading Frames", id: "translation-frames" },
    { title: "ORF Analysis", id: "translation-orfs" },
    { title: "ORF Relationships", id: "translation-relationships" },
    { title: "Six-Frame Landscape", id: "translation-landscape" },
    { title: "GC Density", id: "translation-gc" },
    { title: "Codon Usage", id: "translation-codons" },
    { title: "Coordinate Maps", id: "translation-maps" },
    ...(comparison ? [{ title: "Genetic Code Comparison", id: "translation-comparison" }] : []),
  ];
  const sectionProps = (title: string) => ({ id: sections.find((section) => section.title === title)?.id, className: "scroll-mt-28" });
  return <div className="min-w-0 space-y-3">
    <Panel title="Translation Summary">
      <StatGrid>{fields.filter((key) => key in data).map((key) => <Stat key={key} label={resultLabel(key)} value={<Value value={data[key]} />} />)}</StatGrid>
      <Disclosure summary="Translation metadata"><ReturnedData label="Translation metadata" value={Object.fromEntries(Object.entries(data).filter(([key, value]) => !fields.includes(key) && key !== "multi_code_comparison" && key !== "genetic_code_comparison" && !Array.isArray(value) && !isResultObject(value)))} /></Disclosure>
    </Panel>
    <Accordion type="multiple" value={openSections} onValueChange={setOpenSections} className="space-y-2">
      <div {...sectionProps("Reading Frames")}><AdvancedDetail title="Reading Frames" icon={Layers}><FrameGroups value={data['frames']} label="Reading frames" /></AdvancedDetail></div>
      <div {...sectionProps("ORF Analysis")}><AdvancedDetail title="ORF Analysis" icon={Dna}>
        {visibleSources(["orfs", "all_orfs"]).map((key) => key === "orfs" ? <DataTable key={key} value={data[key]} label="ORFs" /> : <Disclosure key={key} summary="All ORFs"><DataTable value={data[key]} label="All ORFs" /></Disclosure>)}
        {!("orfs" in data) && !("all_orfs" in data) && <Value value={undefined} />}
      </AdvancedDetail></div>
      <div {...sectionProps("ORF Relationships")}><AdvancedDetail title="ORF Relationships" icon={Network}><DataTable value={data['orf_overlaps']} label="ORF overlaps and nesting" /></AdvancedDetail></div>
      <div {...sectionProps("Six-Frame Landscape")}><AdvancedDetail title="Six-Frame Landscape" icon={Activity}>
        {visibleSources(["landscape_tracks", "six_frame_tracks"]).map((key) => <Disclosure key={key} summary={resultLabel(key)} defaultOpen={key === "landscape_tracks"}><FrameGroups value={data[key]} label={resultLabel(key)} /></Disclosure>)}
        {!("landscape_tracks" in data) && !("six_frame_tracks" in data) && <Value value={undefined} />}
      </AdvancedDetail></div>
      <div {...sectionProps("GC Density")}><AdvancedDetail title="GC Density" icon={Activity}>
        {visibleSources(["gc_density_bins", "binned_gc_density"]).map((key) => <div key={key} className="mb-4"><DataTable value={data[key]} label={resultLabel(key)} /></div>)}
        {!("gc_density_bins" in data) && !("binned_gc_density" in data) && <Value value={undefined} />}
      </AdvancedDetail></div>
      <div {...sectionProps("Codon Usage")}><AdvancedDetail title="Codon Usage" icon={TableProperties}>
        {usageKeys.map((key) => {
          const usage = data[key];
          return <Disclosure key={key} summary={resultLabel(key)} defaultOpen={key === usageKeys[0]}>
            {isResultObject(usage) ? <>
              <ReturnedData label="Codon usage metrics" value={Object.fromEntries(Object.entries(usage).filter(([name]) => name !== "codons" && name !== "codon_entries"))} />
              {["codons", "codon_entries"].filter((name) => name in usage).map((name) => <Disclosure key={name} summary={resultLabel(name)} defaultOpen={name === "codons"}><DataTable value={usage[name]} label={`${resultLabel(key)} · ${resultLabel(name)}`} searchable /></Disclosure>)}
            </> : <ReturnedData value={usage} label={resultLabel(key)} />}
          </Disclosure>;
        })}
        {!usageKeys.length && <Value value={undefined} />}
      </AdvancedDetail></div>
      <div {...sectionProps("Coordinate Maps")}><AdvancedDetail title="Coordinate Maps" icon={Map}><FrameGroups value={data['coordinate_maps']} label="Coordinate maps" /></AdvancedDetail></div>
      {comparison && <div {...sectionProps("Genetic Code Comparison")}><AdvancedDetail title="Genetic Code Comparison" icon={GitCompareArrows}>
        {visibleSources(["multi_code_comparison", "genetic_code_comparison"]).filter((key) => hasComparison(data[key])).map((key) => <Disclosure key={key} summary={resultLabel(key)} defaultOpen><ReturnedData value={data[key]} label={resultLabel(key)} /></Disclosure>)}
      </AdvancedDetail></div>}
    </Accordion>
    <Disclosure summary="Raw API Response"><pre tabIndex={0} aria-label="Advanced translation JSON" className="max-h-96 max-w-full overflow-auto whitespace-pre-wrap break-words rounded-lg bg-background p-3 font-mono text-xs leading-5">{JSON.stringify(data, null, 2)}</pre></Disclosure>
  </div>;
}