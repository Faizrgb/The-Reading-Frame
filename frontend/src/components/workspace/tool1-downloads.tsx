import { useEffect, useRef, useState } from "react";
import { Download, Loader2, Package, FileDown } from "lucide-react";
import { Button } from "@/components/ui/button";
import { DropdownMenu, DropdownMenuContent, DropdownMenuItem, DropdownMenuLabel, DropdownMenuSeparator, DropdownMenuTrigger } from "@/components/ui/dropdown-menu";
import { datasetsFor, fastaFor, type ExportPackage, type ExportResult } from "@/lib/tool1-export-data";
import { completeZip, csvFile, deliverFile, individualFile, type DownloadFile, type ExportFormat } from "@/lib/tool1-export-files";

function useDownload(source: unknown) {
  const [busy, setBusy] = useState(false);
  const [prepared, setPrepared] = useState<DownloadFile | null>(null);
  const [message, setMessage] = useState("");
  const latest = useRef(source);
  latest.current = source;
  useEffect(() => { setPrepared(null); setMessage(""); }, [source]);
  const prepare = async (generate: () => Promise<DownloadFile>) => {
    const started = source;
    setBusy(true); setMessage(""); setPrepared(null);
    try {
      const file = await generate();
      if (latest.current !== started) return;
      // A second explicit click preserves user activation for Safari and iOS,
      // even when PDF/ZIP generation takes several seconds.
      setPrepared(file);
    } catch (error) { if (latest.current === started) setMessage(error instanceof Error ? error.message : "Download preparation failed. Please retry."); }
    finally { setBusy(false); }
  };
  const save = async () => {
    if (!prepared) return;
    try { if (await deliverFile(prepared)) { setMessage("Download initiated."); setPrepared(null); } }
    catch { setMessage("The download could not start. Please retry."); }
  };
  const feedback = <>
    {prepared && <Button type="button" variant="outline" size="sm" className="h-auto min-h-9 max-w-full whitespace-normal break-all py-2" onClick={save}><FileDown className="shrink-0" /> Save {prepared.filename}</Button>}
    {message && <p role="status" className="max-w-full break-words text-xs text-muted-foreground">{message}</p>}
  </>;
  return { busy, prepare, feedback };
}

export function Tool1DownloadMenu({ result }: { result: ExportResult | undefined }) {
  const { busy, prepare, feedback } = useDownload(result);
  const datasets = result ? datasetsFor(result) : [];
  const formats: { format: ExportFormat; title: string }[] = [{ format: "pdf", title: "Download PDF Report" }, { format: "html", title: "Download HTML Report" }, { format: "json", title: "Download JSON Data" }, ...(result && fastaFor(result) ? [{ format: "fasta" as const, title: result.kind === "alignment" ? "Download FASTA Alignment" : "Download FASTA Sequence" }] : [])];
  return <div className="flex min-w-0 flex-wrap items-center gap-2 border-b border-border pb-3">
    <DropdownMenu><DropdownMenuTrigger asChild><Button type="button" variant="outline" size="sm" disabled={!result || busy}>{busy ? <Loader2 className="animate-spin motion-reduce:animate-none" /> : <Download />} Download results</Button></DropdownMenuTrigger>
      <DropdownMenuContent align="start" className="max-h-[70vh] max-w-[calc(100vw-2rem)] overflow-y-auto">
        {formats.map(({ format, title }) => <DropdownMenuItem key={format} onSelect={() => { if (result) void prepare(() => individualFile(result, format)); }}>{title}</DropdownMenuItem>)}
        <DropdownMenuItem onSelect={() => { if (result) void prepare(() => completeZip(result.kind === "alignment" ? { alignment: result } : { sequence: result })); }}>Download Complete ZIP</DropdownMenuItem>
        <DropdownMenuSeparator /><DropdownMenuLabel>Download CSV Data</DropdownMenuLabel>
        {datasets.map((dataset) => <DropdownMenuItem key={dataset.name} className="max-w-96 whitespace-normal break-words" onSelect={() => void prepare(() => Promise.resolve(csvFile(dataset)))}>{dataset.name.replace(/_/g, " ")}</DropdownMenuItem>)}
      </DropdownMenuContent>
    </DropdownMenu>{feedback}
  </div>;
}

export function Tool1CompleteDownload({ results }: { results: ExportPackage }) {
  const { busy, prepare, feedback } = useDownload(results);
  const included = [results.sequence && "Composition", results.alignment && "Alignment"].filter(Boolean).join(" + ");
  return <div className="flex min-w-0 flex-wrap items-center gap-2">
    <Button type="button" variant="outline" size="sm" className="h-auto min-h-9 max-w-full whitespace-normal py-1.5 text-left" disabled={!included || busy} onClick={() => void prepare(() => completeZip(results))}>{busy ? <Loader2 className="animate-spin motion-reduce:animate-none" /> : <Package />} Download Complete Tool 1 Results</Button>
    {included && <span className="text-xs text-muted-foreground">{included}</span>}{feedback}
  </div>;
}