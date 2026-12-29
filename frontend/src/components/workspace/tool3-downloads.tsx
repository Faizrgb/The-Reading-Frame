import { useEffect, useRef, useState } from "react";
import { Download, FileDown, Loader2 } from "lucide-react";
import { Button } from "@/components/ui/button";
import { DropdownMenu, DropdownMenuContent, DropdownMenuItem, DropdownMenuLabel, DropdownMenuSeparator, DropdownMenuTrigger } from "@/components/ui/dropdown-menu";
import { datasetName, tool3Datasets, tool3Fasta, type Tool3Export } from "@/lib/tool3-export-data";
import { csvFile, deliverFile, tool3File, tool3Zip } from "@/lib/tool3-export-files";
import type { DownloadFile, ExportFormat } from "@/lib/tool1-export-files";

/** Same prepare-then-save pattern and styling as Tools 1 and 2. */
export function Tool3DownloadMenu({ result, fingerprint }: { result: Tool3Export | undefined; fingerprint: string }) {
  const [busy, setBusy] = useState(false);
  const [prepared, setPrepared] = useState<DownloadFile | null>(null);
  const [message, setMessage] = useState("");
  const latest = useRef({ result, fingerprint });
  latest.current = { result, fingerprint };
  useEffect(() => { setPrepared(null); setMessage(""); }, [result, fingerprint]);
  const current = (started: Tool3Export | undefined, key: string) => latest.current.result === started && latest.current.fingerprint === key;
  const prepare = async (generate: () => Promise<DownloadFile>) => {
    const started = result, key = fingerprint;
    setBusy(true); setMessage(""); setPrepared(null);
    try { const file = await generate(); if (current(started, key)) setPrepared(file); }
    catch (error) { if (current(started, key)) setMessage(error instanceof Error ? error.message : "Export preparation failed. Please retry."); }
    finally { setBusy(false); }
  };
  const save = async () => {
    if (!prepared || !result) return;
    try { if (await deliverFile(prepared)) { setMessage("Download initiated."); setPrepared(null); } }
    catch { setMessage("The download could not start. Please retry."); }
  };
  const tables = result ? tool3Datasets(result) : [];
  const formats: { format: ExportFormat; title: string }[] = [
    { format: "pdf", title: "PDF Report" }, { format: "html", title: "HTML Report" }, { format: "json", title: "Complete JSON Data" },
    ...(result && tool3Fasta(result) ? [{ format: "fasta" as const, title: "Protein FASTA" }] : []),
  ];
  return <div className="flex min-w-0 flex-wrap items-center gap-2 pb-1">
    <DropdownMenu><DropdownMenuTrigger asChild><Button type="button" variant="outline" size="sm" disabled={!result || busy}>{busy ? <Loader2 className="animate-spin motion-reduce:animate-none" /> : <Download />} {busy ? "Preparing export…" : "Export Results"}</Button></DropdownMenuTrigger>
      <DropdownMenuContent align="start" side="bottom" collisionPadding={12} className="max-h-[min(70vh,var(--radix-dropdown-menu-content-available-height))] max-w-[calc(100vw-2rem)] overflow-y-auto">
        {formats.map(({ format, title }) => <DropdownMenuItem key={format} onSelect={() => { if (result) void prepare(() => tool3File(result, format)); }}>{title}</DropdownMenuItem>)}
        <DropdownMenuSeparator />
        <DropdownMenuItem onSelect={() => { if (result) void prepare(() => tool3Zip(result)); }}>Complete Results ZIP</DropdownMenuItem>
        {result && tables.length > 0 && <><DropdownMenuSeparator /><DropdownMenuLabel>CSV Tables</DropdownMenuLabel>
          {tables.map((table) => <DropdownMenuItem key={table.name} className="max-w-96 whitespace-normal break-words" onSelect={() => void prepare(() => Promise.resolve(csvFile(table)))}>{datasetName(result, table.name)}</DropdownMenuItem>)}
        </>}
      </DropdownMenuContent>
    </DropdownMenu>
    {prepared && result && <Button type="button" variant="outline" size="sm" className="h-auto min-h-9 max-w-full whitespace-normal break-all py-2" onClick={save}><FileDown className="shrink-0" />Save {prepared.filename}</Button>}
    {message && <p role="status" className="max-w-full break-words text-xs text-muted-foreground">{message}</p>}
  </div>;
}
