import { useState, type ReactNode } from "react";
import { ChevronLeft, ChevronRight, type LucideIcon } from "lucide-react";
import { AccordionContent, AccordionItem, AccordionTrigger } from "@/components/ui/accordion";
import { Button } from "@/components/ui/button";
import { Td, Th } from "@/components/workspace/parts";
import "./advanced-results.css";

export function AdvancedDetail({ title, summary, icon: Icon, children }: {
  title: string; summary?: string | undefined; icon: LucideIcon; children: ReactNode;
}) {
  return (
    <AccordionItem value={title} className="advanced-detail overflow-hidden rounded-lg border border-border bg-card/80">
      <AccordionTrigger className="gap-3 px-4 py-3 hover:no-underline hover:bg-muted/40 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-inset focus-visible:ring-ring motion-reduce:transition-none">
        <span className="flex min-w-0 flex-1 items-center gap-3">
          <Icon className="size-4 shrink-0 text-primary" aria-hidden="true" />
          <span className="min-w-0">
            <span className="block font-display text-sm font-semibold">{title}</span>
            {summary && <span className="mt-1 block text-xs font-normal leading-5 text-muted-foreground">{summary}</span>}
          </span>
        </span>
      </AccordionTrigger>
      <AccordionContent className="space-y-4 border-t border-border px-4 pb-4 pt-4">{children}</AccordionContent>
    </AccordionItem>
  );
}

const PAGE_SIZE = 25;

export function AdvancedTable({ label, heads, rows, empty }: {
  label: string; heads: string[]; rows: ReactNode[][]; empty: string;
}) {
  const [requestedPage, setPage] = useState(0);
  const pageCount = Math.ceil(rows.length / PAGE_SIZE);
  const page = Math.min(requestedPage, Math.max(0, pageCount - 1));
  if (!rows.length) return <p className="text-sm text-muted-foreground">{empty}</p>;
  return (
    <div className="min-w-0 space-y-2">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <h4 className="text-xs font-semibold text-foreground">{label}</h4>
        <span className="text-xs tabular-nums text-muted-foreground">{rows.length.toLocaleString()} records</span>
      </div>
      <div role="region" aria-label={label} tabIndex={0} className="advanced-table max-h-80 overflow-auto rounded-lg border border-border focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring">
        <table className="w-full min-w-[520px] border-collapse">
          <thead><tr>{heads.map((h) => <Th key={h}>{h}</Th>)}</tr></thead>
          <tbody>{rows.slice(page * PAGE_SIZE, (page + 1) * PAGE_SIZE).map((row, i) => (
            <tr key={page * PAGE_SIZE + i} className="transition-colors hover:bg-muted/30 motion-reduce:transition-none">
              {row.map((cell, j) => <Td key={j} className="align-top text-xs tabular-nums"><div className="max-h-32 min-w-12 max-w-80 overflow-auto whitespace-normal break-words" tabIndex={0}>{cell ?? "Not reported"}</div></Td>)}
            </tr>
          ))}</tbody>
        </table>
      </div>
      {pageCount > 1 && (
        <div className="flex flex-wrap items-center justify-between gap-2">
          <p role="status" className="text-xs tabular-nums text-muted-foreground">{page * PAGE_SIZE + 1}–{Math.min((page + 1) * PAGE_SIZE, rows.length)} of {rows.length.toLocaleString()}</p>
          <div className="flex items-center gap-2">
            <Button type="button" variant="outline" size="icon" aria-label={`Previous page of ${label}`} disabled={page === 0} onClick={() => setPage(page - 1)}><ChevronLeft /></Button>
            <label className="flex items-center gap-1 text-xs text-muted-foreground">Page
              <select aria-label={`Page of ${label}`} value={page} onChange={(e) => setPage(Number(e.target.value))} className="h-9 rounded-md border border-input bg-background px-2 text-foreground focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring">
                {Array.from({ length: pageCount }, (_, i) => <option key={i} value={i}>{i + 1}</option>)}
              </select>
              / {pageCount}
            </label>
            <Button type="button" variant="outline" size="icon" aria-label={`Next page of ${label}`} disabled={page === pageCount - 1} onClick={() => setPage(page + 1)}><ChevronRight /></Button>
          </div>
        </div>
      )}
    </div>
  );
}