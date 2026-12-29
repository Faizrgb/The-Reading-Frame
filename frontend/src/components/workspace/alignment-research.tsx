import { useState } from "react";
import type { AlignmentDifference, AlignmentPositionRow, PairwiseAlignmentResponse } from "@/lib/api";
import { Panel, Scroller, Tag, Td, Th } from "@/components/workspace/parts";

const dash = (v: unknown) => (v === null || v === undefined || v === "" ? <span className="text-muted-foreground">n/a</span> : String(v));

function eventTone(t?: string) {
  const s = (t ?? "").toUpperCase();
  if (s.includes("SUBST") || s === "MISMATCH") return "warn" as const;
  if (s.includes("MATCH")) return "good" as const;
  return "accent" as const;
}

function Differences({ title, rows }: { title: string; rows: AlignmentDifference[] | null | undefined }) {
  const list = rows ?? [];
  return (
    <Panel title={title} meta={`${list.length} event${list.length === 1 ? "" : "s"}`}>
      {list.length === 0 ? (
        <p className="text-sm text-muted-foreground">No difference records returned in this direction.</p>
      ) : (
        <Scroller label={title}>
          <table className="w-full min-w-[760px] border-collapse">
            <thead><tr><Th>Event</Th><Th align="right">Pos A</Th><Th align="right">Pos B</Th><Th>Ref (A)</Th><Th>Alt (B)</Th><Th>Notation</Th><Th align="right">Length</Th><Th>5′ context</Th><Th>3′ context</Th></tr></thead>
            <tbody>
              {list.map((d, i) => (
                <tr key={i}>
                  <Td><Tag tone={eventTone(d.event_type)}>{d.event_type ?? "n/a"}</Tag></Td>
                  <Td align="right">{dash(d.pos_a_1based)}</Td>
                  <Td align="right">{dash(d.pos_b_1based)}</Td>
                  <Td><span className="font-mono text-xs">{dash(d.ref_base_a)}</span></Td>
                  <Td><span className="font-mono text-xs">{dash(d.alt_base_b)}</span></Td>
                  <Td><span className="font-mono text-xs">{dash(d.mutation_notation)}</span></Td>
                  <Td align="right">{dash(d.length)}</Td>
                  <Td><span className="font-mono text-xs">{dash(d.context_5p)}</span></Td>
                  <Td><span className="font-mono text-xs">{dash(d.context_3p)}</span></Td>
                </tr>
              ))}
            </tbody>
          </table>
        </Scroller>
      )}
    </Panel>
  );
}

/** Regions are rendered from the keys the backend actually returns; no field names are assumed. */
function Regions({ title, rows }: { title: string; rows: Record<string, unknown>[] | null | undefined }) {
  const list = rows ?? [];
  const keys = Array.from(new Set(list.flatMap((r) => Object.keys(r))));
  return (
    <Panel title={title} meta={`${list.length} block${list.length === 1 ? "" : "s"}`}>
      {list.length === 0 ? (
        <p className="text-sm text-muted-foreground">No {title.toLowerCase()} returned for this alignment.</p>
      ) : (
        <Scroller label={title}>
          <table className="w-full min-w-[560px] border-collapse">
            <thead><tr>{keys.map((k) => <Th key={k}>{k.replace(/_/g, " ")}</Th>)}</tr></thead>
            <tbody>
              {list.map((r, i) => (
                <tr key={i}>{keys.map((k) => <Td key={k}><span className="font-mono text-xs break-all">{dash(typeof r[k] === "object" && r[k] !== null ? JSON.stringify(r[k]) : r[k])}</span></Td>)}</tr>
              ))}
            </tbody>
          </table>
        </Scroller>
      )}
    </Panel>
  );
}

const PAGE = 50;

function PositionMap({ rows }: { rows: AlignmentPositionRow[] | null | undefined }) {
  const list = rows ?? [];
  const [page, setPage] = useState(0);
  const pages = Math.max(1, Math.ceil(list.length / PAGE));
  const p = Math.min(page, pages - 1);
  const slice = list.slice(p * PAGE, p * PAGE + PAGE);
  return (
    <Panel title="Position / coordinate mapping" meta={`${list.length} alignment columns · gaps shown as "-" with no sequence coordinate`}>
      {list.length === 0 ? (
        <p className="text-sm text-muted-foreground">No position map returned.</p>
      ) : (
        <>
          <Scroller label="Position map">
            <table className="w-full min-w-[720px] border-collapse">
              <thead><tr><Th align="right">Column (0-based)</Th><Th align="right">Alignment pos (1-based)</Th><Th align="right">Seq A (1-based)</Th><Th align="right">Seq B (1-based)</Th><Th align="right">Seq A (0-based)</Th><Th align="right">Seq B (0-based)</Th><Th>Base A</Th><Th>Base B</Th><Th>Column type</Th></tr></thead>
              <tbody>
                {slice.map((r, i) => (
                  <tr key={r.column_index_0based ?? i}>
                    <Td align="right">{dash(r.column_index_0based)}</Td>
                    <Td align="right">{dash(r.alignment_position_1based)}</Td>
                    <Td align="right">{dash(r.seq_a_pos_1based)}</Td>
                    <Td align="right">{dash(r.seq_b_pos_1based)}</Td>
                    <Td align="right">{dash(r.seq_a_pos_0based)}</Td>
                    <Td align="right">{dash(r.seq_b_pos_0based)}</Td>
                    <Td><span className="font-mono text-xs">{dash(r.base_a)}</span></Td>
                    <Td><span className="font-mono text-xs">{dash(r.base_b)}</span></Td>
                    <Td><Tag tone={eventTone(r.column_type)}>{r.column_type ?? "n/a"}</Tag></Td>
                  </tr>
                ))}
              </tbody>
            </table>
          </Scroller>
          {pages > 1 && (
            <div className="mt-3 flex items-center justify-between gap-3 text-xs text-muted-foreground">
              <span>Columns {p * PAGE + 1}–{Math.min(list.length, (p + 1) * PAGE)} of {list.length}</span>
              <div className="flex gap-2">
                <button type="button" className="rounded-full border border-border px-3 py-1 disabled:opacity-40" disabled={p === 0} onClick={() => setPage(p - 1)}>Previous</button>
                <span className="self-center">Page {p + 1} / {pages}</span>
                <button type="button" className="rounded-full border border-border px-3 py-1 disabled:opacity-40" disabled={p >= pages - 1} onClick={() => setPage(p + 1)}>Next</button>
              </div>
            </div>
          )}
        </>
      )}
    </Panel>
  );
}

export function AlignmentResearchDetails({ data }: { data: PairwiseAlignmentResponse }) {
  const rc = data.reverse_complement_comparison;
  return (
    <>
      <Differences title="Differences, A → B" rows={data.differences_a_to_b} />
      <Differences title="Differences, B → A" rows={data.differences_b_to_a} />
      <Regions title="Conserved regions" rows={data.conserved_regions} />
      <Regions title="Variable regions" rows={data.variable_regions} />
      <PositionMap key={data.alignment_id} rows={data.position_map} />
      {rc && typeof rc === "object" && (
        <Panel title="Reverse-complement comparison" meta="As returned by the platform">
          <dl className="grid gap-3 sm:grid-cols-3 text-sm">
            <div><dt className="text-xs text-muted-foreground">Forward score</dt><dd>{dash(rc["forward_score"])}</dd></div>
            <div><dt className="text-xs text-muted-foreground">Reverse score</dt><dd>{dash(rc["reverse_score"])}</dd></div>
            <div><dt className="text-xs text-muted-foreground">Best orientation</dt><dd>{dash(rc["best_orientation"])}</dd></div>
          </dl>
        </Panel>
      )}
    </>
  );
}
