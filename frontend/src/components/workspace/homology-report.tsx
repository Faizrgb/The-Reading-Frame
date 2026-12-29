import { Disclosure } from "./status";
import { KeyValues, Notice, Scroller } from "./parts";
import type { HomologyV2AlignmentEvaluation, HomologyV2Report } from "@/lib/api";
import { alignmentKind, reportLabel, reportObject, reportValue } from "@/lib/homology-v2";
import { homologySequenceDiscrepancies } from "@/lib/homology-report-integrity";

const alignmentStyles = {
  identical: "bg-accent/20 font-bold",
  similar: "bg-muted underline decoration-accent",
  mismatch: "text-destructive",
  insertion: "border-b-2 border-accent",
  deletion: "border-b-2 border-dashed border-foreground",
} as const;

export function HomologyAlignment({ alignment }: { alignment: HomologyV2AlignmentEvaluation }) {
  const target = alignment.aligned_target_sequence;
  const template = alignment.aligned_template_sequence;
  const match = alignment.alignment_match_line;
  const valid = typeof target === "string" && typeof template === "string" && target.length === template.length && target.length > 0;
  const metrics = Object.entries(alignment).filter(([key]) => !["aligned_target_sequence", "aligned_template_sequence", "alignment_match_line", "candidate"].includes(key));
  return <Disclosure summary="Alignment information" defaultOpen>
    <KeyValues rows={metrics.map(([key, value]) => [reportLabel(key), <span className="whitespace-pre-wrap break-all">{reportValue(value)}</span>])} />
    {valid ? <div className="mt-4 space-y-3">
      <div className="flex flex-wrap gap-3 text-xs">{Object.entries(alignmentStyles).map(([kind, className]) => <span key={kind} className={className}>{reportLabel(kind)}</span>)}</div>
      <Scroller label="Target–template alignment"><div className="max-h-96 space-y-4 overflow-y-auto p-3 font-mono text-xs leading-6">
        {Array.from({ length: Math.ceil(target.length / 60) }, (_, block) => {
          const start = block * 60;
          const row = (sequence: string) => Array.from(sequence.slice(start, start + 60), (residue, index) => {
            const column = start + index;
            const kind = alignmentKind(target[column] ?? "", template[column] ?? "", match?.[column] ?? "");
            return <span key={column} title={`${reportLabel(kind)} · alignment column ${column + 1}`} className={`inline-block w-[1ch] text-center ${alignmentStyles[kind]}`}>{residue}</span>;
          });
          return <div key={start} className="w-max whitespace-pre">
            <p className="text-muted-foreground">Alignment columns {start + 1}–{Math.min(start + 60, target.length)}</p>
            <div><span className="inline-block w-24">Target</span>{row(target)}</div>
            {typeof match === "string" && <div><span className="inline-block w-24" />{match.slice(start, start + 60)}</div>}
            <div><span className="inline-block w-24">Template</span>{row(template)}</div>
          </div>;
        })}
      </div></Scroller>
    </div> : <div className="mt-3"><Notice tone="info" title="A complete aligned sequence pair is not available in this report." />
      {[target, template, match].some((value) => typeof value === "string") && <pre className="mt-3 max-h-80 overflow-auto whitespace-pre font-mono text-xs">{JSON.stringify({ aligned_target_sequence: target, aligned_template_sequence: template, alignment_match_line: match }, null, 2)}</pre>}
    </div>}
    {reportObject(alignment.candidate) && <div className="mt-4"><Disclosure summary="Nested template candidate"><ReportFields data={reportObject(alignment.candidate) ?? {}} /></Disclosure></div>}
  </Disclosure>;
}

/** Traverse returned sections without inventing unverified validation-field names. */
function ReportFields({ data, depth = 0 }: { data: Record<string, unknown>; depth?: number }) {
  const scalars = Object.entries(data).filter(([, value]) => !reportObject(value));
  const sections = Object.entries(data).filter(([, value]) => reportObject(value));
  return <div className="min-w-0 space-y-3">
    <KeyValues rows={scalars.map(([key, value]) => [key === "quality_rating" ? "Backend quality rating (not structural accuracy)" : reportLabel(key), <pre className="max-h-80 overflow-auto whitespace-pre-wrap break-all font-mono text-xs">{value == null ? "Not available" : reportValue(value)}</pre>])} />
    {sections.map(([key, value]) => {
      const object = reportObject(value);
      if (!object) return null;
      return <Disclosure key={key} summary={reportLabel(key)}>{depth < 5 ? <ReportFields data={object} depth={depth + 1} /> : <pre className="max-h-80 overflow-auto text-xs">{reportValue(value)}</pre>}</Disclosure>;
    })}
  </div>;
}

export function HomologyReport({ report }: { report: HomologyV2Report }) {
  const { alignment_evaluation, template_preparation, structural_validation, quality_metrics, ...remaining } = report;
  const discrepancies = homologySequenceDiscrepancies(report);
  return <div className="space-y-4">
    <Notice tone="info" title="Geometric validation checks are not a measurement of global structural accuracy. Template identity is not prediction accuracy; ProMod3 does not supply pLDDT confidence." />
    {discrepancies.length > 0 && <Notice tone="warning" title="Sequence discrepancy in the returned report — model/target correspondence must be reviewed, even if backend validation reports success." items={discrepancies} />}
    {reportObject(template_preparation) && <Disclosure summary="Template preparation"><ReportFields data={reportObject(template_preparation) ?? {}} /></Disclosure>}
    {alignment_evaluation && reportObject(alignment_evaluation) ? <HomologyAlignment alignment={alignment_evaluation} /> : <Notice tone="info" title="Alignment evaluation was not returned." />}
    {reportObject(structural_validation) && <Disclosure summary="Structural validation" defaultOpen><ReportFields data={reportObject(structural_validation) ?? {}} /></Disclosure>}
    {reportObject(quality_metrics) && <Disclosure summary="Backend quality metrics" meta="Resource-reported values; quality rating is not experimentally established accuracy"><ReportFields data={reportObject(quality_metrics) ?? {}} /></Disclosure>}
    <Disclosure summary="Report metadata and provenance"><ReportFields data={remaining} /></Disclosure>
    {typeof report.disclaimer === "string" && <Notice tone="info" title={report.disclaimer} />}
    <Disclosure summary="Complete modelling report JSON"><pre className="max-h-96 overflow-auto whitespace-pre-wrap break-words font-mono text-xs">{JSON.stringify(report, null, 2)}</pre></Disclosure>
  </div>;
}