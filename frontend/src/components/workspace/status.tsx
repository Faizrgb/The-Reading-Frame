import type { ReactNode } from "react";
import { useState } from "react";
import {
  AlertTriangle, CheckCircle2, ChevronDown, CircleDashed, CircleSlash, Clock, HelpCircle, Loader2, MinusCircle, XCircle,
} from "lucide-react";

/* ------------------------------ status language ----------------------------- */

export type StatusKind =
  | "success" | "warning" | "error" | "running" | "queued"
  | "unavailable" | "not-assessed" | "not-reported" | "not-calculable" | "neutral";

const STATUS: Record<StatusKind, { label: string; icon: typeof CheckCircle2; className: string }> = {
  success: { label: "Success", icon: CheckCircle2, className: "border-emerald-600/45 bg-emerald-500/10" },
  warning: { label: "Warning", icon: AlertTriangle, className: "border-amber-500/50 bg-amber-500/12" },
  error: { label: "Error", icon: XCircle, className: "border-destructive/45 bg-destructive/10" },
  running: { label: "Running", icon: Loader2, className: "border-accent/55 bg-accent/12" },
  queued: { label: "Queued", icon: Clock, className: "border-border bg-muted/60" },
  unavailable: { label: "Unavailable", icon: CircleSlash, className: "border-border bg-muted/70" },
  "not-assessed": { label: "Not assessed", icon: HelpCircle, className: "border-border bg-muted/50" },
  "not-reported": { label: "Not reported", icon: MinusCircle, className: "border-border bg-muted/50" },
  "not-calculable": { label: "Not calculable", icon: CircleDashed, className: "border-border bg-muted/50" },
  neutral: { label: "—", icon: CircleDashed, className: "border-border bg-muted/50" },
};

/** Maps backend resource/evidence state strings onto the shared status vocabulary. */
export function statusFromBackend(state?: string | null): StatusKind {
  switch ((state ?? "").toUpperCase()) {
    case "AVAILABLE":
    case "COMPLETED":
    case "SUCCESS":
      return "success";
    case "RUNNING":
      return "running";
    case "QUEUED":
    case "PENDING":
      return "queued";
    case "PARTIAL":
    case "RATE_LIMITED":
    case "TIMEOUT":
      return "warning";
    case "FAILED":
    case "MISCONFIGURED":
      return "error";
    case "UNAVAILABLE":
      return "unavailable";
    case "UNSUPPORTED":
      return "not-assessed";
    default:
      return "neutral";
  }
}

/**
 * Status chip. Always pairs an icon and a word with the colour, so status is
 * never communicated by colour alone.
 */
export function StatusBadge({ kind, label, title }: { kind: StatusKind; label?: string; title?: string }) {
  const preset = STATUS[kind];
  const Icon = preset.icon;
  const text = label ?? preset.label;
  return (
    <span
      title={title}
      className={`inline-flex max-w-full items-center gap-1.5 break-all rounded-full border px-2.5 py-0.5 text-[0.65rem] font-semibold uppercase tracking-[0.1em] text-foreground ${preset.className}`}
    >
      <Icon className={`size-3 shrink-0 ${kind === "running" ? "animate-spin motion-reduce:animate-none" : ""}`} aria-hidden="true" />
      {text}
    </span>
  );
}

/** Short, explicit reason a value is absent — never rendered as a zero or a dash alone. */
export function AbsentValue({ kind, reason }: { kind: Extract<StatusKind, "unavailable" | "not-assessed" | "not-reported" | "not-calculable">; reason?: string }) {
  return (
    <span className="inline-flex flex-col gap-1">
      <StatusBadge kind={kind} />
      {reason && <span className="text-[0.68rem] leading-4 text-muted-foreground">{reason}</span>}
    </span>
  );
}

/* --------------------------------- disclosure ------------------------------- */

export function Disclosure({
  summary,
  meta,
  children,
  defaultOpen = false,
}: {
  summary: string;
  meta?: string;
  children: ReactNode;
  defaultOpen?: boolean;
}) {
  const [open, setOpen] = useState(defaultOpen);
  return (
    <div className="rounded-xl border border-border bg-card/60">
      <button
        type="button"
        aria-expanded={open}
        onClick={() => setOpen(!open)}
        className="flex w-full items-center justify-between gap-3 px-4 py-3 text-left focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
      >
        <span>
          <span className="block text-[0.7rem] font-semibold uppercase tracking-[0.12em]">{summary}</span>
          {meta && <span className="mt-1 block text-[0.68rem] text-muted-foreground">{meta}</span>}
        </span>
        <ChevronDown className={`size-4 shrink-0 text-muted-foreground transition-transform duration-200 motion-reduce:transition-none ${open ? "rotate-180" : ""}`} aria-hidden="true" />
      </button>
      {open && <div className="border-t border-border p-4">{children}</div>}
    </div>
  );
}

/* --------------------------------- provenance ------------------------------- */

export type ProvenanceRow = { label: string; value: ReactNode };

/**
 * One reusable provenance surface for every workspace. Only rows the backend
 * actually supplied are shown; nothing is inferred or filled in.
 */
export function Provenance({ rows, title = "Provenance", meta }: { rows: ProvenanceRow[]; title?: string; meta?: string }) {
  const visible = rows.filter((r) => r.value !== null && r.value !== undefined && r.value !== "" && r.value !== "—");
  if (!visible.length) return null;
  return (
    <Disclosure summary={title} meta={meta ?? "Method, versions, identifiers and timestamps as reported by the platform"}>
      <dl className="divide-y divide-border text-sm">
        {visible.map((row) => (
          <div key={row.label} className="grid gap-1 py-2 sm:grid-cols-[minmax(0,190px)_minmax(0,1fr)] sm:gap-4">
            <dt className="text-[0.68rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground">{row.label}</dt>
            <dd className="break-words text-foreground">{row.value}</dd>
          </div>
        ))}
      </dl>
    </Disclosure>
  );
}

/* ------------------------------- result footer ------------------------------ */

/**
 * Subtle method / interpretation / limitations strip that sits under a result
 * block. Deliberately quiet: it explains, it does not compete with the data.
 */
export function ResultFooter({
  method,
  interpretation,
  limitations,
}: {
  method: string;
  interpretation: string;
  limitations: string;
}) {
  return (
    <div className="mt-6 rounded-xl border border-border/70 bg-muted/30 px-4 py-3">
      <dl className="grid gap-3 text-[0.72rem] leading-5 text-muted-foreground sm:grid-cols-3">
        {[["Method", method], ["Interpretation", interpretation], ["Limitations", limitations]].map(([k, v]) => (
          <div key={k}>
            <dt className="font-semibold uppercase tracking-[0.12em] text-foreground/70">{k}</dt>
            <dd className="mt-1">{v}</dd>
          </div>
        ))}
      </dl>
    </div>
  );
}

/* ------------------------------- research mode ------------------------------ */

export function ResearchModeToggle({ on, onChange }: { on: boolean; onChange: (next: boolean) => void }) {
  return (
    <button
      type="button"
      role="switch"
      aria-checked={on}
      onClick={() => onChange(!on)}
      className={`inline-flex items-center gap-2 rounded-full border px-3.5 py-1.5 text-[0.68rem] font-semibold uppercase tracking-[0.1em] transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
        on ? "border-transparent bg-foreground text-background" : "border-border text-muted-foreground hover:border-accent hover:text-foreground"
      }`}
    >
      <span className={`size-2 rounded-full ${on ? "bg-background" : "bg-muted-foreground"}`} aria-hidden="true" />
      Research mode {on ? "on" : "off"}
    </button>
  );
}

/* --------------------------------- skeletons -------------------------------- */

export function Skeleton({ className = "" }: { className?: string }) {
  return <span className={`block animate-pulse rounded-md bg-muted motion-reduce:animate-none ${className}`} aria-hidden="true" />;
}

export function ResultSkeleton({ label }: { label: string }) {
  return (
    <div className="space-y-4 rounded-2xl border border-border bg-card/70 p-5 sm:p-6" aria-live="polite" aria-busy="true">
      <p className="flex items-center gap-2 text-xs font-semibold uppercase tracking-[0.12em] text-muted-foreground">
        <Loader2 className="size-3.5 animate-spin motion-reduce:animate-none" aria-hidden="true" /> {label}
      </p>
      <div className="grid gap-px overflow-hidden rounded-xl border border-border bg-border sm:grid-cols-4">
        {[0, 1, 2, 3].map((i) => (
          <div key={i} className="space-y-2 bg-card px-4 py-4">
            <Skeleton className="h-2 w-16" />
            <Skeleton className="h-5 w-20" />
            <Skeleton className="h-2 w-24" />
          </div>
        ))}
      </div>
      <Skeleton className="h-3 w-2/3" />
      <Skeleton className="h-3 w-1/2" />
    </div>
  );
}
