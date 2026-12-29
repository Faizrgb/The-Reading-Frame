import type { ReactNode } from "react";
import { AlertTriangle, Check, Copy, Info, Loader2 } from "lucide-react";
import { useState } from "react";

import { Button } from "@/components/ui/button";

/* -------------------------------- containers ------------------------------- */

export function Panel({
  title,
  meta,
  action,
  children,
  className = "",
}: {
  title?: string;
  meta?: ReactNode;
  action?: ReactNode;
  children: ReactNode;
  className?: string;
}) {
  return (
    <section className={`rounded-2xl border border-border bg-card/80 p-5 sm:p-6 ${className}`}>
      {(title || action) && (
        <div className="mb-5 flex flex-wrap items-baseline justify-between gap-3 border-b border-border pb-3">
          <div>
            {title && <h2 className="font-display text-sm font-bold uppercase tracking-[0.14em]">{title}</h2>}
            {meta && <p className="mt-1 text-xs text-muted-foreground">{meta}</p>}
          </div>
          {action}
        </div>
      )}
      {children}
    </section>
  );
}

export function WorkLayout({ input, results }: { input: ReactNode; results: ReactNode }) {
  return (
    <div className="grid grid-cols-[minmax(0,1fr)] items-start gap-6 lg:grid-cols-[minmax(0,360px)_minmax(0,1fr)]">
      <div className="min-w-0 lg:sticky lg:top-28">{input}</div>
      <div className="min-w-0 space-y-6">{results}</div>
    </div>
  );
}

/* ---------------------------------- fields -------------------------------- */

export function Field({ label, hint, children }: { label: string; hint?: string; children: ReactNode }) {
  return (
    <label className="block">
      <span className="block text-[0.7rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">{label}</span>
      <div className="mt-2">{children}</div>
      {hint && <span className="mt-1.5 block text-xs leading-5 text-muted-foreground">{hint}</span>}
    </label>
  );
}

const controlClass =
  "w-full rounded-xl border border-input bg-background px-3 py-2.5 text-sm text-foreground placeholder:text-muted-foreground/70 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring";

export function TextArea(props: React.TextareaHTMLAttributes<HTMLTextAreaElement>) {
  return <textarea {...props} className={`${controlClass} min-h-[170px] resize-y font-mono text-[0.78rem] leading-6 tracking-[0.02em] ${props.className ?? ""}`} />;
}

export function TextInput(props: React.InputHTMLAttributes<HTMLInputElement>) {
  return <input {...props} className={`${controlClass} ${props.className ?? ""}`} />;
}

export function SelectInput(props: React.SelectHTMLAttributes<HTMLSelectElement>) {
  return <select {...props} className={`${controlClass} ${props.className ?? ""}`} />;
}

export function ExampleButton({ onClick, children }: { onClick: () => void; children: ReactNode }) {
  return (
    <button
      type="button"
      onClick={onClick}
      className="rounded-full border border-border px-3 py-1 text-[0.68rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground transition-colors hover:border-accent hover:text-foreground focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
    >
      {children}
    </button>
  );
}

export function FileDrop({ onText, accept = ".fa,.fasta,.txt,.seq" }: { onText: (text: string) => void; accept?: string }) {
  return (
    <label className="flex cursor-pointer items-center justify-between gap-3 rounded-xl border border-dashed border-input px-3 py-2.5 text-xs text-muted-foreground transition-colors hover:border-accent hover:text-foreground focus-within:ring-2 focus-within:ring-ring">
      <span>Load a FASTA or plain-text file</span>
      <span className="font-semibold uppercase tracking-[0.1em]">Browse</span>
      <input
        type="file"
        accept={accept}
        className="sr-only"
        onChange={async (event) => {
          const file = event.target.files?.[0];
          if (!file) return;
          onText(await file.text());
          event.target.value = "";
        }}
      />
    </label>
  );
}

export function RunButton({ pending, children, disabled }: { pending: boolean; children: ReactNode; disabled?: boolean }) {
  return (
    <Button type="submit" variant="frame" size="lg" className="w-full" disabled={pending || disabled}>
      {pending ? (
        <>
          <Loader2 className="animate-spin" aria-hidden="true" /> Running
        </>
      ) : (
        children
      )}
    </Button>
  );
}

/* --------------------------------- feedback -------------------------------- */

export function Notice({ tone, title, items }: { tone: "error" | "warning" | "info"; title: string; items?: string[] }) {
  const palette =
    tone === "error"
      ? "border-destructive/40 bg-destructive/8 text-foreground"
      : tone === "warning"
        ? "border-amber-500/40 bg-amber-500/8 text-foreground"
        : "border-border bg-muted/50 text-muted-foreground";
  const Icon = tone === "info" ? Info : AlertTriangle;
  return (
    <div role={tone === "error" ? "alert" : undefined} className={`rounded-xl border px-4 py-3 text-sm ${palette}`}>
      <p className="flex items-start gap-2 font-semibold">
        <Icon className="mt-0.5 size-4 shrink-0" aria-hidden="true" />
        <span>{title}</span>
      </p>
      {items && items.length > 0 && (
        <ul className="mt-2 space-y-1 pl-6 text-sm leading-6">
          {items.map((item) => (
            <li key={item} className="list-disc">{item}</li>
          ))}
        </ul>
      )}
    </div>
  );
}

export function EmptyState({ children }: { children: ReactNode }) {
  return (
    <div className="rounded-2xl border border-dashed border-border bg-card/40 px-6 py-14 text-center">
      <p className="mx-auto max-w-md text-sm leading-6 text-muted-foreground">{children}</p>
    </div>
  );
}

export function RunningState({ label }: { label: string }) {
  return (
    <div className="flex items-center gap-3 rounded-2xl border border-border bg-card/60 px-6 py-8 text-sm text-muted-foreground" aria-live="polite">
      <Loader2 className="size-4 animate-spin" aria-hidden="true" /> {label}
    </div>
  );
}

/* ----------------------------------- data ---------------------------------- */

export function StatGrid({ children, cols = 4 }: { children: ReactNode; cols?: 2 | 3 | 4 }) {
  const map = { 2: "sm:grid-cols-2", 3: "sm:grid-cols-3", 4: "sm:grid-cols-2 lg:grid-cols-4" } as const;
  return <dl className={`grid grid-cols-2 gap-px overflow-hidden rounded-xl border border-border bg-border ${map[cols]}`}>{children}</dl>;
}

export function Stat({ label, value, note }: { label: string; value: ReactNode; note?: string | null }) {
  return (
    <div className="bg-card px-4 py-4">
      <dt className="text-[0.65rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">{label}</dt>
      <dd className="mt-1.5 font-display text-xl font-bold leading-tight tabular-nums">{value ?? "—"}</dd>
      {note && <p className="mt-1.5 text-[0.7rem] leading-5 text-muted-foreground">{note}</p>}
    </div>
  );
}

export function KeyValues({ rows }: { rows: [string, ReactNode][] }) {
  const visible = rows.filter(([, value]) => value !== null && value !== undefined && value !== "");
  if (!visible.length) return null;
  return (
    <dl className="divide-y divide-border text-sm">
      {visible.map(([label, value]) => (
        <div key={label} className="grid gap-1 py-2.5 sm:grid-cols-[minmax(0,180px)_minmax(0,1fr)] sm:gap-4">
          <dt className="text-xs font-semibold uppercase tracking-[0.1em] text-muted-foreground">{label}</dt>
          <dd className="break-words text-foreground">{value}</dd>
        </div>
      ))}
    </dl>
  );
}

export function Tag({ children, tone = "neutral" }: { children: ReactNode; tone?: "neutral" | "accent" | "good" | "warn" | "bad" }) {
  const palette = {
    neutral: "border-border bg-muted/60 text-muted-foreground",
    accent: "border-accent/50 bg-accent/12 text-foreground",
    good: "border-emerald-600/40 bg-emerald-500/10 text-foreground",
    warn: "border-amber-500/45 bg-amber-500/12 text-foreground",
    bad: "border-destructive/40 bg-destructive/10 text-foreground",
  }[tone];
  return <span className={`inline-flex items-center rounded-full border px-2.5 py-0.5 text-[0.65rem] font-semibold uppercase tracking-[0.1em] ${palette}`}>{children}</span>;
}

export function CopyButton({ value, label = "Copy" }: { value: string; label?: string }) {
  const [copied, setCopied] = useState(false);
  return (
    <button
      type="button"
      onClick={async () => {
        try {
          await navigator.clipboard.writeText(value);
          setCopied(true);
          setTimeout(() => setCopied(false), 1600);
        } catch {
          setCopied(false);
        }
      }}
      className="inline-flex items-center gap-1.5 rounded-full border border-border px-3 py-1 text-[0.68rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground transition-colors hover:border-accent hover:text-foreground focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
    >
      {copied ? <Check className="size-3" aria-hidden="true" /> : <Copy className="size-3" aria-hidden="true" />}
      {copied ? "Copied" : label}
    </button>
  );
}

export function SequenceBlock({ sequence, chunk = 10, perLine = 60 }: { sequence: string; chunk?: number; perLine?: number }) {
  const lines: { start: number; text: string }[] = [];
  for (let i = 0; i < sequence.length; i += perLine) {
    lines.push({ start: i + 1, text: sequence.slice(i, i + perLine) });
  }
  return (
    <div className="max-h-[320px] overflow-auto rounded-xl border border-border bg-muted/40 p-3 font-mono text-[0.72rem] leading-6">
      {lines.map((line) => (
        <div key={line.start} className="flex gap-3 whitespace-pre">
          <span className="w-12 shrink-0 select-none text-right text-muted-foreground tabular-nums">{line.start}</span>
          <span className="tracking-[0.08em]">
            {line.text.match(new RegExp(`.{1,${chunk}}`, "g"))?.join(" ")}
          </span>
        </div>
      ))}
    </div>
  );
}

export function Scroller({ children, label }: { children: ReactNode; label: string }) {
  return (
    <div role="region" aria-label={label} tabIndex={0} className="overflow-x-auto rounded-xl border border-border focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring">
      {children}
    </div>
  );
}

export function Th({ children, align = "left" }: { children: ReactNode; align?: "left" | "right" }) {
  return (
    <th scope="col" className={`whitespace-nowrap border-b border-border bg-muted/50 px-3 py-2.5 text-[0.65rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground ${align === "right" ? "text-right" : "text-left"}`}>
      {children}
    </th>
  );
}

export function Td({ children, align = "left", className = "" }: { children: ReactNode; align?: "left" | "right"; className?: string }) {
  return <td className={`border-b border-border px-3 py-2.5 text-sm ${align === "right" ? "text-right tabular-nums" : ""} ${className}`}>{children}</td>;
}

export const num = (value: number | null | undefined, digits = 2) =>
  value === null || value === undefined || Number.isNaN(value) ? "—" : Number(value).toFixed(digits);

export const int = (value: number | null | undefined) =>
  value === null || value === undefined ? "—" : Number(value).toLocaleString();

/** Handoff between workspaces (ORF → protein), kept in-session only. */
export const handoff = {
  key: "trf:protein-handoff",
  set(value: { sequence: string; label?: string; orfId?: string }) {
    try {
      sessionStorage.setItem(this.key, JSON.stringify(value));
    } catch {
      /* storage unavailable */
    }
  },
  take(): { sequence: string; label?: string; orfId?: string } | null {
    try {
      const raw = sessionStorage.getItem(this.key);
      if (!raw) return null;
      sessionStorage.removeItem(this.key);
      return JSON.parse(raw) as { sequence: string; label?: string; orfId?: string };
    } catch {
      return null;
    }
  },
};

/** Handoff of a nucleotide sequence (sequence → translation), kept in-session only. */
export const nucleotideHandoff = {
  key: "trf:nucleotide-handoff",
  set(value: { sequence: string; label?: string }) {
    try {
      sessionStorage.setItem(this.key, JSON.stringify(value));
    } catch {
      /* storage unavailable */
    }
  },
  take(): { sequence: string; label?: string } | null {
    try {
      const raw = sessionStorage.getItem(this.key);
      if (!raw) return null;
      sessionStorage.removeItem(this.key);
      return JSON.parse(raw) as { sequence: string; label?: string };
    } catch {
      return null;
    }
  },
};

/** Shared mode switch used in the workspace frame (Basic / Advanced / Structure …). */
export function ModeTabs<T extends string>({ modes, active, onChange }: { modes: readonly T[]; active: T; onChange: (mode: T) => void }) {
  return (
    <div role="tablist" aria-label="Workspace mode" className="flex gap-2">
      {modes.map((mode) => (
        <button
          key={mode}
          type="button"
          role="tab"
          aria-selected={mode === active}
          onClick={() => onChange(mode)}
          className={`whitespace-nowrap rounded-full border px-3.5 py-1.5 text-[0.68rem] font-semibold uppercase tracking-[0.1em] transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
            mode === active ? "border-transparent bg-foreground text-background" : "border-border text-muted-foreground hover:border-accent hover:text-foreground"
          }`}
        >
          {mode}
        </button>
      ))}
    </div>
  );
}
