import type { ReactNode } from "react";
import { useEffect, useState } from "react";
import { Link } from "@tanstack/react-router";
import { ArrowLeft } from "lucide-react";

import { SiteHeader } from "@/components/site-header";
import { WORKSPACES } from "@/components/workspace/workspace-frame";

export type TutorialSection = { id: string; title: string; body: ReactNode };

/** A single explained result: what it is, how it is derived, how to read it, and what it does not mean. */
export function ResultExplainer({
  name,
  nature,
  what,
  derived,
  meaning,
  notMeaning,
}: {
  name: string;
  nature: string;
  what: string;
  derived: string;
  meaning: string;
  notMeaning: string;
}) {
  return (
    <article className="rounded-xl border border-border bg-card/70 p-4 sm:p-5">
      <header className="flex flex-wrap items-center gap-2.5">
        <h4 className="font-display text-sm font-bold">{name}</h4>
        <span className="rounded-full border border-border bg-muted/60 px-2.5 py-0.5 text-[0.62rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground">
          {nature}
        </span>
      </header>
      <dl className="mt-3 space-y-2.5 text-sm leading-6">
        {[["What it is", what], ["How it is derived", derived], ["How to read it", meaning], ["What it does not mean", notMeaning]].map(([k, v]) => (
          <div key={k} className="grid gap-0.5 sm:grid-cols-[minmax(0,150px)_minmax(0,1fr)] sm:gap-4">
            <dt className="text-[0.66rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground sm:pt-1">{k}</dt>
            <dd className="text-muted-foreground">{v}</dd>
          </div>
        ))}
      </dl>
    </article>
  );
}

export function TutorialProse({ children }: { children: ReactNode }) {
  return <div className="space-y-3 text-sm leading-7 text-muted-foreground">{children}</div>;
}

export function TutorialList({ items, ordered = false }: { items: ReactNode[]; ordered?: boolean }) {
  const Tag = ordered ? "ol" : "ul";
  return (
    <Tag className={`space-y-2 pl-5 text-sm leading-7 text-muted-foreground ${ordered ? "list-decimal" : "list-disc"}`}>
      {items.map((item, i) => <li key={i}>{item}</li>)}
    </Tag>
  );
}

export function Glossary({ terms }: { terms: [string, string][] }) {
  return (
    <dl className="divide-y divide-border rounded-xl border border-border bg-card/60 px-4">
      {terms.map(([term, definition]) => (
        <div key={term} className="grid gap-1 py-3 sm:grid-cols-[minmax(0,220px)_minmax(0,1fr)] sm:gap-5">
          <dt className="text-sm font-semibold">{term}</dt>
          <dd className="text-sm leading-6 text-muted-foreground">{definition}</dd>
        </div>
      ))}
    </dl>
  );
}

export function TutorialShell({
  tool,
  toolTitle,
  intro,
  sections,
}: {
  tool: (typeof WORKSPACES)[number]["to"];
  toolTitle: string;
  intro: string;
  sections: TutorialSection[];
}) {
  const [active, setActive] = useState(sections[0]?.id ?? "");

  useEffect(() => {
    const observer = new IntersectionObserver(
      (entries) => {
        const visible = entries.filter((e) => e.isIntersecting).sort((a, b) => a.boundingClientRect.top - b.boundingClientRect.top);
        if (visible[0]?.target.id) setActive(visible[0].target.id);
      },
      { rootMargin: "-140px 0px -60% 0px", threshold: 0 },
    );
    sections.forEach((s) => {
      const el = document.getElementById(s.id);
      if (el) observer.observe(el);
    });
    return () => observer.disconnect();
  }, [sections]);

  return (
    <div className="min-h-screen bg-background text-foreground">
      <SiteHeader />
      <main className="relative px-4 pb-24 pt-28 sm:px-8 sm:pt-32">
        <div className="page-grid" aria-hidden="true" />
        <div className="relative mx-auto max-w-[1280px]">
          <Link to={tool} className="back-link">
            <ArrowLeft aria-hidden="true" /> Back to tool
          </Link>

          <header className="mt-6 border-b border-border pb-7">
            <p className="eyebrow">Tutorial</p>
            <h1 className="mt-4 font-display text-3xl font-bold leading-[1.05] sm:text-4xl lg:text-5xl">{toolTitle}</h1>
            <p className="mt-4 max-w-3xl text-base leading-7 text-muted-foreground">{intro}</p>
          </header>

          <div className="mt-9 grid items-start gap-8 lg:grid-cols-[minmax(0,260px)_minmax(0,1fr)]">
            <nav aria-label="Tutorial contents" className="lg:sticky lg:top-28">
              <p className="text-[0.66rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">Contents</p>
              <ol className="mt-3 flex gap-2 overflow-x-auto pb-2 lg:flex-col lg:gap-0 lg:overflow-visible lg:pb-0">
                {sections.map((s, i) => (
                  <li key={s.id} className="shrink-0 lg:shrink lg:border-b lg:border-border/60 lg:last:border-0">
                    <a
                      href={`#${s.id}`}
                      aria-current={active === s.id ? "true" : undefined}
                      className={`block whitespace-nowrap rounded-full border px-3 py-1.5 text-xs font-semibold transition-colors lg:whitespace-normal lg:rounded-none lg:border-0 lg:px-0 lg:py-2.5 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
                        active === s.id
                          ? "border-foreground bg-foreground text-background lg:bg-transparent lg:text-foreground"
                          : "border-border text-muted-foreground hover:text-foreground"
                      }`}
                    >
                      <span className="mr-2 tabular-nums opacity-60">{String(i + 1).padStart(2, "0")}</span>
                      {s.title}
                    </a>
                  </li>
                ))}
              </ol>
            </nav>

            <div className="min-w-0 space-y-12">
              {sections.map((s, i) => (
                <section key={s.id} id={s.id} className="scroll-mt-32">
                  <h2 className="font-display text-xl font-bold sm:text-2xl">
                    <span className="mr-3 text-sm tabular-nums text-muted-foreground">{String(i + 1).padStart(2, "0")}</span>
                    {s.title}
                  </h2>
                  <div className="mt-4 space-y-4">{s.body}</div>
                </section>
              ))}

              <footer className="border-t border-border pt-6">
                <Link to={tool} className="back-link">
                  <ArrowLeft aria-hidden="true" /> Back to {toolTitle}
                </Link>
              </footer>
            </div>
          </div>
        </div>
      </main>
    </div>
  );
}
