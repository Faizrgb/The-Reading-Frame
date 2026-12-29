import type { ReactNode } from "react";
import { Link } from "@tanstack/react-router";
import { ArrowLeft } from "lucide-react";

import { SiteHeader } from "@/components/site-header";

export const WORKSPACES = [
  { to: "/tools/sequence-analysis", index: "01", label: "Sequence Analysis" },
  { to: "/tools/translation", index: "02", label: "Translation" },
  { to: "/tools/protein-analysis", index: "03", label: "Protein Analysis" },
  { to: "/tools/amr-analysis", index: "04", label: "AMR Analysis" },
] as const;

type WorkspaceFrameProps = {
  active: (typeof WORKSPACES)[number]["to"];
  index: string;
  title: string;
  description: string;
  /** Mode switch (Basic / Advanced / Structure …) rendered beside the tutorial link. */
  modes?: ReactNode;
  /** Right-aligned controls such as the research-mode switch. */
  toolbar?: ReactNode;
  children: ReactNode;
};

const TUTORIALS = {
  "/tools/sequence-analysis": "/tools/sequence-analysis/tutorial",
  "/tools/translation": "/tools/translation/tutorial",
  "/tools/protein-analysis": "/tools/protein-analysis/tutorial",
  "/tools/amr-analysis": "/tools/amr-analysis/tutorial",
} as const;

export function WorkspaceFrame({ active, index, title, description, modes, toolbar, children }: WorkspaceFrameProps) {
  return (
    <div className="min-h-screen bg-background text-foreground">
      <SiteHeader />
      <main className="relative px-4 pb-20 pt-28 sm:px-8 sm:pt-32">
        <div className="page-grid" aria-hidden="true" />
        <div className="relative mx-auto max-w-[1280px]">
          <Link to="/" hash="tools" className="back-link">
            <ArrowLeft aria-hidden="true" /> All tools
          </Link>

          <header className="mt-6 border-b border-border pb-7">
            <p className="eyebrow">Workspace {index} / 04</p>
            <h1 className="mt-4 font-display text-4xl font-bold leading-[1.02] sm:text-5xl lg:text-6xl">{title}</h1>
            <p className="mt-4 max-w-2xl text-base leading-7 text-muted-foreground">{description}</p>
          </header>

          <nav aria-label="Switch workspace" className="mt-6 -mx-4 overflow-x-auto px-4 sm:mx-0 sm:px-0">
            <ul className="flex w-max gap-2 sm:w-auto sm:flex-wrap">
              {WORKSPACES.map((w) => (
                <li key={w.to}>
                  <Link
                    to={w.to}
                    aria-current={w.to === active ? "page" : undefined}
                    className={`block whitespace-nowrap rounded-full border px-4 py-2 text-xs font-semibold uppercase tracking-[0.12em] transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring focus-visible:ring-offset-2 focus-visible:ring-offset-background ${
                      w.to === active
                        ? "border-transparent bg-primary text-primary-foreground"
                        : "border-border bg-card/70 text-muted-foreground hover:border-accent hover:text-foreground"
                    }`}
                  >
                    <span className="mr-2 opacity-60">{w.index}</span>
                    {w.label}
                  </Link>
                </li>
              ))}
            </ul>
          </nav>

          <div className="mt-5 flex flex-wrap items-center justify-between gap-3 border-b border-border pb-5">
            <div className="-mx-4 flex max-w-full items-center gap-2 overflow-x-auto px-4 sm:mx-0 sm:px-0">
              {modes}
              <Link
                to={TUTORIALS[active]}
                className="whitespace-nowrap rounded-full border border-border px-3.5 py-1.5 text-[0.68rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground transition-colors hover:border-accent hover:text-foreground focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
              >
                Tutorial
              </Link>
            </div>
            {toolbar}
          </div>

          <div className="mt-8">{children}</div>
        </div>
      </main>
    </div>
  );
}
