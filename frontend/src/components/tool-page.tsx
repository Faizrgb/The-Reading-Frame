import { Link } from "@tanstack/react-router";
import { ArrowLeft, ArrowUpRight } from "lucide-react";

import { Button } from "@/components/ui/button";
import { SiteHeader } from "@/components/site-header";
import { ToolGlyph } from "@/components/tool-glyph";

type ToolPageProps = {
  index: string;
  title: string;
  description: string;
  kind: "sequence" | "translation" | "protein" | "amr";
};

export function ToolPage({ index, title, description, kind }: ToolPageProps) {
  return (
    <div className="min-h-screen bg-background text-foreground">
      <SiteHeader />
      <main className="relative overflow-hidden px-5 pb-16 pt-32 sm:px-8 sm:pt-40">
        <div className="page-grid" aria-hidden="true" />
        <div className="relative mx-auto max-w-[1240px]">
          <Link to="/" hash="tools" className="back-link">
            <ArrowLeft aria-hidden="true" /> Back to all tools
          </Link>

          <section className="tool-page-shell mt-10">
            <div className="tool-page-copy">
              <p className="eyebrow">Tool {index} / 04</p>
              <h1 className="mt-5 max-w-4xl font-display text-5xl font-bold leading-[0.95] sm:text-7xl lg:text-8xl">{title}</h1>
              <p className="mt-7 max-w-2xl text-lg leading-8 text-muted-foreground sm:text-xl">{description}</p>
              <div className="mt-12 border-l border-accent pl-5">
                <p className="text-sm font-semibold uppercase tracking-[0.15em] text-foreground">Scientific workspace</p>
                <p className="mt-2 max-w-xl text-sm leading-6 text-muted-foreground">The detailed analysis interface will connect to the platform’s existing verified scientific services in the next phase.</p>
              </div>
            </div>

            <div className="tool-page-visual">
              <span className="tool-index">{index}</span>
              <ToolGlyph kind={kind} />
              <span className="visual-caption">Workspace entry</span>
            </div>
          </section>

          <div className="mt-8 grid gap-4 border-t border-border pt-8 sm:grid-cols-[1fr_auto] sm:items-center">
            <p className="max-w-xl text-sm leading-6 text-muted-foreground">No analysis has been run. This page intentionally contains no simulated scientific output.</p>
            <Button asChild variant="outlineFrame">
              <Link to="/" hash="tools">Choose another tool <ArrowUpRight aria-hidden="true" /></Link>
            </Button>
          </div>
        </div>
      </main>
    </div>
  );
}