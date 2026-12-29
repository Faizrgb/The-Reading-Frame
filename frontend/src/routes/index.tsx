import { createFileRoute, Link } from "@tanstack/react-router";
import { ArrowDown, ArrowRight, ArrowUpRight, ChevronDown, CircleCheck, Dna, Microscope, Network, Sparkles } from "lucide-react";
import { useState } from "react";

import { CursorDot } from "@/components/cursor-dot";
import { MolecularVisual } from "@/components/molecular-visual";
import { SiteHeader } from "@/components/site-header";
import { ToolGlyph } from "@/components/tool-glyph";
import { Button } from "@/components/ui/button";
import { useReveal } from "@/hooks/use-reveal";

export const Route = createFileRoute("/")({
  head: () => ({ meta: [
    { title: "The Reading Frame | From Sequence to Biological Insight" },
    { name: "description", content: "A computational bioinformatics platform for exploring biological sequence, translation, protein, structure and antimicrobial-resistance analysis." },
    { property: "og:title", content: "The Reading Frame | From Sequence to Biological Insight" },
    { property: "og:description", content: "Explore sequence, translation, protein, structure and antimicrobial-resistance analysis." },
    { property: "og:type", content: "website" },
    { name: "twitter:card", content: "summary_large_image" },
  ]}),
  component: Index,
});

const tools = [
  { index: "01", name: "Sequence Analysis & Alignment", description: "Explore sequence composition, patterns, complexity and alignment.", focus: ["Composition", "Alignment", "Sequence quality"], route: "/tools/sequence-analysis" as const, kind: "sequence" as const, accent: "blue" },
  { index: "02", name: "DNA → Protein Translation", description: "Translate coding sequences, inspect reading frames and investigate ORFs.", focus: ["Reading frames", "ORF discovery", "Genetic codes"], route: "/tools/translation" as const, kind: "translation" as const, accent: "lilac" },
  { index: "03", name: "Protein Analysis", description: "Characterize protein physicochemical properties and investigate structure.", focus: ["Properties", "Hydropathy", "Structure evidence"], route: "/tools/protein-analysis" as const, kind: "protein" as const, accent: "green" },
  { index: "04", name: "AMR Analysis", description: "Investigate antimicrobial-resistance determinants using multiple evidence resources.", focus: ["Resource evidence", "Findings", "Provenance"], route: "/tools/amr-analysis" as const, kind: "amr" as const, accent: "coral" },
];

const objectives = [
  {
    number: "01",
    title: "Make Bioinformatics More Accessible",
    body: "The Reading Frame aims to make computational biology easier to approach by bringing sequence, translation, protein, structural, and antimicrobial-resistance analysis into focused, understandable workspaces. The goal is to reduce unnecessary complexity without reducing the depth of the underlying science.",
  },
  {
    number: "02",
    title: "Turn Results into Understanding",
    body: "The platform is designed not only to calculate results, but to help users understand them. Methods, evidence, provenance, and scientific limitations are kept visible so users can explore what a result means, how it was produced, and how confidently it should be interpreted.",
  },
  {
    number: "03",
    title: "Build a Foundation for Learning and Research",
    body: "The Reading Frame is intended to support both learning and deeper scientific investigation, allowing users to begin with straightforward analysis and progressively explore advanced computational approaches, while maintaining a foundation that can grow with new tools, resources, and research capabilities.",
  },
];

const differences = [
  {
    icon: Dna,
    title: "Focused Tools, Without an Overloaded Workflow",
    body: "The Reading Frame brings together four major scientific workspaces: Sequence Analysis & Alignment, DNA → Protein Translation, Protein Analysis, and AMR Analysis. Each remains focused and independent, so users can choose the analysis they need without facing one interface that tries to contain everything.",
  },
  {
    icon: Sparkles,
    title: "Designed to Be Understood",
    body: "The interface is built for clarity, so a student who is new to bioinformatics can navigate the tools and understand what they are doing. Every tool includes a dedicated tutorial, and results include clear descriptions of what each value or finding represents and how it should be understood.",
  },
  {
    icon: Microscope,
    title: "Evidence, Methods, and Context Stay Visible",
    body: "A result is more meaningful when its origin and limitations are clear. The Reading Frame distinguishes calculated properties, empirical estimates, computational predictions, and experimental or external evidence while keeping methods, provenance, resource information, and supporting evidence visible.",
  },
  {
    icon: Network,
    title: "From Basic to Advanced",
    body: "Basic mode presents the important results in a straightforward way. Advanced mode provides additional analyses, deeper metrics, and more detailed scientific information. The same tool can support someone learning the fundamentals and someone carrying out a more detailed investigation.",
  },
];

const journey = [
  ["01", "Start with biological data", "Enter a sequence or supported identifier in the workspace suited to your question."],
  ["02", "Choose a focused analysis", "Work with sequence, translation, protein, structure, or antimicrobial-resistance evidence without unnecessary steps."],
  ["03", "Examine methods and evidence", "See the calculations, source records, status, and provenance supplied by the analysis."],
  ["04", "Interpret with context", "Read what each result means, how it should be used, and where its limitations begin."],
  ["05", "Understand the biology", "Move beyond obtaining an output toward a clearer scientific interpretation."],
];

function Index() {
  const [openTools, setOpenTools] = useState<ReadonlySet<number>>(() => new Set([0]));
  const toggleTool = (index: number) =>
    setOpenTools((prev) => {
      const next = new Set(prev);
      if (next.has(index)) next.delete(index); else next.add(index);
      return next;
    });
  useReveal();

  return (
    <div className="landing-page overflow-hidden bg-background text-foreground">
      <CursorDot />
      <SiteHeader />
      <main>
        <section className="landing-hero">
          <div className="landing-grid" aria-hidden="true" />
          <div className="relative mx-auto grid max-w-[1500px] grid-cols-1 px-5 pb-20 pt-32 sm:px-8 lg:min-h-[900px] lg:grid-cols-[minmax(0,1.25fr)_minmax(430px,0.75fr)] lg:items-center lg:px-12 lg:pt-28">
            <div className="relative z-10">
              <div className="mb-7 flex items-center gap-4 animate-rise">
                <span className="landing-pulse" aria-hidden="true" />
                <p className="eyebrow">Computational bioinformatics platform</p>
              </div>
              <h1 className="landing-title animate-rise-delay">The Reading<br />Frame</h1>
              <div className="mt-8 grid max-w-3xl gap-5 border-t border-border pt-6 sm:grid-cols-[minmax(0,1fr)_minmax(230px,0.55fr)]">
                <p className="font-display text-base font-bold uppercase text-foreground sm:text-lg">From sequence to biological insight</p>
                <p className="text-sm leading-6 text-muted-foreground">Focused scientific workspaces for sequence, translation, protein, structural, and antimicrobial-resistance analysis.</p>
              </div>
              <div className="mt-8 flex flex-wrap items-center gap-4">
                <Button asChild variant="frame" size="lg"><a href="#tools">Explore the tools <ArrowDown aria-hidden="true" /></a></Button>
                <span className="landing-meta">Four focused workspaces</span>
              </div>
            </div>
            <div className="relative min-h-[360px] sm:min-h-[500px] lg:min-h-[700px]">
              <MolecularVisual />
            </div>
          </div>
          <div className="landing-hero-footer"><span>TRF / Discovery interface</span><span>Sequence · Translation · Protein · AMR</span></div>
        </section>

        <section className="landing-intro" data-reveal>
          <div className="landing-chapter">01 / Orientation</div>
          <div className="landing-intro-copy">
            <p className="eyebrow">What is The Reading Frame?</p>
            <h2>A clearer way to investigate biological information.</h2>
            <p>The Reading Frame brings focused computational biology tools into one coherent environment. It is designed for careful exploration, readable evidence, and scientific context.</p>
          </div>
          <p className="landing-margin-note">Begin with a focused question. Explore the result at the level of detail you need.</p>
        </section>

        <section id="tools" className="lenses-section scroll-mt-20">
          <div className="mx-auto max-w-[1500px] px-5 py-20 sm:px-8 sm:py-28 lg:px-12">
            <div className="lenses-heading" data-reveal>
              <div><p className="eyebrow">What can you explore?</p><h2>Four lenses on biological sequence.</h2></div>
              <p>Choose a scientific workspace. Select a row to see what it is designed to investigate.</p>
            </div>
            <div className="lens-list">
              {tools.map((tool, index) => {
                const expanded = openTools.has(index);
                return (
                  <article key={tool.index} className={`lens-row lens-row-${tool.accent} ${expanded ? "is-open" : ""}`} data-reveal style={{ transitionDelay: `${index * 70}ms` }}>
                    <div className="lens-card-head">
                      <span className="lens-index">{tool.index}</span>
                      <div className="lens-glyph"><ToolGlyph kind={tool.kind} /></div>
                      <span className="lens-category">Scientific workspace</span>
                    </div>
                    <h3 className="lens-name">{tool.name}</h3>
                    <p className="lens-summary">{tool.description}</p>
                    <div className="lens-focus" aria-label="Areas covered">
                      {tool.focus.map((item) => <span key={item}>{item}</span>)}
                    </div>
                    <div id={`tool-detail-${tool.index}`} className={`lens-detail ${expanded ? "is-open" : ""}`}>
                      <div className="lens-detail-inner">
                        <p>Open the dedicated workspace for guided input, clear results, and deeper scientific context when you need it.</p>
                      </div>
                    </div>
                    <div className="lens-actions">
                      <Button
                        variant="ghost"
                        className="lens-trigger"
                        aria-expanded={expanded}
                        aria-controls={`tool-detail-${tool.index}`}
                        type="button"
                        onClick={() => toggleTool(index)}
                      >
                        {expanded ? "Hide details" : "Explore details"}
                        <ChevronDown className={expanded ? "rotate-180" : ""} aria-hidden="true" />
                      </Button>
                      <Button asChild variant="outlineFrame" className="lens-open"><Link to={tool.route}>Open tool <ArrowUpRight aria-hidden="true" /></Link></Button>
                    </div>
                  </article>
                );
              })}
            </div>
          </div>
        </section>

        <section className="journey-section">
          <div className="difference-shell mx-auto max-w-[1500px] px-5 sm:px-8 lg:px-12">
            <div className="journey-heading" data-reveal>
              <div><p className="eyebrow">A path to understanding</p><h2>Results are the beginning of the investigation.</h2></div>
              <p>This is a flexible model, not a required order of operations. Each workspace can stand on its own.</p>
            </div>
            <div className="journey-track" data-reveal>
              <div className="journey-line" aria-hidden="true"><span /></div>
              {journey.map(([number, title, body]) => (
                <article className="journey-step" key={number}>
                  <div className="journey-node"><span>{number}</span></div>
                  <div><h3>{title}</h3><p>{body}</p></div>
                </article>
              ))}
            </div>
          </div>
        </section>

        <section id="objectives" className="editorial-section scroll-mt-24">
          <div className="editorial-lead" data-reveal>
            <h2 className="section-heading">Objectives</h2>
            <p className="section-lede">Science becomes more useful when it becomes more understandable.</p>
            <blockquote>From simply obtaining a result to understanding the biology behind it.</blockquote>
          </div>
          <div className="objective-list" data-reveal>
            {objectives.map((item) => (
              <article key={item.number}>
                <span>{item.number}</span>
                <div><h3>{item.title}</h3><p>{item.body}</p></div>
              </article>
            ))}
          </div>
        </section>

        <section id="difference" className="difference-section scroll-mt-24">
          <div className="mx-auto max-w-[1500px] px-5 py-20 sm:px-8 sm:py-28 lg:px-12">
            <div className="difference-title" data-reveal><h2 className="section-heading">What Makes Us Different</h2><p className="section-lede">Depth without unnecessary friction.</p></div>
            <div className="difference-grid" data-reveal>
              {differences.map((item, index) => {
                const Icon = item.icon;
                return <article key={item.title}><div className="difference-icon"><Icon aria-hidden="true" /></div><span>0{index + 1}</span><h3>{item.title}</h3><p>{item.body}</p></article>;
              })}
            </div>
          </div>
        </section>

        <section id="future" className="future-section scroll-mt-24">
          <div className="future-copy" data-reveal>
            <h2 className="section-heading">Future Upgrades</h2>
            <p className="section-lede">A platform designed to grow. More questions, deeper investigation, the same clear foundation.</p>
            <div className="future-columns">
              <p>The Reading Frame is being built as a foundation that can grow with the wider field of computational biology. Future development can expand beyond its current capabilities into areas such as NGS and genomics, transcriptomics, comparative genomics, phylogenetics, variant analysis, metagenomics, pathway and network biology, molecular docking, single-cell analysis, and multi-omics.</p>
              <p>Existing tools can also become deeper through new analysis methods, trusted scientific resources, larger-scale analyses, richer structural investigation, and improved reproducibility and reporting.</p>
            </div>
            <div className="future-statement">
              <CircleCheck aria-hidden="true" />
              <div><h3>Toward a Broader Computational Biology Platform</h3><p>The long-term direction is to bring more of the computational biology landscape into The Reading Frame while maintaining clear interfaces, understandable results, scientific context, traceable evidence, and room for deeper research. The future is not simply about adding more tools. It is about expanding the biological questions the platform can help users investigate.</p></div>
            </div>
          </div>
        </section>

        <section id="creator" className="creator-section" data-reveal>
          <div><p className="eyebrow">Created by</p><h2>Faiz Khan</h2><p>MSc Bioinformatics</p></div>
          <div className="creator-mark" aria-hidden="true">TRF</div>
        </section>

        <section className="landing-final" data-reveal>
          <div className="landing-final-line" aria-hidden="true" />
          <p className="eyebrow">Begin an investigation</p>
          <h2>Enter The<br />Reading Frame</h2>
          <Button asChild variant="frame" size="lg"><a href="#tools">Choose a tool <ArrowUpRight aria-hidden="true" /></a></Button>
        </section>
      </main>
      <footer className="landing-footer"><span>The Reading Frame</span><span>From sequence to biological insight</span></footer>
    </div>
  );
}