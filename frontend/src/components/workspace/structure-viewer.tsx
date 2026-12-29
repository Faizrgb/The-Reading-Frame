import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { Camera, Expand, Maximize2, Orbit, RotateCcw } from "lucide-react";

import { AbsentValue, StatusBadge } from "@/components/workspace/status";
import type { ChainMapping } from "@/lib/structure-chains";
import { QUALITY_BANDS, qualityColor, type ResidueQuality } from "@/lib/homology-benchmark";

/* ----------------------------- 3Dmol.js loading ----------------------------- */

const CDN = "https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js";
type Mol3D = {
  createViewer: (el: HTMLElement, config: Record<string, unknown>) => Viewer;
};
type Viewer = {
  addModel: (data: string, format: string) => void;
  setStyle: (sel: Record<string, unknown>, style: Record<string, unknown>) => void;
  addStyle: (sel: Record<string, unknown>, style: Record<string, unknown>) => void;
  zoomTo: (sel?: Record<string, unknown>) => void;
  zoom: (factor: number) => void;
  render: () => void;
  clear: () => void;
  spin: (axis: boolean | string) => void;
  pngURI: () => string;
  getModel: () => { selectedAtoms: (sel: Record<string, unknown>) => AtomRecord[] };
  setClickable: (sel: Record<string, unknown>, clickable: boolean, cb: (atom: AtomRecord) => void) => void;
  resize: () => void;
};
type AtomRecord = { chain?: string; resi?: number; resn?: string; icode?: string; hetflag?: boolean; elem?: string };

let loader: Promise<Mol3D> | null = null;
function load3Dmol(): Promise<Mol3D> {
  if (typeof window === "undefined") return Promise.reject(new Error("Viewer is only available in the browser."));
  const existing = (window as unknown as { $3Dmol?: Mol3D }).$3Dmol;
  if (existing) return Promise.resolve(existing);
  if (loader) return loader;
  loader = new Promise<Mol3D>((resolve, reject) => {
    const script = document.createElement("script");
    script.src = CDN;
    script.async = true;
    script.onload = () => {
      const mol = (window as unknown as { $3Dmol?: Mol3D }).$3Dmol;
      mol ? resolve(mol) : reject(new Error("The 3D viewer library loaded but did not initialise."));
    };
    script.onerror = () => reject(new Error("The 3D viewer library could not be loaded. Check the network connection and try again."));
    document.head.appendChild(script);
  });
  return loader;
}

/* --------------------------------- residues --------------------------------- */

export type StructureResidue = { chain: string; resi: number; icode: string; resn: string };

const AA3to1: Record<string, string> = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I",
  LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P", SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V",
  SEC: "U", PYL: "O", MSE: "M",
};
const one = (resn: string) => AA3to1[resn.toUpperCase()] ?? "X";
const key = (r: StructureResidue) => `${r.chain}:${r.resi}${r.icode}`;

/* ------------------------------ toolbar button ------------------------------ */

function ToolButton({ label, onClick, active, children }: { label: string; onClick: () => void; active?: boolean; children: React.ReactNode }) {
  return (
    <button
      type="button"
      onClick={onClick}
      title={label}
      aria-label={label}
      aria-pressed={active}
      className={`inline-flex size-8 items-center justify-center rounded-full border transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
        active ? "border-transparent bg-foreground text-background" : "border-border bg-background/85 text-foreground hover:border-accent"
      }`}
    >
      {children}
    </button>
  );
}

/* --------------------------------- component -------------------------------- */

export type StructureSource = {
  id: string;
  url: string;
  format: "pdb" | "cif";
  provenance: string;
  tier: string;
  verified: boolean;
  /** Distinguishes several hits that share one coordinate file. */
  key?: string;
  /** Backend-reported matching chains; absent for uploads. */
  chains?: ChainMapping;
  /** Residue-level quality from a benchmark run; keyed by model residue number. */
  quality?: ResidueQuality;
};

const REPRESENTATIONS = ["cartoon", "stick", "sphere", "line"] as const;
type Representation = (typeof REPRESENTATIONS)[number];

export function StructureViewer({ source, querySequence }: { source: StructureSource; querySequence?: string | undefined }) {
  const host = useRef<HTMLDivElement>(null);
  const shell = useRef<HTMLDivElement>(null);
  const viewer = useRef<Viewer | null>(null);

  const [state, setState] = useState<"loading" | "ready" | "error">("loading");
  const [error, setError] = useState<string>("");
  const [residues, setResidues] = useState<StructureResidue[]>([]);
  const [chains, setChains] = useState<string[]>([]);
  const [hiddenChains, setHiddenChains] = useState<string[]>([]);
  const [representation, setRepresentation] = useState<Representation>("cartoon");
  const [hetatm, setHetatm] = useState(true);
  const [spinning, setSpinning] = useState(false);
  const [selected, setSelected] = useState<StructureResidue | null>(null);
  /** Author chain ID whose sequence track is shown; null = all chains. */
  const [focusChain, setFocusChain] = useState<string | null>(null);
  const mapping = source.chains;
  // 3Dmol.js assigns atom.chain from author IDs for PDB and from _atom_site.auth_asym_id for mmCIF,
  // so matching copies are addressed by their author chain ID, never by the label ID.
  const matchingAuth = useMemo(() => (mapping?.copies ?? []).map((c) => c.auth).filter((c): c is string => !!c), [mapping]);
  const defaultMissing = state === "ready" && !!mapping?.defaultAuth && !chains.includes(mapping.defaultAuth);

  const visibleChains = useMemo(() => chains.filter((c) => !hiddenChains.includes(c)), [chains, hiddenChains]);

  /** Residue numbers actually present in the coordinates, grouped by the colour
   * their returned quality value maps to. Residues with no returned value are
   * left unpainted rather than given a default colour. */
  const qualityBuckets = useMemo(() => {
    const quality = source.quality;
    if (!quality) return null;
    const buckets = new Map<string, number[]>();
    for (const r of residues) {
      const color = qualityColor(quality.values[String(r.resi)]);
      if (!color) continue;
      const list = buckets.get(color) ?? [];
      list.push(r.resi);
      buckets.set(color, list);
    }
    return buckets.size ? Array.from(buckets.entries()) : null;
  }, [source.quality, residues]);
  const qualityCovered = useMemo(() => (source.quality
    ? residues.filter((r) => qualityColor(source.quality!.values[String(r.resi)]) != null).length
    : 0), [source.quality, residues]);

  const paint = useCallback(() => {
    const v = viewer.current;
    if (!v) return;
    v.setStyle({}, {});
    if (qualityBuckets) {
      for (const [color, residueNumbers] of qualityBuckets) {
        v.addStyle({ resi: residueNumbers }, { [representation]: { color } });
      }
    } else {
      for (const chain of visibleChains) {
        v.addStyle({ chain }, { [representation]: { colorscheme: "chain" } });
      }
    }
    if (hetatm) v.addStyle({ hetflag: true }, { stick: { radius: 0.18, colorscheme: "default" } });
    if (selected) {
      v.addStyle(
        { chain: selected.chain, resi: selected.resi },
        { stick: { radius: 0.3, color: "#c2410c" }, sphere: { radius: 0.5, color: "#c2410c" } },
      );
    }
    v.render();
  }, [visibleChains, representation, hetatm, selected, qualityBuckets]);

  useEffect(() => {
    let cancelled = false;
    const abort = new AbortController();
    setState("loading");
    setSelected(null);

    (async () => {
      try {
        const [mol, text] = await Promise.all([
          load3Dmol(),
          fetch(source.url, { signal: abort.signal }).then((r) => {
            if (!r.ok) throw new Error(`The structure file could not be retrieved (HTTP ${r.status}).`);
            return r.text();
          }),
        ]);
        if (cancelled || !host.current) return;

        host.current.innerHTML = "";
        const v = mol.createViewer(host.current, { backgroundColor: "white", antialias: true });
        v.addModel(text, source.format);

        const atoms = v.getModel().selectedAtoms({});
        const seen = new Set<string>();
        const found: StructureResidue[] = [];
        for (const a of atoms) {
          if (a.hetflag || a.resi == null || !a.resn) continue;
          const r: StructureResidue = { chain: a.chain ?? "A", resi: a.resi, icode: (a.icode ?? "").trim(), resn: a.resn };
          const k = key(r);
          if (!seen.has(k)) { seen.add(k); found.push(r); }
        }

        v.setClickable({}, true, (atom) => {
          if (atom.resi == null || !atom.resn) return;
          setSelected({ chain: atom.chain ?? "A", resi: atom.resi, icode: (atom.icode ?? "").trim(), resn: atom.resn });
        });

        viewer.current = v;
        setResidues(found);
        setChains(Array.from(new Set(found.map((r) => r.chain))));
        setHiddenChains([]);
        v.zoomTo();
        setState("ready");
      } catch (e) {
        if (cancelled) return;
        setError(e instanceof Error ? e.message : "The structure could not be displayed.");
        setState("error");
      }
    })();

    return () => {
      cancelled = true;
      abort.abort();
      /* Release the previous model and its WebGL canvas so swapping models does
       * not accumulate GPU contexts (browsers cap them, mobile especially). */
      const old = viewer.current as unknown as { spin?: (on: boolean) => void; clear?: () => void } | null;
      try { old?.spin?.(false); old?.clear?.(); } catch { /* viewer already torn down */ }
      const canvas = host.current?.querySelector("canvas");
      const gl = canvas?.getContext("webgl2") ?? canvas?.getContext("webgl");
      gl?.getExtension("WEBGL_lose_context")?.loseContext();
      if (host.current) host.current.innerHTML = "";
      viewer.current = null;
    };
  }, [source.url, source.format]);

  useEffect(() => { if (state === "ready") paint(); }, [state, paint]);

  useEffect(() => {
    if (state !== "ready") return;
    const d = mapping?.defaultAuth;
    setFocusChain(d && chains.includes(d) ? d : null);
  }, [state, chains, mapping, source.key]);

  useEffect(() => {
    const v = viewer.current;
    if (state !== "ready" || !v) return;
    v.zoomTo(focusChain ? { chain: focusChain } : undefined);
    v.render();
  }, [state, focusChain]);

  const reset = () => {
    setSelected(null);
    setHiddenChains([]);
    setRepresentation("cartoon");
    setHetatm(true);
    setFocusChain(mapping?.defaultAuth && chains.includes(mapping.defaultAuth) ? mapping.defaultAuth : null);
    if (spinning) { viewer.current?.spin(false); setSpinning(false); }
    viewer.current?.zoomTo();
    viewer.current?.render();
  };

  const screenshot = () => {
    const uri = viewer.current?.pngURI();
    if (!uri) return;
    const a = document.createElement("a");
    a.href = uri;
    a.download = `${source.id}.png`;
    a.click();
  };

  const fullscreen = () => {
    const el = shell.current;
    if (!el) return;
    if (document.fullscreenElement) void document.exitFullscreen();
    else void el.requestFullscreen?.().then(() => setTimeout(() => viewer.current?.resize(), 120));
  };

  const trackByChain = useMemo(() => {
    const map = new Map<string, StructureResidue[]>();
    for (const r of residues) {
      if (!map.has(r.chain)) map.set(r.chain, []);
      map.get(r.chain)!.push(r);
    }
    return Array.from(map.entries())
      .filter(([chain]) => !focusChain || chain === focusChain)
      .map(([chain, list]) => [chain, list.sort((a, b) => a.resi - b.resi)] as const);
  }, [residues, focusChain]);

  return (
    <div className="space-y-4">
      <div className="flex flex-wrap items-center gap-2">
        <StatusBadge kind={source.verified ? "success" : "warning"} label={source.provenance} />
        <span className="text-[0.68rem] uppercase tracking-[0.1em] text-muted-foreground">{source.tier}</span>
        <span className="font-mono text-xs text-muted-foreground">{source.id}</span>
      </div>

      <div ref={shell} className="relative overflow-hidden rounded-xl border border-border bg-background">
        <div ref={host} className="h-[380px] w-full sm:h-[440px]" />

        {state === "loading" && (
          <p className="absolute inset-0 flex items-center justify-center bg-background/85 text-xs uppercase tracking-[0.12em] text-muted-foreground" aria-live="polite">
            Loading structure…
          </p>
        )}
        {state === "error" && (
          <div className="absolute inset-0 flex items-center justify-center bg-background/95 p-6">
            <p className="max-w-sm text-center text-sm leading-6 text-muted-foreground">{error}</p>
          </div>
        )}

        {state === "ready" && (
          <div className="pointer-events-auto absolute right-3 top-3 flex flex-col items-end gap-2">
            <div className="flex gap-1.5 rounded-full border border-border bg-background/85 p-1 backdrop-blur-sm">
              <ToolButton label="Reset view" onClick={reset}><RotateCcw className="size-3.5" aria-hidden="true" /></ToolButton>
              <ToolButton label="Zoom in" onClick={() => { viewer.current?.zoom(1.2); viewer.current?.render(); }}><Maximize2 className="size-3.5" aria-hidden="true" /></ToolButton>
              <ToolButton
                label="Auto-spin"
                active={spinning}
                onClick={() => { const next = !spinning; setSpinning(next); viewer.current?.spin(next ? "y" : false); }}
              >
                <Orbit className="size-3.5" aria-hidden="true" />
              </ToolButton>
              <ToolButton label="Screenshot" onClick={screenshot}><Camera className="size-3.5" aria-hidden="true" /></ToolButton>
              <ToolButton label="Fullscreen" onClick={fullscreen}><Expand className="size-3.5" aria-hidden="true" /></ToolButton>
            </div>
            <div className="flex flex-wrap items-center justify-end gap-1.5 rounded-full border border-border bg-background/85 px-2 py-1 backdrop-blur-sm">
              <label className="sr-only" htmlFor="representation">Representation</label>
              <select
                id="representation"
                value={representation}
                onChange={(e) => setRepresentation(e.target.value as Representation)}
                className="rounded-full bg-transparent px-1.5 py-0.5 text-[0.65rem] font-semibold uppercase tracking-[0.1em] focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
              >
                {REPRESENTATIONS.map((r) => <option key={r} value={r}>{r}</option>)}
              </select>
              <button
                type="button"
                onClick={() => setHetatm(!hetatm)}
                aria-pressed={hetatm}
                className={`rounded-full px-2 py-0.5 text-[0.65rem] font-semibold uppercase tracking-[0.1em] transition-colors ${hetatm ? "bg-foreground text-background" : "text-muted-foreground"}`}
              >
                Ligands
              </button>
              {chains.map((c) => (
                <button
                  key={c}
                  type="button"
                  onClick={() => setHiddenChains((prev) => (prev.includes(c) ? prev.filter((x) => x !== c) : [...prev, c]))}
                  aria-pressed={!hiddenChains.includes(c)}
                  title={`Chain ${c} visibility`}
                  className={`rounded-full px-2 py-0.5 font-mono text-[0.65rem] font-semibold transition-colors ${hiddenChains.includes(c) ? "text-muted-foreground" : "bg-foreground text-background"}`}
                >
                  {c}
                </button>
              ))}
            </div>
          </div>
        )}
      </div>

      <p className="text-[0.7rem] leading-5 text-muted-foreground">
        Drag to rotate, scroll to zoom, right-drag to pan. Click any residue in the structure to select it.
      </p>

      {/* sequence ↔ structure track */}
      {state === "ready" && (
        <div className="rounded-xl border border-border bg-card/60 p-4">
          <div className="flex flex-wrap items-baseline justify-between gap-2">
            <p className="text-[0.7rem] font-semibold uppercase tracking-[0.12em]">Structure sequence track</p>
            <p className="text-[0.68rem] text-muted-foreground">
              {selected
                ? `Selected chain ${selected.chain}, residue ${selected.resn} ${selected.resi}${selected.icode}`
                : "No residue selected"}
            </p>
          </div>

          <div className="mt-3 flex flex-wrap items-center gap-2 text-[0.7rem]">
            <label htmlFor="track-chain" className="font-semibold">Chain shown</label>
            <select
              id="track-chain"
              value={focusChain ?? ""}
              onChange={(e) => setFocusChain(e.target.value || null)}
              className="rounded-md border border-input bg-background px-2 py-1 font-mono text-[0.7rem] focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring"
            >
              <option value="">All chains</option>
              {matchingAuth.filter((c) => chains.includes(c)).length > 0 && (
                <optgroup label="Matching query entity">
                  {(mapping?.copies ?? []).filter((c) => c.auth && chains.includes(c.auth)).map((c) => (
                    <option key={`m-${c.auth}`} value={c.auth!}>Author {c.auth} (label {c.label ?? "—"}{c.unobserved != null ? `, ${c.unobserved} unobserved` : ""})</option>
                  ))}
                </optgroup>
              )}
              <optgroup label={matchingAuth.length ? "Other chains in this structure" : "Chains in this structure"}>
                {chains.filter((c) => !matchingAuth.includes(c)).map((c) => <option key={`o-${c}`} value={c}>Author {c}</option>)}
              </optgroup>
            </select>
            {focusChain && matchingAuth.includes(focusChain) && (
              <StatusBadge kind="success" label={`Matches query${mapping?.entityDescription ? `: ${mapping.entityDescription}` : ""}`} />
            )}
          </div>
          {(!mapping || mapping.status === "unmapped") && (
            <p className="mt-2 text-[0.7rem] leading-5 text-muted-foreground">
              {mapping ? "The backend did not report which author chain matches your query, so no chain is presented as the match. Choose any chain to inspect it." : "No chain-matching metadata accompanies this structure. Choose any chain to inspect it."}
            </p>
          )}
          {defaultMissing && (
            <p className="mt-2 text-[0.7rem] leading-5 text-foreground">
              The reported matching author chain {mapping!.defaultAuth} was not found in this coordinate file, so all chains are shown and none is claimed as the match.
            </p>
          )}

          {residues.length === 0 ? (
            <div className="mt-3">
              <AbsentValue kind="not-calculable" reason="This structure contains no standard amino acid residues to track." />
            </div>
          ) : (
            <div className="mt-3 space-y-3">
              {trackByChain.map(([chain, list]) => (
                <div key={chain}>
                  <p className="text-[0.66rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground">
                    Chain {chain} · {list.length} resolved residues · numbering {list[0]!.resi}–{list[list.length - 1]!.resi}
                  </p>
                  <div className="mt-1.5 flex flex-wrap gap-px font-mono text-[0.7rem]">
                    {list.map((r) => {
                      const isSelected = selected && key(selected) === key(r);
                      const qualityValue = source.quality?.values[String(r.resi)];
                      const quality = qualityColor(qualityValue);
                      return (
                        <button
                          key={key(r)}
                          type="button"
                          onClick={() => setSelected(r)}
                          title={`Chain ${r.chain} · ${r.resn} ${r.resi}${r.icode}${quality ? ` · ${source.quality!.label} ${qualityValue!.toFixed(3)}` : ""}`}
                          style={quality && !isSelected ? { background: quality, color: "#fff" } : undefined}
                          className={`size-[18px] rounded-[3px] transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-ring ${
                            isSelected ? "bg-foreground text-background" : quality ? "" : "bg-muted text-foreground hover:bg-accent/30"
                          }`}
                        >
                          {one(r.resn)}
                        </button>
                      );
                    })}
                  </div>
                </div>
              ))}
            </div>
          )}

          {source.quality && (
            <div className="mt-3 rounded-lg border border-border bg-background/60 p-3">
              <p className="text-[0.66rem] font-semibold uppercase tracking-[0.1em] text-muted-foreground">
                Residue colouring · {source.quality.label}
              </p>
              <p className="mt-1 text-[0.7rem] leading-5 text-muted-foreground">
                {qualityCovered} of {residues.length} modelled residues carry a returned value. Residues without a value are
                left grey — no colour is invented for them.
              </p>
              <ul className="mt-2 flex flex-wrap gap-2 text-[0.66rem]">
                {QUALITY_BANDS.map((band) => (
                  <li key={band.color} className="flex items-center gap-1.5">
                    <span className="inline-block size-3 rounded-[3px]" style={{ background: band.color }} aria-hidden="true" />
                    <span className="tabular-nums">{band.label}</span>
                  </li>
                ))}
              </ul>
              <p className="mt-2 text-[0.66rem] leading-5 text-muted-foreground">
                Job <span className="font-mono">{source.quality.jobId}</span> · structure{" "}
                <span className="font-mono">{source.quality.structureId || "—"}</span>
              </p>
            </div>
          )}

          <div className="mt-4 border-t border-border pt-3 text-[0.7rem] leading-5 text-muted-foreground">
            <p>
              This track shows the structure's own residue numbering, chains and insertion codes, and only residues actually
              resolved in the coordinates. Gaps in the numbering are unresolved residues.
            </p>
            <p className="mt-1.5">
              The backend does not return a residue-level alignment between your query sequence
              {querySequence ? ` (${querySequence.length} residues)` : ""} and this structure, so no query numbering is drawn
              here. Structure position 1 is not query position 1, and the two must not be assumed equivalent.
            </p>
            {!source.verified && (source.key ?? "").startsWith("homology:") && (
              <p className="mt-1.5 text-foreground">
                Computational homology model generated on demand: it is not an experimental structure and its quality is not independently verified.
              </p>
            )}
            {!source.verified && !(source.key ?? "").startsWith("homology:") && (
              <p className="mt-1.5 text-foreground">
                Custom / user-provided structure: source and quality are not independently verified. A PDB or mmCIF file is a
                format, not evidence of experimental determination.
              </p>
            )}
          </div>
        </div>
      )}
    </div>
  );
}
