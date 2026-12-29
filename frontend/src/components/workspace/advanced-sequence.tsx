import type { ReactNode } from "react";
import { Activity, Dna, Fingerprint, Layers, ScanSearch, Scissors, Thermometer, Weight } from "lucide-react";
import { Accordion } from "@/components/ui/accordion";
import { AdvancedDetail, AdvancedTable } from "@/components/workspace/advanced-result-ui";

import { CopyButton, KeyValues, Panel, SequenceBlock, Stat, StatGrid, int, num } from "@/components/workspace/parts";
import { Provenance, ResultFooter } from "@/components/workspace/status";
import type { AdvancedSequenceAnalyzeResponse } from "@/lib/api";

/** Renders only sections and fields the advanced endpoint actually returned. */
export function AdvancedSequenceResults({ data }: { data: AdvancedSequenceAnalyzeResponse }) {
  const thermo = data.thermodynamic_analysis;
  const mw = data.molecular_weight_analysis;
  const ent = data.entropy_profile;
  const low = data.low_complexity_analysis;
  const win = data.sliding_window_analysis;
  const kmer = data.kmer_analysis;
  const motif = data.motif_scan_result;
  const digest = data.restriction_digestion_analysis;
  const rc = data.reverse_complement_analysis;
  const has = (v: unknown) => v !== null && v !== undefined;
  const count = (rows: unknown[] | undefined, label: string) => rows ? `${rows.length.toLocaleString()} ${label}` : `${label}: not reported`;

  return (
    <div className="composition-advanced min-w-0 space-y-3">
      <Panel title="Advanced composition" meta={`Advanced analysis ${data.analysis_id}`}>
        <StatGrid>
          <Stat label="GC content" value={`${num(data.gc_percent)}%`} />
          <Stat label="AT content" value={`${num(data.at_percent)}%`} />
          <Stat label="GC skew" value={num(data.gc_skew, 4)} note="(G − C) / (G + C)" />
          <Stat label="AT skew" value={num(data.at_skew, 4)} note="(A − T) / (A + T)" />
        </StatGrid>
      </Panel>

      <div className="flex items-center gap-2 border-b border-border pb-2 pt-2">
        <Layers className="size-4 text-primary" aria-hidden="true" />
        <h2 className="font-display text-sm font-semibold">Advanced evidence</h2>
      </div>
      <Accordion type="multiple" className="space-y-2">
      {thermo && (
        <AdvancedDetail title="Thermodynamics and melting temperature" icon={Thermometer} summary={has(thermo.primary_recommended_tm) ? `Recommended Tm ${num(thermo.primary_recommended_tm)} °C` : undefined}>
          <StatGrid>
            {has(thermo.primary_recommended_tm) && <Stat label="Recommended Tm" value={`${num(thermo.primary_recommended_tm)} °C`} />}
            {has(thermo.santalucia_nn_tm) && <Stat label="SantaLucia NN" value={`${num(thermo.santalucia_nn_tm)} °C`} />}
            {has(thermo.marmur_doty_tm) && <Stat label="Marmur–Doty" value={`${num(thermo.marmur_doty_tm)} °C`} />}
            {has(thermo.schildkraut_tm) && <Stat label="Schildkraut" value={`${num(thermo.schildkraut_tm)} °C`} />}
            {has(thermo.wallace_rule_tm) && <Stat label="Wallace rule" value={`${num(thermo.wallace_rule_tm)} °C`} note="Intended for short oligos" />}
            {has(thermo.delta_h_kcal_mol) && <Stat label="ΔH" value={num(thermo.delta_h_kcal_mol)} note="kcal/mol" />}
            {has(thermo.delta_s_cal_mol_k) && <Stat label="ΔS" value={num(thermo.delta_s_cal_mol_k)} note="cal/(mol·K)" />}
            {has(thermo.delta_g_kcal_mol_37c) && <Stat label="ΔG at 37 °C" value={num(thermo.delta_g_kcal_mol_37c)} note="kcal/mol" />}
          </StatGrid>
          <div className="mt-4">
            <KeyValues
              rows={[
                ["Na⁺ concentration", has(thermo.salt_na_mm) ? `${num(thermo.salt_na_mm, 1)} mM` : null],
                ["Primer concentration", has(thermo.primer_concentration_nm) ? `${num(thermo.primer_concentration_nm, 1)} nM` : null],
                ["Recommendation", thermo.recommendation_rationale ?? null],
              ]}
            />
          </div>
          <ResultFooter
            method="Melting temperatures calculated by the platform using several published models under the stated salt and primer conditions."
            interpretation="Models disagree by design. Use the recommended value as the primary estimate and the others for comparison."
            limitations="These are calculated estimates, not measured melting points. Long sequences and the Wallace rule can give unrealistic values."
          />
        </AdvancedDetail>
      )}

      {mw && (
        <AdvancedDetail title="Molecular weight" icon={Weight} summary={has(mw.ds_dna_kda) ? `dsDNA ${num(mw.ds_dna_kda, 4)} kDa` : undefined}>
          <StatGrid cols={3}>
            {has(mw.ss_dna_daltons) && <Stat label="ssDNA" value={`${num(mw.ss_dna_daltons)} Da`} note={has(mw.ss_dna_kda) ? `${num(mw.ss_dna_kda, 4)} kDa` : null} />}
            {has(mw.ds_dna_daltons) && <Stat label="dsDNA" value={`${num(mw.ds_dna_daltons)} Da`} note={has(mw.ds_dna_kda) ? `${num(mw.ds_dna_kda, 4)} kDa` : null} />}
            {has(mw.ss_rna_daltons) && <Stat label="ssRNA" value={`${num(mw.ss_rna_daltons)} Da`} note={has(mw.ss_rna_kda) ? `${num(mw.ss_rna_kda, 4)} kDa` : null} />}
          </StatGrid>
          <div className="mt-4">
            <KeyValues
              rows={[
                ["Terminal groups", mw.terminal_group_assumption ?? null],
                ...Object.entries(mw.formula_disclosures ?? {}).map(([k, v]): [string, ReactNode] => [`Formula (${k})`, <span className="font-mono text-xs">{v}</span>]),
              ]}
            />
          </div>
        </AdvancedDetail>
      )}

      {ent && (
        <AdvancedDetail title="Sequence complexity and entropy" icon={Fingerprint} summary={has(ent.whole_sequence_entropy_bits) ? `Shannon entropy ${num(ent.whole_sequence_entropy_bits, 4)} bits` : undefined}>
          <StatGrid>
            <Stat label="Shannon entropy" value={has(ent.whole_sequence_entropy_bits) ? `${num(ent.whole_sequence_entropy_bits, 4)} bits` : "Not reported"} />
            {has(ent.max_possible_entropy_bits) && <Stat label="Maximum possible" value={`${num(ent.max_possible_entropy_bits, 2)} bits`} />}
            {has(ent.normalized_entropy) && <Stat label="Normalised entropy" value={num(ent.normalized_entropy, 4)} />}
            {has(ent.sliding_window_entropy_mean) && <Stat label="Mean window entropy" value={`${num(ent.sliding_window_entropy_mean, 4)} bits`} />}
          </StatGrid>
          {ent.symbol_probabilities && Object.keys(ent.symbol_probabilities).length > 0 && (
            <div className="mt-4">
              <KeyValues rows={[
                ["Symbols observed", has(ent.unique_symbols_observed) ? `${ent.unique_symbols_observed} of ${ent.alphabet_size ?? "?"}` : null],
                ["Symbol probabilities", Object.entries(ent.symbol_probabilities).map(([k, v]) => `${k}: ${num(v, 4)}`).join(" · ")],
              ]} />
            </div>
          )}
        </AdvancedDetail>
      )}

      {low && (
        <AdvancedDetail title="Low complexity, homopolymers and repeats" icon={Dna} summary={`${count(low.homopolymers, "homopolymers")} · ${count(low.short_tandem_repeats, "tandem repeats")}`}>
          <StatGrid cols={2}>
            <Stat label="Low-complexity bases" value={int(low.total_low_complexity_bases)} />
            <Stat label="Low-complexity fraction" value={has(low.low_complexity_percent) ? `${num(low.low_complexity_percent)}%` : "—"} />
          </StatGrid>
          <div className="mt-4 space-y-4">
            <SimpleTable label="Homopolymers" empty="No homopolymer runs reported." heads={["Base", "Start", "End", "Length", "Sequence"]}
              rows={(low.homopolymers ?? []).map((h) => [h.base, h.start_1based, h.end_1based, h.length, <Mono>{h.sequence}</Mono>])} />
            <SimpleTable label="Short tandem repeats" empty="No short tandem repeats reported." heads={["Unit", "Unit length", "Copies", "Start", "End", "Sequence"]}
              rows={(low.short_tandem_repeats ?? []).map((r) => [<Mono>{r.unit}</Mono>, r.unit_length, r.repeat_count, r.start_1based, r.end_1based, <Mono>{r.full_sequence}</Mono>])} />

          </div>
        </AdvancedDetail>
      )}

      {win && (
        <AdvancedDetail title="Sliding-window GC/AT and skew" icon={Activity} summary={`${count(win.windows, "window records")} · window ${win.window_size ?? "Not reported"} bp · step ${win.step_size ?? "Not reported"} bp`}>
          <StatGrid>
            {has(win.mean_gc_percent) && <Stat label="Mean GC" value={`${num(win.mean_gc_percent)}%`} note={has(win.min_gc_percent) ? `range ${num(win.min_gc_percent)}–${num(win.max_gc_percent)}%` : null} />}
            {has(win.mean_at_percent) && <Stat label="Mean AT" value={`${num(win.mean_at_percent)}%`} />}
            {has(win.mean_gc_skew) && <Stat label="Mean GC skew" value={num(win.mean_gc_skew, 4)} note={has(win.min_gc_skew) ? `range ${num(win.min_gc_skew, 4)} to ${num(win.max_gc_skew, 4)}` : null} />}
            {has(win.mean_at_skew) && <Stat label="Mean AT skew" value={num(win.mean_at_skew, 4)} />}
          </StatGrid>
          <KeyValues rows={[["Reported windows", win.total_windows], ["Mean entropy (bits)", win.mean_entropy]]} />
          <div className="mt-4">
            <SimpleTable label="Windows" empty="No windows reported." heads={["#", "Start", "End", "Length", "GC %", "AT %", "GC skew", "AT skew", "Entropy (bits)", "Ambiguous"]}
              rows={(win.windows ?? []).map((w) => [w.window_index, w.start_1based, w.end_1based, w.window_length, num(w.gc_percent), num(w.at_percent), num(w.gc_skew, 4), num(w.at_skew, 4), num(w.shannon_entropy, 4), w.ambiguous_count])} />
          </div>
        </AdvancedDetail>
      )}

      {(kmer || low?.repeated_kmers) && (
        <AdvancedDetail title="K-mer analysis and occurrences" icon={Layers} summary={`${count(kmer?.profiles ? Object.keys(kmer.profiles) : undefined, "profiles")} · ${count(low?.repeated_kmers, "repeated k-mer records")}`}>
          {kmer?.exclude_ambiguous !== undefined && <p className="text-xs text-muted-foreground">{kmer.exclude_ambiguous ? "Ambiguous k-mers excluded" : "Ambiguous k-mers not excluded"}</p>}
            <SimpleTable label="Repeated k-mers" empty="No repeated k-mers reported." heads={["K-mer", "Length", "Occurrences", "Positions"]}
              rows={(low?.repeated_kmers ?? []).map((r) => [<Mono>{r.kmer}</Mono>, r.length, r.occurrences_count, (r.positions_1based ?? []).join(", ")])} />
          <div className="space-y-5">
            {Object.entries(kmer?.profiles ?? {}).map(([k, p]) => (
              <div key={k}>
                <p className="mb-2 text-xs text-muted-foreground">
                  k = {p.k ?? k} · {int(p.unique_kmers_observed)} of {int(p.possible_kmers_count)} possible observed · {int(p.total_valid_kmers)} counted
                  {has(p.cpg_observed_expected_ratio) && ` · CpG observed/expected ${num(p.cpg_observed_expected_ratio, 4)}`}
                </p>
                <SimpleTable label={`${k}-mers`} empty="No k-mers reported." heads={["K-mer", "Observed", "Frequency", "Expected", "Obs/Exp"]}
                  rows={(p.kmers ?? []).map((e) => [<Mono>{e.kmer}</Mono>, e.observed_count, num(e.frequency, 4), num(e.expected_count, 2), num(e.observed_expected_ratio, 4)])} />
              </div>
            ))}
          </div>
        </AdvancedDetail>
      )}

      {motif && (
        <AdvancedDetail title="Motif scan" icon={ScanSearch} summary={count(motif.matches, "match records")}>
          {(motif.motifs_queried ?? []).length === 0 && !(motif.matches ?? []).length ? (
            <p className="text-sm text-muted-foreground">No motifs were requested. Add motifs in the input panel to scan for them.</p>
          ) : (
            <SimpleTable label="Motif matches" empty="No matches found for the requested motifs." heads={["Motif", "Strand", "Start", "End", "Match", "5′ flank", "3′ flank"]}
              rows={(motif.matches ?? []).map((m) => [<Mono>{m.motif}</Mono>, m.strand, m.start_1based, m.end_1based, <Mono>{m.matched_sequence}</Mono>, <Mono>{m.flanking_5p}</Mono>, <Mono>{m.flanking_3p}</Mono>])} />
          )}
        </AdvancedDetail>
      )}

      {digest && (
        <AdvancedDetail title="Restriction digestion" icon={Scissors} summary={count(digest.results, "enzyme results")}>
          {(digest.results ?? []).length === 0 ? (
            <p className="text-sm text-muted-foreground">No enzymes were evaluated. Add enzyme names in the input panel to simulate a digest.</p>
          ) : (
            <div className="space-y-5">
              {(digest.results ?? []).map((r, i) => (
                <div key={`${r.enzyme_name}-${i}`}>
                  <p className="mb-2 max-h-32 overflow-auto break-words text-xs text-muted-foreground" tabIndex={0}>
                    <strong className="text-foreground">{r.enzyme_name}</strong> · site <span className="font-mono">{r.recognition_site}</span> · {int(r.cut_count)} cuts
                    {(r.cut_positions_1based ?? []).length > 0 && ` at ${(r.cut_positions_1based ?? []).join(", ")}`}
                  </p>
                  {r.fragment_sizes && <p className="max-h-24 overflow-auto break-words text-xs text-muted-foreground" tabIndex={0}>Fragment sizes (bp): {r.fragment_sizes.join(", ")}</p>}
                  <SimpleTable label={`${r.enzyme_name} fragments`} empty="No fragments reported." heads={["#", "Start", "End", "Length", "Sequence"]}
                    rows={(r.fragments ?? []).map((f) => [f.fragment_index, f.start_1based, f.end_1based, f.length, <Mono>{f.sequence}</Mono>])} />
                </div>
              ))}
            </div>
          )}
          <ResultFooter method="In-silico digest of the linear input against the platform's enzyme catalogue." interpretation="Fragment sizes assume complete digestion." limitations="Methylation sensitivity, star activity and partial digestion are not modelled." />
        </AdvancedDetail>
      )}

      </Accordion>

      {rc?.reverse_complement_sequence && (
        <Panel title="Reverse complement" meta={`${int(rc.length)} nt · GC ${num(rc.gc_percent)}%`} action={<CopyButton value={rc.reverse_complement_sequence} />}>
          <SequenceBlock sequence={rc.reverse_complement_sequence} />
          <div className="mt-4">
            <KeyValues rows={[
              ["AT content", has(rc.at_percent) ? `${num(rc.at_percent)}%` : null],
              ["Original hash", rc.original_sequence_hash ? <Mono>{rc.original_sequence_hash}</Mono> : null],
              ["Reverse complement hash", rc.reverse_complement_hash ? <Mono>{rc.reverse_complement_hash}</Mono> : null],
            ]} />
          </div>
        </Panel>
      )}

      <Provenance
        title="Advanced analysis provenance"
        rows={[
          { label: "Analysis ID", value: <Mono>{data.analysis_id}</Mono> },
          { label: "Sequence ID", value: <Mono>{data.sequence_id}</Mono> },
          { label: "Sequence hash", value: data.sequence_hash ? <Mono>{data.sequence_hash}</Mono> : null },
          { label: "Software version", value: data.software_version },
          { label: "Biopython version", value: data.biopython_version },
          { label: "Created", value: data.created_at },
        ]}
      />
    </div>
  );
}

function Mono({ children }: { children: ReactNode }) {
  return <span className="break-all font-mono text-xs">{children}</span>;
}

const SimpleTable = AdvancedTable;
