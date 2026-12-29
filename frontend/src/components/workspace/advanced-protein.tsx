import { Panel, Stat, StatGrid, num } from "@/components/workspace/parts";
import { Disclosure, ResultFooter } from "@/components/workspace/status";
import { AdvancedTable } from "@/components/workspace/advanced-result-ui";
import type {
  AdvancedProteinResponse, HydrophobicMoment, HydrophobicityStats, MultiScaleProfile,
} from "@/lib/api";

/**
 * Research Mode presentation for the advanced protein analysis response.
 * Presentation only: every value comes from the verified backend contract
 * (AdvancedProteinResponse); nothing is computed or substituted here.
 */

function scaleLabel(name: string): string {
  const known: Record<string, string> = {
    kyte_doolittle: "Kyte–Doolittle",
    hopp_woods: "Hopp–Woods",
    eisenberg: "Eisenberg",
    wimley_white: "Wimley–White",
  };
  return known[name] ?? name.replace(/_/g, " ");
}

const words = (value: string | null | undefined) => value ? value.replace(/_/g, " ") : null;

function contextLabel(context: string): string {
  const known: Record<string, string> = { alpha_helix: "α-helix", beta_strand: "β-strand" };
  return known[context] ?? context.replace(/_/g, " ");
}

function LineChart({ points, yLabel, caption }: {
  points: { x: number; y: number }[]; yLabel: string; caption: string;
}) {
  if (points.length < 2) return null;
  const width = 900;
  const height = 200;
  const xs = points.map((p) => p.x);
  const ys = points.map((p) => p.y);
  const minX = Math.min(...xs);
  const maxX = Math.max(...xs);
  const minY = Math.min(...ys, 0);
  const maxY = Math.max(...ys, 0);
  const x = (v: number) => (maxX === minX ? 0 : ((v - minX) / (maxX - minX)) * width);
  const y = (v: number) => height - (maxY === minY ? 0.5 : (v - minY) / (maxY - minY)) * height;
  const path = points.map((p, i) => `${i === 0 ? "M" : "L"}${x(p.x).toFixed(2)},${y(p.y).toFixed(2)}`).join(" ");
  return (
    <figure>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        className="h-[200px] w-full"
        role="img"
        aria-label={`${yLabel}: values from ${num(minY)} to ${num(maxY)} across ${points.length} points`}
      >
        <line x1="0" x2={width} y1={y(0)} y2={y(0)} stroke="var(--border)" strokeWidth="1" strokeDasharray="4 4" />
        <path d={path} fill="none" stroke="var(--molecule-blue)" strokeWidth="2" strokeLinejoin="round" />
      </svg>
      <figcaption className="mt-2 flex flex-wrap justify-between gap-2 text-[0.7rem] text-muted-foreground">
        <span>{num(minX)}</span>
        <span>{caption} · dashed line = 0</span>
        <span>{num(maxX)}</span>
      </figcaption>
    </figure>
  );
}

function ProfilePanel({ profile }: { profile: MultiScaleProfile }) {
  return (
    <Disclosure
      summary={scaleLabel(profile.scale_name)}
      meta={[words(profile.scale_property), words(profile.direction), profile.unit].filter(Boolean).join(" · ")}
    >
      <LineChart
        points={profile.points.map((p) => ({ x: p.position, y: p.value }))}
        yLabel={`${scaleLabel(profile.scale_name)} profile`}
        caption={`Residue position${profile.unit ? ` · ${profile.unit}` : ""}`}
      />
      {(profile.citation || profile.direction) && (
        <p className="text-[0.7rem] leading-5 text-muted-foreground">
          {[words(profile.direction), profile.citation].filter(Boolean).join(" · ")}
        </p>
      )}
    </Disclosure>
  );
}

function StatsSection({ stats }: { stats: HydrophobicityStats[] }) {
  return (
    <>
      <AdvancedTable
        label="Hydrophobicity statistics by scale"
        heads={["Scale", "Unit", "Mean", "Minimum", "Maximum", "Std dev", "Hydrophobic fraction"]}
        rows={stats.map((s) => [
          scaleLabel(s.scale_name),
          s.unit ?? "—",
          num(s.mean, 4),
          num(s.minimum, 4),
          num(s.maximum, 4),
          num(s.std_dev, 4),
          num(s.hydrophobic_fraction, 4),
        ])}
        empty="No per-scale statistics were returned."
      />
      {stats.filter((s) => s.high_hydrophobicity_segments.length > 0).map((s) => (
        <Disclosure
          key={s.scale_name}
          summary={`High-hydrophobicity segments — ${scaleLabel(s.scale_name)}`}
          meta={`${s.high_hydrophobicity_segments.length} segments · ${s.note}`}
        >
          <AdvancedTable
            label={`Segments on the ${scaleLabel(s.scale_name)} scale`}
            heads={["Start", "End", "Length", "Mean score"]}
            rows={s.high_hydrophobicity_segments.map((seg) => [
              typeof seg['start'] === "number" ? String(seg['start']) : "—",
              typeof seg['end'] === "number" ? String(seg['end']) : "—",
              typeof seg['length'] === "number" ? String(seg['length']) : "—",
              typeof seg['mean_score'] === "number" ? num(seg['mean_score'] as number, 4) : "—",
            ])}
            empty="No high-hydrophobicity segments were detected on this scale."
          />
        </Disclosure>
      ))}
    </>
  );
}

function MomentSection({ moment }: { moment: HydrophobicMoment }) {
  return (
    <Disclosure
      summary={`${contextLabel(moment.structural_context)} hydrophobic moment`}
      meta={`Window ${moment.window_size} residues · ${num(moment.angular_periodicity_deg, 1)}° periodicity`}
    >
      <StatGrid>
        <Stat label="Mean moment" value={num(moment.mean_moment, 4)} note="amphipathicity" />
        <Stat label="Maximum moment" value={num(moment.max_moment, 4)} note={`at residue ${moment.max_moment_position}`} />
        <Stat label="Window" value={`${moment.window_size}`} note="residues" />
<Stat label="Angular periodicity" value={`${num(moment.angular_periodicity_deg, 1)}°`} note={contextLabel(moment.structural_context)} />
        </StatGrid>
      <div className="mt-4">
        <LineChart
          points={moment.profile.map((p) => ({ x: p.position, y: p.value }))}
          yLabel={`${contextLabel(moment.structural_context)} hydrophobic moment profile`}
          caption="Window start (residue)"
        />
      </div>
      <p className="mt-2 text-[0.7rem] leading-5 text-muted-foreground">{moment.note}</p>
    </Disclosure>
  );
}

export function AdvancedProteinResults({ data }: { data: AdvancedProteinResponse }) {
  const groups = data.grouped_composition?.groups;
  const groupRows = groups
    ? Object.entries(groups).map(([name, g]) => [
        name.replace(/_/g, " "),
        typeof g['count'] === "number" ? String(g['count']) : "—",
        typeof g['percent'] === "number" ? `${num(g['percent'] as number, 2)}%` : "—",
      ])
    : [];
  const c = data.sequence_complexity;

  return (
    <>
      {data.charge_vs_ph && data.charge_vs_ph.points.length > 0 && (
        <Panel
          title="Charge vs. pH"
          meta={`Net-charge titration · ${data.charge_vs_ph.points.length} points`}
          action={undefined}
        >
          <LineChart
            points={data.charge_vs_ph.points.map((p) => ({ x: p.ph, y: p.charge }))}
            yLabel="Net charge vs. pH"
            caption="pH · net charge (elementary charges)"
          />
          <div className="mt-4">
            <StatGrid cols={2}>
              <Stat label="Isoelectric point (titration)" value={num(data.charge_vs_ph.isoelectric_point)} note="pH of zero net charge" />
              <Stat label="Points" value={`${data.charge_vs_ph.points.length}`} note="pH steps" />
            </StatGrid>
          </div>
          <ResultFooter
            method={data.charge_vs_ph.note}
            interpretation="The curve shows how the calculated net charge changes with pH; it crosses zero at the isoelectric point."
            limitations="Calculated from tabulated pKa values; it is not a measured titration."
          />
        </Panel>
      )}

      {groupRows.length > 0 && (
        <Panel title="Grouped biochemical composition" meta="Residue groups as classified by the platform">
          <AdvancedTable
            label="Residue groups"
            heads={["Group", "Residues", "Percent"]}
            rows={groupRows}
            empty="No residue groups were returned."
          />
          {data.grouped_composition?.note && (
            <p className="mt-3 text-[0.7rem] leading-5 text-muted-foreground">{data.grouped_composition.note}</p>
          )}
        </Panel>
      )}

      {c && (
        <Panel title="Sequence complexity" meta="Shannon entropy of the residue composition">
          <StatGrid>
            <Stat label="Shannon entropy" value={num(c.shannon_entropy, 4)} note="bits" />
            <Stat label="Normalized entropy" value={num(c.normalized_entropy, 4)} note="0–1" />
            <Stat label="Residue diversity" value={`${c.residue_diversity} / ${c.max_possible_diversity}`} note="distinct residues" />
            <Stat label="Dominant residue" value={c.dominant_residue} note={`${num(c.dominant_fraction * 100, 1)}% of residues`} />
          </StatGrid>
          <ResultFooter
            method={c.note}
            interpretation="Low entropy means the composition is dominated by few residue types; high entropy means a diverse composition."
            limitations="Entropy describes composition only; it does not locate low-complexity regions within the sequence."
          />
        </Panel>
      )}

      {data.multi_scale_profiles && data.multi_scale_profiles.length > 0 && (
        <Panel title="Multi-scale hydropathy" meta={`${data.multi_scale_profiles.length} scales · windowed profiles`}>
          <div className="space-y-3">
            {data.multi_scale_profiles.map((p) => <ProfilePanel key={p.scale_name} profile={p} />)}
          </div>
          <ResultFooter
            method="Each scale assigns every residue a published hydrophobicity value, averaged over the sliding window."
            interpretation="Scales disagree by design; compare shapes across scales rather than treating any one value as definitive."
            limitations="A hydrophobic peak on any scale is not by itself evidence of a transmembrane segment."
          />
        </Panel>
      )}

      {data.hydrophobicity_stats && data.hydrophobicity_stats.length > 0 && (
        <Panel title="Hydrophobicity statistics" meta="Per-scale summary of the windowed profiles">
          <StatsSection stats={data.hydrophobicity_stats} />
        </Panel>
      )}

      {data.hydrophobic_moments && data.hydrophobic_moments.length > 0 && (
        <Panel title="Hydrophobic moments" meta="Amphipathicity for helix and strand periodicities">
          <div className="space-y-3">
            {data.hydrophobic_moments.map((m) => <MomentSection key={m.structural_context} moment={m} />)}
          </div>
          <ResultFooter
            method="The hydrophobic moment measures the periodicity of hydrophobic residues at the angular repeat of an α-helix or β-strand."
            interpretation="A high moment at helix or strand periodicity suggests an amphipathic segment worth investigating."
            limitations="A hydrophobic moment is a compositional signal; it does not prove a helix, strand or membrane association."
          />
        </Panel>
      )}

      <Disclosure summary="Raw API response" meta="Complete advanced response as returned by the platform — debugging view">
        <pre className="max-h-96 overflow-auto whitespace-pre-wrap break-words rounded-lg bg-muted/50 p-3 font-mono text-[0.7rem] leading-5">
          {JSON.stringify(data, null, 2)}
        </pre>
      </Disclosure>
    </>
  );
}
