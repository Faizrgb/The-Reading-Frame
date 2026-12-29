import { useEffect, useMemo, useRef, useState } from "react";
import { useMutation, useQuery } from "@tanstack/react-query";
import { Button } from "@/components/ui/button";
import { api, type HomologyV2JobStatusResponse } from "@/lib/api";
import {
  benchmarkBelongsToJob, benchmarkCoverage, benchmarkFingerprint, benchmarkReference, benchmarkRequest,
  benchmarkResiduePoints, numField, qualityByResidue, strField, type BenchmarkInputs, type ResidueQuality,
  jobLabel, jobMatches,
} from "@/lib/homology-benchmark";
import { Field, KeyValues, Notice, Panel, SelectInput, Stat, StatGrid, TextInput } from "./parts";
import { Disclosure, StatusBadge } from "./status";
import { AdvancedTable } from "./advanced-result-ui";

const num2 = (value: number | null | undefined, digits = 3) =>
  value == null || !Number.isFinite(value) ? "—" : value.toFixed(digits);
const pct = (value: number | null | undefined) =>
  value == null || !Number.isFinite(value) ? "—" : `${value.toFixed(2)}%`;

const DEFAULT_INPUTS: BenchmarkInputs = {
  referencePdbId: "", referenceChainId: "A", allowTemplateAsReference: false,
  runQmean: false, qmeanConsent: false, qmeanEmail: "", qmeanMethod: "qmeandisco",
};

/** Completed jobs the backend still holds, plus the job submitted in this session. */
function usableJobs(list: HomologyV2JobStatusResponse[] | undefined, current: HomologyV2JobStatusResponse | null) {
  const seen = new Set<string>();
  const out: HomologyV2JobStatusResponse[] = [];
  for (const job of [...(current ? [current] : []), ...(list ?? [])]) {
    if (seen.has(job.job_id)) continue;
    seen.add(job.job_id);
    if (job.lifecycle_status === "completed" && job.model_available === true) out.push(job);
  }
  return out;
}

export function HomologyBenchmark({ currentJob, onResidueQuality }: {
  currentJob: HomologyV2JobStatusResponse | null;
  onResidueQuality: (quality: ResidueQuality | null) => void;
}) {
  const [inputs, setInputs] = useState<BenchmarkInputs>(DEFAULT_INPUTS);
  const [manualJob, setManualJob] = useState(false);
  const [manualJobId, setManualJobId] = useState("");
  const [validation, setValidation] = useState("");
  const mounted = useRef(false);
  useEffect(() => { mounted.current = true; return () => { mounted.current = false; }; }, []);

  const jobs = useQuery({
    queryKey: ["homology-v2", "jobs"],
    queryFn: ({ signal }) => api.listHomologyJobs(signal),
    staleTime: 30_000, retry: false, refetchOnWindowFocus: false,
  });
  const options = useMemo(() => usableJobs(jobs.data, currentJob), [jobs.data, currentJob]);
  const [selectedJobId, setSelectedJobId] = useState("");
  const [jobSearch, setJobSearch] = useState("");
  const filtered = useMemo(() => options.filter((job) => job.job_id === selectedJobId || jobMatches(job, jobSearch)), [options, jobSearch, selectedJobId]);
  /* The job this session just produced wins over the backend list, and keeps
   * winning until the user picks a different job by hand. */
  const [userPickedJob, setUserPickedJob] = useState(false);
  useEffect(() => {
    if (userPickedJob) return;
    const preferred = currentJob ?? options[0];
    if (preferred && preferred.job_id !== selectedJobId) setSelectedJobId(preferred.job_id);
  }, [currentJob, options, selectedJobId, userPickedJob]);

  const activeJobId = manualJob ? manualJobId.trim() : selectedJobId;
  const activeJob = options.find((job) => job.job_id === activeJobId) ?? null;
  const fingerprint = benchmarkFingerprint(inputs);

  const benchmark = useMutation({
    mutationFn: ({ jobId, body }: { jobId: string; body: ReturnType<typeof benchmarkRequest>; inputs: BenchmarkInputs }) =>
      api.benchmarkHomologyJob(jobId, body),
    retry: false,
  });

  const shown = benchmark.data && benchmark.variables
    && benchmark.variables.jobId === activeJobId
    && benchmarkFingerprint(benchmark.variables.inputs) === fingerprint
    && benchmark.data.job_id === activeJobId
    ? benchmark.data : undefined;
  const benchmarkReport = shown && activeJob && !benchmarkBelongsToJob(shown, activeJob)
    ? undefined : shown;
  const accuracy = benchmarkReport?.accuracy_benchmark ?? null;
  const quality = benchmarkReport?.independent_quality ?? null;
  const residuePoints = useMemo(() => benchmarkReport ? benchmarkResiduePoints(benchmarkReport) : [], [benchmarkReport]);

  /* Publish residue-level quality to the shared 3D viewer only while the
   * benchmark still matches the job and the inputs it was run with. */
  useEffect(() => {
    if (!benchmarkReport || !activeJob || !residuePoints.length) { onResidueQuality(null); return; }
    const lddt = qualityByResidue(residuePoints, "actual_local_lddt");
    const qmean = qualityByResidue(residuePoints, "qmeandisco_local_score");
    const values = Object.keys(lddt).length ? lddt : qmean;
    if (!Object.keys(values).length) { onResidueQuality(null); return; }
    onResidueQuality({
      label: Object.keys(lddt).length
        ? `Actual local lDDT vs ${accuracy?.reference_pdb_id ?? "reference"}`
        : "Estimated local QMEANDisCo",
      values,
      jobId: activeJob.job_id,
      structureId: activeJob.generated_structure_id ?? "",
    });
  }, [benchmarkReport, activeJob, residuePoints, accuracy?.reference_pdb_id, onResidueQuality]);

  const run = () => {
    setValidation("");
    if (!activeJobId) { setValidation("Select a completed modelling job, or enter its job ID."); return; }
    if (!manualJob && !activeJob) { setValidation("The selected job is not a completed job with an available model."); return; }
    try {
      const body = benchmarkRequest(inputs);
      benchmark.mutate({ jobId: activeJobId, body, inputs });
    } catch (error) {
      setValidation(error instanceof Error ? error.message : "The benchmark request is incomplete.");
    }
  };

  const coverage = benchmarkReport ? benchmarkCoverage(benchmarkReport) : null;
  const qmean = quality?.qmean ?? null;
  const stereo = quality?.stereochemistry_and_molprobity ?? null;

  return <Panel
    title="Structural accuracy benchmark"
    meta="OpenStructure comparison against an experimental reference"
    action={<StatusBadge kind="warning" label="Computational model" />}
  >
    <div className="space-y-4">
      <Notice tone="info" title="This compares the generated model against an experimental reference structure. The scores measure geometric agreement with that reference — they are not experimental accuracy of the model." />

      <div className="space-y-3">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <p className="text-[0.7rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">Modelling job</p>
          <Button type="button" variant="outline" size="sm" onClick={() => { setManualJob((value) => !value); setValidation(""); }}>
            {manualJob ? "Choose from the job list" : "Enter a job ID instead"}
          </Button>
        </div>

        {manualJob ? (
          <Field label="Modelling job ID" hint="The job must be completed and have a generated model.">
            <TextInput
              aria-label="Modelling job ID" value={manualJobId} disabled={benchmark.isPending}
              onChange={(event) => { setManualJobId(event.target.value.trim()); setValidation(""); }}
              placeholder="e.g. db91836f-191a-498a-9ea6-4a374f5f1524"
            />
          </Field>
        ) : (
          <div className="space-y-2">
          <Field label="Search completed jobs" hint={jobSearch ? `${filtered.length} of ${options.length} jobs match.` : "Filter by protein, template, length, structure ID or job ID."}>
            <TextInput
              type="search" aria-label="Search completed jobs" value={jobSearch} disabled={benchmark.isPending || jobs.isPending}
              onChange={(event) => setJobSearch(event.target.value)} placeholder="e.g. kinase, 1UBQ, 194"
            />
          </Field>
          <Field label="Completed modelling job" hint={jobs.isError ? `The job list could not be retrieved: ${jobs.error.message}. You can enter a job ID instead.` : "Only completed jobs with an available model are listed."}>
            <SelectInput
              aria-label="Completed modelling job" value={selectedJobId} disabled={benchmark.isPending || jobs.isPending}
              onChange={(event) => { setUserPickedJob(true); setSelectedJobId(event.target.value); setValidation(""); }}
            >
              <option value="">{jobs.isPending ? "Loading jobs…" : options.length ? "Select a completed job" : "No completed jobs are available"}</option>
              {filtered.map((job) => (
                <option key={job.job_id} value={job.job_id}>
                  {jobLabel(job)}
                </option>
              ))}
            </SelectInput>
          </Field>
          </div>
        )}
        {jobs.isError && <Notice tone="warning" title={`Job list unavailable: ${jobs.error.message}`} />}
        {activeJob && <KeyValues rows={[
          ["Job ID", <span className="font-mono text-xs">{activeJob.job_id}</span>],
          ["Generated structure", <span className="font-mono text-xs">{activeJob.generated_structure_id ?? "—"}</span>],
          ["Template", `${activeJob.template_pdb_id} · author chain ${activeJob.template_chain_id}`],
          ["Target length", `${activeJob.target_length} residues`],
        ]} />}
      </div>

      <div className="grid gap-3 sm:grid-cols-2">
        <Field label="Reference PDB ID" hint="Four-character experimental structure to compare against.">
          <TextInput
            aria-label="Reference PDB ID" value={inputs.referencePdbId} disabled={benchmark.isPending}
            onChange={(event) => setInputs((value) => ({ ...value, referencePdbId: event.target.value.toUpperCase() }))}
            placeholder="e.g. 2C95"
          />
        </Field>
        <Field label="Reference chain" hint="Author chain ID or mmCIF label chain ID.">
          <TextInput
            aria-label="Reference chain" value={inputs.referenceChainId} disabled={benchmark.isPending}
            onChange={(event) => setInputs((value) => ({ ...value, referenceChainId: event.target.value.toUpperCase() }))}
            placeholder="A"
          />
        </Field>
      </div>

      <label className="flex items-start gap-2 text-xs leading-5 text-muted-foreground">
        <input
          type="checkbox" className="mt-0.5 size-4 shrink-0 accent-accent" disabled={benchmark.isPending}
          checked={inputs.allowTemplateAsReference}
          onChange={(event) => setInputs((value) => ({ ...value, allowTemplateAsReference: event.target.checked }))}
        />
        <span>Allow the modelling template to be used as the reference. Leave unchecked for a blind benchmark against an independent experimental structure.</span>
      </label>

      <div className="rounded-xl border border-border p-3">
        <label className="flex items-start gap-2 text-xs leading-5">
          <input
            type="checkbox" className="mt-0.5 size-4 shrink-0 accent-accent" disabled={benchmark.isPending}
            checked={inputs.runQmean}
            onChange={(event) => setInputs((value) => ({ ...value, runQmean: event.target.checked, qmeanConsent: event.target.checked ? value.qmeanConsent : false }))}
          />
          <span className="font-semibold">Request external QMEAN assessment</span>
        </label>
        <p className="mt-1.5 text-xs leading-5 text-muted-foreground">
          QMEANDisCo / QMEAN4/6 are computed by the external SWISS-MODEL service, which means the model coordinates are uploaded
          to that service. This box is unchecked by default and nothing is sent until you consent.
        </p>
        {inputs.runQmean && <div className="mt-3 space-y-3">
          <label className="flex items-start gap-2 text-xs leading-5">
            <input
              type="checkbox" className="mt-0.5 size-4 shrink-0 accent-accent" disabled={benchmark.isPending}
              checked={inputs.qmeanConsent}
              onChange={(event) => setInputs((value) => ({ ...value, qmeanConsent: event.target.checked }))}
            />
            <span>I consent to uploading this model's coordinates to the external SWISS-MODEL QMEAN service.</span>
          </label>
          <Field label="Email for the QMEAN submission" hint="The SWISS-MODEL service requires an email address to accept a submission.">
            <TextInput
              type="email" aria-label="Email for the QMEAN submission" value={inputs.qmeanEmail} disabled={benchmark.isPending}
              onChange={(event) => setInputs((value) => ({ ...value, qmeanEmail: event.target.value }))}
              placeholder="you@example.org"
            />
          </Field>
          <Field label="QMEAN method">
            <SelectInput
              aria-label="QMEAN method" value={inputs.qmeanMethod} disabled={benchmark.isPending}
              onChange={(event) => setInputs((value) => ({ ...value, qmeanMethod: event.target.value }))}
            >
              <option value="qmeandisco">QMEANDisCo</option>
              <option value="qmean">QMEAN</option>
            </SelectInput>
          </Field>
        </div>}
      </div>

      {validation && <Notice tone="error" title={validation} />}
      {benchmark.isError && <Notice tone="error" title={(benchmark.error as Error).message} />}

      <Button type="button" variant="frame" className="h-auto min-h-10 w-full max-w-full whitespace-normal py-2 text-center sm:w-auto" disabled={benchmark.isPending || !activeJobId} onClick={run}>
        {benchmark.isPending ? "Running structural accuracy benchmark…" : "Run Structural Accuracy Benchmark"}
      </Button>

      {benchmark.isPending && <p role="status" className="text-xs text-muted-foreground">Comparing coordinates with OpenStructure. This can take a few seconds.</p>}

      {benchmarkReport && !accuracy && <Notice tone="warning" title="The benchmark did not return an accuracy result. Nothing is presented as a score." />}

      {accuracy && <>
        <div className="space-y-2">
          <StatusBadge kind={accuracy.status === "completed" ? "success" : accuracy.status === "no_reference_supplied" ? "unavailable" : "error"} label={`benchmark ${accuracy.status}`} />
          <p className="text-sm leading-6">{accuracy.status_message}</p>
        </div>

        <StatGrid cols={3}>
          <Stat label="TM-score" value={num2(accuracy.tm_score)} note="0–1, geometric agreement with the reference" />
          <Stat label="lDDT (all-atom)" value={num2(accuracy.lddt_global)} note="0–1, local distance agreement" />
          <Stat label="Backbone lDDT" value={num2(accuracy.bb_lddt_global)} note="0–1, C-alpha local agreement" />
          <Stat label="GDT-TS" value={num2(accuracy.gdt_ts)} note="0–1, 1/2/4/8 Å cutoffs" />
          <Stat label="GDT-HA" value={num2(accuracy.gdt_ha)} note="0–1, 0.5/1/2/4 Å cutoffs" />
          <Stat label="Cα RMSD" value={accuracy.ca_rmsd_angstrom == null ? "—" : `${num2(accuracy.ca_rmsd_angstrom, 3)} Å`} note="after rigid superposition" />
        </StatGrid>

        <div className="mt-4">
          <p className="text-[0.7rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">Coverage — two different quantities</p>
          <StatGrid cols={2}>
            <Stat
              label="Template-supported coverage"
              value={pct(coverage?.templateSupportedCoveragePercent ?? null)}
              note="Share of the target supported by the template alignment (report sequence_coverage_percent)."
            />
            <Stat
              label="Model completeness"
              value={pct(coverage?.modelCompletenessPercent ?? null)}
              note="Share of the target present in the model coordinates (structural validation)."
            />
          </StatGrid>
          <StatGrid cols={2}>
            <Stat label="Model mapped to reference" value={pct(accuracy.comparison_coverage_of_model_percent)} note="Residues compared against reference coordinates." />
            <Stat label="Reference mapped to model" value={pct(accuracy.comparison_coverage_of_reference_percent)} note="Resolved reference residues matched by the model." />
          </StatGrid>
        </div>

        <Disclosure summary="Reference and comparison provenance" defaultOpen>
          <KeyValues rows={[
            ["Experimental reference", benchmarkReference(accuracy)],
            ["Reference title", accuracy.reference_title ?? "—"],
            ["Reference method", accuracy.reference_experimental_method ?? "—"],
            ["Reference resolution", accuracy.reference_resolution_angstrom == null ? "—" : `${num2(accuracy.reference_resolution_angstrom, 2)} Å`],
            ["Reference format", accuracy.reference_format ?? "—"],
            ["Reference residues", accuracy.reference_total_residues == null ? "—" : `${accuracy.reference_total_residues} resolved`],
            ["Reference numbering", accuracy.reference_first_residue_number == null ? "—" : `${accuracy.reference_first_residue_number}–${accuracy.reference_last_residue_number ?? "—"}`],
            ["Reference unobserved", accuracy.reference_unobserved_residue_count == null ? "—" : `${accuracy.reference_unobserved_residue_count} residues`],
            ["Model residues", accuracy.model_total_residues == null ? "—" : String(accuracy.model_total_residues)],
            ["Mapped residue pairs", accuracy.mapped_residue_pairs_count == null ? "—" : String(accuracy.mapped_residue_pairs_count)],
            ["Ligands in reference", accuracy.reference_ligands_present?.length ? accuracy.reference_ligands_present.join(", ") : "—"],
            ["Ligand context", accuracy.reference_ligand_context_note ?? "—"],
            ["OpenStructure version", accuracy.openstructure_version ?? "—"],
            ["Model clashes / bad bonds / bad angles", `${accuracy.model_clashes_count ?? "—"} / ${accuracy.model_bad_bonds_count ?? "—"} / ${accuracy.model_bad_angles_count ?? "—"}`],
            ["Reference clashes / bad bonds / bad angles", `${accuracy.reference_clashes_count ?? "—"} / ${accuracy.reference_bad_bonds_count ?? "—"} / ${accuracy.reference_bad_angles_count ?? "—"}`],
          ]} />
          {Array.isArray(accuracy.inconsistent_residues) && accuracy.inconsistent_residues.length > 0 && (
            <div className="mt-3"><Notice tone="warning" title="Aligned positions where the reference and model residue names differ" items={accuracy.inconsistent_residues.map((row) => typeof row === "string" ? row : JSON.stringify(row))} /></div>
          )}
        </Disclosure>

        {accuracy.warnings?.length ? <Notice tone="warning" title="Benchmark warnings" items={accuracy.warnings} /> : null}
        {accuracy.scientific_disclaimers?.length ? <Notice tone="info" title="What these scores measure" items={accuracy.scientific_disclaimers} /> : null}

        <div className="mt-4">
          <AdvancedTable
            label="Residue-level accuracy"
            heads={["Model residue", "AA", "Local lDDT", "Backbone lDDT", "QMEANDisCo", "Reference residue", "Reference AA", "Ramachandran", "Violation"]}
            rows={residuePoints.map((point) => [
              <span className="font-mono">{numField(point, "residue_number") ?? point.residue_number}{strField(point, "insertion_code") ?? ""}</span>,
              strField(point, "amino_acid") ?? "—",
              num2(numField(point, "actual_local_lddt")),
              num2(numField(point, "actual_backbone_local_lddt")),
              num2(numField(point, "qmeandisco_local_score")),
              strField(point, "reference_residue_id") ?? "—",
              strField(point, "reference_amino_acid") ?? "—",
              strField(point, "ramahandran_region") ?? "—",
              point.has_stereochemical_violation === true ? "yes" : "no",
            ])}
            empty="No residue-level comparison was returned."
          />
        </div>
      </>}

      {quality && <div className="mt-4 space-y-3">
        <p className="text-[0.7rem] font-semibold uppercase tracking-[0.12em] text-muted-foreground">Independent model quality</p>
        {qmean && <Disclosure summary="QMEAN (external SWISS-MODEL service)" defaultOpen={qmean.status === "completed"}>
          <StatusBadge kind={qmean.status === "completed" ? "success" : qmean.status === "running" ? "running" : "unavailable"} label={`QMEAN ${qmean.status}`} />
          <p className="mt-2 text-sm leading-6">{qmean.status_message}</p>
          {qmean.status === "completed" ? <>
            <StatGrid cols={2}>
              <Stat label="QMEANDisCo global" value={qmean.qmeandisco_global == null ? "—" : `${num2(qmean.qmeandisco_global)}${qmean.qmeandisco_error == null ? "" : ` ± ${num2(qmean.qmeandisco_error)}`}`} note="Estimated quality, not experimental lDDT" />
              <Stat label="QMEAN4 normalized" value={num2(qmean.qmean4_norm_score)} note={qmean.qmean4_z_score == null ? "Z-score not returned" : `Z-score ${num2(qmean.qmean4_z_score)}`} />
              <Stat label="QMEAN6 normalized" value={num2(qmean.qmean6_norm_score)} note={qmean.qmean6_z_score == null ? "Z-score not returned" : `Z-score ${num2(qmean.qmean6_z_score)}`} />
              <Stat label="Method" value={qmean.method ?? "—"} note={qmean.qmean_version ? `service ${qmean.qmean_version}` : null} />
            </StatGrid>
            <KeyValues rows={[
              ["Torsion Z", num2(qmean.torsion_z_score)], ["C-beta Z", num2(qmean.cbeta_z_score)],
              ["Interaction Z", num2(qmean.interaction_z_score)], ["Packing Z", num2(qmean.packing_z_score)],
              ["Secondary-structure agreement Z", num2(qmean.ss_agreement_z_score)], ["Accessibility agreement Z", num2(qmean.acc_agreement_z_score)],
              ["SMTL version", qmean.smtl_version ?? "—"],
              ["Results page", qmean.results_page_url ? <a className="underline decoration-accent underline-offset-4" href={qmean.results_page_url} target="_blank" rel="noreferrer">SWISS-MODEL report</a> : "—"],
              ["Results JSON", qmean.results_json_url ? <a className="underline decoration-accent underline-offset-4" href={qmean.results_json_url} target="_blank" rel="noreferrer">official JSON</a> : "—"],
            ]} />
            {qmean.disclaimer && <Notice tone="info" title={qmean.disclaimer} />}
          </> : <Notice tone="info" title="No QMEAN scores are shown because the service did not return any for this run." />}
        </Disclosure>}

        {stereo && <Disclosure summary="Stereochemistry and MolProbity" defaultOpen>
          <StatusBadge kind={stereo.status.startsWith("completed") ? "success" : "unavailable"} label={stereo.status} />
          <p className="mt-2 text-sm leading-6">{stereo.status_message}</p>
          <KeyValues rows={[
            ["MolProbity score", num2(stereo.molprobity_score)], ["Clashscore", num2(stereo.molprobity_clashscore)],
            ["Rotamer outliers", stereo.rotamer_outliers_percent == null ? "—" : `${num2(stereo.rotamer_outliers_percent)}%`],
            ["C-beta deviations", stereo.cbeta_deviations_count == null ? "—" : String(stereo.cbeta_deviations_count)],
            ["RMS bonds (Å)", num2(stereo.rms_bonds_angstrom)], ["RMS angles (°)", num2(stereo.rms_angles_degrees)],
            ["Ramachandran favored", numField(stereo, "ramahandran_favored_percent") == null ? "—" : `${num2(numField(stereo, "ramahandran_favored_percent"), 1)}% (${numField(stereo, "ramahandran_favored_count") ?? "—"})`],
            ["Ramachandran allowed", numField(stereo, "ramahandran_allowed_percent") == null ? "—" : `${num2(numField(stereo, "ramahandran_allowed_percent"), 1)}% (${numField(stereo, "ramahandran_allowed_count") ?? "—"})`],
            ["Ramachandran outliers", numField(stereo, "ramahandran_outlier_percent") == null ? "—" : `${num2(numField(stereo, "ramahandran_outlier_percent"), 1)}% (${numField(stereo, "ramahandran_outlier_count") ?? "—"})`],
            ["Non-proline cis bonds", stereo.cis_non_proline_count == null ? "—" : String(stereo.cis_non_proline_count)],
            ["OpenStructure clashes", stereo.ost_clashes_count == null ? "—" : String(stereo.ost_clashes_count)],
            ["Bad bonds (12σ)", stereo.ost_bad_bonds_count_12sigma == null ? "—" : String(stereo.ost_bad_bonds_count_12sigma)],
            ["Bad angles (12σ)", stereo.ost_bad_angles_count_12sigma == null ? "—" : String(stereo.ost_bad_angles_count_12sigma)],
          ]} />
        </Disclosure>}
        {quality.scientific_notes?.length ? <Notice tone="info" title="Notes returned with the quality assessment" items={quality.scientific_notes} /> : null}
      </div>}

      {benchmarkReport && <Disclosure summary="Complete benchmark response JSON" meta="Everything the backend returned for this run">
        <pre className="max-h-96 overflow-auto whitespace-pre-wrap break-words font-mono text-xs">{JSON.stringify(benchmarkReport, null, 2)}</pre>
      </Disclosure>}
    </div>
  </Panel>;
}
