import { useEffect, useRef, useState } from "react";
import { useMutation, useQuery } from "@tanstack/react-query";
import { Download, RotateCcw } from "lucide-react";
import { Button } from "@/components/ui/button";
import { api, type HomologyV2JobSubmitRequest, type HomologyV2JobStatusResponse, type StructureHit } from "@/lib/api";
import { chainMapping } from "@/lib/structure-chains";
import { deliverFile } from "@/lib/tool1-export-files";
import { hasHomologyModel, HOMOLOGY_TIER, homologyModelSource, homologyPollInterval, homologyRequest, isTerminalHomology, reportValue } from "@/lib/homology-v2";
import { Field, KeyValues, Notice, Panel, SelectInput, TextInput } from "./parts";
import { Disclosure, StatusBadge } from "./status";
import type { StructureSource } from "./structure-viewer";
import { HomologyReport } from "./homology-report";

export function HomologyWorkflow({ sequence, template, onView, onCompletedJob }: {
  sequence: string;
  template: StructureHit | null;
  onView: (source: StructureSource | null, reveal?: boolean) => void;
  onCompletedJob?: (job: HomologyV2JobStatusResponse | null) => void;
}) {
  const mapping = template ? chainMapping(template) : null;
  const [pdb, setPdb] = useState(template?.structure_id ?? "");
  const [chain, setChain] = useState(mapping?.defaultAuth ?? "A");
  const [custom, setCustom] = useState<{ name: string; text: string } | null>(null);
  const [validation, setValidation] = useState("");
  const [downloadMessage, setDownloadMessage] = useState("");
  const [jobId, setJobId] = useState<string | null>(null);
  const [viewError, setViewError] = useState("");
  const [viewPending, setViewPending] = useState(false);
  const revealOnLoad = useRef(false);
  const currentJobId = useRef(jobId);
  currentJobId.current = jobId;
  const mounted = useRef(false);
  useEffect(() => { mounted.current = true; return () => { mounted.current = false; }; }, []);

  const submit = useMutation({
    mutationFn: (body: HomologyV2JobSubmitRequest) => api.createHomologyJob(body),
    retry: false,
    onSuccess: (job) => { if (mounted.current) setJobId(job.job_id); },
  });
  const status = useQuery({
    queryKey: ["homology-v2", jobId, "status"],
    queryFn: ({ signal }) => { if (!jobId) throw new Error("No modelling job was submitted."); return api.getHomologyJob(jobId, signal); },
    enabled: !!jobId,
    ...(jobId && submit.data ? { initialData: submit.data } : {}),
    refetchInterval: (query) => query.state.error ? false : homologyPollInterval(query.state.data?.lifecycle_status),
    refetchOnWindowFocus: false,
    staleTime: 0,
    retry: false,
  });
  const job = jobId ? status.data ?? submit.data : undefined;
  const active = submit.isPending || (!!job && !isTerminalHomology(job.lifecycle_status));
  useEffect(() => {
    if (active) return;
    setPdb(template?.structure_id ?? "");
    setChain(template ? chainMapping(template).defaultAuth ?? "" : "A");
    setCustom(null);
    setValidation("");
  }, [template]);

  const structure = useQuery({
    queryKey: ["homology-v2", jobId, "structure"],
    queryFn: ({ signal }) => { if (!jobId) throw new Error("No job ID."); return api.getHomologyStructure(jobId, signal); },
    enabled: !!jobId && !!job && hasHomologyModel(job) && !status.isError,
    staleTime: Infinity, retry: false,
  });
  const report = useQuery({
    queryKey: ["homology-v2", jobId, "report"],
    queryFn: ({ signal }) => { if (!jobId) throw new Error("No job ID."); return api.getHomologyReport(jobId, signal); },
    enabled: !!jobId && !!job && isTerminalHomology(job.lifecycle_status) && !status.isError,
    staleTime: Infinity, retry: false,
  });
  const [modelSource, setModelSource] = useState<StructureSource | null>(null);
  const completedJob = job && hasHomologyModel(job) ? job : null;
  const completedJobId = completedJob ? completedJob.job_id : null;
  const completedRef = useRef<HomologyV2JobStatusResponse | null>(null);
  completedRef.current = completedJob;
  /* Tell the benchmark panel which completed job this session actually holds. */
  useEffect(() => { onCompletedJob?.(completedRef.current); }, [completedJobId, onCompletedJob]);
  const generatedId = job?.generated_structure_id;
  const legacyModelId = job?.model_structure_id;
  useEffect(() => {
    setModelSource(null);
    if (!structure.data || !report.data || !completedJobId || status.isError) { onView(null); return; }
    let url: string | undefined;
    try {
      // Both files are keyed by the current job; verify report identity before publishing a source.
      const source = homologyModelSource({ lifecycle_status: "completed", model_available: true, job_id: completedJobId, generated_structure_id: generatedId ?? null, model_structure_id: legacyModelId ?? null }, "", report.data);
      url = URL.createObjectURL(structure.data);
      const loaded = { ...source, url };
      setViewError("");
      setModelSource(loaded);
      onView(loaded, revealOnLoad.current);
      revealOnLoad.current = false;
    } catch (error) {
      onView(null);
      setViewError(error instanceof Error ? error.message : "The generated model could not be loaded.");
    }
    return () => { if (url) URL.revokeObjectURL(url); onView(null); };
  }, [structure.data, report.data, completedJobId, generatedId, legacyModelId, status.isError, onView]);

  const viewGenerated = async () => {
    if (!jobId || !job || !hasHomologyModel(job) || status.isError || viewPending) return;
    if (modelSource) { onView(modelSource, true); return; }
    const requestedJobId = jobId;
    setViewError(""); setViewPending(true); revealOnLoad.current = true;
    try {
      // Retry canonical downloads for this completed job, never template coordinates or inline status text.
      const [pdbResult, reportResult] = await Promise.all([structure.refetch(), report.refetch()]);
      if (!mounted.current || currentJobId.current !== requestedJobId) return;
      if (pdbResult.error) throw pdbResult.error;
      if (reportResult.error) throw reportResult.error;
    } catch (error) {
      if (mounted.current && currentJobId.current === requestedJobId) {
        revealOnLoad.current = false;
        setViewError(error instanceof Error ? error.message : "The generated model could not be retrieved. Please retry.");
      }
    } finally {
      if (mounted.current && currentJobId.current === requestedJobId) setViewPending(false);
    }
  };

  const save = async (kind: "pdb" | "report") => {
    if (!job || !jobId || status.isError) return;
    try {
      const blob = kind === "pdb" ? structure.data : report.data ? new Blob([JSON.stringify(report.data, null, 2)], { type: "application/json" }) : undefined;
      if (!blob) return;
      const name = (job.generated_structure_id ?? job.model_structure_id ?? jobId).replace(/[^a-zA-Z0-9_-]/g, "_");
      const saved = await deliverFile({ blob, filename: `TheReadingFrame_${name}_${kind === "pdb" ? "model.pdb" : "report.json"}` });
      if (mounted.current) setDownloadMessage(saved ? "Download initiated." : "Download cancelled.");
    } catch { if (mounted.current) setDownloadMessage("The download could not start. Please retry."); }
  };
  return <Panel title="On-demand homology modelling" meta={HOMOLOGY_TIER.label} action={<StatusBadge kind="warning" label="Computational model" />}>
    <div className="space-y-4">
      <form className="space-y-4" onSubmit={(event) => {
        event.preventDefault();
        if (active) return;
        try {
          const body = homologyRequest(sequence, pdb, chain, custom?.text);
           setValidation(""); setDownloadMessage(""); setViewError(""); setJobId(null); setModelSource(null); onView(null); revealOnLoad.current = false;
          submit.mutate(body);
        } catch (error) { setValidation(error instanceof Error ? error.message : "Invalid modelling input."); }
      }}>
        {template && !custom && pdb === template.structure_id && <div>
          <p className="text-sm font-semibold">Selected template: {pdb} · author chain {chain || "—"}</p>
          <KeyValues rows={[
            ["Matched entity", template.entity_description ?? "—"],
            ["Label chain", mapping?.copies.find((copy) => copy.auth === chain)?.label ?? "—"],
            ["Experimental method", reportValue(template.quality_metrics?.experimental_method)],
            ["Resolution (Å)", reportValue(template.quality_metrics?.resolution_angstrom)],
            ["Sequence identity (%)", reportValue(template.sequence_identity_percent)],
            ["Query coverage (%)", reportValue(template.sequence_coverage_percent)],
          ]} />
        </div>}
        <div className="grid gap-3 sm:grid-cols-2">
          <Field label="Template PDB ID" hint={custom ? `Local template: ${custom.name}` : "Select an experimental result above, or enter a PDB ID."}>
            <TextInput aria-label="Template PDB ID" value={pdb} disabled={active || !!custom} onChange={(event) => setPdb(event.target.value.toUpperCase())} placeholder="e.g. 11SY" />
          </Field>
          <Field label="Template author chain" hint="Independent of the chain shown in the 3D viewer.">
            {template && mapping?.copies.some((copy) => copy.auth) && !custom && pdb === template.structure_id ? <SelectInput aria-label="Template author chain" value={chain} disabled={active} onChange={(event) => setChain(event.target.value)}>
              <option value="">Select an author chain</option>
              {mapping.copies.filter((copy) => copy.auth).map((copy) => <option key={`${copy.auth}|${copy.label}`} value={copy.auth ?? ""}>Author {copy.auth} · label {copy.label ?? "—"}</option>)}
            </SelectInput> : <TextInput aria-label="Template author chain" disabled={active} value={chain} onChange={(event) => setChain(event.target.value)} />}
          </Field>
        </div>
        {template && mapping?.status === "unmapped" && !custom && <Notice tone="info" title="Matching author-chain metadata is unavailable. Enter the template's author chain explicitly; no chain is claimed as the query match." />}
        <Disclosure summary="Custom local PDB template">
          <label className="block text-xs text-muted-foreground">Local PDB template<input aria-label="Local PDB template" className="mt-2 block w-full" type="file" accept=".pdb,.ent" disabled={active} onChange={async (event) => {
            const file = event.target.files?.[0]; if (!file) return;
            try { const text = await file.text(); if (mounted.current) { setCustom({ name: file.name, text }); setValidation(""); } }
            catch { if (mounted.current) setValidation("The template file could not be read."); }
          }} /></label>
          {custom && <Button type="button" variant="outline" size="sm" disabled={active} onClick={() => setCustom(null)}>Remove local template</Button>}
        </Disclosure>
        {validation && <Notice tone="error" title={validation} />}
        {submit.isError && <Notice tone="error" title={submit.error.message} />}
         <Button type="submit" variant="frame" disabled={active || viewPending || !sequence.trim()}>Generate Homology Model</Button>
      </form>
      {job && <div className="space-y-3" aria-live="polite">
        <StatusBadge kind={job.lifecycle_status === "completed" ? "success" : active ? "running" : "error"} label={job.lifecycle_status} />
        <p className="text-sm">{job.status_message}</p>
        <progress aria-label="Modelling progress" className="h-2 w-full accent-accent" value={job.progress_percent} max={100} />
        <KeyValues rows={[
          ["Job ID", job.job_id], ["Progress (%)", reportValue(job.progress_percent)],
          ["Selected template", job.selected_template], ["Template PDB", job.template_pdb_id], ["Author chain", job.template_chain_id], ["Label chain", job.label_chain_id ?? "—"],
          ["Sequence identity (%)", reportValue(job.sequence_identity_percent)], ["Sequence coverage (%)", reportValue(job.sequence_coverage_percent)], ["ProMod3 version", job.promod3_version],
        ]} />
        {job.warnings?.length > 0 && <Notice tone="warning" title="Modelling warnings" items={job.warnings} />}
        {job.error_message && <Notice tone="error" title={job.error_message} />}
        {isTerminalHomology(job.lifecycle_status) && job.lifecycle_status !== "completed" && <Notice tone="error" title={`Modelling ended: ${job.lifecycle_status}. No generated model is presented.`} />}
        {status.isError && <Notice tone="error" title={`Status updates paused: ${status.error.message}. Completion is not confirmed.`} />}
        {status.isError && <Button type="button" variant="outline" size="sm" onClick={() => void status.refetch()}><RotateCcw />Retry status check</Button>}
        {!isTerminalHomology(job.lifecycle_status) && homologyPollInterval(job.lifecycle_status) === false && <Notice tone="warning" title="Unrecognized lifecycle status. Automatic polling stopped; check the status again." />}
        {!isTerminalHomology(job.lifecycle_status) && homologyPollInterval(job.lifecycle_status) === false && <Button type="button" variant="outline" onClick={() => void status.refetch()}>Check status</Button>}
        {job.disclaimer && <Notice tone="info" title={job.disclaimer} />}
        {job.lifecycle_status === "completed" && !job.model_available && <Notice tone="warning" title="The completed job did not report an available model." />}
        {hasHomologyModel(job) && <>
          <Disclosure summary="Model information" defaultOpen><KeyValues rows={[
            ["Generated structure ID", job.generated_structure_id ?? job.model_structure_id ?? "—"], ["Engine", job.engine_name], ["ProMod3 version", job.promod3_version], ["OpenStructure version", job.openstructure_version], ["Target length", job.target_length], ["Execution duration (seconds)", reportValue(job.execution_duration_seconds)],
          ]} /></Disclosure>
          <Disclosure summary="Template information"><KeyValues rows={[
            ["PDB ID", job.template_pdb_id], ["Author chain", job.template_chain_id], ["Label chain", job.label_chain_id ?? "—"], ["Resolution (Å)", reportValue(job.template_resolution_angstrom)], ["Experimental method", job.template_experimental_method ?? "—"],
          ]} /></Disclosure>
          {structure.isFetching && <p className="text-xs text-muted-foreground">Retrieving generated PDB…</p>}
          {structure.isError && <><Notice tone="error" title={`Generated PDB retrieval failed: ${structure.error.message}`} /><Button type="button" variant="outline" onClick={() => void structure.refetch()}>Retry PDB retrieval</Button></>}
           {!status.isError && <Button type="button" variant="outline" disabled={viewPending || structure.isFetching || report.isFetching} aria-busy={viewPending || structure.isFetching || report.isFetching} onClick={() => void viewGenerated()}>{viewPending || structure.isFetching || report.isFetching ? "Loading generated model…" : "View generated model in 3D"}</Button>}
           {viewError && <Notice tone="error" title={viewError} />}
        </>}
        {report.isFetching && <p className="text-xs text-muted-foreground">Retrieving modelling report…</p>}
        {report.isError && <><Notice tone="error" title={`Report retrieval failed: ${report.error.message}`} /><Button type="button" variant="outline" onClick={() => void report.refetch()}>Retry report retrieval</Button></>}
        {report.data && !status.isError && <HomologyReport report={report.data} />}
        <div className="flex flex-wrap gap-2">
          {structure.data && hasHomologyModel(job) && !status.isError && <Button type="button" variant="outline" size="sm" onClick={() => void save("pdb")}><Download />Download generated PDB</Button>}
          {report.data && !status.isError && <Button type="button" variant="outline" size="sm" onClick={() => void save("report")}><Download />Download modelling report JSON</Button>}
        </div>
        {downloadMessage && <p role="status" className="text-xs text-muted-foreground">{downloadMessage}</p>}
      </div>}
    </div>
  </Panel>;
}