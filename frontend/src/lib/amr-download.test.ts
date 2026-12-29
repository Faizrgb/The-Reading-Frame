import { afterEach, test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { unzipSync } from "fflate";
import { api, ApiError } from "./api";
import { backendPdfFilename, backendZipFilename, canDownloadAmr, readAmrPdf, readAmrZip } from "./amr-download";

const originalFetch = globalThis.fetch;
afterEach(() => { globalThis.fetch = originalFetch; });
// Genuine backend export captured from a PARTIAL analysis; never used by the app.
const zip = new Uint8Array(readFileSync(new URL("./fixtures/amr-complete-export.zip", import.meta.url)));
const zipResponse = (filename = "analysis_amr_export.zip") => new Response(zip, { headers: { "Content-Type": "application/zip", "Content-Disposition": `attachment; filename="${filename}"` } });

test("COMPLETE analyses may download their existing ZIP", () => {
  assert.equal(canDownloadAmr("complete-id", "COMPLETE"), true);
});
test("the live backend COMPLETED spelling may download its existing ZIP", () => {
  assert.equal(canDownloadAmr("complete-id", "COMPLETED"), true);
});
test("PARTIAL analyses may download their complete available ZIP", () => {
  assert.equal(canDownloadAmr("partial-id", "PARTIAL"), true);
});
test("missing identity and non-terminal results cannot download", () => {
  assert.equal(canDownloadAmr("", "COMPLETE"), false);
  for (const status of ["FAILED", "RUNNING", undefined]) assert.equal(canDownloadAmr("id", status), false);
});
test("canonical GET uses the displayed ID, binary Accept, and cancellation; never submits an analysis", async () => {
  const controller = new AbortController();
  const ids = ["viewed-first", "viewed-second/encoded"];
  const calls: string[] = [];
  globalThis.fetch = (async (input, init) => {
    const path = new URL(String(input)).pathname;
    calls.push(path);
    assert.equal(init?.method, "GET"); assert.equal(init?.body, undefined);
    assert.equal(init?.signal, controller.signal);
    assert.equal((init?.headers as Record<string, string>)["Accept"], "application/zip");
    return zipResponse();
  }) as typeof fetch;
  for (const id of ids) {
    const file = await api.downloadAmrComplete(id, controller.signal);
    assert.equal(file.filename, "analysis_amr_export.zip"); assert.equal(file.blob.type, "application/zip");
    assert.deepEqual(new Uint8Array(await file.blob.arrayBuffer()), zip);
  }
  assert.deepEqual(calls, ids.map(id => `/api/v1/amr/analysis/${encodeURIComponent(id)}/export/zip`));
});
test("real reference ZIP is readable and retains its PARTIAL analysis association", () => {
  const entries = unzipSync(zip);
  const payload = entries["AMR_Analysis_Export/complete_analysis.json"];
  assert.ok(payload);
  const data = JSON.parse(new TextDecoder().decode(payload));
  assert.equal(data.analysis_manifest.analysis_id, "amr_run_96976c71");
  assert.equal(data.analysis_manifest.final_status, "PARTIAL");
});
test("Content-Disposition preserves quoted filenames and prefers RFC 5987 Unicode", () => {
  assert.equal(backendZipFilename('attachment; filename="analysis report.zip"'), "analysis report.zip");
  assert.equal(backendZipFilename("attachment; filename=fallback.zip; filename*=UTF-8''analysis%20%CE%B2.zip"), "analysis β.zip");
  assert.equal(backendZipFilename("attachment; filename=analysis.zip"), "analysis.zip");
});
test("missing or unsafe filenames are not invented", async () => {
  assert.equal(backendZipFilename(null), null);
  assert.equal(backendZipFilename('attachment; filename="../analysis.zip"'), null);
  await assert.rejects(readAmrZip(new Response(zip, { headers: { "Content-Type": "application/zip" } })), /expose Content-Disposition/);
});
test("unexpected or invalid binary responses never become successful ZIP downloads", async () => {
  await assert.rejects(readAmrZip(new Response("error", { headers: { "Content-Type": "text/html", "Content-Disposition": "attachment; filename=analysis.zip" } })), /unexpected file type/);
  await assert.rejects(readAmrZip(new Response("", { headers: { "Content-Type": "application/zip", "Content-Disposition": "attachment; filename=analysis.zip" } })), /empty or invalid ZIP/);
});
test("HTTP errors retain detail and allow a retry on the same ID", async () => {
  let calls = 0;
  globalThis.fetch = (async (input) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/amr/analysis/current-id/export/zip");
    calls++;
    return calls === 1 ? new Response(JSON.stringify({ detail: "Export temporarily unavailable" }), { status: 503 }) : zipResponse();
  }) as typeof fetch;
  await assert.rejects(api.downloadAmrComplete("current-id"), error => error instanceof ApiError && error.status === 503 && error.message === "Export temporarily unavailable");
  assert.equal((await api.downloadAmrComplete("current-id")).blob.size, zip.length);
  assert.equal(calls, 2);
});
test("network failures are retryable API errors, not downloaded content", async () => {
  globalThis.fetch = (async () => { throw new Error("offline"); }) as typeof fetch;
  await assert.rejects(api.downloadAmrComplete("current-id"), error => error instanceof ApiError && error.status === 0);
});

const pdf = new TextEncoder().encode("%PDF-1.4\n% genuine backend response fixture\n%%EOF");
const pdfResponse = (filename = "analysis_amr_report.pdf") => new Response(pdf, { headers: { "Content-Type": "application/pdf", "Content-Disposition": `attachment; filename="${filename}"` } });

test("backend PDF uses the displayed analysis ID and preserves Content-Disposition", async () => {
  const controller = new AbortController();
  globalThis.fetch = (async (input, init) => {
    assert.equal(new URL(String(input)).pathname, "/api/v1/amr/analysis/current-analysis/export");
    assert.equal(new URL(String(input)).searchParams.get("format"), "pdf");
    assert.equal(init?.method, "GET");
    assert.equal(init?.body, undefined);
    assert.equal(init?.signal, controller.signal);
    assert.equal((init?.headers as Record<string, string>)["Accept"], "application/pdf");
    return pdfResponse("current-analysis_amr_report.pdf");
  }) as typeof fetch;
  const file = await api.downloadAmrPdf("current-analysis", controller.signal);
  assert.equal(file.filename, "current-analysis_amr_report.pdf");
  assert.equal(file.blob.type, "application/pdf");
  assert.deepEqual(new Uint8Array(await file.blob.arrayBuffer()), pdf);
});

test("PDF filenames and binary signatures are verified without browser PDF generation", async () => {
  assert.equal(backendPdfFilename("attachment; filename=report.pdf"), "report.pdf");
  assert.equal(backendPdfFilename("attachment; filename=report.zip"), null);
  assert.equal(backendPdfFilename(null), null);
  await assert.rejects(readAmrPdf(new Response(pdf, { headers: { "Content-Type": "application/pdf" } })), /expose Content-Disposition/);
  await assert.rejects(readAmrPdf(new Response("not a pdf", { headers: { "Content-Type": "application/pdf", "Content-Disposition": "attachment; filename=report.pdf" } })), /invalid PDF/);
});

test("PDF HTTP failures retain detail and can be retried for the same analysis", async () => {
  let calls = 0;
  globalThis.fetch = (async () => {
    calls++;
    return calls === 1 ? new Response(JSON.stringify({ detail: "PDF temporarily unavailable" }), { status: 503 }) : pdfResponse();
  }) as typeof fetch;
  await assert.rejects(api.downloadAmrPdf("current-analysis"), error => error instanceof ApiError && error.status === 503 && error.message === "PDF temporarily unavailable");
  assert.equal((await api.downloadAmrPdf("current-analysis")).filename, "analysis_amr_report.pdf");
  assert.equal(calls, 2);
});