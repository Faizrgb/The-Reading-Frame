import type { DownloadFile } from "./tool1-export-files";

/** Only terminal analyses with available results may export their stored ZIP. */
export function canDownloadAmr(analysisId: string, status: string | undefined) {
  return Boolean(analysisId.trim()) && (status === "COMPLETE" || status === "COMPLETED" || status === "PARTIAL");
}

function backendFilename(disposition: string | null, extension: "zip" | "pdf"): string | null {
  if (!disposition) return null;
  const encoded = /filename\*\s*=\s*UTF-8''([^;]+)/i.exec(disposition)?.[1];
  let name: string | undefined;
  if (encoded) {
    try { name = decodeURIComponent(encoded.trim()); } catch { return null; }
  } else {
    name = /filename\s*=\s*"([^"]+)"/i.exec(disposition)?.[1]
      ?? /filename\s*=\s*([^;]+)/i.exec(disposition)?.[1]?.trim();
  }
  // Do not silently replace a missing/unsafe server filename with an invented one.
  return name && !/[\\/\u0000-\u001f\u007f]/.test(name) && new RegExp(`\\.${extension}$`, "i").test(name) ? name : null;
}

export const backendZipFilename = (disposition: string | null) => backendFilename(disposition, "zip");
export const backendPdfFilename = (disposition: string | null) => backendFilename(disposition, "pdf");

export async function readAmrZip(response: Response): Promise<DownloadFile> {
  const filename = backendZipFilename(response.headers.get("Content-Disposition"));
  if (!filename) throw new Error("The service did not provide a readable ZIP filename. The backend must expose Content-Disposition in its CORS headers. Please retry after it is updated.");
  const blob = await response.blob();
  const type = blob.type.split(";")[0];
  if (type !== "application/zip" && type !== "application/x-zip-compressed" && type !== "application/octet-stream") {
    throw new Error("The service returned an unexpected file type instead of a ZIP. Please retry.");
  }
  const bytes = new Uint8Array(await blob.slice(0, 4).arrayBuffer());
  if (bytes[0] !== 0x50 || bytes[1] !== 0x4b || !((bytes[2] === 3 && bytes[3] === 4) || (bytes[2] === 5 && bytes[3] === 6))) {
    throw new Error("The service returned an empty or invalid ZIP file. Please retry.");
  }
  return { blob, filename };
}

export async function readAmrPdf(response: Response): Promise<DownloadFile> {
  const filename = backendPdfFilename(response.headers.get("Content-Disposition"));
  if (!filename) throw new Error("The service did not provide a readable PDF filename. The backend must expose Content-Disposition in its CORS headers. Please retry after it is updated.");
  const blob = await response.blob();
  const type = blob.type.split(";")[0];
  if (type !== "application/pdf" && type !== "application/octet-stream") {
    throw new Error("The service returned an unexpected file type instead of a PDF. Please retry.");
  }
  const bytes = new Uint8Array(await blob.slice(0, 5).arrayBuffer());
  if (new TextDecoder().decode(bytes) !== "%PDF-") {
    throw new Error("The service returned an empty or invalid PDF file. Please retry.");
  }
  return { blob, filename };
}