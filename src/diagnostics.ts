/**
 * Diagnostic codes and the decoder for the kernel's diagnostics buffers.
 *
 * To add a code: add the Rust `DiagnosticCode` variant (next wire number, listed in
 * `DiagnosticCode::ALL`), then add one entry to {@link DIAGNOSTIC_CODES} below with its doc.
 * The `DiagnosticCode` type follows from the table, and a test fails if the table misses a code
 * the kernel can emit.
 */

import type { Diagnostic, SourceRef } from "./types.js";
import { getWasm } from "./wasm-kernel.js";

/** Wire value (Rust `code as u32`) to {@link DiagnosticCode}. */
export const DIAGNOSTIC_CODES = {
  /**
   * Two overlapping faces of one surface with opposite orientation cancel each other: the overlap
   * is in no output group. `sources` are the two faces; `measure` is the overlap area.
   */
  1: "oppositeDuplicateFaces",
  /**
   * Shell clipping: the shell faces bounding one volume cell disagree about which side of the
   * shell it is on (mixed face winding). The side with more bounding shell area wins. `sources`
   * are the disagreeing shell faces, the losing side's first; `measure` is the losing side's area.
   */
  2: "misorientedShell",
  /**
   * Part of a shell inside the solid separates nothing (it ends mid-block, or floats inside), so it
   * cuts nothing there. `sources` are the shell faces involved; `measure` is that area (the
   * result's `uncutShellArea`).
   */
  3: "partialCut",
  /**
   * A connected part of the solid that the shell never reaches. It is kept whole on the shell's
   * back side, so front + back is still the whole solid. `sources` are its solid faces; `measure`
   * is its volume.
   */
  4: "untouchedComponent",
} as const satisfies Readonly<Record<number, string>>;

/** What a {@link Diagnostic} reports. See {@link DIAGNOSTIC_CODES} for what each code means. */
export type DiagnosticCode = (typeof DIAGNOSTIC_CODES)[keyof typeof DIAGNOSTIC_CODES];

/** The {@link DiagnosticCode} for a wire value, or `undefined` if this wrapper does not know it. */
export function diagnosticCodeFromWire(wire: number): DiagnosticCode | undefined {
  const codes: Readonly<Record<number, DiagnosticCode>> = DIAGNOSTIC_CODES;
  return codes[wire];
}

/** Decode the kernel's diagnostics buffers (filled by the last operation that reports them). */
export function readDiagnostics(): Diagnostic[] {
  const wasm = getWasm();
  const count = wasm.wasm_brep3d_get_out_diag_count();
  if (count === 0) return [];
  const meta = new Uint32Array(wasm.memory.buffer, wasm.wasm_brep3d_get_out_diag_meta_ptr(), count * 3);
  const sources = new Uint32Array(
    wasm.memory.buffer,
    wasm.wasm_brep3d_get_out_diag_sources_ptr(),
    wasm.wasm_brep3d_get_out_diag_sources_len(),
  );
  const measures = new Float64Array(wasm.memory.buffer, wasm.wasm_brep3d_get_out_diag_measure_ptr(), count);
  const out: Diagnostic[] = [];
  for (let d = 0; d < count; d++) {
    const wire = meta[d * 3] ?? 0;
    const start = meta[d * 3 + 1] ?? 0;
    const n = meta[d * 3 + 2] ?? 0;
    const refs: SourceRef[] = [];
    for (let i = start; i < start + n; i++) {
      refs.push({ body: sources[i * 2] ?? 0, face: sources[i * 2 + 1] ?? 0 });
    }
    const measure = measures[d] ?? Number.NaN;
    const code = diagnosticCodeFromWire(wire);
    if (code === undefined) {
      throw new Error(`polystrata-3d: unknown diagnostic code ${wire} (kernel and wrapper out of sync)`);
    }
    out.push({ code, sources: refs, measure: Number.isNaN(measure) ? null : measure });
  }
  return out;
}
