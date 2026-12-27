/**
 * Standard 2-body Boolean operation selector.
 */
export type BooleanOp = "union" | "intersect" | "difference" | "xor";

/**
 * Winding rule used to classify inside/outside of a 3D solid from its signed 3D solid-angle winding number:
 * - `"positive"`: `w >= 1` (standard CAD/B-Rep convention where outward shell = +1, interior void = -1)
 * - `"nonZero"`: `w !== 0`
 * - `"evenOdd"`: `|w| % 2 === 1`
 */
export type WindingRule = "positive" | "nonZero" | "evenOdd";

/**
 * Configuration options for the 3D Stratified Tolerance Complex kernel.
 */
export interface KernelOptions {
  /**
   * Explicit base snap tolerance `r0` in world units.
   * When omitted or `<= 0`, the kernel selects a scale-aware tolerance (`1e-8 * boundingBoxDiagonal`).
   * A value below `1e-9 * boundingBoxDiagonal` is raised to that floor. Vertex tolerance balls grow
   * to at most `r_max = 2 * r0`. (`boundingBoxDiagonal` is at least `1`.)
   */
  snapTolerance?: number;
  /**
   * Merge collinear degree-2 vertices on output boundary loops (default: `true`).
   */
  simplifyCollinear?: boolean;
  /**
   * Winding rule used to determine inside/outside for each input solid (default: `"positive"`).
   */
  windingRule?: WindingRule;
}

/**
 * A 3D point in IEEE-754 double-precision (`f64`) world coordinates.
 */
export interface Point3D {
  x: number;
  y: number;
  z: number;
}

/**
 * A 3-element coordinate tuple `[x, y, z]`.
 */
export type TuplePoint3D = readonly [number, number, number];

/**
 * A planar 3D polygon face with an outward-oriented outer boundary loop and zero or more interior holes.
 */
export interface Face3D {
  /** Outer boundary loop in CCW order when viewed against `normal`. */
  outer: Point3D[];
  /** Optional interior hole loops in CW order when viewed against `normal`. */
  holes: Point3D[][];
  /** Outward unit normal vector `(nx, ny, nz)`. */
  normal: Point3D;
}

/**
 * A 3D planar Boundary-Representation (B-Rep) solid.
 */
export interface Solid3D {
  faces: Face3D[];
}

/**
 * A single 3D surface triangle emitted by ear-clipping a `Face3D`.
 */
export interface Triangle3D {
  a: Point3D;
  b: Point3D;
  c: Point3D;
  normal: Point3D;
  faceIndex: number;
}

/**
 * Output of a 3D Boolean or topological healing operation.
 */
export interface BRepResult3D {
  /** Closed watertight 3D planar B-Rep solid. */
  solid: Solid3D;
  /** Triangulated surface mesh of `solid` for immediate 3D WebGL/Canvas rendering. */
  triangles: Triangle3D[];
  /** Signed enclosed volume via the Divergence Theorem (`(1/6) ∑ a · (b × c)`). */
  totalVolume: number;
  /** Total boundary surface area. */
  totalSurfaceArea: number;
  /** Number of canonical 3D vertices (`0-strata`). */
  vertexCount: number;
  /** Number of canonical 3D edges (`1-strata`). */
  edgeCount: number;
  /** Number of unmatched directed half-edges (`0` for a closed watertight 2-manifold). */
  unmatchedHalfEdgeCount: number;
}

/**
 * Lightweight zero-copy TypedArray result returned by `prepareBooleanTask` / `prepareBooleanTask3D`.
 */
export interface WasmBRep3DResult {
  readonly faceCount: number;
  readonly loopCount: number;
  readonly triangleCount: number;
  readonly totalVolume: number;
  readonly totalSurfaceArea: number;
  readonly vertexCount: number;
  readonly edgeCount: number;
  readonly unmatchedHalfEdgeCount: number;
  readonly coords: Float64Array;
  readonly loopMeta: Uint32Array;
  readonly faceNormals: Float64Array;
  readonly triangles: Float64Array;
}

/**
 * An open (or closed) surface: any set of planar faces. Face order is the index reported in
 * {@link SourceRef.face}.
 */
export interface Surface3D {
  faces: Face3D[];
}

/**
 * Provenance of an output face: input `body` (its position in the operation's arguments, so `0`
 * for the surface of `clipSurface`) and the index of the face in that body's input `faces`.
 */
export interface SourceRef {
  body: number;
  face: number;
}

/**
 * One group of clipped surface pieces.
 */
export interface SurfacePieces3D {
  faces: Face3D[];
  /** One entry per face in `faces`: the input face it was cut from. */
  source: SourceRef[];
  /** Triangulation of `faces`; `faceIndex` indexes this group's `faces`. */
  triangles: Triangle3D[];
  totalArea: number;
  vertexCount: number;
  edgeCount: number;
  /** Open (unmatched) edges of the group; greater than 0 for an open sheet. */
  boundaryEdgeCount: number;
}

/** What a {@link Diagnostic} reports (one name per kernel wire code; see `DIAGNOSTIC_CODES`). */
export type { DiagnosticCode } from "./diagnostics.js";
import type { DiagnosticCode } from "./diagnostics.js";

/**
 * A problem found in the input. Operations never throw on geometry: they return a result plus a list
 * of diagnostics.
 */
export interface Diagnostic {
  code: DiagnosticCode;
  /** The input faces involved. */
  sources: SourceRef[];
  /** A size for the problem (an area, a length, ...) as documented on the code, or `null`. */
  measure: number | null;
}

/**
 * Output of `clipSurface`: the surface cut into the pieces inside the solid, outside it, and lying
 * on its boundary.
 */
export interface SurfaceClipResult3D {
  inside: SurfacePieces3D;
  outside: SurfacePieces3D;
  onBoundary: SurfacePieces3D;
  /** One entry per `onBoundary` face: does its normal agree with the solid face it lies on? */
  onBoundarySameNormal: boolean[];
  diagnostics: Diagnostic[];
}

/** A side of a shell: `"front"` is where its face normals point, `"back"` the other side. */
export type ShellSide = "front" | "back";

/** One side of a solid cut by a shell (`splitSolidByShell`). */
export interface ShellClipResult3D {
  /** Watertight (`unmatchedHalfEdgeCount === 0`) for a closed input solid. */
  result: BRepResult3D;
  /**
   * Shell area inside the solid that separates nothing (pieces that end or float inside it). When
   * non-zero, a `partialCut` diagnostic carries the same area.
   */
  uncutShellArea: number;
  diagnostics: Diagnostic[];
}

/** Output of `splitSolidByShell`: both sides, cut from the same cells. */
export interface ShellSplitResult3D {
  front: ShellClipResult3D;
  back: ShellClipResult3D;
}
