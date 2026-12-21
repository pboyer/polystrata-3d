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
   * to at most `r_max = 2 * r0`. (`boundingBoxDiagonal` is at least `1`.) Keep it well below the
   * smallest feature of the model: a tolerance near the model's size collapses it, and the result
   * comes back empty with no diagnostic.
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
 *
 * Preconditions, which the kernel does not check: every coordinate is finite (no `NaN` or
 * `Infinity`) and of model scale. Input that breaks them can come back empty with no diagnostic.
 * {@link splitSurfaces} also needs a Well-formed Surface (see its doc).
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

/** Where a Piece meets a face of the other Surface, and which side of that face it lies on. */
export interface Border3D {
  /** The other Surface's face. */
  other: SourceRef;
  /**
   * `"front"` when the Piece, where it meets that face, lies on the side the face's normal points
   * to.
   */
  side: ShellSide;
}

/**
 * One Facet of a Surface, inferred from the Surface's own faces: input faces on the same plane,
 * facing the same way and sharing an edge where both have boundaries. Two separately drawn coplanar
 * planes that meet along an edge are therefore one Facet.
 */
export interface Facet3D {
  /** The input faces of the Facet, ascending. */
  faces: number[];
  /** Is the Facet Split: do its Pieces, joined across its Seams, form more than one region? */
  split: boolean;
}

/**
 * One side of `splitSurfaces`: the Pieces of one Surface, Split by the other. A Piece is a connected
 * region of one Source face left after the Split; it never continues across a fold or a Seam.
 *
 * Per-face arrays (indexed like `pieces.faces`) and per-Piece arrays (indexed by Piece,
 * `0..pieceCount`) are kept apart: a Piece is normally one face, but face assembly may divide a
 * warped Piece into several faces at a high snap tolerance.
 */
export interface SurfaceSplitSide3D {
  /** All output faces, in Piece order. `pieces.source[i]` is face `i`'s Source face. */
  pieces: SurfacePieces3D;
  /** Per face: its Piece (`0..pieceCount`). */
  piece: number[];
  /** The number of Pieces: the length of every per-Piece array. */
  pieceCount: number;
  /** Per Piece: its Source face. Pieces are ordered by Source face. */
  pieceSource: SourceRef[];
  /**
   * Per Piece: is it an Overlap (both Surfaces cover it on the same plane, whatever their
   * orientation)? An Overlap is its own Piece in both bodies.
   */
  overlap: boolean[];
  /** Per Piece: its Facet (an index into `facets`). */
  pieceFacet: number[];
  /**
   * Per Piece: its Borders, without duplicates, sorted by `other` then side (`"front"` first). A
   * Piece has no Border against a coplanar face (an Overlap) nor along an Incomplete cut.
   */
  borders: Border3D[][];
  /** Per input face: is the Source face Split (divided into two or more Pieces)? */
  sourceFaceSplit: boolean[];
  /**
   * The Facets of the Surface, ordered by their first face. Every input face is in exactly one (a
   * degenerate face is a Facet of its own).
   */
  facets: Facet3D[];
  /** Is the Surface Split anywhere: any Facet Split. */
  split: boolean;
}

/**
 * Output of `splitSurfaces`: the Pieces of each Surface, Split by the other. `a` is body 0 and `b`
 * body 1 in every {@link SourceRef}.
 */
export interface SurfaceSplitResult3D {
  a: SurfaceSplitSide3D;
  b: SurfaceSplitSide3D;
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
