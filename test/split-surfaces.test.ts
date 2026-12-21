import { describe, expect, it } from "vitest";
import {
  computeLoopNormal3D,
  splitSurfaces,
  type Border3D,
  type Face3D,
  type Point3D,
  type Surface3D,
  type SurfaceSplitSide3D,
} from "../src/index.js";

function face(points: [number, number, number][], holes: [number, number, number][][] = []): Face3D {
  const toPoints = (ring: [number, number, number][]): Point3D[] => ring.map(([x, y, z]) => ({ x, y, z }));
  const outer = toPoints(points);
  return { outer, holes: holes.map(toPoints), normal: computeLoopNormal3D(outer) };
}

/** A quad at z = 0 over [x0,x1] x [y0,y1], normal up. */
function flatQuad(x0: number, x1: number, y0: number, y1: number): Face3D {
  return face([
    [x0, y0, 0],
    [x1, y0, 0],
    [x1, y1, 0],
    [x0, y1, 0],
  ]);
}

/** A quad on the plane x = `x` over [y0,y1] x [z0,z1], normal +x. */
function panelX(x: number, y0: number, y1: number, z0: number, z1: number): Face3D {
  return face([
    [x, y0, z0],
    [x, y1, z0],
    [x, y1, z1],
    [x, y0, z1],
  ]);
}

/** A vertical quad over the segment p -> q (in xy), from z0 to z1. */
function panelThrough(p: [number, number], q: [number, number], z0: number, z1: number): Face3D {
  return face([
    [p[0], p[1], z0],
    [q[0], q[1], z0],
    [q[0], q[1], z1],
    [p[0], p[1], z1],
  ]);
}

const bottom: Surface3D = { faces: [flatQuad(0, 10, 0, 10)] };
/** The bottom drawn as two Subregions split at x = 5. */
const splitBottom: Surface3D = { faces: [flatQuad(0, 5, 0, 10), flatQuad(5, 10, 0, 10)] };

function faceArea(f: Face3D): number {
  // Shoelace in 3D: half the length of the summed cross products, per loop (holes subtract).
  const loopArea = (ring: Point3D[]) => {
    let x = 0;
    let y = 0;
    let z = 0;
    for (let i = 0; i < ring.length; i++) {
      const a = ring[i]!;
      const b = ring[(i + 1) % ring.length]!;
      x += a.y * b.z - a.z * b.y;
      y += a.z * b.x - a.x * b.z;
      z += a.x * b.y - a.y * b.x;
    }
    return 0.5 * Math.hypot(x, y, z);
  };
  return loopArea(f.outer) - f.holes.reduce((s, h) => s + loopArea(h), 0);
}

/** Per Piece: the summed area of its faces. */
function pieceAreas(side: SurfaceSplitSide3D): number[] {
  const areas = new Array<number>(side.pieceCount).fill(0);
  side.pieces.faces.forEach((f, i) => {
    areas[side.piece[i]!]! += faceArea(f);
  });
  return areas;
}

function triangleArea(side: SurfaceSplitSide3D): number {
  let area = 0;
  for (const t of side.pieces.triangles) {
    const u = { x: t.b.x - t.a.x, y: t.b.y - t.a.y, z: t.b.z - t.a.z };
    const v = { x: t.c.x - t.a.x, y: t.c.y - t.a.y, z: t.c.z - t.a.z };
    area += 0.5 * Math.hypot(u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x);
  }
  return area;
}

/** The Borders of the one Piece with a face that has a vertex where `on` holds. */
function bordersWhere(side: SurfaceSplitSide3D, on: (p: Point3D) => boolean): Border3D[] {
  const pieces = new Set(side.pieces.faces.flatMap((f, i) => (f.outer.some(on) ? [side.piece[i]!] : [])));
  expect(pieces.size).toBe(1);
  return side.borders[[...pieces][0]!]!;
}

/** Invariants of every side. */
function checkSide(side: SurfaceSplitSide3D, body: number, faceCount: number) {
  const { pieces } = side;
  expect(pieces.source).toHaveLength(pieces.faces.length);
  expect(side.piece).toHaveLength(pieces.faces.length);
  expect(side.pieceSource).toHaveLength(side.pieceCount);
  expect(side.overlap).toHaveLength(side.pieceCount);
  expect(side.sourceFaceSplit).toHaveLength(faceCount);
  side.piece.forEach((p, i) => {
    expect(p).toBeLessThan(side.pieceCount);
    expect(pieces.source[i]).toEqual(side.pieceSource[p]);
  });
  for (const src of side.pieceSource) expect(src.body).toBe(body);
  side.sourceFaceSplit.forEach((isSplit, f) => {
    expect(isSplit).toBe(side.pieceSource.filter((s) => s.face === f).length >= 2);
  });
  // Every input face is in exactly one Facet; Facets are ordered by first face, faces ascending.
  const facetFaces = side.facets.flatMap((f) => f.faces);
  expect([...facetFaces].sort((x, y) => x - y)).toEqual(Array.from({ length: faceCount }, (_, i) => i));
  for (const f of side.facets) expect(f.faces).toEqual([...f.faces].sort((x, y) => x - y));
  const firsts = side.facets.map((f) => f.faces[0]!);
  expect(firsts).toEqual([...firsts].sort((x, y) => x - y));
  expect(side.pieceFacet).toHaveLength(side.pieceCount);
  side.pieceFacet.forEach((facet, p) => {
    expect(side.facets[facet]!.faces).toContain(side.pieceSource[p]!.face);
  });
  expect(side.split).toBe(side.facets.some((f) => f.split));
  expect(side.borders).toHaveLength(side.pieceCount);
  for (const list of side.borders) {
    for (const border of list) expect(border.other.body).toBe(1 - body);
  }
  // Triangles cover the side's area.
  expect(Math.abs(triangleArea(side) - pieces.totalArea)).toBeLessThanOrEqual(1e-9 * Math.max(pieces.totalArea, 1));
}

describe("splitSurfaces", () => {
  it("splits a panel and the bottom it crosses", () => {
    const res = splitSurfaces({ faces: [panelX(5, 0, 10, -1, 1)] }, bottom);
    checkSide(res.a, 0, 1);
    checkSide(res.b, 1, 1);
    expect(res.a.split).toBe(true);
    expect(res.b.split).toBe(true);
    for (const area of pieceAreas(res.b)) expect(area).toBeCloseTo(50, 9);
    for (const area of pieceAreas(res.a)) expect(area).toBeCloseTo(10, 9);
    expect(res.a.pieces.totalArea).toBeCloseTo(20, 9);
    expect(res.b.pieces.totalArea).toBeCloseTo(100, 9);
    expect(res.diagnostics).toEqual([]);
  });

  it("gives the Pieces on either side of a crossing face opposite Borders", () => {
    const res = splitSurfaces({ faces: [panelX(5, 0, 10, -1, 1)] }, bottom);
    // The panel's normal is +x; the bottom's is +z.
    expect(bordersWhere(res.b, (p) => p.x > 5 + 1e-9)).toEqual([{ other: { body: 0, face: 0 }, side: "front" }]);
    expect(bordersWhere(res.b, (p) => p.x < 5 - 1e-9)).toEqual([{ other: { body: 0, face: 0 }, side: "back" }]);
    expect(bordersWhere(res.a, (p) => p.z > 1e-9)).toEqual([{ other: { body: 1, face: 0 }, side: "front" }]);
    expect(bordersWhere(res.a, (p) => p.z < -1e-9)).toEqual([{ other: { body: 1, face: 0 }, side: "back" }]);
  });

  it("splits neither when B passes through A's hole", () => {
    const holed = face(
      [
        [0, 0, 0],
        [10, 0, 0],
        [10, 10, 0],
        [0, 10, 0],
      ],
      [
        [
          [3, 3, 0],
          [3, 7, 0],
          [7, 7, 0],
          [7, 3, 0],
        ],
      ],
    );
    const res = splitSurfaces({ faces: [holed] }, { faces: [panelX(5, 4, 6, -1, 1)] });
    expect(res.a.split).toBe(false);
    expect(res.b.split).toBe(false);
    expect(res.a.pieces.totalArea).toBeCloseTo(84, 9);
    expect(res.a.borders).toEqual([[]]);
    expect(res.b.borders).toEqual([[]]);
  });

  it("splits no Source face when the cut runs along a Subregion seam, but splits the Facet", () => {
    const res = splitSurfaces({ faces: [panelX(5, -1, 11, -1, 1)] }, splitBottom);
    checkSide(res.a, 0, 1);
    checkSide(res.b, 1, 2);
    expect(res.b.sourceFaceSplit).toEqual([false, false]);
    expect(res.b.pieceSource).toEqual([
      { body: 1, face: 0 },
      { body: 1, face: 1 },
    ]);
    expect(res.b.facets).toEqual([{ faces: [0, 1], split: true }]);
    expect(res.b.pieceFacet).toEqual([0, 0]);
    expect(res.b.split).toBe(true);
    expect(res.b.borders).toEqual([
      [{ other: { body: 0, face: 0 }, side: "back" }],
      [{ other: { body: 0, face: 0 }, side: "front" }],
    ]);
  });

  it("infers one unsplit Facet for a bottom drawn as two Subregions", () => {
    const res = splitSurfaces({ faces: [panelX(20, 0, 1, 0, 1)] }, splitBottom);
    checkSide(res.b, 1, 2);
    expect(res.b.facets).toEqual([{ faces: [0, 1], split: false }]);
    expect(res.b.pieceFacet).toEqual([0, 0]);
    expect(res.b.split).toBe(false);
  });

  it("infers two Facets for a tent, each split by a panel across it", () => {
    const tent: Surface3D = {
      faces: [
        face([
          [-1, -1, 2],
          [5, -1, 4],
          [5, 11, 4],
          [-1, 11, 2],
        ]),
        face([
          [5, -1, 4],
          [11, -1, 2],
          [11, 11, 2],
          [5, 11, 4],
        ]),
      ],
    };
    const across = splitSurfaces({ faces: [panelThrough([-2, 5], [12, 5], 0, 6)] }, tent);
    checkSide(across.b, 1, 2);
    expect(across.b.pieceCount).toBe(4);
    expect(across.b.pieceFacet).toEqual([0, 0, 1, 1]);
    expect(across.b.facets).toEqual([
      { faces: [0], split: true },
      { faces: [1], split: true },
    ]);
  });

  it("makes a coplanar Overlap its own Piece on both sides, whatever the orientation", () => {
    const same = flatQuad(5, 15, 0, 10);
    const opposite = { ...same, outer: [...same.outer].reverse(), normal: { x: 0, y: 0, z: -1 } };
    for (const quad of [same, opposite]) {
      const res = splitSurfaces({ faces: [quad] }, bottom);
      for (const [side, body] of [
        [res.a, 0],
        [res.b, 1],
      ] as const) {
        checkSide(side, body, 1);
        expect(side.split).toBe(true);
        expect(side.pieceCount).toBe(2);
        expect(side.overlap.filter((o) => o)).toHaveLength(1);
        const areas = pieceAreas(side);
        expect(areas[side.overlap.indexOf(true)]).toBeCloseTo(50, 9);
        expect(areas[side.overlap.indexOf(false)]).toBeCloseTo(50, 9);
        // No Border against the coplanar face, on either Piece.
        expect(side.borders).toEqual([[], []]);
      }
      expect(res.diagnostics).toEqual([]);
    }
  });

  it("emits a Piece pinched to a single vertex as one face", () => {
    const panels = [
      panelThrough([5, 0], [3, 4], -1, 1),
      panelThrough([3, 4], [7, 4], -1, 1),
      panelThrough([7, 4], [5, 0], -1, 1),
    ];
    const res = splitSurfaces({ faces: panels }, bottom);
    checkSide(res.a, 0, 3);
    checkSide(res.b, 1, 1);
    expect(res.b.pieceCount).toBe(2);
    expect(res.b.pieces.faces).toHaveLength(2);
    expect(pieceAreas(res.b).some((a) => Math.abs(a - 92) < 1e-9)).toBe(true);
  });

  it("reports source faces in the caller's indices when a degenerate face is dropped", () => {
    const degenerate: Face3D = { outer: [], holes: [], normal: { x: 0, y: 0, z: 1 } };
    const res = splitSurfaces({ faces: [panelX(5, 0, 10, -1, 1)] }, { faces: [degenerate, flatQuad(0, 10, 0, 10)] });
    checkSide(res.b, 1, 2);
    expect(res.b.sourceFaceSplit).toEqual([false, true]);
    for (const src of res.b.pieceSource) expect(src).toEqual({ body: 1, face: 1 });
    // The dropped face is a Facet of its own.
    expect(res.b.facets).toEqual([
      { faces: [0], split: false },
      { faces: [1], split: true },
    ]);
    expect(res.b.pieceFacet).toEqual([1, 1]);
    // Borders name the other Surface's faces in the caller's indices too.
    for (const list of res.a.borders) expect(list.map((b) => b.other)).toEqual([{ body: 1, face: 1 }]);
  });

  it("leaves B whole when A is empty, and gives empty sides for two empty inputs", () => {
    const res = splitSurfaces({ faces: [] }, bottom);
    checkSide(res.a, 0, 0);
    checkSide(res.b, 1, 1);
    expect(res.a.pieceCount).toBe(0);
    expect(res.b.pieceCount).toBe(1);
    expect(res.b.split).toBe(false);
    expect(res.b.pieces.totalArea).toBeCloseTo(100, 9);

    const none = splitSurfaces({ faces: [] }, { faces: [] });
    for (const side of [none.a, none.b]) {
      expect(side.pieces.faces).toEqual([]);
      expect(side.pieceCount).toBe(0);
      expect(side.sourceFaceSplit).toEqual([]);
      expect(side.facets).toEqual([]);
      expect(side.pieceFacet).toEqual([]);
      expect(side.borders).toEqual([]);
      expect(side.split).toBe(false);
    }
    expect(none.diagnostics).toEqual([]);
  });
});
