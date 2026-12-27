import { describe, expect, it } from "vitest";
import {
  clipSurface,
  computeLoopNormal3D,
  createBox3D,
  type Face3D,
  type Point3D,
  type Surface3D,
  type SurfaceClipResult3D,
} from "../src/index.js";
import { diagnosticCodeFromWire } from "../src/diagnostics.js";
import { getWasm } from "../src/wasm-kernel.js";

function face(points: [number, number, number][]): Face3D {
  const outer: Point3D[] = points.map(([x, y, z]) => ({ x, y, z }));
  return { outer, holes: [], normal: computeLoopNormal3D(outer) };
}

/** A quad over [x0,x1] x [y0,y1] on the plane z = z0 + slope * x, normal facing up. */
function tiltedQuad(x0: number, x1: number, y0: number, y1: number, z0: number, slope: number): Face3D {
  const z = (x: number) => z0 + slope * x;
  return face([
    [x0, y0, z(x0)],
    [x1, y0, z(x1)],
    [x1, y1, z(x1)],
    [x0, y1, z(x0)],
  ]);
}

/** The probe case: a 10 x 10 x 3 block and the canopy z = 2 + 0.14 x overhanging it by 1 on every side. */
const block = createBox3D({ x: 0, y: 0, z: 0 }, { x: 10, y: 10, z: 3 });
const probeCanopy: Surface3D = { faces: [tiltedQuad(-1, 11, -1, 11, 2, 0.14)] };
const stretch = Math.sqrt(1 + 0.14 * 0.14);
const canopyArea = 12 * 12 * stretch;

function totalArea(res: SurfaceClipResult3D): number {
  return res.inside.totalArea + res.outside.totalArea + res.onBoundary.totalArea;
}

describe("clipSurface", () => {
  it("cuts the probe canopy into inside and outside pieces that partition its area", () => {
    const res = clipSurface(probeCanopy, block);

    expect(res.inside.faces.length).toBeGreaterThan(0);
    expect(res.outside.faces.length).toBeGreaterThan(0);
    expect(res.onBoundary.faces).toHaveLength(0);
    expect(res.diagnostics).toEqual([]);

    // Inside the block the canopy covers x in [0, 50/7], y in [0, 10] (same value as the Rust test).
    const insideArea = 10 * (50 / 7) * stretch;
    expect(Math.abs(res.inside.totalArea - insideArea)).toBeLessThan(1e-9 * insideArea);
    expect(Math.abs(totalArea(res) - canopyArea)).toBeLessThan(1e-9 * canopyArea);

    for (const group of [res.inside, res.outside]) {
      // Each group's triangles cover its area.
      let triArea = 0;
      for (const t of group.triangles) {
        const u = { x: t.b.x - t.a.x, y: t.b.y - t.a.y, z: t.b.z - t.a.z };
        const v = { x: t.c.x - t.a.x, y: t.c.y - t.a.y, z: t.c.z - t.a.z };
        triArea += 0.5 * Math.hypot(u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x);
        expect(t.faceIndex).toBeLessThan(group.faces.length);
      }
      expect(Math.abs(triArea - group.totalArea)).toBeLessThan(1e-9 * group.totalArea);
      expect(group.boundaryEdgeCount).toBeGreaterThan(0);
      expect(group.source).toHaveLength(group.faces.length);
      for (const src of group.source) expect(src).toEqual({ body: 0, face: 0 });
    }
  });

  it("reports sources as raw input face indices, even when the kernel drops a degenerate face", () => {
    const degenerate: Face3D = {
      outer: [
        { x: 0, y: 0, z: 0 },
        { x: 1, y: 0, z: 0 },
      ],
      holes: [],
      normal: { x: 0, y: 0, z: 1 },
    };
    const res = clipSurface({ faces: [degenerate, probeCanopy.faces[0]!] }, block);
    const sources = [...res.inside.source, ...res.outside.source];
    expect(sources.length).toBeGreaterThan(0);
    for (const src of sources) expect(src).toEqual({ body: 0, face: 1 });
  });

  it("reports opposite duplicate faces with both sources and the overlap area", () => {
    const quad = probeCanopy.faces[0]!;
    const flipped = face(quad.outer.map((p) => [p.x, p.y, p.z] as [number, number, number]).reverse());
    const res = clipSurface({ faces: [quad, flipped] }, block);
    expect(res.diagnostics).toHaveLength(1);
    const d = res.diagnostics[0]!;
    expect(d.code).toBe("oppositeDuplicateFaces");
    expect(d.sources).toEqual([
      { body: 0, face: 0 },
      { body: 0, face: 1 },
    ]);
    expect(d.measure).not.toBeNull();
    expect(Math.abs(d.measure! - canopyArea)).toBeLessThan(1e-9 * canopyArea);
  });

  it("knows every diagnostic code the kernel can emit", () => {
    const max = getWasm().wasm_brep3d_diag_code_max();
    expect(max).toBeGreaterThan(0);
    for (let wire = 1; wire <= max; wire++) expect(diagnosticCodeFromWire(wire)).toBeDefined();
  });

  it("puts a canopy on the lid and a slab on the bottom on the boundary, with the normal flag", () => {
    const onLid = clipSurface({ faces: [tiltedQuad(-1, 11, -1, 11, 3, 0)] }, block);
    expect(onLid.inside.faces).toHaveLength(0);
    expect(Math.abs(onLid.onBoundary.totalArea - 100)).toBeLessThan(1e-9);
    expect(Math.abs(onLid.outside.totalArea - 44)).toBeLessThan(1e-9);
    expect(onLid.onBoundarySameNormal).toHaveLength(onLid.onBoundary.faces.length);
    expect(onLid.onBoundarySameNormal.every((s) => s)).toBe(true);

    // The bottom faces down; the slab faces up.
    const onBottom = clipSurface({ faces: [tiltedQuad(-1, 11, -1, 11, 0, 0)] }, block);
    expect(Math.abs(onBottom.onBoundary.totalArea - 100)).toBeLessThan(1e-9);
    expect(onBottom.onBoundarySameNormal.length).toBeGreaterThan(0);
    expect(onBottom.onBoundarySameNormal.every((s) => !s)).toBe(true);
  });
});
