import { describe, expect, it } from "vitest";
import {
  clipSurface,
  computeLoopNormal3D,
  createBox3D,
  splitSolidByShell,
  splitSurfaces,
  union3D,
  type Face3D,
  type Point3D,
  type Surface3D,
} from "../src/index.js";
import { getWasm } from "../src/wasm-kernel.js";

function face(points: [number, number, number][]): Face3D {
  const outer: Point3D[] = points.map(([x, y, z]) => ({ x, y, z }));
  return { outer, holes: [], normal: computeLoopNormal3D(outer) };
}

const block = createBox3D({ x: 0, y: 0, z: 0 }, { x: 10, y: 10, z: 3 });
const z = (x: number) => 2 + 0.14 * x;
const canopy: Surface3D = {
  faces: [face([[-1, -1, z(-1)], [11, -1, z(11)], [11, 11, z(11)], [-1, 11, z(-1)]])],
};

/** The raw generic result getters, as the last entry point left them. */
function generic() {
  const wasm = getWasm();
  return {
    volume: wasm.wasm_brep3d_get_out_volume(),
    area: wasm.wasm_brep3d_get_out_area(),
    vertexCount: wasm.wasm_brep3d_get_out_vertex_count(),
    edgeCount: wasm.wasm_brep3d_get_out_edge_count(),
    unmatchedHalfEdgeCount: wasm.wasm_brep3d_get_out_unmatched_he_count(),
  };
}

/** A Boolean that leaves non-zero generic counts behind. */
function unionTwoBoxes() {
  const a = createBox3D({ x: 0, y: 0, z: 0 }, { x: 2, y: 2, z: 2 });
  const b = createBox3D({ x: 1, y: 1, z: 1 }, { x: 3, y: 3, z: 3 });
  const res = union3D(a, b);
  expect(generic().vertexCount).toBe(res.vertexCount);
  expect(res.vertexCount).toBeGreaterThan(0);
  return res;
}

describe("WASM generic result getters", () => {
  it.each([
    ["clip", () => clipSurface({ faces: [] }, block)],
    ["split", () => splitSurfaces({ faces: [] }, { faces: [] })],
  ] as const)("are overwritten by an empty surface %s", (_name, run) => {
    unionTwoBoxes();
    run();
    expect(generic()).toEqual({
      volume: 0,
      area: 0,
      vertexCount: 0,
      edgeCount: 0,
      unmatchedHalfEdgeCount: 0,
    });
  });

  it("total the surface split's sides", () => {
    unionTwoBoxes();
    const { a, b } = splitSurfaces(canopy, { faces: [face([[5, -2, 0], [5, 12, 0], [5, 12, 5], [5, -2, 5]])] });
    const sides = [a.pieces, b.pieces];
    const sum = (f: (g: (typeof sides)[number]) => number) => sides.reduce((s, g) => s + f(g), 0);
    const g = generic();
    expect(a.pieceCount).toBe(2);
    expect(g.vertexCount).toBe(sum((g) => g.vertexCount));
    expect(g.edgeCount).toBe(sum((g) => g.edgeCount));
    expect(g.unmatchedHalfEdgeCount).toBe(sum((g) => g.boundaryEdgeCount));
    expect(g.volume).toBe(0);
    expect(g.area).toBeCloseTo(sum((g) => g.totalArea), 9);
  });

  it("total the surface clip's groups", () => {
    unionTwoBoxes();
    const res = clipSurface(canopy, block);
    const groups = [res.inside, res.outside, res.onBoundary];
    const sum = (f: (g: (typeof groups)[number]) => number) => groups.reduce((s, g) => s + f(g), 0);
    const g = generic();
    expect(g.vertexCount).toBe(sum((g) => g.vertexCount));
    expect(g.edgeCount).toBe(sum((g) => g.edgeCount));
    expect(g.unmatchedHalfEdgeCount).toBe(sum((g) => g.boundaryEdgeCount));
    expect(g.volume).toBe(0);
    expect(g.area).toBeCloseTo(sum((g) => g.totalArea), 9);
  });

  it("total the shell split's sides", () => {
    unionTwoBoxes();
    const { front, back } = splitSolidByShell(block, canopy);
    const g = generic();
    expect(g.vertexCount).toBe(front.result.vertexCount + back.result.vertexCount);
    expect(g.edgeCount).toBe(front.result.edgeCount + back.result.edgeCount);
    expect(g.unmatchedHalfEdgeCount).toBe(0);
    expect(g.volume).toBeCloseTo(300, 9);
    // And a Boolean after them writes its own counts again.
    const res = unionTwoBoxes();
    expect(generic().edgeCount).toBe(res.edgeCount);
  });
});
