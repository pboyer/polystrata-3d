import { describe, expect, it } from "vitest";
import {
  computeLoopNormal3D,
  createBox3D,
  difference3D,
  intersect3D,
  splitSolidByShell,
  type Face3D,
  type Point3D,
  type Solid3D,
  type Surface3D,
} from "../src/index.js";

function face(points: [number, number, number][]): Face3D {
  const outer: Point3D[] = points.map(([x, y, z]) => ({ x, y, z }));
  return { outer, holes: [], normal: computeLoopNormal3D(outer) };
}

/** The probe case: a 10 x 10 x 3 block and the canopy z = 2 + 0.14 x over [-1, 11]^2, normal up. */
const block = createBox3D({ x: 0, y: 0, z: 0 }, { x: 10, y: 10, z: 3 });
const z = (x: number) => 2 + 0.14 * x;
const canopyCorners: [number, number, number][] = [
  [-1, -1, z(-1)],
  [11, -1, z(11)],
  [11, 11, z(11)],
  [-1, 11, z(-1)],
];
const probeCanopy: Surface3D = { faces: [face(canopyCorners)] };

/** The probe canopy swept straight up to z = 20: a closed solid. */
function sweptCanopy(): Solid3D {
  const top = 20;
  const faces: Face3D[] = [face([...canopyCorners].reverse())];
  for (let i = 0; i < 4; i++) {
    const a = canopyCorners[i]!;
    const b = canopyCorners[(i + 1) % 4]!;
    faces.push(face([a, b, [b[0], b[1], top], [a[0], a[1], top]]));
  }
  faces.push(face(canopyCorners.map(([x, y]) => [x, y, top] as [number, number, number])));
  return { faces };
}

describe("splitSolidByShell", () => {
  it("cuts the probe block into two watertight halves of 250/7 and 1850/7", () => {
    const { front, back } = splitSolidByShell(block, probeCanopy);
    expect(front.result.totalVolume).toBeCloseTo(250 / 7, 9);
    expect(back.result.totalVolume).toBeCloseTo(1850 / 7, 9);
    expect(front.result.totalVolume + back.result.totalVolume).toBeCloseTo(300, 9);
    for (const half of [front, back]) {
      expect(half.result.unmatchedHalfEdgeCount).toBe(0);
      expect(half.result.solid.faces.length).toBeGreaterThan(0);
      expect(half.result.triangles.length).toBeGreaterThan(0);
      expect(half.uncutShellArea).toBe(0);
      expect(half.diagnostics).toEqual([]);
    }
  });

  it("gives halves that do not overlap and match the sweep cross-check", () => {
    const { front, back } = splitSolidByShell(block, probeCanopy);
    expect(intersect3D(front.result.solid, back.result.solid).totalVolume).toBeCloseTo(0, 9);
    const sweep = sweptCanopy();
    expect(back.result.totalVolume).toBeCloseTo(difference3D(block, sweep).totalVolume, 9);
    expect(front.result.totalVolume).toBeCloseTo(intersect3D(block, sweep).totalVolume, 9);
  });

  it("reports a shell that separates nothing as a PartialCut and keeps the block whole", () => {
    const plate = face([
      [2, 2, 1.5],
      [8, 2, 1.5],
      [8, 8, 1.5],
      [2, 8, 1.5],
    ]);
    const { front, back } = splitSolidByShell(block, { faces: [plate] });
    expect(front.result.totalVolume).toBe(0);
    expect(back.result.totalVolume).toBeCloseTo(300, 9);
    for (const half of [front, back]) {
      expect(half.uncutShellArea).toBeCloseTo(36, 9);
      expect(half.diagnostics).toHaveLength(1);
      expect(half.diagnostics[0]!.code).toBe("partialCut");
      expect(half.diagnostics[0]!.sources).toEqual([{ body: 1, face: 0 }]);
      expect(half.diagnostics[0]!.measure).toBeCloseTo(36, 9);
    }
  });

  it("keeps a solid component the shell never reaches whole on the back side", () => {
    const farBox = createBox3D({ x: 20, y: 0, z: 0 }, { x: 30, y: 10, z: 4 });
    const twoBoxes: Solid3D = { faces: [...block.faces, ...farBox.faces] };
    const { front, back } = splitSolidByShell(twoBoxes, probeCanopy);
    expect(front.result.totalVolume).toBeCloseTo(250 / 7, 9);
    expect(back.result.totalVolume).toBeCloseTo(1850 / 7 + 400, 9);
    for (const half of [front, back]) {
      expect(half.diagnostics).toHaveLength(1);
      const [d] = half.diagnostics;
      expect(d!.code).toBe("untouchedComponent");
      expect(d!.measure).toBeCloseTo(400, 9);
      expect(d!.sources).toEqual([6, 7, 8, 9, 10, 11].map((f) => ({ body: 0, face: f })));
    }
  });

  it("reports a misoriented shell with its faces", () => {
    const box = createBox3D({ x: 0, y: 0, z: 0 }, { x: 9, y: 10, z: 4 });
    // Tent over the block, crest at x = 5 above the lid; the right face is flipped.
    const left = face([
      [-1, -1, 3],
      [5, -1, 5.5],
      [5, 11, 5.5],
      [-1, 11, 3],
    ]);
    const flippedRight = face([
      [5, 11, 5.5],
      [11, 11, 3],
      [11, -1, 3],
      [5, -1, 5.5],
    ]);
    const mixed = splitSolidByShell(box, { faces: [left, flippedRight] });
    expect(mixed.back.diagnostics.map((d) => d.code)).toEqual(["misorientedShell"]);
    expect(mixed.back.diagnostics[0]!.sources).toEqual([
      { body: 1, face: 1 },
      { body: 1, face: 0 },
    ]);
  });
});
