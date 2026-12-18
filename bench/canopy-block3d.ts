import {
  clipSurface,
  createBox3D,
  extrudePolygon3D,
  type Face3D,
  type Point3D,
  type Solid3D,
  type Surface3D,
} from "../src/index.js";

/**
 * Canopy-and-block workloads: an open canopy surface cut by a closed block solid with `clipSurface`.
 * Only polystrata-3d runs these (the other libraries have no surface-clipping operation).
 */
export interface CanopyBlockWorkload3D {
  id: string;
  name: string;
  description: string;
  canopy: Surface3D;
  block: Solid3D;
}

export interface CanopyBlockResult3D {
  workload: CanopyBlockWorkload3D;
  opsPerSec: number;
  meanMs: number;
  p50Ms: number;
  p95Ms: number;
  insideFaces: number;
  outsideFaces: number;
  onBoundaryFaces: number;
  /** Inside area + outside area + on-boundary area minus the canopy's area (should be ~0). */
  areaError: number;
  errorMessage?: string;
}

const p = (x: number, y: number, z: number): Point3D => ({ x, y, z });

/** A planar face from its outer loop (normal from the loop's winding). */
function face(...pts: Point3D[]): Face3D {
  const n = { x: 0, y: 0, z: 0 };
  for (let i = 0; i < pts.length; i++) {
    const a = pts[i]!;
    const b = pts[(i + 1) % pts.length]!;
    n.x += (a.y - b.y) * (a.z + b.z);
    n.y += (a.z - b.z) * (a.x + b.x);
    n.z += (a.x - b.x) * (a.y + b.y);
  }
  const len = Math.hypot(n.x, n.y, n.z) || 1;
  return { outer: pts, holes: [], normal: { x: n.x / len, y: n.y / len, z: n.z / len } };
}

function polygonArea3D(pts: readonly Point3D[]): number {
  let x = 0;
  let y = 0;
  let z = 0;
  for (let i = 0; i < pts.length; i++) {
    const a = pts[i]!;
    const b = pts[(i + 1) % pts.length]!;
    x += a.y * b.z - a.z * b.y;
    y += a.z * b.x - a.x * b.z;
    z += a.x * b.y - a.y * b.x;
  }
  return 0.5 * Math.hypot(x, y, z);
}

function faceArea(f: Face3D): number {
  let a = polygonArea3D(f.outer);
  for (const h of f.holes) a -= polygonArea3D(h);
  return a;
}

function surfaceArea(faces: readonly Face3D[]): number {
  return faces.reduce((s, f) => s + faceArea(f), 0);
}

/** Split every face of an axis-aligned box into an `n x n` grid of coplanar quads. */
function createGriddedBox3D(min: Point3D, max: Point3D, n: number): Solid3D {
  const faces: Face3D[] = [];
  for (const f of createBox3D(min, max).faces) {
    const [a, b, , d] = f.outer as [Point3D, Point3D, Point3D, Point3D];
    const u = { x: (b.x - a.x) / n, y: (b.y - a.y) / n, z: (b.z - a.z) / n };
    const v = { x: (d.x - a.x) / n, y: (d.y - a.y) / n, z: (d.z - a.z) / n };
    const at = (i: number, j: number) => p(a.x + i * u.x + j * v.x, a.y + i * u.y + j * v.y, a.z + i * u.z + j * v.z);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        faces.push({ outer: [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)], holes: [], normal: f.normal });
      }
    }
  }
  return { faces };
}

export function createCanopyBlockWorkloads3D(): CanopyBlockWorkload3D[] {
  const workloads: CanopyBlockWorkload3D[] = [];

  // 1. The probe case: a tilted canopy z = 2 + 0.14x over a 10 x 10 x 3 block.
  {
    const z = (x: number) => 2 + 0.14 * x;
    workloads.push({
      id: "tilted-over-box",
      name: "Tilted Canopy over Box Block",
      description: "One sloped quad entering through a panel and leaving through the lid of a box block.",
      canopy: { faces: [face(p(-1, -1, z(-1)), p(11, -1, z(11)), p(11, 11, z(11)), p(-1, 11, z(-1)))] },
      block: createBox3D({ x: 0, y: 0, z: 0 }, { x: 10, y: 10, z: 3 }),
    });
  }

  // 2. A tent canopy (crest along x at y = 6) over an L-shaped block.
  {
    const zs = (y: number) => 2.4 + 0.3 * (y + 1);
    const zn = (y: number) => 2.4 + 0.3 * (13 - y);
    workloads.push({
      id: "tent-over-l-block",
      name: "Tent Canopy over L-Shaped Block",
      description: "Two sloped quads meeting at a crest, cut by an extruded L-shaped block (8 faces).",
      canopy: {
        faces: [
          face(p(-1, -1, zs(-1)), p(13, -1, zs(-1)), p(13, 6, zs(6)), p(-1, 6, zs(6))),
          face(p(-1, 6, zn(6)), p(13, 6, zn(6)), p(13, 13, zn(13)), p(-1, 13, zn(13))),
        ],
      },
      block: extrudePolygon3D(
        [
          [0, 0],
          [12, 0],
          [12, 6],
          [6, 6],
          [6, 12],
          [0, 12],
        ],
        [],
        0,
        3,
      ),
    });
  }

  // 3. A fourslope canopy over a box block whose faces are each split into a 4 x 4 grid of coplanar quads
  //    (blocks coming from meshes have many coplanar faces per panel).
  {
    const e = 1.5; // rim height: the canopy cuts every panel at z = 2.2 and leaves through the lid
    const r = 5; // crest height
    const sw = p(-1, -1, e);
    const se = p(13, -1, e);
    const ne = p(13, 9, e);
    const nw = p(-1, 9, e);
    const rw = p(4, 4, r);
    const re = p(8, 4, r);
    workloads.push({
      id: "fourslope-over-gridded-box",
      name: "Fourslope Canopy over Gridded Box Block",
      description: "Two trapezoids and two triangles over a 12 x 8 x 3 box with 96 coplanar grid faces.",
      canopy: { faces: [face(sw, se, re, rw), face(se, ne, re), face(ne, nw, rw, re), face(nw, sw, rw)] },
      block: createGriddedBox3D({ x: 0, y: 0, z: 0 }, { x: 12, y: 8, z: 3 }, 4),
    });
  }

  // 4. A tent canopy split into one quad pair per segment, over a stepped block of 8 segments.
  {
    const segments = 8;
    const w = 5;
    const ring: [number, number][] = [];
    for (let i = 0; i < segments; i++) {
      const y = i % 2 === 0 ? 0 : 1; // staggered front panel
      ring.push([i * w, y], [(i + 1) * w, y]);
    }
    for (let i = segments - 1; i >= 0; i--) {
      const y = i % 2 === 0 ? 10 : 11; // staggered back panel
      ring.push([(i + 1) * w, y], [i * w, y]);
    }
    const zs = (y: number) => 2.4 + 0.35 * (y + 1);
    const zn = (y: number) => 2.4 + 0.35 * (12 - y);
    const crest = 5.5;
    const faces: Face3D[] = [];
    for (let i = 0; i < segments; i++) {
      const x0 = i === 0 ? -1 : i * w;
      const x1 = i === segments - 1 ? segments * w + 1 : (i + 1) * w;
      faces.push(face(p(x0, -1, zs(-1)), p(x1, -1, zs(-1)), p(x1, crest, zs(crest)), p(x0, crest, zs(crest))));
      faces.push(face(p(x0, crest, zn(crest)), p(x1, crest, zn(crest)), p(x1, 12, zn(12)), p(x0, 12, zn(12))));
    }
    workloads.push({
      id: "tent-over-steps",
      name: "Segmented Tent Canopy over a Stepped Block",
      description: `A ${2 * segments}-quad tent canopy over an extruded stepped outline with staggered panels (${ring.length + 2} faces).`,
      canopy: { faces },
      block: extrudePolygon3D(ring, [], 0, 3),
    });
  }

  return workloads;
}

export function measureCanopyBlockWorkload3D(
  workload: CanopyBlockWorkload3D,
  targetDurationMs = 90,
): CanopyBlockResult3D {
  try {
    const res = clipSurface(workload.canopy, workload.block);
    const areaError = Math.abs(
      surfaceArea(res.inside.faces) +
        surfaceArea(res.outside.faces) +
        surfaceArea(res.onBoundary.faces) -
        surfaceArea(workload.canopy.faces),
    );

    const warmupStart = performance.now();
    while (performance.now() - warmupStart < 8) clipSurface(workload.canopy, workload.block);

    const samples: number[] = [];
    const startPanel = performance.now();
    while ((performance.now() - startPanel < targetDurationMs && samples.length < 400) || samples.length < 2) {
      const t0 = performance.now();
      clipSurface(workload.canopy, workload.block);
      samples.push(performance.now() - t0);
    }
    samples.sort((a, b) => a - b);
    const trim = samples.length >= 10 ? Math.max(1, Math.floor(samples.length * 0.9)) : samples.length;
    let sum = 0;
    for (let i = 0; i < trim; i++) sum += samples[i]!;
    const meanMs = sum / trim;
    return {
      workload,
      opsPerSec: meanMs > 0 ? 1000 / meanMs : 0,
      meanMs,
      p50Ms: samples[Math.floor(samples.length * 0.5)]!,
      p95Ms: samples[Math.floor(samples.length * 0.95)]!,
      insideFaces: res.inside.faces.length,
      outsideFaces: res.outside.faces.length,
      onBoundaryFaces: res.onBoundary.faces.length,
      areaError,
    };
  } catch (err) {
    return {
      workload,
      opsPerSec: 0,
      meanMs: Infinity,
      p50Ms: Infinity,
      p95Ms: Infinity,
      insideFaces: 0,
      outsideFaces: 0,
      onBoundaryFaces: 0,
      areaError: Infinity,
      errorMessage: err instanceof Error ? err.message : String(err),
    };
  }
}

export function runCanopyBlockBenchmarks3D(
  targetDurationPerWorkloadMs = 90,
  onProgress?: (msg: string) => void,
): CanopyBlockResult3D[] {
  return createCanopyBlockWorkloads3D().map((w) => {
    onProgress?.(`Clipping canopy surfaces: ${w.name}...`);
    return measureCanopyBlockWorkload3D(w, targetDurationPerWorkloadMs);
  });
}
