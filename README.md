# polystrata-3d

**[Interactive 3D Planar B-Rep Lab](https://polystrata-3d.ptrbyr.com)** &bull; **[Live 3D Benchmark Suite](https://polystrata-3d.ptrbyr.com/benchmark)** &bull; **[npm](https://www.npmjs.com/package/polystrata-3d)** &bull; **[crates.io](https://crates.io/crates/polystrata-3d)** &bull; **[docs.rs](https://docs.rs/polystrata-3d)**

`polystrata-3d` is a high-performance, topologically robust **3D Planar Boundary-Representation (B-Rep) Boolean & Healing kernel** implemented in Rust and compiled to WebAssembly.

Unlike triangle-mesh CSG libraries (`manifold-3d`, `three-bvh-csg`), `polystrata-3d` operates directly on **exact planar polygon faces with interior holes** in IEEE-754 `f64` precision, unifying coplanar regions, resolving 3D T-junctions conformally, and stripping non-manifold dangling fins to guarantee closed, watertight 2-manifold (`∂₁ · ∂₂ = 0`) output.

- **Zero dependencies**, self-contained dual ESM + CommonJS build (including embedded WASM) and native Rust crate ([`polystrata-3d` on crates.io](https://crates.io/crates/polystrata-3d)).
- **Faster than `manifold-3d` (v3.5.4 C++/WASM) on 7 of 10 3D CAD, bicylinder, and glancing workloads** (`1.04×–2.17×` faster), while emitting **3×–4× fewer polygonal faces** and **10⁸× lower volume error** (`~10⁻¹³` vs. `~10⁻⁵`).
- **100% watertight 2-manifold pass rate (`24/24`)** across the 3D adversarial glancing & degeneracy stress suite (`manifold-3d`: `23/24` with 1 crash on non-manifold input; `three-bvh-csg`: `3/24`; `@jscad/modeling`: `4/24`).
- Looking for 2D polygon clipping? See [**`polystrata`**](https://github.com/pboyer/polystrata).

---

## Installation

**JavaScript / TypeScript ([npm](https://www.npmjs.com/package/polystrata-3d)):**
```bash
npm install polystrata-3d
```

**Rust ([crates.io](https://crates.io/crates/polystrata-3d) / [docs.rs](https://docs.rs/polystrata-3d)):**
```bash
cargo add polystrata-3d
```

---

## Quick Start (TypeScript / JavaScript)

```ts
import {
  union,
  intersect,
  difference,
  xor,
  heal,
  createBox,
  extrudePolygon,
  transformSolid,
  initPolystrata3D,
} from "polystrata-3d";

// Optional on Node.js / Bun / Deno / Web Workers; recommended once at startup on browser main threads:
await initPolystrata3D();

const boxA = createBox([-5, -5, -5], [5, 5, 5]);
const boxB = createBox([0, 0, 0], [8, 8, 8]);

const diff = difference(boxA, boxB);
console.log(diff.solid.faces);          // Exact unified planar faces ({ outer, holes, normal })
console.log(diff.triangles);            // Ready-to-render 3D surface triangles
console.log(diff.totalVolume);          // 875.0
console.log(diff.unmatchedHalfEdgeCount); // 0 (watertight 2-manifold)
```

### Quick Start (Rust)

```rust
use polystrata_3d::{union, intersect, difference, xor, heal, KernelOptions, Point3D, Face3D, Solid3D};

let opts = KernelOptions::default();
let res = difference(&solid_a, &solid_b, opts);
assert_eq!(res.unmatched_half_edge_count, 0);
```

---

## Surface clipping

Three more operations work with open surfaces (any set of planar faces, called a `Surface3D`):

| Operation | TypeScript | Rust | What you get |
| :--- | :--- | :--- | :--- |
| Cut a surface by a solid | `clipSurface(surface, solid, options?)` | `clip_surface_by_solid(&surface, &solid, opts)` | The surface pieces **inside** the solid, **outside** it, and lying **on its boundary**. |
| Cut a solid by a shell | `splitSolidByShell(solid, shell, options?)` | `split_solid_by_shell(&solid, &shell, opts)` | The part of the solid in **front** of the shell and the part **behind** it. |
| Split two surfaces by each other | `splitSurfaces(a, b, options?)` | `split_surfaces(&a, &b, opts)` | For each surface, its **Pieces**: the regions the other surface divides it into. |

These operations do not throw on bad geometry. They return a result and a list of [diagnostics](#diagnostics). Every output face names the input face it came from as a `SourceRef` `{ body, face }`: `body` is the argument position (`0` or `1`) and `face` is the index in that argument's `faces`.

### `clipSurface`

```ts
import { clipSurface, computeLoopNormal, createBox } from "polystrata-3d";

const block = createBox([0, 0, 0], [10, 10, 3]);
// A sloped canopy, z = 2 + 0.14 x, normal up. It goes in through the panel x = 0 and out through the lid.
const outer = [
  { x: -1, y: -1, z: 1.86 },
  { x: 11, y: -1, z: 3.54 },
  { x: 11, y: 11, z: 3.54 },
  { x: -1, y: 11, z: 1.86 },
];
const canopy = { faces: [{ outer, holes: [], normal: computeLoopNormal(outer) }] };

const { inside, outside, onBoundary, onBoundarySameNormal, diagnostics } = clipSurface(canopy, block);
console.log(inside.totalArea);         // 72.125 (the canopy inside the block)
console.log(inside.source);            // [{ body: 0, face: 0 }]: each piece names the canopy face it came from
console.log(inside.boundaryEdgeCount); // 4 (the pieces are open sheets)
```

- Each group (`inside`, `outside`, `onBoundary`) is a `SurfacePieces3D`: its faces, their sources and triangles, and its area and counts.
- A surface piece that lies on a face of the solid, or closer to it than the snap tolerance, goes to `onBoundary`. `onBoundarySameNormal[i]` tells you if face `i` of `onBoundary` points the same way as the solid face under it.
- Inside and outside follow `options.windingRule` applied to the solid's winding number. Which group a piece goes to depends only on the solid, not on the orientation of the surface's faces.

### `splitSolidByShell`

```ts
import { splitSolidByShell } from "polystrata-3d";

const { front, back } = splitSolidByShell(block, canopy);
console.log(front.result.totalVolume); // 35.714 (above the canopy: the canopy's normals point up)
console.log(back.result.totalVolume);  // 264.286
console.log(front.result.unmatchedHalfEdgeCount); // 0: each side is a closed solid
```

- `front` is the side the shell's face normals point to. Each side is a `ShellClipResult3D`: `result` (a `BRepResult3D`, watertight for a closed input solid), `uncutShellArea` and `diagnostics`.
- The two sides come from the same cells, so they share their cut faces exactly, and their volumes add up to the solid's volume.
- The parts of the shell outside the solid are trimmed away. Where the shell stops inside the solid, the solid is cut only where the shell really separates it (see `partialCut`).

### `splitSurfaces`

```ts
import { splitSurfaces, computeLoopNormal } from "polystrata-3d";

const quad = (outer) => ({ outer, holes: [], normal: computeLoopNormal(outer) });
// A flat sheet at z = 0, and a panel on the plane x = 5 that stands on it from one side to the other.
const sheet = {
  faces: [quad([{ x: 0, y: 0, z: 0 }, { x: 10, y: 0, z: 0 }, { x: 10, y: 10, z: 0 }, { x: 0, y: 10, z: 0 }])],
};
const panel = {
  faces: [quad([{ x: 5, y: -1, z: 0 }, { x: 5, y: 11, z: 0 }, { x: 5, y: 11, z: 2 }, { x: 5, y: -1, z: 2 }])],
};

const { a, b } = splitSurfaces(sheet, panel);
console.log(a.split, a.pieceCount); // true 2: the panel's bottom edge divides the sheet
console.log(b.split, b.pieceCount); // false 1: the sheet does not divide the panel
console.log(a.borders[0]);          // [{ other: { body: 1, face: 0 }, side: "front" }]
console.log(a.borders[1]);          // [{ other: { body: 1, face: 0 }, side: "back" }]
```

- Each side (`a`, `b`) is a `SurfaceSplitSide3D`. `pieces` holds its output faces (a `SurfacePieces3D`) and `piece[i]` is the Piece of face `i`. A Piece is a connected region of one input face left after the split; `pieceSource` names that face.
- A surface is split only where the other one passes through it or rests an edge on it, from one side of a face to the other. A cut that ends inside a face splits nothing and leaves no trace.
- `borders[p]` lists the faces of the other surface that Piece `p` meets, each with the side of that face the Piece lies on (`"front"` is where the face's normal points).
- Where both surfaces cover the same area on the same plane, that area is a Piece of both, flagged in `overlap`. It has no border against the coplanar face.
- `facets` groups the input faces that form one planar region: faces on the same plane, facing the same way and sharing an edge. `sourceFaceSplit[f]` tells you if input face `f` is divided. A Facet's `split` tells you if the region is divided, which is also the case when the cut runs exactly along the edge between two of its faces. The side's `split` is true when any Facet is split.

### Input rules

- **Surface for `clipSurface`:** any planar faces. They do not need to be connected, closed or consistently oriented. A face can have holes. Faces of the same surface can overlap: overlaps with the same orientation are kept once; overlaps with opposite orientations cancel (see `oppositeDuplicateFaces`).
- **Shell for `splitSolidByShell`:** planar faces that join along shared edges. The two faces of a shared edge must have the same end points, up to the snap tolerance (`snapTolerance`). A gap larger than the tolerance is not closed, and the shell does not cut there (see `partialCut`). All faces must be oriented the same way, so that their normals point to the same side (see `misorientedShell`). The kernel does not repair shells: orienting faces and closing gaps is your job.
- **Surfaces for `splitSurfaces`:** the faces of each surface must meet only along shared edges. No face may cross, overlap or rest an edge inside another face of the same surface. The kernel does not check this: input that breaks it gives wrong Pieces without a diagnostic.
- **Solid:** as for the Booleans, a closed solid. Inside follows `windingRule`.

### Diagnostics

A `Diagnostic` is `{ code, sources, measure }`: the input faces involved and a size for the problem. The codes are strings in TypeScript and `DiagnosticCode` variants in Rust (`OppositeDuplicateFaces`, ...).

| Code | Operation | Meaning | `sources` | `measure` |
| :--- | :--- | :--- | :--- | :--- |
| `oppositeDuplicateFaces` | `clipSurface`, `splitSurfaces` | Two overlapping faces of the surface have opposite orientations and cancel each other: the overlap is in no output group. One per pair of faces. | The two faces. | The overlap area. |
| `misorientedShell` | `splitSolidByShell` | The shell faces that bound one part of the solid disagree about which side is front. The side with more shell area wins (a tie goes to `back`). One per such part. | The shell faces that disagree, the losing side's first. | The losing side's shell area. |
| `partialCut` | `splitSolidByShell` | Part of the shell separates nothing: it stops inside the solid, has a gap, or lies inside the solid without reaching its boundary. The solid is cut only where the shell separates it. At most one per result. | The shell faces involved. | The shell area that separated nothing (`uncutShellArea`). |
| `untouchedComponent` | `splitSolidByShell` | A separate part of the solid that the shell never reaches. It is put whole on the `back` side, so `front` + `back` is still the solid. One per such part. | The solid faces of that part. | Its volume. |

Both sides of a split carry the same list. `splitSolidByShell` does not check the shell for opposite duplicate faces.

---

## Benchmarks vs. `manifold-3d`, `three-bvh-csg`, and `@jscad/modeling`

Run the 3D benchmark suite locally with `npm run bench`:

| 3D Workload | Input Faces | `polystrata-3d` (Planar B-Rep) | `manifold-3d` v3.5.4 (C++/WASM) | `three-bvh-csg` v0.0.18 | `@jscad/modeling` v2.13.0 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **Multi-Hole Flange & Tilted Pillar** | 14 + 6 | **5,063 op/s** (`22F/92T`, PASS) | 4,882 op/s (`92F/92T`, PASS) | 1,672 op/s (NON-MANIFOLD) | 4,952 op/s (NON-MANIFOLD) |
| **Coplanar Overlapping Hexahedra** | 6 + 6 | **25,779 op/s** (`6F/12T`, PASS) | 16,360 op/s (`28F/28T`, PASS) | 4,305 op/s (NON-MANIFOLD) | 40,097 op/s (`6F/12T`, PASS) |
| **8-Tooth Star Gear & Hex Cutter** | 18 + 8 | **3,574 op/s** (`39F/136T`, PASS) | 3,315 op/s (`156F/156T`, PASS) | 1,303 op/s (NON-MANIFOLD) | 3,353 op/s (NON-MANIFOLD) |
| **Steinmetz Bicylinder (Tangent)** | 18 + 18 | **3,250 op/s** (`68F/184T`, PASS) | 2,440 op/s (`184F/184T`, PASS) | 1,250 op/s (NON-MANIFOLD) | 1,717 op/s (`68F/184T`, PASS) |
| **UV-Spheres 3.5° Glancing Lens** | 144 + 144 | **2,124 op/s** (`288F/552T`, PASS) | 5,141 op/s (`576F/576T`, PASS) | 2,996 op/s (NON-MANIFOLD) | 696 op/s (NON-MANIFOLD) |
| **Torus Saddle Cut by 2° Cylinder** | 160 + 18 | **1,219 op/s** (`157F/494T`, PASS) | 1,972 op/s (`558F/558T`, PASS) | 850 op/s (NON-MANIFOLD) | 413 op/s (NON-MANIFOLD) |
| **Nearly Parallel Cylinders (1.75°)** | 18 + 18 | **3,440 op/s** (`50F/180T`, PASS) | 1,583 op/s (`222F/222T`, PASS) | 922 op/s (NON-MANIFOLD) | 1,669 op/s (NON-MANIFOLD) |
| **Pointed Cone Grazing Box (0.8°)** | 6 + 17 | **10,857 op/s** (`23F/50T`, PASS) | 16,375 op/s (`50F/50T`, PASS) | 5,155 op/s (NON-MANIFOLD) | 12,695 op/s (NON-MANIFOLD) |
| **Intermeshing Comb Teeth (1.1°)** | 14 + 14 | **4,588 op/s** (`36F/132T`, PASS) | 3,243 op/s (`134F/134T`, PASS) | 1,357 op/s (NON-MANIFOLD) | 3,154 op/s (NON-MANIFOLD) |
| **Box with Non-Manifold Dangling Fin** | 7 + 6 | **16,569 op/s** (`12F/36T`, PASS) | **CRASH** (`NotManifold`) | 7,240 op/s (NON-MANIFOLD) | 17,623 op/s (NON-MANIFOLD) |
| **24-Scenario 3D Stress Suite (72 ops)** | — | **1,737 op/s — 24/24 (100%) 2-Manifold** | 1,950 op/s — 23/24 (95.8%) (1 crash) | 1,015 op/s — 3/24 (12.5%) | 942 op/s — 4/24 (16.7%) |

---

## License

[MIT](./LICENSE)
