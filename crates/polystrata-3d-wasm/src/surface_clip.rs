//! Surface clipping: cut an open surface by a solid.

use super::*;

/// One group of clipped surface pieces.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SurfacePieces3D {
    pub faces: Vec<Face3D>,
    /// One entry per face in `faces`: the input face it was cut from.
    pub source: Vec<SourceRef>,
    pub triangles: Vec<[Point3D; 3]>,
    pub total_area: f64,
    pub vertex_count: usize,
    pub edge_count: usize,
    /// Unmatched half-edges of the group: the open edges. Greater than 0 for an open sheet.
    pub boundary_edge_count: usize,
}

/// The result of [`clip_surface_by_solid`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SurfaceClipResult3D {
    pub inside: SurfacePieces3D,
    pub outside: SurfacePieces3D,
    pub on_boundary: SurfacePieces3D,
    /// One entry per `on_boundary` face: does its normal agree with the solid face it lies on?
    pub on_boundary_same_normal: Vec<bool>,
    pub diagnostics: Vec<Diagnostic>,
}

/// Cut `surface` by `solid` into the pieces inside it, outside it, and lying on its boundary.
///
/// Every output face carries a [`SourceRef`] to the surface face it was cut from (`body` 0 is the
/// surface, `body` 1 the solid). Inside/outside follows `options.winding_rule` applied to the
/// solid's winding number. Nothing fails on geometry: problems go in `diagnostics`.
pub fn clip_surface_by_solid(
    surface: &Surface3D,
    solid: &Solid3D,
    options: KernelOptions,
) -> SurfaceClipResult3D {
    clip_surface_faces_by_solid(&surface.faces, &solid.faces, options)
}

/// [`clip_surface_by_solid`] on face slices (lets the WASM layer skip a copy).
pub(crate) fn clip_surface_faces_by_solid(
    surface: &[Face3D],
    solid: &[Face3D],
    options: KernelOptions,
) -> SurfaceClipResult3D {
    const SURFACE: usize = 0;
    const SOLID: usize = 1;
    let Some(split) = split_phase(
        &[surface, solid],
        &[BodyKind::Surface, BodyKind::Solid],
        options,
    ) else {
        return SurfaceClipResult3D::default();
    };
    let classes = classify_by_solid(&split.arr, SURFACE, SOLID, options.winding_rule);
    let mut result = emit_surface_pieces(&split, SURFACE, &classes, options);
    result.diagnostics = split.diagnostics;
    result
}

// ---------------------------------------------------------------------------------------------
// Split phase
// ---------------------------------------------------------------------------------------------

/// The split phase's output: the planar arrangement of all bodies with coincident patches merged,
/// and, for every patch, the surface faces it was cut from. No flap pruning, no radial sort, no
/// cells: a surface-by-surface split reuses this phase alone.
pub(crate) struct SurfaceSplit {
    pub(crate) arr: arrangement::Arrangement3D,
    /// Per patch (indexed like `arr.patches`): the `norm_faces` indices of the `Surface` bodies'
    /// faces that cover the patch. Empty for dead patches and for patches no surface covers.
    pub(crate) patch_sources: Vec<Vec<usize>>,
    /// Problems found while splitting (see [`opposite_duplicate_diagnostics`]).
    pub(crate) diagnostics: Vec<Diagnostic>,
}

/// Run the front end on `bodies` and merge coincident patches (Stage 3b-0). Returns `None` when
/// nothing survives.
pub(crate) fn split_phase(
    bodies: &[&[Face3D]],
    kinds: &[BodyKind],
    options: KernelOptions,
) -> Option<SurfaceSplit> {
    let mut arr = arrangement::build(bodies, kinds, options)?;
    if arr.patches.is_empty() {
        return None;
    }
    dedup_coincident_patches(&mut arr.patches, arr.edges.len(), &arr.body_kinds);
    let patch_sources = surface_patch_sources(&arr);
    let diagnostics = opposite_duplicate_diagnostics(&arr);
    Some(SurfaceSplit {
        arr,
        patch_sources,
        diagnostics,
    })
}

/// One [`DiagnosticCode::OppositeDuplicateFaces`] per pair of faces of one `Surface` body that
/// overlap with opposite orientation, measuring their overlap area. Reads every patch's
/// `surface_faces`, dead ones included: a patch where the faces cancelled is emitted dead, so this
/// sees cancellations both from Stage 3a (same plane) and from Stage 3b-0 (merged patches).
fn opposite_duplicate_diagnostics(arr: &arrangement::Arrangement3D) -> Vec<Diagnostic> {
    let source = |nf_idx: usize| arr.norm_faces[nf_idx].source_ref();
    let mut overlap: std::collections::BTreeMap<(SourceRef, SourceRef), f64> =
        std::collections::BTreeMap::new();
    for patch in &arr.patches {
        let faces = &patch.surface_faces;
        for (k, &(a, sa)) in faces.iter().enumerate() {
            for &(b, sb) in &faces[k + 1..] {
                if sa == sb || arr.norm_faces[a].body_index != arr.norm_faces[b].body_index {
                    continue;
                }
                let (sa, sb) = (source(a), source(b));
                let key = if sa <= sb { (sa, sb) } else { (sb, sa) };
                *overlap.entry(key).or_insert(0.0) += patch.area_2d;
            }
        }
    }
    overlap
        .into_iter()
        .map(|((a, b), area)| Diagnostic {
            code: DiagnosticCode::OppositeDuplicateFaces,
            sources: vec![a, b],
            measure: Some(area),
        })
        .collect()
}

/// For every alive patch, the faces of `Surface` bodies covering it: the faces whose consolidated
/// boundary winds around the patch's sample point (the same test Stage 3a uses for `delta_w`).
fn surface_patch_sources(arr: &arrangement::Arrangement3D) -> Vec<Vec<usize>> {
    let mut sources = vec![Vec::new(); arr.patches.len()];
    let is_surface = |b: usize| arr.body_kinds[b] == BodyKind::Surface;
    if !arr.body_kinds.contains(&BodyKind::Surface) {
        return sources;
    }

    let mut surface_faces_on_plane: Vec<Vec<usize>> = vec![Vec::new(); arr.planes.len()];
    for (nf_idx, nf) in arr.norm_faces.iter().enumerate() {
        if is_surface(nf.body_index) {
            surface_faces_on_plane[nf.plane_id].push(nf_idx);
        }
    }
    let mut edges_by_plane: Vec<Vec<usize>> = vec![Vec::new(); arr.planes.len()];
    for (e_id, e) in arr.edges.iter().enumerate() {
        if !e.alive || e.v0 == e.v1 {
            continue;
        }
        for &p_id in &e.planes {
            if !surface_faces_on_plane[p_id].is_empty() {
                edges_by_plane[p_id].push(e_id);
            }
        }
    }

    for (patch_idx, patch) in arr.patches.iter().enumerate() {
        if !patch.alive || !(0..arr.body_count).any(|b| is_surface(b) && patch.delta_w[b] != 0) {
            continue;
        }
        let home = &arr.planes[patch.plane_id];
        let sample_3d = home.unproject_3d(patch.sample_2d.x, patch.sample_2d.y);
        // Covering faces whose orientation agrees with the surviving patch (the sign of its
        // body's `delta_w`) come first: oppositely wound duplicates cancel, so the piece is
        // cut from a face that faces its way.
        let mut agreeing = Vec::new();
        let mut opposing = Vec::new();
        for &q in &patch.merged_planes {
            let pl = &arr.planes[q];
            let sample_q = if q == patch.plane_id {
                patch.sample_2d
            } else {
                pl.project_2d(sample_3d)
            };
            // +1 when plane q's canonical normal agrees with the patch's plane.
            let q_sign = if pl.normal.dot(home.normal) >= 0.0 { 1 } else { -1 };
            for &nf_idx in &surface_faces_on_plane[q] {
                let dw = patch.delta_w[arr.norm_faces[nf_idx].body_index];
                if dw == 0 {
                    continue;
                }
                let w = consolidated_face_winding_2d(
                    sample_q,
                    nf_idx,
                    &edges_by_plane[q],
                    &arr.edges,
                    &arr.verts,
                    pl,
                );
                if w != 0 {
                    // Face loops wind positively in their plane's frame; `orient_sign` says which
                    // way the face points relative to the canonical normal.
                    let orient = w * arr.norm_faces[nf_idx].orient_sign * q_sign;
                    if orient.signum() == dw.signum() {
                        agreeing.push(nf_idx);
                    } else {
                        opposing.push(nf_idx);
                    }
                }
            }
        }
        let found = &mut sources[patch_idx];
        found.extend(agreeing);
        found.extend(opposing);
        if found.is_empty() {
            // The winding test missed (sample on a snapped boundary): fall back to a face of a
            // surface body this patch belongs to, on its own plane, preferring one that faces
            // the patch's way.
            let on_plane = || {
                surface_faces_on_plane[patch.plane_id].iter().copied().filter(|&nf_idx| {
                    patch.delta_w[arr.norm_faces[nf_idx].body_index] != 0
                })
            };
            let agrees = |nf_idx: usize| {
                let nf = &arr.norm_faces[nf_idx];
                nf.orient_sign.signum() == patch.delta_w[nf.body_index].signum()
            };
            if let Some(nf_idx) = on_plane().find(|&nf| agrees(nf)).or_else(|| on_plane().next()) {
                found.push(nf_idx);
            }
        }
    }
    sources
}

// ---------------------------------------------------------------------------------------------
// Classify phase
// ---------------------------------------------------------------------------------------------

/// Where a surface patch lies relative to a solid.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum PatchClass {
    Inside,
    Outside,
    /// Coplanar with a face of the solid. `same_normal`: the surface and the solid face point the
    /// same way.
    OnBoundary {
        same_normal: bool,
    },
}

/// Classify every alive patch of body `surface` against body `solid`: `None` for patches that are
/// dead or not part of `surface`. Inside/outside is `rule.apply` of the solid's generalized
/// winding number at the patch's sample point; the surface's own winding is never read.
pub(crate) fn classify_by_solid(
    arr: &arrangement::Arrangement3D,
    surface: usize,
    solid: usize,
    rule: WindingRule,
) -> Vec<Option<PatchClass>> {
    arr.patches
        .iter()
        .map(|patch| {
            // A patch merged away by Stage 3b-0 is dead with an empty `delta_w`.
            if !patch.alive {
                return None;
            }
            let dw_surface = patch.delta_w[surface];
            if dw_surface == 0 {
                return None;
            }
            let dw_solid = patch.delta_w[solid];
            if dw_solid != 0 {
                return Some(PatchClass::OnBoundary {
                    same_normal: dw_solid.signum() == dw_surface.signum(),
                });
            }
            let pl = &arr.planes[patch.plane_id];
            let sample = pl.unproject_3d(patch.sample_2d.x, patch.sample_2d.y);
            let solid_faces = arr.faces_by_body[solid].iter().map(|&nf| &arr.norm_faces[nf]);
            let w = winding_at(sample, solid_faces, &arr.planes, &patch.merged_planes);
            Some(if rule.apply(w) {
                PatchClass::Inside
            } else {
                PatchClass::Outside
            })
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Output
// ---------------------------------------------------------------------------------------------

impl PatchClass {
    /// The output group of a patch of this class: 0 inside, 1 outside, 2 on the boundary.
    fn group(self) -> usize {
        match self {
            PatchClass::Inside => 0,
            PatchClass::Outside => 1,
            PatchClass::OnBoundary { .. } => 2,
        }
    }

    fn same_normal(self) -> bool {
        matches!(self, PatchClass::OnBoundary { same_normal: true })
    }
}

/// Patches merged into one output face share all of these. Field order is the output order.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PieceKey {
    /// [`PatchClass::group`].
    group: usize,
    plane: usize,
    /// The surface's orientation on `plane` (`delta_w` sign).
    orient: i32,
    /// The surface face the patches were cut from (a `norm_faces` index).
    source_nf: usize,
    same_normal: bool,
}

/// Merge the classified patches of body `surface` by (group, plane, orientation, source face,
/// same-normal flag), simplify collinear vertices over all groups at once (so a vertex on a cut
/// edge looks the same from both sides), and assemble the three groups.
fn emit_surface_pieces(
    split: &SurfaceSplit,
    surface: usize,
    classes: &[Option<PatchClass>],
    options: KernelOptions,
) -> SurfaceClipResult3D {
    let arr = &split.arr;
    let mut buckets: std::collections::BTreeMap<PieceKey, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (patch_idx, class) in classes.iter().enumerate() {
        let Some(class) = *class else { continue };
        let Some(&source_nf) = split.patch_sources[patch_idx].first() else {
            continue;
        };
        let patch = &arr.patches[patch_idx];
        let key = PieceKey {
            group: class.group(),
            plane: patch.plane_id,
            orient: patch.delta_w[surface].signum(),
            source_nf,
            same_normal: class.same_normal(),
        };
        buckets.entry(key).or_default().push(patch_idx);
    }

    let mut loops: Vec<PlaneFace> = Vec::new();
    // The key of each emitted face.
    let mut loop_keys: Vec<PieceKey> = Vec::new();
    for (&key, list) in &buckets {
        emit_patch_group(
            key.plane,
            key.orient,
            list,
            &arr.patches,
            &arr.edges,
            &arr.verts,
            &arr.planes[key.plane],
            &mut loops,
        );
        loop_keys.resize(loops.len(), key);
    }
    if options.simplify_collinear {
        simplify_global_collinear_vertices_3d(&mut loops, &arr.verts, arr.r0);
    }

    let mut group_loops: [Vec<_>; 3] = Default::default();
    let mut group_keys: [Vec<PieceKey>; 3] = Default::default();
    for (l, key) in loops.into_iter().zip(loop_keys) {
        group_loops[key.group].push(l);
        group_keys[key.group].push(key);
    }

    let on_boundary = PatchClass::OnBoundary { same_normal: false }.group();
    let mut result = SurfaceClipResult3D::default();
    for (group, (g_loops, g_keys)) in group_loops.into_iter().zip(group_keys).enumerate() {
        let source_nf: Vec<usize> = g_keys.iter().map(|k| k.source_nf).collect();
        let (pieces, origin) = assemble_pieces(arr, g_loops, &source_nf);
        if group == on_boundary {
            result.on_boundary_same_normal = origin.iter().map(|&o| g_keys[o].same_normal).collect();
        }
        *[&mut result.inside, &mut result.outside, &mut result.on_boundary][group] = pieces;
    }
    result
}

/// Assemble `loops` (each with the `norm_faces` index it was cut from) into one group of pieces;
/// also returns, per output face, the index into `loops` it came from.
pub(crate) fn assemble_pieces(
    arr: &arrangement::Arrangement3D,
    loops: Vec<PlaneFace>,
    loop_source_nf: &[usize],
) -> (SurfacePieces3D, Vec<usize>) {
    let (brep, origin) =
        assemble_brep_result_3d_tracked(loops, &arr.verts, &arr.planes, arr.center, arr.diagonal);
    let source: Vec<SourceRef> = origin
        .iter()
        .map(|&o| arr.norm_faces[loop_source_nf[o]].source_ref())
        .collect();
    let triangles = brep
        .solid
        .faces
        .iter()
        .flat_map(triangulate_face_3d)
        .collect();
    let pieces = SurfacePieces3D {
        total_area: brep.total_surface_area,
        vertex_count: brep.vertex_count,
        edge_count: brep.edge_count,
        boundary_edge_count: brep.unmatched_half_edge_count,
        faces: brep.solid.faces,
        source,
        triangles,
    };
    (pieces, origin)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{tent_canopy, probe_canopy, probe_block, reversed, tilted_quad};

    fn surface_area(s: &Surface3D) -> f64 {
        s.faces.iter().map(|f| f.area()).sum()
    }

    fn assert_rel(actual: f64, expected: f64, rel: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= rel * expected.abs().max(1e-300),
            "{what}: {actual} vs expected {expected}"
        );
    }

    #[test]
    fn probe_canopy_splits_into_inside_and_outside_partitioning_its_area() {
        let canopy = probe_canopy();
        let res = clip_surface_by_solid(&canopy, &probe_block(), KernelOptions::default());

        assert!(!res.inside.faces.is_empty(), "inside is empty");
        assert!(!res.outside.faces.is_empty(), "outside is empty");
        assert!(res.on_boundary.faces.is_empty());
        assert!(res.diagnostics.is_empty());

        // Inside the block the canopy covers x in [0, 50/7], y in [0, 10], stretched by its slope.
        let stretch = (1.0f64 + 0.14 * 0.14).sqrt();
        assert_rel(
            res.inside.total_area,
            10.0 * (50.0 / 7.0) * stretch,
            1e-9,
            "inside area",
        );
        let total = surface_area(&canopy);
        assert_rel(
            res.inside.total_area + res.outside.total_area + res.on_boundary.total_area,
            total,
            1e-9,
            "area partition",
        );
        assert_rel(
            res.outside.total_area,
            total - res.inside.total_area,
            1e-9,
            "outside area",
        );

        // The reported areas are the areas of the faces and of the triangles.
        for group in [&res.inside, &res.outside] {
            let face_area: f64 = group.faces.iter().map(|f| f.area()).sum();
            assert_rel(face_area, group.total_area, 1e-12, "face area");
            let tri_area: f64 = group
                .triangles
                .iter()
                .map(|[a, b, c]| 0.5 * b.sub(*a).cross(c.sub(*a)).norm())
                .sum();
            assert_rel(tri_area, group.total_area, 1e-9, "triangle area");
            // Open sheets have open edges.
            assert!(group.boundary_edge_count > 0);
        }
    }

    /// `Solid3D::from_box` with every face split into an `n x n` grid of coplanar quads, as blocks
    /// coming from meshes are. Each panel plane then carries many faces of one closed body.
    fn gridded_box(min: [f64; 3], max: [f64; 3], n: usize) -> Solid3D {
        let mut faces = Vec::new();
        for f in Solid3D::from_box(min, max).faces {
            let (a, b, d) = (f.outer[0], f.outer[1], f.outer[3]);
            let u = b.sub(a).scale(1.0 / n as f64);
            let v = d.sub(a).scale(1.0 / n as f64);
            let at = |i: usize, j: usize| a.add(u.scale(i as f64)).add(v.scale(j as f64));
            for i in 0..n {
                for j in 0..n {
                    let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                    faces.push(Face3D::from_outer(&q.map(|p| [p.x, p.y, p.z])));
                }
            }
        }
        Solid3D::new(faces)
    }

    #[test]
    fn block_with_gridded_panels_clips_the_probe_canopy_like_the_plain_box() {
        // Exercises the per-body closed-solid shortcuts (multi-face passive planes, same-body
        // chord skipping) with an open surface in the same call.
        let canopy = probe_canopy();
        let plain = clip_surface_by_solid(&canopy, &probe_block(), KernelOptions::default());
        let gridded = clip_surface_by_solid(
            &canopy,
            &gridded_box([0.0, 0.0, 0.0], [10.0, 10.0, 3.0], 4),
            KernelOptions::default(),
        );
        assert!(gridded.diagnostics.is_empty());
        assert!(gridded.on_boundary.faces.is_empty());
        assert_rel(gridded.inside.total_area, plain.inside.total_area, 1e-9, "inside area");
        assert_rel(gridded.outside.total_area, plain.outside.total_area, 1e-9, "outside area");
    }

    /// Every output face names its input face: body 0, and a face lying in that face's plane with
    /// the same normal and its vertices inside that face's bounds.
    fn assert_sources_point_at_input_faces(surface: &Surface3D, res: &SurfaceClipResult3D) {
        for group in [&res.inside, &res.outside, &res.on_boundary] {
            assert_eq!(group.source.len(), group.faces.len());
            for (face, src) in group.faces.iter().zip(&group.source) {
                assert_eq!(src.body, 0);
                let input = &surface.faces[src.face as usize];
                assert!(
                    face.normal.dot(input.normal) > 1.0 - 1e-9,
                    "normal differs from source"
                );
                let o = input.outer[0];
                for p in &face.outer {
                    assert!(
                        input.normal.dot(p.sub(o)).abs() < 1e-9,
                        "vertex off the source plane"
                    );
                    let (mn, mx) = input.outer.iter().fold(
                        (
                            Point3D::new(f64::MAX, f64::MAX, f64::MAX),
                            Point3D::new(f64::MIN, f64::MIN, f64::MIN),
                        ),
                        |(mn, mx), q| {
                            (
                                Point3D::new(mn.x.min(q.x), mn.y.min(q.y), mn.z.min(q.z)),
                                Point3D::new(mx.x.max(q.x), mx.y.max(q.y), mx.z.max(q.z)),
                            )
                        },
                    );
                    let eps = 1e-9;
                    assert!(
                        p.x >= mn.x - eps
                            && p.x <= mx.x + eps
                            && p.y >= mn.y - eps
                            && p.y <= mx.y + eps,
                        "vertex outside the source face's bounds"
                    );
                }
            }
        }
    }

    #[test]
    fn every_output_face_names_the_input_face_it_was_cut_from() {
        let canopy = probe_canopy();
        let res = clip_surface_by_solid(&canopy, &probe_block(), KernelOptions::default());
        assert_sources_point_at_input_faces(&canopy, &res);

        // Crest at 4 (above the 3 m lid), rims at 1: both slopes enter and leave the block.
        let tent = tent_canopy(1.0, 4.0);
        let res = clip_surface_by_solid(&tent, &probe_block(), KernelOptions::default());
        assert_sources_point_at_input_faces(&tent, &res);
        for face in 0..2 {
            for group in [&res.inside, &res.outside] {
                assert!(
                    group.source.iter().any(|s| s.face == face),
                    "face {face} missing"
                );
            }
        }
        assert_rel(
            res.inside.total_area + res.outside.total_area,
            surface_area(&tent),
            1e-9,
            "tent area partition",
        );
    }

    #[test]
    fn canopy_missing_the_block_is_all_outside() {
        // Above the lid everywhere.
        let canopy = Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, 4.0, 0.14)]);
        let res = clip_surface_by_solid(&canopy, &probe_block(), KernelOptions::default());
        assert!(res.inside.faces.is_empty() && res.on_boundary.faces.is_empty());
        assert_rel(
            res.outside.total_area,
            surface_area(&canopy),
            1e-9,
            "outside area",
        );
        assert_sources_point_at_input_faces(&canopy, &res);
    }

    #[test]
    fn canopy_wholly_inside_the_block_is_all_inside() {
        let canopy = Surface3D::new(vec![tilted_quad(2.0, 8.0, 2.0, 8.0, 1.0, 0.1)]);
        let res = clip_surface_by_solid(&canopy, &probe_block(), KernelOptions::default());
        assert!(res.outside.faces.is_empty() && res.on_boundary.faces.is_empty());
        assert_rel(
            res.inside.total_area,
            surface_area(&canopy),
            1e-9,
            "inside area",
        );
        assert_eq!(res.inside.source, vec![SourceRef { body: 0, face: 0 }]);
        // One untouched quad: four open edges.
        assert_eq!(res.inside.boundary_edge_count, 4);
    }
    #[test]
    fn same_orientation_duplicate_clips_like_the_single_face() {
        let single = clip_surface_by_solid(&probe_canopy(), &probe_block(), KernelOptions::default());
        let quad = tilted_quad(-1.0, 11.0, -1.0, 11.0, 2.0, 0.14);
        let doubled = Surface3D::new(vec![quad.clone(), quad]);
        let res = clip_surface_by_solid(&doubled, &probe_block(), KernelOptions::default());

        assert!(res.diagnostics.is_empty(), "{:?}", res.diagnostics);
        for (got, want) in [
            (&res.inside, &single.inside),
            (&res.outside, &single.outside),
            (&res.on_boundary, &single.on_boundary),
        ] {
            assert_eq!(got.faces.len(), want.faces.len(), "piece count");
            assert!(
                (got.total_area - want.total_area).abs() <= 1e-9 * want.total_area.max(1.0),
                "area: {} vs {}",
                got.total_area,
                want.total_area
            );
            assert_eq!(got.boundary_edge_count, want.boundary_edge_count);
        }
        assert_sources_point_at_input_faces(&doubled, &res);
    }
    #[test]
    fn a_piece_left_by_cancelling_duplicates_comes_from_a_face_of_its_orientation() {
        // [down, up, up]: one pair cancels and an up-facing canopy survives. Its pieces must name
        // an up-facing face (1 or 2) and face up.
        let quad = tilted_quad(-1.0, 11.0, -1.0, 11.0, 2.0, 0.14);
        let surface = Surface3D::new(vec![reversed(&quad), quad.clone(), quad.clone()]);
        let res = clip_surface_by_solid(&surface, &probe_block(), KernelOptions::default());
        let mut pieces = 0;
        for group in [&res.inside, &res.outside, &res.on_boundary] {
            for (face, src) in group.faces.iter().zip(&group.source) {
                assert!(face.normal.z > 0.0, "piece faces down");
                assert_ne!(src.face, 0, "up-facing piece attributed to the down-facing face");
                pieces += 1;
            }
        }
        assert!(pieces > 0);
        assert_sources_point_at_input_faces(&surface, &res);
        // Every order, and the down-facing majority: each piece names a face that faces its way.
        let (up, down) = (quad.clone(), reversed(&quad));
        for faces in [
            vec![up.clone(), down.clone(), up.clone()],
            vec![up.clone(), up.clone(), down.clone()],
            vec![up.clone(), down.clone(), down.clone()],
            vec![down.clone(), up.clone(), down.clone()],
        ] {
            let surface = Surface3D::new(faces);
            let res = clip_surface_by_solid(&surface, &probe_block(), KernelOptions::default());
            assert!(res.inside.faces.len() + res.outside.faces.len() > 0);
            assert_sources_point_at_input_faces(&surface, &res);
        }
    }

    #[test]
    fn opposite_duplicate_reports_both_faces_and_the_overlap_area() {
        let quad = tilted_quad(-1.0, 11.0, -1.0, 11.0, 2.0, 0.14);
        let surface = Surface3D::new(vec![quad.clone(), reversed(&quad)]);
        let res = clip_surface_by_solid(&surface, &probe_block(), KernelOptions::default());

        assert_eq!(res.diagnostics.len(), 1, "{:?}", res.diagnostics);
        let d = &res.diagnostics[0];
        assert_eq!(d.code, DiagnosticCode::OppositeDuplicateFaces);
        assert_eq!(
            d.sources,
            vec![SourceRef { body: 0, face: 0 }, SourceRef { body: 0, face: 1 }]
        );
        // Full overlap: the whole 12 x 12 quad, stretched by its slope.
        let stretch = (1.0f64 + 0.14 * 0.14).sqrt();
        assert_rel(d.measure.unwrap(), 144.0 * stretch, 1e-9, "overlap area");
    }

    #[test]
    fn partial_opposite_overlap_measures_only_the_overlap() {
        // Two flat sheets above the block, z = 5: [0,6]x[0,4] up and [4,10]x[0,4] down.
        let flat = |x0: f64, x1: f64| tilted_quad(x0, x1, 0.0, 4.0, 5.0, 0.0);
        let surface = Surface3D::new(vec![flat(0.0, 6.0), reversed(&flat(4.0, 10.0))]);
        let res = clip_surface_by_solid(&surface, &probe_block(), KernelOptions::default());

        assert_eq!(res.diagnostics.len(), 1, "{:?}", res.diagnostics);
        let d = &res.diagnostics[0];
        assert_eq!(d.code, DiagnosticCode::OppositeDuplicateFaces);
        assert_eq!(
            d.sources,
            vec![SourceRef { body: 0, face: 0 }, SourceRef { body: 0, face: 1 }]
        );
        assert_rel(d.measure.unwrap(), 2.0 * 4.0, 1e-9, "overlap area");
        // The overlap cancels; the rest of each sheet survives.
        assert_rel(res.outside.total_area, 2.0 * 4.0 * 4.0, 1e-9, "outside area");
    }
    #[test]
    fn opposite_duplicates_on_different_carrier_planes_are_reported_too() {
        // Two triangles above the block whose vertices snap together (snap 1e-3) but whose planes
        // differ by more than the clustering angle: the second triangle's corner is 5e-4 higher.
        // They land on different carrier planes, so they only meet in the coincident-patch merge.
        let a = Face3D::from_outer(&[[1.0, 1.0, 5.0], [5.0, 1.0, 5.0], [1.0, 5.0, 5.0]]);
        let b = Face3D::from_outer(&[[1.0, 1.0, 5.0], [1.0, 5.0, 5.0], [5.0, 1.0, 5.0005]]);
        let surface = Surface3D::new(vec![a, b]);
        let options = KernelOptions {
            snap_tolerance: Some(1e-3),
            ..KernelOptions::default()
        };
        let res = clip_surface_by_solid(&surface, &probe_block(), options);

        assert_eq!(res.diagnostics.len(), 1, "{:?}", res.diagnostics);
        let d = &res.diagnostics[0];
        assert_eq!(d.code, DiagnosticCode::OppositeDuplicateFaces);
        assert_eq!(
            d.sources,
            vec![SourceRef { body: 0, face: 0 }, SourceRef { body: 0, face: 1 }]
        );
        assert_rel(d.measure.unwrap(), 8.0, 1e-3, "overlap area");
        assert!(res.outside.faces.is_empty(), "the pair cancels");
    }


    // ---- Surfaces lying on a solid face ----

    /// The pieces of `res` that are not on the boundary, as a total area.
    fn off_boundary_area(res: &SurfaceClipResult3D) -> f64 {
        res.inside.total_area + res.outside.total_area
    }

    #[test]
    fn slab_on_the_bottom_facing_up_is_on_boundary_with_the_flag_clear() {
        // The bottom z = 0 faces down (out of the block); the slab faces up, into the block.
        let slab = Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, 0.0, 0.0)]);
        let res = clip_surface_by_solid(&slab, &probe_block(), KernelOptions::default());

        assert!(res.inside.faces.is_empty());
        assert_rel(res.on_boundary.total_area, 100.0, 1e-9, "on_boundary area");
        assert_rel(res.outside.total_area, 44.0, 1e-9, "outside area");
        assert!(!res.on_boundary_same_normal.is_empty());
        assert!(res.on_boundary_same_normal.iter().all(|&s| !s));
        assert_sources_point_at_input_faces(&slab, &res);
    }

    #[test]
    fn canopy_on_or_a_hair_off_the_lid_is_on_boundary_with_the_same_normal() {
        // z = 3 is the lid; the canopy overhangs by 1 on every side and faces up like the lid.
        // A hair above or below the lid, it snaps to it and clips like the exact one.
        let mut face_counts = Vec::new();
        for dz in [0.0, 1e-10, -1e-10] {
            let canopy = Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, 3.0 + dz, 0.0)]);
            let res = clip_surface_by_solid(&canopy, &probe_block(), KernelOptions::default());
            assert!(res.inside.faces.is_empty(), "dz {dz}: inside not empty");
            assert_rel(res.on_boundary.total_area, 100.0, 1e-9, "on_boundary area");
            assert_rel(res.outside.total_area, 44.0, 1e-9, "outside area");
            assert_eq!(
                res.on_boundary_same_normal.len(),
                res.on_boundary.faces.len()
            );
            assert!(res.on_boundary_same_normal.iter().all(|&s| s));
            assert_sources_point_at_input_faces(&canopy, &res);
            face_counts.push(res.on_boundary.faces.len());
        }
        assert!(face_counts.iter().all(|&n| n == face_counts[0]));
    }

    /// No output face is a sliver: every face has a real area.
    fn assert_no_slivers(res: &SurfaceClipResult3D, min_area: f64) {
        for group in [&res.inside, &res.outside, &res.on_boundary] {
            for f in &group.faces {
                assert!(
                    f.area() >= min_area,
                    "sliver face of area {}: {:?}",
                    f.area(),
                    f.outer
                );
            }
        }
    }

    #[test]
    fn canopy_rim_exactly_on_a_panel_leaves_no_sliver() {
        // Tilted canopy whose low rim is the line x = 0, z = 2 on the panel x = 0; it leaves through
        // the lid at x = 50/7 and overhangs to x = 11.
        let tilted = Surface3D::new(vec![tilted_quad(0.0, 11.0, -1.0, 11.0, 2.0, 0.14)]);
        let res = clip_surface_by_solid(&tilted, &probe_block(), KernelOptions::default());
        let stretch = (1.0f64 + 0.14 * 0.14).sqrt();
        assert!(res.on_boundary.faces.is_empty());
        assert_rel(
            res.inside.total_area,
            10.0 * (50.0 / 7.0) * stretch,
            1e-9,
            "inside",
        );
        assert_rel(
            off_boundary_area(&res),
            surface_area(&tilted),
            1e-9,
            "partition",
        );
        assert_no_slivers(&res, 1.0);

        // Flat canopy at z = 2 whose rims sit on the panels x = 0 and x = 10: all inside, one face.
        let flat = Surface3D::new(vec![tilted_quad(0.0, 10.0, 0.0, 10.0, 2.0, 0.0)]);
        let res = clip_surface_by_solid(&flat, &probe_block(), KernelOptions::default());
        assert!(
            res.outside.faces.is_empty(),
            "outside: {:?}",
            res.outside.faces
        );
        assert!(res.on_boundary.faces.is_empty());
        assert_eq!(res.inside.faces.len(), 1);
        assert_rel(res.inside.total_area, 100.0, 1e-9, "inside");

        // The same with rims a hair outside the panels: the hair is snapped away, not kept.
        let flat = Surface3D::new(vec![tilted_quad(-1e-10, 10.0 + 1e-10, 0.0, 10.0, 2.0, 0.0)]);
        let res = clip_surface_by_solid(&flat, &probe_block(), KernelOptions::default());
        assert!(
            res.outside.faces.is_empty(),
            "outside: {:?}",
            res.outside.faces
        );
        assert_eq!(res.inside.faces.len(), 1);
    }

    #[test]
    fn canopy_grazing_only_a_block_edge_or_corner_is_not_split() {
        let block = probe_block();
        // The plane z = 3 + 0.5 (10 - x) touches the block only along its top edge x = 10, z = 3.
        let edge = Surface3D::new(vec![Face3D::from_outer(&[
            [5.0, -1.0, 5.5],
            [15.0, -1.0, 0.5],
            [15.0, 11.0, 0.5],
            [5.0, 11.0, 5.5],
        ])]);
        // The plane z = 3 + 0.3 (10 - x) + 0.3 (10 - y) touches the block only at its corner (10, 10, 3).
        let z = |x: f64, y: f64| 3.0 + 0.3 * (10.0 - x) + 0.3 * (10.0 - y);
        let corner = Surface3D::new(vec![Face3D::from_outer(&[
            [5.0, 5.0, z(5.0, 5.0)],
            [15.0, 5.0, z(15.0, 5.0)],
            [15.0, 15.0, z(15.0, 15.0)],
            [5.0, 15.0, z(5.0, 15.0)],
        ])]);
        for (what, canopy) in [("edge", edge), ("corner", corner)] {
            let res = clip_surface_by_solid(&canopy, &block, KernelOptions::default());
            assert!(
                res.inside.faces.is_empty(),
                "{what}: inside {:?}",
                res.inside.faces
            );
            assert!(res.on_boundary.faces.is_empty(), "{what}: on_boundary");
            assert_eq!(
                res.outside.faces.len(),
                1,
                "{what}: split into {:?}",
                res.outside.faces
            );
            assert_rel(res.outside.total_area, surface_area(&canopy), 1e-9, what);
            assert_eq!(
                res.outside.boundary_edge_count, 4,
                "{what}: extra vertices or edges"
            );
        }

        // A ramp inside the block from the bottom edge (x = 0, z = 0) to the lid edge
        // (x = 10, z = 3): it touches the boundary only along two edges, so it is one inside face.
        let ramp = Surface3D::new(vec![tilted_quad(0.0, 10.0, 0.0, 10.0, 0.0, 0.3)]);
        let res = clip_surface_by_solid(&ramp, &block, KernelOptions::default());
        assert!(
            res.outside.faces.is_empty(),
            "ramp: outside {:?}",
            res.outside.faces
        );
        assert!(res.on_boundary.faces.is_empty());
        assert_eq!(res.inside.faces.len(), 1);
        assert_rel(res.inside.total_area, surface_area(&ramp), 1e-9, "ramp");
    }

    #[test]
    fn pieces_smaller_than_r0_are_removed_by_consolidation() {
        let block = probe_block();
        // The plane z = 3 - eps + (10 - x) dips under the top edge x = 10, z = 3 by eps, so the
        // inside piece would be a strip x in [10 - eps, 10] of width eps: below r0 it must vanish.
        let canopy = |eps: f64| {
            let z = |x: f64| 3.0 - eps + (10.0 - x);
            Surface3D::new(vec![Face3D::from_outer(&[
                [8.0, -1.0, z(8.0)],
                [12.0, -1.0, z(12.0)],
                [12.0, 11.0, z(12.0)],
                [8.0, 11.0, z(8.0)],
            ])])
        };
        let cases = [
            (1e-10, KernelOptions::default()),
            (
                1e-4,
                KernelOptions {
                    snap_tolerance: Some(1e-3),
                    ..KernelOptions::default()
                },
            ),
        ];
        for (eps, opts) in cases {
            let r = canopy(eps);
            let res = clip_surface_by_solid(&r, &block, opts);
            assert!(
                res.inside.faces.is_empty(),
                "eps {eps}: inside {:?}",
                res.inside.faces
            );
            assert!(res.on_boundary.faces.is_empty(), "eps {eps}: on_boundary");
            assert_eq!(
                res.outside.faces.len(),
                1,
                "eps {eps}: {:?}",
                res.outside.faces
            );
            assert_rel(
                res.outside.total_area,
                surface_area(&r),
                1e-6,
                "outside area",
            );
        }

        // Above r0 the strip is real and kept.
        let r = canopy(0.5);
        let res = clip_surface_by_solid(&r, &block, KernelOptions::default());
        assert_rel(
            res.inside.total_area,
            0.5 * 10.0 * 2f64.sqrt(),
            1e-9,
            "kept strip",
        );
    }

    #[test]
    fn coplanar_classification_holds_for_tilts_large_snap_and_mixed_faces() {
        let block = probe_block();
        let high_r0 = KernelOptions {
            snap_tolerance: Some(1e-2),
            ..KernelOptions::default()
        };
        // Exactly coplanar, and tilted within r0 across the canopy, on both tolerance regimes.
        for opts in [KernelOptions::default(), high_r0] {
            for (z0, slope) in [(3.0, 0.0), (3.0 - 5e-11, 1e-11)] {
                let canopy = Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, z0, slope)]);
                let res = clip_surface_by_solid(&canopy, &block, opts);
                assert!(
                    res.inside.faces.is_empty(),
                    "inside: {:?}",
                    res.inside.faces
                );
                assert_rel(res.on_boundary.total_area, 100.0, 1e-6, "on_boundary");
                assert!(res.on_boundary_same_normal.iter().all(|&s| s));

                let mut slab = tilted_quad(-1.0, 11.0, -1.0, 11.0, z0 - 3.0, slope);
                slab.outer.reverse();
                slab.normal = slab.normal.scale(-1.0);
                let slab = Surface3D::new(vec![slab]);
                let res = clip_surface_by_solid(&slab, &block, opts);
                assert_rel(res.on_boundary.total_area, 100.0, 1e-6, "slab on_boundary");
                // The slab faces down like the bottom.
                assert!(res.on_boundary_same_normal.iter().all(|&s| s));
            }
        }

        // A canopy of three faces: two slopes rising from the panels to a flat top on the lid.
        let canopy = Surface3D::new(vec![
            tilted_quad(0.0, 2.0, 0.0, 10.0, 2.0, 0.5),
            tilted_quad(2.0, 8.0, 0.0, 10.0, 3.0, 0.0),
            tilted_quad(8.0, 10.0, 0.0, 10.0, 7.0, -0.5),
        ]);
        let res = clip_surface_by_solid(&canopy, &block, KernelOptions::default());
        assert!(
            res.outside.faces.is_empty(),
            "outside: {:?}",
            res.outside.faces
        );
        assert_rel(res.on_boundary.total_area, 60.0, 1e-9, "flat top");
        assert!(res.on_boundary.source.iter().all(|s| s.face == 1));
        assert!(res.on_boundary_same_normal.iter().all(|&s| s));
        assert_rel(
            res.inside.total_area,
            2.0 * 20.0 * 1.25f64.sqrt(),
            1e-9,
            "slopes",
        );
    }
}
