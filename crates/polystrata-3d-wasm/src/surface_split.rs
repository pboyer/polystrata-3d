//! Surface-by-surface split: Split two Surfaces by each other and report the Pieces of each.

use super::surface_clip::{assemble_pieces, split_phase, SurfaceSplit};
use super::*;

/// One Facet of a Surface, inferred from the Surface's own faces.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Facet3D {
    /// The input faces of the Facet, ascending.
    pub faces: Vec<u32>,
    /// Is the Facet Split: do its Pieces, joined across its Seams, form more than one region?
    pub split: bool,
}

/// Where a Piece meets a face of the other Surface, and which side of that face it lies on.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Border3D {
    /// The other Surface's face.
    pub other: SourceRef,
    /// `Front` when the Piece, where it meets that face, lies on the side the face's normal
    /// points to.
    pub side: ShellSide,
}

/// One side of a [`split_surfaces`] result: the Pieces of one Surface, Split by the other.
///
/// Per-face data (indexed like `pieces.faces`) and per-Piece data (indexed by Piece id,
/// `0..piece_source.len()`) are kept apart: a Piece is normally one face, but face assembly may
/// divide a warped Piece into several faces at a high snap tolerance.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SurfaceSplitSide3D {
    /// All output faces, in Piece order. `pieces.source[i]` is face `i`'s Source face.
    pub pieces: SurfacePieces3D,
    /// Per face: its Piece.
    pub piece: Vec<u32>,
    /// Per Piece: its Source face. Pieces are ordered by (Source face, first patch).
    pub piece_source: Vec<SourceRef>,
    /// Per Piece: is it an Overlap (both Surfaces cover it on the same plane, whatever their
    /// orientation)? An Overlap is its own Piece in both bodies.
    pub overlap: Vec<bool>,
    /// Per Piece: its Facet (an index into `facets`).
    pub piece_facet: Vec<u32>,
    /// Per Piece: its Borders, without duplicates, sorted by `(other, side)`. A Piece has no
    /// Border against a coplanar face (an Overlap) nor along an Incomplete cut.
    pub borders: Vec<Vec<Border3D>>,
    /// Per input face: is the Source face Split (divided into two or more Pieces)?
    pub source_face_split: Vec<bool>,
    /// The Facets of the Surface, ordered by their first face. Every input face is in exactly
    /// one.
    ///
    /// Facets are inferred from the Surface's own faces only, never the other Surface: input faces
    /// go in one Facet when they are on the same plane, face the same way and share an edge
    /// where both have boundaries. So two separately drawn coplanar planes that meet along an
    /// edge are merged into one Facet.
    pub facets: Vec<Facet3D>,
    /// Is the Surface Split anywhere: any Facet Split.
    pub split: bool,
}

/// The result of [`split_surfaces`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SurfaceSplitResult3D {
    /// Surface `a` (body 0 in every [`SourceRef`]), Split by `b`.
    pub a: SurfaceSplitSide3D,
    /// Surface `b` (body 1), Split by `a`.
    pub b: SurfaceSplitSide3D,
    pub diagnostics: Vec<Diagnostic>,
}

/// Split Surfaces `a` and `b` by each other and return the Pieces of each. This only evaluates
/// the inputs.
///
/// A Surface is Split only along edges the other Surface contributes: where it passes through
/// the Surface, rests an edge on it, or bounds an Overlap. A Piece never continues across a fold
/// or a Seam into another Source face, and an Incomplete cut splits nothing and leaves no trace
/// in the output. Nothing fails on geometry: problems go in `diagnostics`.
///
/// Preconditions, which are not checked: each Surface is well-formed (its faces meet only along
/// shared edges; none crosses, rests an edge inside, or overlaps another face of the same Surface)
/// and every coordinate is finite. `edge_cuts` relies on the first: on a Surface whose own faces
/// cross or T into each other, a face of the other Surface anywhere on a shared plane makes those
/// self-contacts cut, with no Border. Breaking the second empties the result without a diagnostic.
pub fn split_surfaces(
    a: &Surface3D,
    b: &Surface3D,
    options: KernelOptions,
) -> SurfaceSplitResult3D {
    split_surface_faces(&a.faces, &b.faces, options)
}

/// [`split_surfaces`] on face slices (lets the WASM layer skip a copy).
pub(crate) fn split_surface_faces(
    a: &[Face3D],
    b: &[Face3D],
    options: KernelOptions,
) -> SurfaceSplitResult3D {
    let Some(split) = split_phase(
        &[a, b],
        &[BodyKind::Surface, BodyKind::Surface],
        options,
    ) else {
        return SurfaceSplitResult3D::default();
    };
    let arr = &split.arr;
    let face_counts = [a.len(), b.len()];
    let labels: Vec<PieceLabels> = (0..2)
        .map(|body| label_pieces(&split, body, 1 - body, face_counts[body]))
        .collect();
    // Per body, a then b: consumed in order by the side builder below.
    let mut overlap = (0..2)
        .map(|body| piece_overlap(&split, &labels[body], 1 - body))
        .collect::<Vec<_>>()
        .into_iter();
    let mut borders: Vec<Vec<Vec<Border3D>>> = (0..2)
        .map(|body| piece_borders(&split, &labels[body], body, 1 - body))
        .collect();

    // Emit each Piece's patches, grouped by (plane, orientation), for both bodies, so that
    // collinear vertices are simplified over both at once and shared cut vertices match.
    let mut loops: Vec<PlaneFace> = Vec::new();
    // Per loop: (body, Piece).
    let mut loop_piece: Vec<(usize, u32)> = Vec::new();
    for (body, l) in labels.iter().enumerate() {
        let mut groups: std::collections::BTreeMap<(u32, usize, i32), Vec<usize>> =
            std::collections::BTreeMap::new();
        for (p, piece) in l.piece_of_patch.iter().enumerate() {
            let Some(piece) = *piece else { continue };
            let patch = &arr.patches[p];
            groups
                .entry((piece, patch.plane_id, patch.delta_w[body].signum()))
                .or_default()
                .push(p);
        }
        for (&(piece, plane, orient), list) in &groups {
            emit_patch_group(
                plane,
                orient,
                list,
                &arr.patches,
                &arr.edges,
                &arr.verts,
                &arr.planes[plane],
                &mut loops,
            );
            loop_piece.resize(loops.len(), (body, piece));
        }
    }
    if options.simplify_collinear {
        simplify_global_collinear_vertices_3d(&mut loops, &arr.verts, arr.r0);
    }

    let mut body_loops: [Vec<PlaneFace>; 2] = Default::default();
    let mut body_loop_piece: [Vec<u32>; 2] = Default::default();
    for (l, (body, piece)) in loops.into_iter().zip(loop_piece) {
        body_loops[body].push(l);
        body_loop_piece[body].push(piece);
    }
    let mut sides = labels
        .into_iter()
        .zip(body_loops)
        .zip(body_loop_piece)
        .zip(borders.drain(..))
        .map(|(((l, loops), loop_piece), borders)| {
            let source_nf: Vec<usize> = loop_piece
                .iter()
                .map(|&piece| l.piece_source_nf[piece as usize])
                .collect();
            let (pieces, origin) = assemble_pieces(arr, loops, &source_nf);
            SurfaceSplitSide3D {
                pieces,
                piece: origin.iter().map(|&o| loop_piece[o]).collect(),
                piece_source: l
                    .piece_source_nf
                    .iter()
                    .map(|&nf| arr.norm_faces[nf].source_ref())
                    .collect(),
                overlap: overlap.next().unwrap(),
                piece_facet: l.piece_facet,
                borders,
                split: l.facets.iter().any(|f| f.split),
                source_face_split: l.source_face_split,
                facets: l.facets,
            }
        });
    let (side_a, side_b) = (sides.next().unwrap(), sides.next().unwrap());
    SurfaceSplitResult3D {
        a: side_a,
        b: side_b,
        diagnostics: split.diagnostics,
    }
}

/// Does edge `e_id` cut body `body`? An edge cuts a body only when the other body contributed it:
///
/// - (a) the edge carries a boundary of a face of `other`: a cut (T-contact, the border of a
///   coplanar Overlap);
/// - (b) otherwise, the edge carries a boundary of a face of `body`: not a cut (its own fold, Seam
///   or border), except (b′): a cut when one of its planes carries a face of `other` and is not
///   the plane of a face of `body` bounded here (a cut lying exactly along a Seam);
/// - (c) otherwise the edge is an intersection chord: a cut when one of its planes carries a face
///   of `other`.
pub(crate) fn edge_cuts(
    arr: &arrangement::Arrangement3D,
    e_id: usize,
    body: usize,
    other: usize,
) -> bool {
    let edge = &arr.edges[e_id];
    if faces_bounded_on(arr, edge, other).next().is_some() {
        return true;
    }
    let own_planes: Vec<usize> = faces_bounded_on(arr, edge, body)
        .map(|nf| arr.norm_faces[nf].plane_id)
        .collect();
    arr.faces_by_body[other].iter().any(|&nf| {
        let p = arr.norm_faces[nf].plane_id;
        edge.planes.contains(&p) && !own_planes.contains(&p)
    })
}

/// The faces (`norm_faces` indices) of body `body` with a boundary on `edge`.
fn faces_bounded_on<'a>(
    arr: &'a arrangement::Arrangement3D,
    edge: &'a Edge3D,
    body: usize,
) -> impl Iterator<Item = usize> + 'a {
    edge.face_windings
        .iter()
        .filter(move |&&(nf, d)| d != 0 && arr.norm_faces[nf].body_index == body)
        .map(|&(nf, _)| nf)
}

/// Per edge (indexed like `arr.edges`): the patches `keep` accepts that use it, without
/// duplicates.
fn patches_on_edges(
    arr: &arrangement::Arrangement3D,
    keep: impl Fn(usize) -> bool,
) -> Vec<Vec<usize>> {
    let mut on_edge: Vec<Vec<usize>> = vec![Vec::new(); arr.edges.len()];
    for (p, patch) in arr.patches.iter().enumerate() {
        if !keep(p) {
            continue;
        }
        for &(e, _) in &patch.directed_edges {
            if !on_edge[e].contains(&p) {
                on_edge[e].push(p);
            }
        }
    }
    on_edge
}

/// The Pieces of one body of a [`SurfaceSplit`]. Piece ids are dense and ordered by
/// `(Source face, first patch index)`, so they are deterministic.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct PieceLabels {
    /// Per patch (indexed like `arr.patches`): its Piece, or `None` when the patch is dead or not
    /// the body's.
    pub(crate) piece_of_patch: Vec<Option<u32>>,
    /// Per Piece: its Source face (index into the body's input faces).
    pub(crate) piece_source: Vec<u32>,
    /// Per Piece: the `norm_faces` index of its Source face.
    pub(crate) piece_source_nf: Vec<usize>,
    /// Per Piece: its Facet (an index into `facets`).
    pub(crate) piece_facet: Vec<u32>,
    /// Per input face of the body: is the Source face Split (two or more Pieces)?
    pub(crate) source_face_split: Vec<bool>,
    /// The body's Facets, ordered by their first face; see [`SurfaceSplitSide3D::facets`].
    pub(crate) facets: Vec<Facet3D>,
}

/// Label the Pieces of body `body` (with `face_count` input faces), Split by body `other`: the live
/// patches of one Source face, joined across edges that do not cut the body. Patches that touch
/// only at a vertex stay separate Pieces. Also infers the body's Facets and decides which are Split.
pub(crate) fn label_pieces(
    split: &SurfaceSplit,
    body: usize,
    other: usize,
    face_count: usize,
) -> PieceLabels {
    let arr = &split.arr;
    // The Source face (`norm_faces` index) of each live patch of `body`.
    let source_nf: Vec<Option<usize>> = arr
        .patches
        .iter()
        .enumerate()
        .map(|(p, patch)| {
            if !patch.alive || patch.delta_w[body] == 0 {
                return None;
            }
            split.patch_sources[p]
                .iter()
                .copied()
                .find(|&nf| arr.norm_faces[nf].body_index == body)
        })
        .collect();

    // The patches of `body` on each edge.
    let patches_on_edge = patches_on_edges(arr, |p| source_nf[p].is_some());
    // Edges shared by two or more patches of `body` that do not cut it.
    let joining: Vec<usize> = (0..arr.edges.len())
        .filter(|&e| patches_on_edge[e].len() >= 2 && !edge_cuts(arr, e, body, other))
        .collect();
    let mut joined = DisjointSet::new(arr.patches.len());
    for &e in &joining {
        let on_edge = &patches_on_edge[e];
        for (k, &p) in on_edge.iter().enumerate() {
            for &q in &on_edge[k + 1..] {
                if source_nf[p] == source_nf[q] {
                    joined.union(p, q);
                }
            }
        }
    }

    // Number the Pieces by (Source face, first patch index).
    let mut roots: Vec<(usize, usize)> = Vec::new(); // (face_index, root patch)
    for (p, nf) in source_nf.iter().enumerate() {
        if let Some(nf) = nf {
            if joined.find(p) == p {
                roots.push((arr.norm_faces[*nf].face_index, p));
            }
        }
    }
    // The root of a set is its smallest patch index (`DisjointSet` keeps the smaller root).
    roots.sort_unstable();
    let mut piece_of_root = vec![u32::MAX; arr.patches.len()];
    let mut labels = PieceLabels {
        piece_of_patch: vec![None; arr.patches.len()],
        source_face_split: vec![false; face_count],
        ..PieceLabels::default()
    };
    let mut pieces_of_face = vec![0usize; face_count];
    for (piece, &(face, root)) in roots.iter().enumerate() {
        piece_of_root[root] = piece as u32;
        labels.piece_source.push(face as u32);
        labels.piece_source_nf.push(source_nf[root].unwrap());
        pieces_of_face[face] += 1;
    }
    for (p, nf) in source_nf.iter().enumerate() {
        if nf.is_some() {
            labels.piece_of_patch[p] = Some(piece_of_root[joined.find(p)]);
        }
    }
    labels.source_face_split = pieces_of_face.iter().map(|&n| n >= 2).collect();

    // Facets.
    let facet_of_face = infer_facets(arr, body, face_count);
    let facet_count = facet_of_face.iter().max().map_or(0, |&f| f as usize + 1);
    labels.facets = vec![Facet3D::default(); facet_count];
    for (face, &facet) in facet_of_face.iter().enumerate() {
        labels.facets[facet as usize].faces.push(face as u32);
    }
    labels.piece_facet = labels
        .piece_source
        .iter()
        .map(|&face| facet_of_face[face as usize])
        .collect();

    // Facet split: join the Pieces of each Facet across its Seams (edges between its Pieces that
    // do not cut the body), and count the regions.
    let piece_count = labels.piece_source.len();
    let mut regions = DisjointSet::new(piece_count);
    for &e in &joining {
        let pieces: Vec<u32> = patches_on_edge[e]
            .iter()
            .filter_map(|&p| labels.piece_of_patch[p])
            .collect();
        for (k, &p) in pieces.iter().enumerate() {
            for &q in &pieces[k + 1..] {
                if labels.piece_facet[p as usize] == labels.piece_facet[q as usize] {
                    regions.union(p as usize, q as usize);
                }
            }
        }
    }
    let mut regions_of_facet = vec![0usize; facet_count];
    for piece in 0..piece_count {
        if regions.find(piece) == piece {
            regions_of_facet[labels.piece_facet[piece] as usize] += 1;
        }
    }
    for (facet, &n) in labels.facets.iter_mut().zip(&regions_of_facet) {
        facet.split = n >= 2;
    }
    labels
}

/// Per Piece of `labels`: is it an Overlap, covered by a face of body `other` too? Overlap
/// borders cut both bodies, so every patch of a Piece agrees.
fn piece_overlap(split: &SurfaceSplit, labels: &PieceLabels, other: usize) -> Vec<bool> {
    let arr = &split.arr;
    let mut overlap = vec![false; labels.piece_source.len()];
    for (p, piece) in labels.piece_of_patch.iter().enumerate() {
        let Some(piece) = *piece else { continue };
        if split.patch_sources[p]
            .iter()
            .any(|&nf| arr.norm_faces[nf].body_index == other)
        {
            overlap[piece as usize] = true;
        }
    }
    overlap
}

/// The Facet of each input face of `body` (with `face_count` input faces), numbered by first
/// face. Faces go in one Facet when they are on the same plane, face the same way and share an
/// edge where both have nonzero boundary windings. Only `body`'s own faces are used.
fn infer_facets(arr: &arrangement::Arrangement3D, body: usize, face_count: usize) -> Vec<u32> {
    let mut joined = DisjointSet::new(face_count);
    for edge in arr.edges.iter().filter(|e| e.alive) {
        let own: Vec<&NormalizedInputFace> = faces_bounded_on(arr, edge, body)
            .map(|nf| &arr.norm_faces[nf])
            .collect();
        for (k, f) in own.iter().enumerate() {
            for g in &own[k + 1..] {
                if f.plane_id == g.plane_id && f.orient_sign == g.orient_sign {
                    joined.union(f.face_index, g.face_index);
                }
            }
        }
    }
    // Number the Facets by first face.
    let mut facet_of_root = vec![u32::MAX; face_count];
    let mut next = 0;
    (0..face_count)
        .map(|face| {
            let root = joined.find(face);
            if facet_of_root[root] == u32::MAX {
                facet_of_root[root] = next;
                next += 1;
            }
            facet_of_root[root]
        })
        .collect()
}

/// The Borders of each Piece of body `body` (indexed by Piece), Split by body `other`; see
/// [`SurfaceSplitSide3D::borders`].
pub(crate) fn piece_borders(
    split: &SurfaceSplit,
    labels: &PieceLabels,
    body: usize,
    other: usize,
) -> Vec<Vec<Border3D>> {
    let arr = &split.arr;
    // The live patches of `other` on each edge.
    let other_on_edge = patches_on_edges(arr, |p| {
        let patch = &arr.patches[p];
        patch.alive && patch.delta_w[other] != 0
    });
    // The side is read just off the edge, inside the patch: the edge lies on the other face's
    // plane, so it is the sign of that face's normal along `inward`.
    let side_of = |nf: usize, inward: Point3D| {
        let face = &arr.norm_faces[nf];
        let normal = arr.planes[face.plane_id].normal;
        if normal.dot(inward) * face.orient_sign as f64 > 0.0 {
            ShellSide::Front
        } else {
            ShellSide::Back
        }
    };

    let mut borders: Vec<Vec<Border3D>> = vec![Vec::new(); labels.piece_source.len()];
    for (p, piece) in labels.piece_of_patch.iter().enumerate() {
        let Some(piece) = *piece else { continue };
        let patch = &arr.patches[p];
        let pl = &arr.planes[patch.plane_id];
        let out = &mut borders[piece as usize];
        for &(e, dir) in &patch.directed_edges {
            if !edge_cuts(arr, e, body, other) {
                continue;
            }
            let inward = inward_direction(arr, pl, e, dir);
            // The faces of `other` on the edge, off the Piece's plane (a coplanar face meets the
            // Piece in an Overlap). When `other` pruned the edge (an Incomplete cut of `other`),
            // take its faces on the edge's other planes instead. An Incomplete cut of `body`
            // leaves no edge in its patches, so it adds no Border.
            let faces: Vec<usize> = if other_on_edge[e].is_empty() {
                faces_on_edge(arr, e, other, patch.plane_id)
            } else {
                other_on_edge[e]
                    .iter()
                    .filter(|&&q| arr.patches[q].plane_id != patch.plane_id)
                    .flat_map(|&q| split.patch_sources[q].iter().copied())
                    .filter(|&nf| arr.norm_faces[nf].body_index == other)
                    .collect()
            };
            for nf in faces {
                out.push(Border3D {
                    other: arr.norm_faces[nf].source_ref(),
                    side: side_of(nf, inward),
                });
            }
        }
    }
    for list in &mut borders {
        list.sort_unstable();
        list.dedup();
    }
    borders
}

/// The in-plane direction perpendicular to edge `e_id` that points into the patch on plane `pl`
/// using the edge in direction `dir` (`+1` for `v0 -> v1`). A patch's loops keep its interior on
/// their left in the plane's 2D frame (outer loops counter-clockwise, holes clockwise).
fn inward_direction(
    arr: &arrangement::Arrangement3D,
    pl: &CanonicalPlane,
    e_id: usize,
    dir: i32,
) -> Point3D {
    let edge = &arr.edges[e_id];
    let (from, to) = if dir > 0 {
        (edge.v0, edge.v1)
    } else {
        (edge.v1, edge.v0)
    };
    let a = pl.project_2d(arr.verts[from as usize].rep);
    let b = pl.project_2d(arr.verts[to as usize].rep);
    // The left normal of `a -> b`, lifted back to 3D.
    pl.u_axis.scale(a.y - b.y).add(pl.v_axis.scale(b.x - a.x))
}

/// The faces of `other` on a plane of edge `e_id` other than `plane` whose interior contains the
/// edge's midpoint.
fn faces_on_edge(
    arr: &arrangement::Arrangement3D,
    e_id: usize,
    other: usize,
    plane: usize,
) -> Vec<usize> {
    let edge = &arr.edges[e_id];
    let mid = arr.verts[edge.v0 as usize]
        .rep
        .add(arr.verts[edge.v1 as usize].rep)
        .scale(0.5);
    arr.faces_by_body[other]
        .iter()
        .copied()
        .filter(|&nf| {
            let face = &arr.norm_faces[nf];
            face.plane_id != plane
                && edge.planes.contains(&face.plane_id)
                && loops_winding_2d(arr.planes[face.plane_id].project_2d(mid), &face.loops_2d) != 0
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{bottom, tent_canopy, reversed, tilted_quad, split_bottom, panel_x};

    const A: usize = 0;
    const B: usize = 1;

    /// A vertical quad over the segment `p -> q` (in xy), from `z0` to `z1`.
    fn panel_through(p: [f64; 2], q: [f64; 2], z0: f64, z1: f64) -> Face3D {
        let (p0, p1) = ([p[0], p[1], z0], [p[0], p[1], z1]);
        Face3D::from_outer(&[p0, [q[0], q[1], z0], [q[0], q[1], z1], p1])
    }

    /// Three panels around the triangle (5, 0), (3, 4), (7, 4): its corner touches the bottom's
    /// edge, so the bottom outside it is pinched to the vertex (5, 0).
    fn pinch_panels() -> Vec<Face3D> {
        vec![
            panel_through([5.0, 0.0], [3.0, 4.0], -1.0, 1.0),
            panel_through([3.0, 4.0], [7.0, 4.0], -1.0, 1.0),
            panel_through([7.0, 4.0], [5.0, 0.0], -1.0, 1.0),
        ]
    }

    fn run(a: &[Face3D], b: &[Face3D]) -> SurfaceSplit {
        split_phase(
            &[a, b],
            &[BodyKind::Surface, BodyKind::Surface],
            KernelOptions::default(),
        )
        .expect("two Surface bodies run through the split phase")
    }

    /// The live patches of `body`.
    fn live_patches(split: &SurfaceSplit, body: usize) -> Vec<usize> {
        (0..split.arr.patches.len())
            .filter(|&p| {
                let patch = &split.arr.patches[p];
                patch.alive && patch.delta_w[body] != 0
            })
            .collect()
    }

    fn patch_edges(split: &SurfaceSplit, p: usize) -> Vec<usize> {
        split.arr.patches[p]
            .directed_edges
            .iter()
            .map(|&(e, _)| e)
            .collect()
    }

    /// The alive edges whose two ends satisfy `on` (input coordinates).
    fn edges_where(split: &SurfaceSplit, on: impl Fn(Point3D) -> bool) -> Vec<usize> {
        let arr = &split.arr;
        let at = |v: u32| arr.verts[v as usize].rep.add(arr.center);
        (0..arr.edges.len())
            .filter(|&e| {
                let edge = &arr.edges[e];
                edge.alive && edge.v0 != edge.v1 && on(at(edge.v0)) && on(at(edge.v1))
            })
            .collect()
    }

    /// The edges on the line x = 5, z = 0.
    fn x5_bottom_edges(split: &SurfaceSplit) -> Vec<usize> {
        edges_where(split, |p| (p.x - 5.0).abs() < 1e-9 && p.z.abs() < 1e-9)
    }

    #[test]
    fn crossing_panel_cuts_bottom_into_two_patches() {
        let split = run(&[panel_x(5.0, -1.0, 11.0, -1.0, 1.0)], &bottom().faces);
        let live = live_patches(&split, B);
        assert_eq!(live.len(), 2);
        let (e0, e1) = (patch_edges(&split, live[0]), patch_edges(&split, live[1]));
        let shared: Vec<usize> = e0.iter().copied().filter(|e| e1.contains(e)).collect();
        assert_eq!(shared.len(), 1);
        // The chord carries no boundary windings: the edge-cut rule depends on it.
        assert!(split.arr.edges[shared[0]].face_windings.is_empty());
        assert!(edge_cuts(&split.arr, shared[0], B, A));
        assert!(edge_cuts(&split.arr, shared[0], A, B));
    }

    #[test]
    fn poking_panel_leaves_bottom_one_patch() {
        let split = run(&[panel_x(5.0, -1.0, 5.0, -1.0, 1.0)], &bottom().faces);
        assert_eq!(live_patches(&split, B).len(), 1);
    }

    #[test]
    fn subregion_seam_is_not_a_cut() {
        let split = run(&[panel_x(20.0, 0.0, 1.0, 0.0, 1.0)], &split_bottom().faces);
        let seam = x5_bottom_edges(&split);
        assert_eq!(seam.len(), 1);
        assert!(!edge_cuts(&split.arr, seam[0], B, A));
    }

    #[test]
    fn t_contact_edge_is_a_cut() {
        let split = run(&[panel_x(5.0, -1.0, 11.0, 0.0, 2.0)], &bottom().faces);
        let contact = x5_bottom_edges(&split);
        assert!(!contact.is_empty());
        for &e in &contact {
            assert!(edge_cuts(&split.arr, e, B, A));
        }
        // The panel's own border is also a cut of the panel (b′) where it lies on the bottom, and
        // only there.
        let on_bottom = edges_where(&split, |p| {
            (p.x - 5.0).abs() < 1e-9 && p.z.abs() < 1e-9 && (0.0..=10.0).contains(&p.y)
        });
        assert_eq!(on_bottom.len(), 1);
        for e in contact {
            assert_eq!(edge_cuts(&split.arr, e, A, B), on_bottom.contains(&e));
        }
    }

    /// The panel-bottom chord at x = 5 merges with the Subregion seam into one edge that carries
    /// the bottom's own windings: rule (b′) still makes it a cut.
    #[test]
    fn panel_on_subregion_seam_is_a_cut() {
        let split = run(&[panel_x(5.0, -1.0, 11.0, -1.0, 1.0)], &split_bottom().faces);
        let seam = x5_bottom_edges(&split);
        assert_eq!(seam.len(), 1);
        assert!(edge_cuts(&split.arr, seam[0], B, A));
    }

    /// B's crest lies on A's plane, but A is far away. The crest stays a fold.
    #[test]
    fn fold_on_the_other_bodys_plane_is_not_a_cut() {
        let tent = tent_canopy(2.0, 4.0);
        // Coplanar with the left canopy plane, beyond its far end in y.
        let left = &tent.faces[0];
        let (p, q) = (left.outer[0], left.outer[1]);
        let a = Face3D::from_outer(&[
            [p.x, 20.0, p.z],
            [q.x, 20.0, q.z],
            [q.x, 30.0, q.z],
            [p.x, 30.0, p.z],
        ]);
        let split = run(&[a], &tent.faces);
        let crest = edges_where(&split, |p| {
            (p.x - 5.0).abs() < 1e-9 && (p.z - 4.0).abs() < 1e-9 && p.y < 12.0
        });
        assert_eq!(crest.len(), 1);
        assert!(!edge_cuts(&split.arr, crest[0], B, A));
    }

    /// A triangle of panels touching the bottom's edge at (5, 0) leaves a bottom patch pinched to
    /// that vertex. It still comes out as one face (with one hole), not two.
    #[test]
    fn pinched_patch_emits_one_face() {
        let panels = pinch_panels();
        let split = run(&panels, &bottom().faces);
        let arr = &split.arr;
        let live = live_patches(&split, B);
        let areas: Vec<f64> = live.iter().map(|&p| arr.patches[p].area_2d).collect();
        assert_eq!(areas, [92.0, 8.0]);
        let patch = &arr.patches[live[0]];
        let mut out = Vec::new();
        emit_patch_group(
            patch.plane_id,
            patch.delta_w[B].signum(),
            &live[..1],
            &arr.patches,
            &arr.edges,
            &arr.verts,
            &arr.planes[patch.plane_id],
            &mut out,
        );
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].holes.len(), 1);
    }

    // ----- Pieces -----

    fn labels(a: &[Face3D], b: &[Face3D], body: usize) -> PieceLabels {
        let split = run(a, b);
        let face_count = [a.len(), b.len()][body];
        label_pieces(&split, body, 1 - body, face_count)
    }

    // ----- Facets -----

    fn facet(faces: &[u32], split: bool) -> Facet3D {
        Facet3D { faces: faces.to_vec(), split }
    }

    #[test]
    fn disjoint_quads_are_two_unsplit_facets() {
        let b = [
            tilted_quad(0.0, 1.0, 0.0, 1.0, 0.0, 0.0),
            tilted_quad(5.0, 6.0, 0.0, 1.0, 0.0, 0.0),
        ];
        let l = labels(&[panel_x(20.0, 0.0, 1.0, 0.0, 1.0)], &b, B);
        assert_eq!(l.piece_source, [0, 1]);
        assert_eq!(l.facets, [facet(&[0], false), facet(&[1], false)]);
        assert_eq!(l.piece_facet, [0, 1]);
    }

    #[test]
    fn coplanar_faces_facing_opposite_ways_are_two_facets() {
        let b = [
            tilted_quad(0.0, 5.0, 0.0, 10.0, 0.0, 0.0),
            reversed(&tilted_quad(5.0, 10.0, 0.0, 10.0, 0.0, 0.0)),
        ];
        let l = labels(&[panel_x(20.0, 0.0, 1.0, 0.0, 1.0)], &b, B);
        assert_eq!(l.facets, [facet(&[0], false), facet(&[1], false)]);
    }

    /// A panel that splits one Subregion leaves the Facet whole when both Pieces still meet the
    /// other Subregion across the Seam.
    #[test]
    fn source_face_split_but_facet_joined_across_the_seam() {
        // Crosses the left Subregion [0,5]x[0,10] at y = 5, ending on the Seam at x = 5.
        let a = [panel_through([-1.0, 5.0], [5.0, 5.0], -1.0, 1.0)];
        let l = labels(&a, &split_bottom().faces, B);
        assert_eq!(l.source_face_split, [true, false]);
        assert_eq!(l.facets, [facet(&[0, 1], false)]);
    }

    #[test]
    fn every_live_patch_of_the_body_has_a_piece() {
        let a = [panel_x(5.0, -1.0, 11.0, -1.0, 1.0)];
        let split = run(&a, &bottom().faces);
        let l = label_pieces(&split, B, A, 1);
        for (p, piece) in l.piece_of_patch.iter().enumerate() {
            let patch = &split.arr.patches[p];
            assert_eq!(piece.is_some(), patch.alive && patch.delta_w[B] != 0);
        }
    }

    #[test]
    fn faces_touching_at_a_vertex_are_separate_pieces() {
        // Two crossing panels cut the bottom into four quadrants that meet only at (5, 5).
        let a = [
            panel_x(5.0, -1.0, 11.0, -1.0, 1.0),
            panel_through([-1.0, 5.0], [11.0, 5.0], -1.0, 1.0),
        ];
        let l = labels(&a, &bottom().faces, B);
        assert_eq!(l.piece_source, [0, 0, 0, 0]);
    }

    // ----- split_surfaces -----

    /// The Borders of the one Piece with a face that has a vertex where `on` holds.
    fn borders_where(side: &SurfaceSplitSide3D, on: impl Fn(Point3D) -> bool) -> Vec<Border3D> {
        let faces: Vec<usize> = (0..side.pieces.faces.len())
            .filter(|&f| side.pieces.faces[f].outer.iter().any(|&p| on(p)))
            .collect();
        let piece = side.piece[faces[0]];
        assert!(faces.iter().all(|&f| side.piece[f] == piece), "more than one Piece");
        side.borders[piece as usize].clone()
    }

    fn border(body: u32, face: u32, side: ShellSide) -> Border3D {
        Border3D {
            other: SourceRef { body, face },
            side,
        }
    }

    fn assert_rel(actual: f64, expected: f64, rel: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= rel * expected.abs().max(1e-300),
            "{what}: {actual} vs expected {expected}"
        );
    }

    fn split(a: Vec<Face3D>, b: Vec<Face3D>) -> SurfaceSplitResult3D {
        split_surfaces(&Surface3D::new(a), &Surface3D::new(b), KernelOptions::default())
    }

    /// Per Piece: its area (the sum of its faces).
    fn piece_areas(side: &SurfaceSplitSide3D) -> Vec<f64> {
        let mut areas = vec![0.0; side.piece_source.len()];
        for (face, &piece) in side.pieces.faces.iter().zip(&side.piece) {
            areas[piece as usize] += face.area();
        }
        areas
    }

    /// Invariants of every side: the per-face and per-Piece arrays line up, every Piece has a
    /// face, sources name the side's body, Split matches the Piece count, and the triangles cover
    /// the area.
    fn check_side(side: &SurfaceSplitSide3D, body: u32, face_count: usize) {
        let pieces = &side.pieces;
        assert_eq!(pieces.source.len(), pieces.faces.len());
        assert_eq!(side.piece.len(), pieces.faces.len());
        assert_eq!(side.source_face_split.len(), face_count);
        assert_eq!(side.overlap.len(), side.piece_source.len());
        for (f, &piece) in side.piece.iter().enumerate() {
            assert_eq!(pieces.source[f], side.piece_source[piece as usize]);
        }
        for (piece, src) in side.piece_source.iter().enumerate() {
            assert_eq!(src.body, body);
            assert!((src.face as usize) < face_count);
            assert!(side.piece.contains(&(piece as u32)), "Piece {piece} has no face");
        }
        for (f, &is_split) in side.source_face_split.iter().enumerate() {
            let n = side.piece_source.iter().filter(|s| s.face as usize == f).count();
            assert_eq!(is_split, n >= 2, "source face {f}");
        }
        // Every input face is in exactly one Facet; Facets are ordered by first face, and the
        // faces in each ascend.
        let mut seen: Vec<u32> = side.facets.iter().flat_map(|f| f.faces.clone()).collect();
        for f in &side.facets {
            assert!(f.faces.windows(2).all(|w| w[0] < w[1]), "faces ascend: {:?}", f.faces);
        }
        let firsts: Vec<u32> = side.facets.iter().map(|f| f.faces[0]).collect();
        assert!(firsts.windows(2).all(|w| w[0] < w[1]), "Facets by first face: {firsts:?}");
        seen.sort_unstable();
        assert_eq!(seen, (0..face_count as u32).collect::<Vec<_>>());
        assert_eq!(side.piece_facet.len(), side.piece_source.len());
        for (piece, &facet) in side.piece_facet.iter().enumerate() {
            let face = side.piece_source[piece].face;
            assert!(side.facets[facet as usize].faces.contains(&face));
        }
        assert_eq!(side.split, side.facets.iter().any(|f| f.split));
        assert_eq!(side.borders.len(), side.piece_source.len());
        for list in &side.borders {
            assert!(list.windows(2).all(|w| w[0] < w[1]), "unsorted or duplicate: {list:?}");
            assert!(list.iter().all(|b| b.other.body == 1 - body));
        }
        let face_area: f64 = pieces.faces.iter().map(|f| f.area()).sum();
        assert_rel(face_area, pieces.total_area, 1e-9, "face area");
        let tri_area: f64 = pieces
            .triangles
            .iter()
            .map(|[a, b, c]| 0.5 * b.sub(*a).cross(c.sub(*a)).norm())
            .sum();
        assert_rel(tri_area, pieces.total_area, 1e-9, "triangle area");
    }

    fn check(res: &SurfaceSplitResult3D, a_faces: usize, b_faces: usize) {
        check_side(&res.a, 0, a_faces);
        check_side(&res.b, 1, b_faces);
    }

    #[test]
    fn panel_across_bottom_splits_both() {
        let res = split(vec![panel_x(5.0, 0.0, 10.0, -1.0, 1.0)], bottom().faces);
        check(&res, 1, 1);
        assert!(res.a.split && res.b.split);
        assert_eq!(res.b.pieces.faces.len(), 2);
        assert_eq!(res.a.pieces.faces.len(), 2);
        for area in piece_areas(&res.b) {
            assert_rel(area, 50.0, 1e-9, "bottom Piece");
        }
        for area in piece_areas(&res.a) {
            assert_rel(area, 10.0, 1e-9, "panel Piece");
        }
        assert_eq!(res.a.overlap, [false, false]);
        assert_eq!(res.b.overlap, [false, false]);
        assert!(res.diagnostics.is_empty());
    }

    #[test]
    fn panel_across_bottom_borders_have_opposite_sides() {
        let res = split(vec![panel_x(5.0, 0.0, 10.0, -1.0, 1.0)], bottom().faces);
        // The bottom Piece with x > 5 is where the panel's normal (+x) points.
        let bottom_borders = |x_side: f64| {
            borders_where(&res.b, |p| (p.x - 5.0) * x_side > 1e-9)
        };
        assert_eq!(bottom_borders(1.0), [border(0, 0, ShellSide::Front)]);
        assert_eq!(bottom_borders(-1.0), [border(0, 0, ShellSide::Back)]);
        let panel_borders = |z_side: f64| {
            borders_where(&res.a, |p| p.z * z_side > 1e-9)
        };
        assert_eq!(panel_borders(1.0), [border(1, 0, ShellSide::Front)]);
        assert_eq!(panel_borders(-1.0), [border(1, 0, ShellSide::Back)]);
    }

    /// Two panels meeting at (2, 2) cut the corner `[2,10] x [0,2]` off the bottom. The rest is an
    /// L-shaped Piece: it meets the panel x = 2 from x < 2, though most of its area lies at x > 2.
    #[test]
    fn non_convex_piece_borders_take_the_side_at_the_border() {
        let panels = vec![
            // Normal +x.
            panel_x(2.0, -1.0, 2.0, -1.0, 1.0),
            // Normal -y.
            panel_through([2.0, 2.0], [11.0, 2.0], -1.0, 1.0),
        ];
        let res = split(panels, bottom().faces);
        check(&res, 2, 1);
        assert_eq!(res.b.piece_source.len(), 2);
        let corner = borders_where(&res.b, |p| p.x > 2.0 + 1e-9 && p.y < 2.0 - 1e-9);
        assert_eq!(
            corner,
            [border(0, 0, ShellSide::Front), border(0, 1, ShellSide::Front)]
        );
        let l_shape = borders_where(&res.b, |p| p.y > 2.0 + 1e-9);
        assert_eq!(
            l_shape,
            [border(0, 0, ShellSide::Back), border(0, 1, ShellSide::Back)]
        );
        // Each patch of a Piece reads the side at its own Border, so they agree.
        for list in res.a.borders.iter().chain(&res.b.borders) {
            assert!(list.windows(2).all(|w| w[0].other != w[1].other), "{list:?}");
        }
    }

    /// A Piece can meet one face from both sides. The panel x = 5 has an opening at y in [4, 6]
    /// reaching below the bottom; two more panels close off `[5,10] x [0,4]` and `[0,5] x [6,10]`.
    /// The S-shaped rest, joined through the opening, meets the panel from x < 5 at y < 4 and from
    /// x > 5 at y > 6.
    #[test]
    fn piece_through_a_opening_borders_the_panel_on_both_sides() {
        // Normal +x: counter-clockwise in (y, z).
        let opening_panel = Face3D::from_outer(&[
            [5.0, -1.0, -1.0],
            [5.0, 4.0, -1.0],
            [5.0, 4.0, 0.5],
            [5.0, 6.0, 0.5],
            [5.0, 6.0, -1.0],
            [5.0, 11.0, -1.0],
            [5.0, 11.0, 1.0],
            [5.0, -1.0, 1.0],
        ]);
        let panels = vec![
            opening_panel,
            // Normal -y.
            panel_through([5.0, 4.0], [11.0, 4.0], -1.0, 1.0),
            // Normal -y.
            panel_through([-1.0, 6.0], [5.0, 6.0], -1.0, 1.0),
        ];
        let res = split(panels, bottom().faces);
        check(&res, 3, 1);
        assert_eq!(res.b.piece_source.len(), 3);
        let mut expected = vec![
            border(0, 0, ShellSide::Front),
            border(0, 0, ShellSide::Back),
            border(0, 1, ShellSide::Back),
            border(0, 2, ShellSide::Front),
        ];
        expected.sort_unstable();
        let s_shape = borders_where(&res.b, |p| p.x < 1e-9 && p.y < 1e-9);
        assert_eq!(s_shape, expected);
    }

    #[test]
    fn poking_panel_splits_neither() {
        let res = split(vec![panel_x(5.0, -1.0, 5.0, -1.0, 1.0)], bottom().faces);
        check(&res, 1, 1);
        assert!(!res.a.split && !res.b.split);
        // The Incomplete cut leaves no trace: the plain square, no slit vertices.
        assert_eq!(res.b.pieces.faces.len(), 1);
        let face = &res.b.pieces.faces[0];
        assert_eq!(face.outer.len(), 4);
        assert!(face.holes.is_empty());
        assert_rel(face.area(), 100.0, 1e-9, "bottom");
        assert_eq!(res.a.borders, [Vec::<Border3D>::new()]);
        assert_eq!(res.b.borders, [Vec::<Border3D>::new()]);
    }

    #[test]
    fn narrow_panel_splits_only_itself() {
        let res = split(vec![panel_x(5.0, 2.0, 4.0, -1.0, 1.0)], bottom().faces);
        check(&res, 1, 1);
        assert!(res.a.split && !res.b.split);
        assert_eq!(res.a.source_face_split, [true]);
    }

    #[test]
    fn panel_standing_on_bottom_splits_bottom_only() {
        let res = split(vec![panel_x(5.0, -1.0, 11.0, 0.0, 2.0)], bottom().faces);
        check(&res, 1, 1);
        assert!(!res.a.split && res.b.split);
        assert_eq!(res.b.piece_source.len(), 2);
        assert_eq!(
            borders_where(&res.b, |p| p.x > 5.0 + 1e-9),
            [border(0, 0, ShellSide::Front)]
        );
        assert_eq!(
            borders_where(&res.b, |p| p.x < 5.0 - 1e-9),
            [border(0, 0, ShellSide::Back)]
        );
        // Its bottom edge resting on the bottom is a cut of the panel (rule b′); it is above.
        assert_eq!(res.a.borders, [vec![border(1, 0, ShellSide::Front)]]);
    }

    #[test]
    fn wider_panel_borders_the_bottom_only() {
        // An Incomplete cut of the panel: its chord on the bottom is pruned, so the bottom's Borders
        // come from the panel's face on the chord's plane.
        let res = split(vec![panel_x(5.0, -1.0, 11.0, -1.0, 1.0)], bottom().faces);
        check(&res, 1, 1);
        assert!(!res.a.split && res.b.split);
        assert_eq!(res.a.borders, [Vec::<Border3D>::new()]);
        assert_eq!(
            borders_where(&res.b, |p| p.x > 5.0 + 1e-9),
            [border(0, 0, ShellSide::Front)]
        );
        assert_eq!(
            borders_where(&res.b, |p| p.x < 5.0 - 1e-9),
            [border(0, 0, ShellSide::Back)]
        );
    }

    #[test]
    fn near_miss_within_snap_tolerance_is_t_contact() {
        let exact = split(vec![panel_x(5.0, -1.0, 11.0, 0.0, 2.0)], bottom().faces);
        let near = split(vec![panel_x(5.0, -1.0, 11.0, 1e-9, 2.0)], bottom().faces);
        check(&near, 1, 1);
        assert_eq!(near.a.split, exact.a.split);
        assert_eq!(near.b.split, exact.b.split);
        assert_eq!(near.a.piece_source, exact.a.piece_source);
        assert_eq!(near.b.piece_source, exact.b.piece_source);
        assert_eq!(near.a.borders, exact.a.borders);
        assert_eq!(near.b.borders, exact.b.borders);
        assert_eq!(near.a.facets, exact.a.facets);
        assert_eq!(near.b.facets, exact.b.facets);
        for side in [&near.a, &near.b] {
            for face in &side.pieces.faces {
                assert!(face.area() >= 1e-6, "sliver of area {}", face.area());
            }
        }
        for (n, e) in piece_areas(&near.b).iter().zip(piece_areas(&exact.b)) {
            assert_rel(*n, e, 1e-9, "bottom Piece");
        }
    }

    #[test]
    fn panel_on_bottom_border_splits_neither() {
        let res = split(vec![panel_x(10.0, -1.0, 11.0, -1.0, 1.0)], bottom().faces);
        check(&res, 1, 1);
        assert!(!res.a.split && !res.b.split);
    }

    /// The bottom `[0,10]^2` with the hole `[3,7]^2`.
    fn holed_bottom() -> Face3D {
        let ring = |x0: f64, x1: f64| {
            vec![
                Point3D::new(x0, x0, 0.0),
                Point3D::new(x1, x0, 0.0),
                Point3D::new(x1, x1, 0.0),
                Point3D::new(x0, x1, 0.0),
            ]
        };
        let mut hole = ring(3.0, 7.0);
        hole.reverse();
        Face3D::new(ring(0.0, 10.0), vec![hole])
    }

    #[test]
    fn crossing_a_hole_without_touching_splits_neither() {
        let res = split(vec![holed_bottom()], vec![panel_x(5.0, 4.0, 6.0, -1.0, 1.0)]);
        check(&res, 1, 1);
        assert!(!res.a.split && !res.b.split);
        assert_rel(res.a.pieces.total_area, 84.0, 1e-9, "holed bottom");
        // No Borders on either side.
        assert_eq!(res.a.borders, [Vec::<Border3D>::new()]);
        assert_eq!(res.b.borders, [Vec::<Border3D>::new()]);
    }

    #[test]
    fn cut_along_subregion_seam_leaves_one_piece_per_source_face() {
        let res = split(vec![panel_x(5.0, -1.0, 11.0, -1.0, 1.0)], split_bottom().faces);
        check(&res, 1, 2);
        assert_eq!(res.b.source_face_split, [false, false]);
        assert_eq!(piece_areas(&res.b), [50.0, 50.0]);
        assert_eq!(res.b.facets, [facet(&[0, 1], true)]);
        assert!(res.b.split);
        // Pieces are ordered by Source face: [0,5] first, then [5,10].
        assert_eq!(
            res.b.borders,
            [
                vec![border(0, 0, ShellSide::Back)],
                vec![border(0, 0, ShellSide::Front)],
            ]
        );
        assert_eq!(res.a.borders, [Vec::<Border3D>::new()]);
    }

    #[test]
    fn bottom_in_subregions_is_one_unsplit_facet() {
        let res = split(vec![panel_x(20.0, 0.0, 1.0, 0.0, 1.0)], split_bottom().faces);
        check(&res, 1, 2);
        assert_eq!(res.b.facets, [facet(&[0, 1], false)]);
        assert_eq!(res.b.piece_facet, [0, 0]);
        assert_eq!(res.b.source_face_split, [false, false]);
        assert!(!res.b.split);
    }

    #[test]
    fn panel_across_tent_gives_two_pieces_per_canopy_plane() {
        let a = panel_through([-2.0, 5.0], [12.0, 5.0], 0.0, 6.0);
        let res = split(vec![a], tent_canopy(2.0, 4.0).faces);
        check(&res, 1, 2);
        let faces: Vec<u32> = res.b.piece_source.iter().map(|s| s.face).collect();
        assert_eq!(faces, [0, 0, 1, 1]);
        assert_eq!(res.b.source_face_split, [true, true]);
        assert_eq!(res.b.facets, [facet(&[0], true), facet(&[1], true)]);
        assert_eq!(res.b.piece_facet, [0, 0, 1, 1]);
    }

    #[test]
    fn far_quad_on_a_canopy_plane_splits_neither() {
        // B's fold lies on A's plane, but A is far away.
        let tent = tent_canopy(2.0, 4.0);
        let (p, q) = (tent.faces[0].outer[0], tent.faces[0].outer[1]);
        let a = Face3D::from_outer(&[
            [p.x, 20.0, p.z],
            [q.x, 20.0, q.z],
            [q.x, 30.0, q.z],
            [p.x, 30.0, p.z],
        ]);
        let res = split(vec![a], tent.faces);
        check(&res, 1, 2);
        assert!(!res.a.split && !res.b.split);
        assert_eq!(res.a.borders, [Vec::<Border3D>::new()]);
        assert_eq!(res.b.borders, [Vec::<Border3D>::new(), Vec::new()]);
    }

    #[test]
    fn panel_on_the_crest_splits_neither_canopy_plane() {
        // The crest already separates the two Source faces.
        let res = split(vec![panel_x(5.0, -1.0, 11.0, 4.0, 8.0)], tent_canopy(2.0, 4.0).faces);
        check(&res, 1, 2);
        assert!(!res.b.split && !res.a.split);
        assert_eq!(res.b.piece_source.len(), 2);
        assert_eq!(res.b.facets, [facet(&[0], false), facet(&[1], false)]);
        // Each canopy plane meets the panel, one on each side of it.
        assert_eq!(
            res.b.borders,
            [
                vec![border(0, 0, ShellSide::Back)],
                vec![border(0, 0, ShellSide::Front)],
            ]
        );
        // The panel stands above both canopy planes.
        assert_eq!(
            res.a.borders,
            [vec![border(1, 0, ShellSide::Front), border(1, 1, ShellSide::Front)]]
        );
    }

    /// On each side of a half-overlapping quad, exactly one of the two Pieces is the Overlap,
    /// with area 50.
    fn assert_half_overlap(res: &SurfaceSplitResult3D) {
        check(res, 1, 1);
        assert!(res.a.split && res.b.split);
        for side in [&res.a, &res.b] {
            let areas = piece_areas(side);
            assert_eq!(areas, [50.0, 50.0]);
            assert_eq!(side.overlap.iter().filter(|&&o| o).count(), 1, "{:?}", side.overlap);
            // No Border against the coplanar face, on either Piece.
            assert_eq!(side.borders, [Vec::<Border3D>::new(), Vec::new()]);
        }
    }

    #[test]
    fn coplanar_overlap_is_its_own_piece() {
        // Facing the other way gives the same Pieces and areas, with `overlap` set.
        let a = tilted_quad(5.0, 15.0, 0.0, 10.0, 0.0, 0.0);
        for a in [a.clone(), reversed(&a)] {
            let res = split(vec![a], bottom().faces);
            assert_half_overlap(&res);
            assert!(res.diagnostics.is_empty());
        }
    }

    #[test]
    fn pinched_piece_is_one_face() {
        let panels = pinch_panels();
        let res = split(panels, bottom().faces);
        check(&res, 3, 1);
        assert_eq!(res.b.pieces.faces.len(), 2);
        let areas = piece_areas(&res.b);
        assert_eq!(areas.len(), 2);
        assert!(areas.iter().any(|&a| (a - 92.0).abs() < 1e-9), "{areas:?}");
    }

    #[test]
    fn empty_a_leaves_b_whole() {
        let res = split(Vec::new(), bottom().faces);
        check(&res, 0, 1);
        assert_eq!(res.a, SurfaceSplitSide3D::default());
        assert!(!res.b.split);
        assert_eq!(res.b.piece_source.len(), 1);
        assert_rel(res.b.pieces.total_area, 100.0, 1e-9, "bottom");
    }

    #[test]
    fn two_empty_inputs_give_the_default_result() {
        assert_eq!(split(Vec::new(), Vec::new()), SurfaceSplitResult3D::default());
    }
}
