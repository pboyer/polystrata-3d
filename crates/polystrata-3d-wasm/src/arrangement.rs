//! The shared front end: Stages 0–3a of the kernel.
//!
//! [`build`] turns a list of bodies (each a set of planar faces) into the planar arrangement
//! every operation starts from: canonical carrier planes, the consolidated 3D vertex/edge complex,
//! and the minimal face patches on each plane. Booleans (`execute_brep_3d`) run Stages 3b–4 on it.
//!
//! A body here is just a slice of faces, so open surfaces can be passed in as well as closed
//! solids. The front end itself never assumes closure: its closed-body shortcuts (same-body chord
//! skipping, the Stage-2 active zone, the multi-face passive-plane path) are gated per body on
//! [`Arrangement3D::body_closed`] (Solid bodies only), so a closed solid keeps them next to an open
//! surface. The Stage 3b/4 shortcuts read stricter, global flags: the early stop
//! [`Arrangement3D::solid_bodies_closed`], the ambiguous-spoke check
//! [`Arrangement3D::all_bodies_closed`].

use super::*;

/// The planar arrangement of a set of bodies, in centered coordinates (input minus [`Self::center`]).
pub(crate) struct Arrangement3D {
    /// Number of input bodies (length of every per-body vector, and of each patch's `delta_w`).
    pub(crate) body_count: usize,
    /// Canonical carrier planes (Stage 0).
    pub(crate) planes: Vec<CanonicalPlane>,
    /// Input faces normalized onto their carrier planes, with `(body_index, face_index)` provenance.
    pub(crate) norm_faces: Vec<NormalizedInputFace>,
    /// Indices into `norm_faces`, grouped by body.
    pub(crate) faces_by_body: Vec<Vec<usize>>,
    /// Per-body axis-aligned bounds (centered coordinates).
    pub(crate) body_min: Vec<Point3D>,
    pub(crate) body_max: Vec<Point3D>,
    /// Consolidated 0-strata (Stages 1–2). Merged vertices have `alive == false`.
    pub(crate) verts: Vec<Vert3D>,
    /// Consolidated 1-strata (Stages 1–2). Merged edges have `alive == false`.
    pub(crate) edges: Vec<Edge3D>,
    /// Minimal planar face patches on each carrier plane (Stage 3a).
    pub(crate) patches: Vec<FacePatch3D>,
    /// Centering offset subtracted from every input point.
    pub(crate) center: Point3D,
    /// Bounding-box diagonal (at least 1), the scale for relative tolerances.
    pub(crate) diagonal: f64,
    /// Snap radius.
    pub(crate) r0: f64,
    /// `body_closed[b]`: every input edge carrying a face of body `b` carries exactly two oppositely
    /// oriented faces of `b` (faces of other bodies on the edge are ignored). [`build`] computes it
    /// after Stage 1a and gates its per-body front-end shortcuts on it (for Solid bodies). After
    /// `build` only tests read it: Stage 3b/4 gates on `solid_bodies_closed` and
    /// `all_bodies_closed`, which also reject an input edge shared between bodies.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) body_closed: Vec<bool>,
    /// Stricter, global: every input edge is shared by exactly two oppositely oriented faces of one
    /// body. Implies every `body_closed[b]`; also false when two bodies share an input edge. Gates
    /// the Stage 3b ambiguous-spoke shortcut (so it is off whenever an open Surface is present).
    pub(crate) all_bodies_closed: bool,
    /// [`Self::all_bodies_closed`] for the Solid bodies, with Surface faces ignored: every input
    /// edge that carries a Solid face carries exactly two oppositely oriented faces of one Solid
    /// body. Equal to `all_bodies_closed` when no body is a Surface. Gates the Stage 3b/4 early
    /// stop, so a closed solid keeps it next to an open shell.
    pub(crate) solid_bodies_closed: bool,
    /// How each body is read (one per body). Surface bodies are never used to bound a volume.
    pub(crate) body_kinds: Vec<BodyKind>,
}

/// Does the face's plane `n . p = d` stay within `tol` of the carrier `pl` over the face's extent?
///
/// The angular test alone is not enough: two planes whose normals agree to `1 - 1e-9` still drift
/// apart by `|n - n_c| * extent`, which over a large face is far beyond r0. The separation of two
/// planes is affine along the face, so it peaks at an outer-loop vertex. Each vertex is first
/// projected onto the face's own plane, so a face that is itself slightly non-planar is not
/// penalised for that here.
fn face_plane_within_carrier(
    pl: &CanonicalPlane,
    n: Point3D,
    d: f64,
    outer: &[Point3D],
    tol: f64,
) -> bool {
    outer.iter().all(|&p| {
        let on_face_plane = p.sub(n.scale(n.dot(p) - d));
        (pl.normal.dot(on_face_plane) - pl.d).abs() <= tol
    })
}

/// Run Stages 0–3a on `bodies`, where `kinds[b]` says how body `b` is read. Returns `None` when the
/// input has no points.
pub(crate) fn build(
    bodies: &[&[Face3D]],
    kinds: &[BodyKind],
    options: KernelOptions,
) -> Option<Arrangement3D> {
    let body_count = bodies.len();
    if body_count == 0 {
        return None;
    }
    debug_assert_eq!(kinds.len(), body_count, "one BodyKind per body");

    // Stage 0: Compute global 3D bounding box for coordinate centering & scale-aware tolerance
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut min_z = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    let mut any_pt = false;

    for faces in bodies {
        for face in faces.iter() {
            for pt in &face.outer {
                any_pt = true;
                min_x = min_x.min(pt.x);
                min_y = min_y.min(pt.y);
                min_z = min_z.min(pt.z);
                max_x = max_x.max(pt.x);
                max_y = max_y.max(pt.y);
                max_z = max_z.max(pt.z);
            }
        }
    }

    if !any_pt {
        return None;
    }

    let center = Point3D::new(
        0.5 * (min_x + max_x),
        0.5 * (min_y + max_y),
        0.5 * (min_z + max_z),
    );
    let dx = max_x - min_x;
    let dy = max_y - min_y;
    let dz = max_z - min_z;
    let diagonal = (dx * dx + dy * dy + dz * dz).sqrt().max(1.0);
    let r0 = options
        .snap_tolerance
        .unwrap_or(1e-8 * diagonal)
        .max(1e-9 * diagonal);
    let plane_dist_tol = r0;
    let plane_cos_tol = 1.0 - 1e-9;
    let area_eps = degenerate_area_tol(r0, diagonal);

    // Cluster input faces into Canonical Carrier Planes
    let mut planes: Vec<CanonicalPlane> = Vec::new();
    let mut plane_buckets: [Vec<usize>; 256] = std::array::from_fn(|_| Vec::new());
    let use_plane_grid = plane_dist_tol <= 1e-4 * diagonal;
    let mut norm_faces: Vec<NormalizedInputFace> = Vec::new();

    for (b_idx, faces) in bodies.iter().enumerate() {
        for (face_index, face) in faces.iter().enumerate() {
            if face.outer.len() < 3 {
                continue;
            }
            let mut shifted_outer: Vec<Point3D> =
                face.outer.iter().map(|p| p.sub(center)).collect();
            let raw_normal = match compute_newell_normal(&shifted_outer) {
                Some(n) => n,
                None => continue,
            };

            let mut f_min = Point3D::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
            let mut f_max = Point3D::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            let mut avg = Point3D::default();
            for &p in &shifted_outer {
                avg = avg.add(p);
                f_min.x = f_min.x.min(p.x);
                f_min.y = f_min.y.min(p.y);
                f_min.z = f_min.z.min(p.z);
                f_max.x = f_max.x.max(p.x);
                f_max.y = f_max.y.max(p.y);
                f_max.z = f_max.z.max(p.z);
            }
            avg = avg.scale(1.0 / (shifted_outer.len() as f64));
            let raw_d = raw_normal.dot(avg);
            let (can_n, can_d, orient_sign) = canonicalize_plane(raw_normal, raw_d);

            let mut found_plane = None;
            if use_plane_grid {
                let bx0 = (((can_n.x + 1.0) * 7.5 - 1e-3).floor() as isize).clamp(0, 15) as usize;
                let bx1 = (((can_n.x + 1.0) * 7.5 + 1e-3).ceil() as isize).clamp(0, 15) as usize;
                let by0 = (((can_n.y + 1.0) * 7.5 - 1e-3).floor() as isize).clamp(0, 15) as usize;
                let by1 = (((can_n.y + 1.0) * 7.5 + 1e-3).ceil() as isize).clamp(0, 15) as usize;
                'search_bucket: for bx in bx0..=bx1 {
                    for by in by0..=by1 {
                        for &p_idx in &plane_buckets[(bx << 4) | by] {
                            let pl = &mut planes[p_idx];
                            if (pl.d - can_d).abs() <= plane_dist_tol
                                && pl.normal.dot(can_n) >= plane_cos_tol
                                && face_plane_within_carrier(
                                    pl,
                                    can_n,
                                    can_d,
                                    &shifted_outer,
                                    plane_dist_tol,
                                )
                            {
                                pl.min_pt.x = pl.min_pt.x.min(f_min.x);
                                pl.min_pt.y = pl.min_pt.y.min(f_min.y);
                                pl.min_pt.z = pl.min_pt.z.min(f_min.z);
                                pl.max_pt.x = pl.max_pt.x.max(f_max.x);
                                pl.max_pt.y = pl.max_pt.y.max(f_max.y);
                                pl.max_pt.z = pl.max_pt.z.max(f_max.z);
                                found_plane = Some(p_idx);
                                break 'search_bucket;
                            }
                        }
                    }
                }
            } else {
                for (p_idx, pl) in planes.iter_mut().enumerate() {
                    if (pl.d - can_d).abs() <= plane_dist_tol
                        && pl.normal.dot(can_n) >= plane_cos_tol
                        && face_plane_within_carrier(
                            pl,
                            can_n,
                            can_d,
                            &shifted_outer,
                            plane_dist_tol,
                        )
                    {
                        pl.min_pt.x = pl.min_pt.x.min(f_min.x);
                        pl.min_pt.y = pl.min_pt.y.min(f_min.y);
                        pl.min_pt.z = pl.min_pt.z.min(f_min.z);
                        pl.max_pt.x = pl.max_pt.x.max(f_max.x);
                        pl.max_pt.y = pl.max_pt.y.max(f_max.y);
                        pl.max_pt.z = pl.max_pt.z.max(f_max.z);
                        found_plane = Some(p_idx);
                        break;
                    }
                }
            }

            let plane_id = match found_plane {
                Some(idx) => idx,
                None => {
                    let (u_axis, v_axis) = build_plane_frame(can_n);
                    let origin = can_n.scale(can_d);
                    let idx = planes.len();
                    planes.push(CanonicalPlane {
                        origin,
                        u_axis,
                        v_axis,
                        normal: can_n,
                        d: can_d,
                        min_pt: f_min,
                        max_pt: f_max,
                        area_eps,
                    });
                    if use_plane_grid {
                        let bx = (((can_n.x + 1.0) * 7.5).floor() as isize).clamp(0, 15) as usize;
                        let by = (((can_n.y + 1.0) * 7.5).floor() as isize).clamp(0, 15) as usize;
                        plane_buckets[(bx << 4) | by].push(idx);
                    }
                    idx
                }
            };

            let pl = &planes[plane_id];
            let mut outer_2d: Vec<Point2D> =
                shifted_outer.iter().map(|&p| pl.project_2d(p)).collect();
            let raw_area = signed_area_2d_pts(&outer_2d);
            if raw_area < 0.0 {
                outer_2d.reverse();
                shifted_outer.reverse();
            }
            let area_2d = raw_area.abs();

            let mut holes_2d: Vec<Vec<Point2D>> = Vec::with_capacity(face.holes.len());
            let mut holes_3d_loops: Vec<Vec<Point3D>> = Vec::with_capacity(face.holes.len());
            for hole in &face.holes {
                if hole.len() < 3 {
                    continue;
                }
                let mut shifted_h: Vec<Point3D> = hole.iter().map(|p| p.sub(center)).collect();
                let mut h_2d: Vec<Point2D> =
                    shifted_h.iter().map(|&p| pl.project_2d(p)).collect();
                if signed_area_2d_pts(&h_2d) > 0.0 {
                    h_2d.reverse();
                    shifted_h.reverse();
                }
                holes_2d.push(h_2d);
                holes_3d_loops.push(shifted_h);
            }

            let mut loops_2d = Vec::with_capacity(1 + holes_2d.len());
            loops_2d.push(outer_2d);
            loops_2d.extend(holes_2d);

            let mut loops_3d = Vec::with_capacity(1 + holes_3d_loops.len());
            loops_3d.push(shifted_outer);
            loops_3d.extend(holes_3d_loops);

            norm_faces.push(NormalizedInputFace {
                body_index: b_idx,
                face_index,
                plane_id,
                orient_sign,
                area_2d,
                loops_2d,
                loops_3d,
                min_pt: f_min,
                max_pt: f_max,
            });
        }
    }

    let mut faces_on_plane: Vec<Vec<usize>> = vec![Vec::new(); planes.len()];
    let mut faces_by_body: Vec<Vec<usize>> = vec![Vec::new(); body_count];
    let mut body_min = vec![
        Point3D::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        body_count
    ];
    let mut body_max = vec![
        Point3D::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        body_count
    ];
    for (f_idx, nf) in norm_faces.iter().enumerate() {
        faces_on_plane[nf.plane_id].push(f_idx);
        let b = nf.body_index;
        faces_by_body[b].push(f_idx);
        body_min[b].x = body_min[b].x.min(nf.min_pt.x);
        body_min[b].y = body_min[b].y.min(nf.min_pt.y);
        body_min[b].z = body_min[b].z.min(nf.min_pt.z);
        body_max[b].x = body_max[b].x.max(nf.max_pt.x);
        body_max[b].y = body_max[b].y.max(nf.max_pt.y);
        body_max[b].z = body_max[b].z.max(nf.max_pt.z);
    }

    let r_init = 0.5 * r0;
    let r_max = 2.0 * r0;

    // Stage 1: Unconstrained 3D Locus Injection (`verts`, `edges`)
    let mut verts: Vec<Vert3D> = Vec::new();
    let mut edges: Vec<Edge3D> = Vec::new();
    let mut vert_adj: Vec<Vec<usize>> = Vec::new();
    let mut nf_outer_vids: Vec<Vec<u32>> = vec![Vec::new(); norm_faces.len()];
    let mut nf_all_vids: Vec<Vec<u32>> = vec![Vec::new(); norm_faces.len()];

    // 1a. Inject all input face boundary loops into the global 3D complex
    let x_span_inv = if dx > 1e-9 { 15.0 / dx } else { 0.0 };
    let y_span_inv = if dy > 1e-9 { 15.0 / dy } else { 0.0 };
    let x_low = min_x - center.x;
    let y_low = min_y - center.y;
    let mut vert_xy_buckets: [Vec<u32>; 256] = std::array::from_fn(|_| Vec::new());

    for (nf_idx, nf) in norm_faces.iter().enumerate() {
        let p_tag = [nf.plane_id];
        let fw_tag = [(nf_idx, 1i32)];
        for (loop_idx, ring_3d) in nf.loops_3d.iter().enumerate() {
            let n = ring_3d.len();
            if n < 3 {
                continue;
            }
            let mut ring_vids: Vec<u32> = Vec::with_capacity(n);
            for &pt in ring_3d {
                let vid = if r0 <= 1e-4 * diagonal && dx > 1e-9 && dy > 1e-9 {
                    let bx_min = (((pt.x - r0 - x_low) * x_span_inv).floor() as isize).clamp(0, 15) as usize;
                    let bx_max = (((pt.x + r0 - x_low) * x_span_inv).ceil() as isize).clamp(0, 15) as usize;
                    let by_min = (((pt.y - r0 - y_low) * y_span_inv).floor() as isize).clamp(0, 15) as usize;
                    let by_max = (((pt.y + r0 - y_low) * y_span_inv).ceil() as isize).clamp(0, 15) as usize;
                    let mut best_v = None;
                    let mut best_d_sq = r0 * r0;
                    for bx in bx_min..=bx_max {
                        for by in by_min..=by_max {
                            for &cand_id in &vert_xy_buckets[(bx << 4) | by] {
                                let v_cand = &verts[cand_id as usize];
                                if !v_cand.alive {
                                    continue;
                                }
                                let d_sq = v_cand.pos.sub(pt).norm_sq();
                                if d_sq <= best_d_sq {
                                    best_d_sq = d_sq;
                                    best_v = Some(cand_id);
                                }
                            }
                        }
                    }
                    if let Some(found_id) = best_v {
                        let root = resolve_vert_3d(&mut verts, found_id);
                        if merge_plane_tags(&mut verts[root as usize].planes, &p_tag) {
                            verts[root as usize].dirty_proj = true;
                        }
                        root
                    } else {
                        let id = verts.len() as u32;
                        let mut planes_v = Vec::with_capacity(4);
                        merge_plane_tags(&mut planes_v, &p_tag);
                        verts.push(Vert3D {
                            pos: pt,
                            rep: pt,
                            radius: r_init,
                            weight: 1,
                            parent: id,
                            planes: planes_v,
                            dirty_proj: true,
                            alive: true,
                        });
                        let bx_cur = (((pt.x - x_low) * x_span_inv).floor() as isize).clamp(0, 15) as usize;
                        let by_cur = (((pt.y - y_low) * y_span_inv).floor() as isize).clamp(0, 15) as usize;
                        vert_xy_buckets[(bx_cur << 4) | by_cur].push(id);
                        id
                    }
                } else {
                    find_or_create_vert_3d(&mut verts, pt, r0, r_init, &p_tag)
                };
                if vert_adj.len() < verts.len() {
                    vert_adj.resize_with(verts.len(), Vec::new);
                }
                ring_vids.push(vid);
            }
            for i in 0..n {
                let u = resolve_vert_3d(&mut verts, ring_vids[i]);
                let v = resolve_vert_3d(&mut verts, ring_vids[(i + 1) % n]);
                ring_vids[i] = u;
                if u == v {
                    continue;
                }
                let (a, b, sign) = if u < v { (u, v, 1) } else { (v, u, -1) };
                let mut found_e = false;
                for &e_id in &vert_adj[a as usize] {
                    let e = &mut edges[e_id];
                    if e.alive && e.v0 == a && e.v1 == b {
                        merge_plane_tags(&mut e.planes, &p_tag);
                        merge_face_windings(&mut e.face_windings, &fw_tag, sign);
                        found_e = true;
                        break;
                    }
                }
                if !found_e {
                    let e_id = edges.len();
                    let mut planes_vec = Vec::with_capacity(4);
                    merge_plane_tags(&mut planes_vec, &p_tag);
                    let mut fw = Vec::with_capacity(2);
                    merge_face_windings(&mut fw, &fw_tag, sign);
                    edges.push(Edge3D {
                        v0: a,
                        v1: b,
                        planes: planes_vec,
                        face_windings: fw,
                        alive: true,
                    });
                    vert_adj[a as usize].push(e_id);
                }
            }
            if loop_idx == 0 {
                nf_outer_vids[nf_idx] = ring_vids.clone();
            }
            nf_all_vids[nf_idx].extend_from_slice(&ring_vids);
        }
    }

    let num_stage1a_verts = verts.len();
    let num_stage1a_edges = edges.len();
    // Closedness, per body. Body `b` is closed when every input edge that carries a face of `b`
    // carries exactly two faces of `b`, oppositely oriented. Faces of other bodies on the same edge
    // (a surface resting on a panel, two kissing solids) do not open `b`: the front-end shortcuts
    // gated on `body_closed` only reason about `b`'s own faces.
    let mut body_closed = vec![true; body_count];
    let mut all_bodies_closed = true;
    let mut solid_bodies_closed = true;
    {
        // Exactly two faces of one body, oppositely oriented?
        let closed_pair = |fw: &[(usize, i32)]| match fw {
            [(f0, s0), (f1, s1)] => {
                norm_faces[*f0].body_index == norm_faces[*f1].body_index
                    && s0 * norm_faces[*f0].orient_sign + s1 * norm_faces[*f1].orient_sign == 0
            }
            _ => false,
        };
        let mut solid_windings: Vec<(usize, i32)> = Vec::with_capacity(4);
        let mut edge_count_by_body: Vec<(usize, i32, u8)> = Vec::with_capacity(4);
        for e in &edges[..num_stage1a_edges] {
            if !e.alive {
                continue;
            }
            if !closed_pair(&e.face_windings) {
                all_bodies_closed = false;
            }
            solid_windings.clear();
            solid_windings.extend(
                e.face_windings
                    .iter()
                    .filter(|&&(fi, _)| kinds[norm_faces[fi].body_index] == BodyKind::Solid),
            );
            // An edge of Surface faces only says nothing about the solids.
            let surface_only = solid_windings.is_empty() && !e.face_windings.is_empty();
            if !surface_only && !closed_pair(&solid_windings) {
                solid_bodies_closed = false;
            }
            if e.face_windings.is_empty() {
                // A self-cancelled input edge cannot be attributed to a body: be conservative.
                body_closed.iter_mut().for_each(|c| *c = false);
                continue;
            }
            // (body, oriented winding sum, face count) for the faces on this edge.
            edge_count_by_body.clear();
            for &(fi, s) in &e.face_windings {
                let nf = &norm_faces[fi];
                let w = s * nf.orient_sign;
                match edge_count_by_body.iter_mut().find(|t| t.0 == nf.body_index) {
                    Some(t) => {
                        t.1 += w;
                        t.2 = t.2.saturating_add(1);
                    }
                    None => edge_count_by_body.push((nf.body_index, w, 1)),
                }
            }
            for &(b, w, n) in &edge_count_by_body {
                if n != 2 || w != 0 {
                    body_closed[b] = false;
                }
            }
        }
    }
    debug_assert!(!all_bodies_closed || body_closed.iter().all(|&c| c));
    debug_assert!(!all_bodies_closed || solid_bodies_closed);
    let mut plane_active_1b: Vec<bool> = vec![false; planes.len()];

    // 1b. Inject all 1D polygon-plane intersection chords where faces on `π_b ≠ π_c` cross `π_c`
    // Same-body chord skipping: two faces of one closed solid only meet along their shared input
    // edges, so their chords need not be injected. Gated per body (`closed_solid`), so a closed
    // solid keeps the shortcut when another input is an open surface.
    // A Surface body's faces may cut each other's planes: never skip them, even
    // when the surface happens to be closed. `closed_solid` also gates the other front-end
    // shortcuts below (Stage-2 active zone, multi-face passive planes).
    let closed_solid: Vec<bool> =
        (0..body_count).map(|b| body_closed[b] && kinds[b] == BodyKind::Solid).collect();
    let skip_closed_same_body = r0 <= 1e-4 * diagonal && body_count >= 2;
    let z_low = min_z - center.z;
    let vox_x_inv = if dx > 1e-9 { 31.0 / dx } else { 0.0 };
    let vox_y_inv = if dy > 1e-9 { 31.0 / dy } else { 0.0 };
    let vox_z_inv = if dz > 1e-9 { 31.0 / dz } else { 0.0 };
    let vox_pad = 4.0 * r_max + plane_dist_tol;

    let mut body_vox: Vec<[u32; 1024]> = vec![[0u32; 1024]; body_count];
    if body_count >= 2 && r0 <= 1e-4 * diagonal {
        for nf in &norm_faces {
            let b = nf.body_index;
            let vx0 = (((nf.min_pt.x - vox_pad - x_low) * vox_x_inv).floor() as isize).clamp(0, 31) as usize;
            let vx1 = (((nf.max_pt.x + vox_pad - x_low) * vox_x_inv).floor() as isize).clamp(0, 31) as usize;
            let vy0 = (((nf.min_pt.y - vox_pad - y_low) * vox_y_inv).floor() as isize).clamp(0, 31) as usize;
            let vy1 = (((nf.max_pt.y + vox_pad - y_low) * vox_y_inv).floor() as isize).clamp(0, 31) as usize;
            let vz0 = (((nf.min_pt.z - vox_pad - z_low) * vox_z_inv).floor() as isize).clamp(0, 31) as u32;
            let vz1 = (((nf.max_pt.z + vox_pad - z_low) * vox_z_inv).floor() as isize).clamp(0, 31) as u32;
            let width = vz1 - vz0 + 1;
            let z_mask = if width >= 32 {
                u32::MAX
            } else {
                ((1u32 << width) - 1) << vz0
            };
            let vox = &mut body_vox[b];
            for vx in vx0..=vx1 {
                let row = vx << 5;
                for vy in vy0..=vy1 {
                    vox[row | vy] |= z_mask;
                }
            }
        }
    }

    let y64_inv = if dy > 1e-9 { 63.0 / dy } else { 0.0 };
    let z64_inv = if dz > 1e-9 { 63.0 / dz } else { 0.0 };
    let range_mask_64 = |lo: f64, hi: f64, base: f64, inv: f64| -> u64 {
        if inv == 0.0 {
            return u64::MAX;
        }
        let b0 = (((lo - base) * inv).floor() as isize).clamp(0, 63) as u32;
        let b1 = (((hi - base) * inv).floor() as isize).clamp(0, 63) as u32;
        let width = b1 - b0 + 1;
        if width >= 64 {
            u64::MAX
        } else {
            ((1u64 << width) - 1) << b0
        }
    };

    let mut face_near_other_vox: Vec<bool> = vec![true; norm_faces.len()];
    if body_count >= 2 && r0 <= 1e-4 * diagonal {
        let mut vox_cands: Vec<(f64, u64, u64, usize)> = Vec::new();
        for (nf_idx, nf) in norm_faces.iter().enumerate() {
            let b0 = nf.body_index;
            let vx0 = (((nf.min_pt.x - x_low) * vox_x_inv).floor() as isize).clamp(0, 31) as usize;
            let vx1 = (((nf.max_pt.x - x_low) * vox_x_inv).floor() as isize).clamp(0, 31) as usize;
            let vy0 = (((nf.min_pt.y - y_low) * vox_y_inv).floor() as isize).clamp(0, 31) as usize;
            let vy1 = (((nf.max_pt.y - y_low) * vox_y_inv).floor() as isize).clamp(0, 31) as usize;
            let vz0 = (((nf.min_pt.z - z_low) * vox_z_inv).floor() as isize).clamp(0, 31) as u32;
            let vz1 = (((nf.max_pt.z - z_low) * vox_z_inv).floor() as isize).clamp(0, 31) as u32;
            let width = vz1 - vz0 + 1;
            let z_mask = if width >= 32 {
                u32::MAX
            } else {
                ((1u32 << width) - 1) << vz0
            };
            let mut near_any = false;
            'body_loop: for b in 0..body_count {
                if b == b0
                    || !aabb_overlap_3d(nf.min_pt, nf.max_pt, body_min[b], body_max[b], vox_pad)
                {
                    continue;
                }
                let vox = &body_vox[b];
                for vx in vx0..=vx1 {
                    let row = vx << 5;
                    for vy in vy0..=vy1 {
                        if (vox[row | vy] & z_mask) != 0 {
                            near_any = true;
                            break 'body_loop;
                        }
                    }
                }
            }
            face_near_other_vox[nf_idx] = false;
            if near_any {
                let my = range_mask_64(nf.min_pt.y - vox_pad, nf.max_pt.y + vox_pad, y_low, y64_inv);
                let mz = range_mask_64(nf.min_pt.z - vox_pad, nf.max_pt.z + vox_pad, z_low, z64_inv);
                vox_cands.push((nf.min_pt.x, my, mz, nf_idx));
            }
        }
        // Refine voxel candidates with exact padded AABB overlap between different bodies
        vox_cands.sort_unstable_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(core::cmp::Ordering::Equal));
        for i in 0..vox_cands.len() {
            let (_, my_i, mz_i, fi) = vox_cands[i];
            let nf_i = &norm_faces[fi];
            let max_x_i = nf_i.max_pt.x + vox_pad;
            for j in (i + 1)..vox_cands.len() {
                let (min_x_j, my_j, mz_j, fj) = vox_cands[j];
                if min_x_j > max_x_i {
                    break;
                }
                if (my_i & my_j) == 0 || (mz_i & mz_j) == 0 {
                    continue;
                }
                let nf_j = &norm_faces[fj];
                if nf_i.body_index != nf_j.body_index
                    && aabb_overlap_3d(nf_i.min_pt, nf_i.max_pt, nf_j.min_pt, nf_j.max_pt, vox_pad)
                {
                    face_near_other_vox[fi] = true;
                    face_near_other_vox[fj] = true;
                }
            }
        }
    }

    let all_planes_single_body = skip_closed_same_body
        && faces_on_plane.iter().all(|op| {
            op.len() <= 1
                || op
                    .iter()
                    .all(|&fi| norm_faces[fi].body_index == norm_faces[op[0]].body_index)
        });

    let mut faces_by_min_x: Vec<(f64, u64, u64, usize)> =
        Vec::with_capacity(norm_faces.len());
    for (idx, nf) in norm_faces.iter().enumerate() {
        if all_planes_single_body && closed_solid[nf.body_index] && !face_near_other_vox[idx] {
            continue;
        }
        let my = range_mask_64(nf.min_pt.y, nf.max_pt.y, y_low, y64_inv);
        let mz = range_mask_64(nf.min_pt.z, nf.max_pt.z, z_low, z64_inv);
        faces_by_min_x.push((nf.min_pt.x, my, mz, idx));
    }
    faces_by_min_x
        .sort_unstable_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(core::cmp::Ordering::Equal));

    let mut on_plane_vids_buf: Vec<u32> = Vec::with_capacity(8);
    for (p_id, pl) in planes.iter().enumerate() {
        let on_plane_faces = &faces_on_plane[p_id];
        if on_plane_faces.is_empty() {
            continue;
        }
        let single_body_on_plane = if skip_closed_same_body {
            let b0 = norm_faces[on_plane_faces[0]].body_index;
            if closed_solid[b0] && on_plane_faces.iter().all(|&fi| norm_faces[fi].body_index == b0) {
                Some(b0)
            } else {
                None
            }
        } else {
            None
        };
        if single_body_on_plane.is_some()
            && !on_plane_faces.iter().any(|&fi| face_near_other_vox[fi])
        {
            continue;
        }
        let pl_mask_y = range_mask_64(
            pl.min_pt.y - plane_dist_tol,
            pl.max_pt.y + plane_dist_tol,
            y_low,
            y64_inv,
        );
        let pl_mask_z = range_mask_64(
            pl.min_pt.z - plane_dist_tol,
            pl.max_pt.z + plane_dist_tol,
            z_low,
            z64_inv,
        );
        let max_px = pl.max_pt.x + plane_dist_tol;
        for &(other_min_x, nf_mask_y, nf_mask_z, other_idx) in &faces_by_min_x {
            if other_min_x > max_px {
                break;
            }
            if (pl_mask_y & nf_mask_y) == 0 || (pl_mask_z & nf_mask_z) == 0 {
                continue;
            }
            let other_nf = &norm_faces[other_idx];
            if other_nf.plane_id == p_id {
                continue;
            }
            if single_body_on_plane == Some(other_nf.body_index) {
                continue;
            }
            if !aabb_overlap_3d(
                pl.min_pt,
                pl.max_pt,
                other_nf.min_pt,
                other_nf.max_pt,
                plane_dist_tol,
            ) {
                continue;
            }
            if !plane_straddles_aabb(
                pl.normal,
                pl.d,
                other_nf.min_pt,
                other_nf.max_pt,
                plane_dist_tol,
            ) {
                continue;
            }
            let other_pl = &planes[other_nf.plane_id];
            if !plane_straddles_aabb(
                other_pl.normal,
                other_pl.d,
                pl.min_pt,
                pl.max_pt,
                plane_dist_tol,
            ) {
                continue;
            }

            // Fast Stage 1a vertex-sharing check for simple triangle/quad faces:
            // Two simple triangles/quads on distinct planes `pl != other_pl` that share a Stage 1a
            // edge (`shared_vids >= 2`) already have their unique line of intersection `pl ∩ other_pl`
            // injected as that shared Stage 1a edge.
            if r0 <= 1e-4 * diagonal && on_plane_faces.len() == 1 {
                let tf_idx = on_plane_faces[0];
                let tf = &norm_faces[tf_idx];
                if tf.loops_3d.len() == 1
                    && tf.loops_3d[0].len() <= 4
                    && other_nf.loops_3d.len() == 1
                    && other_nf.loops_3d[0].len() <= 4
                {
                    let tf_vids = &nf_all_vids[tf_idx];
                    let other_vids = &nf_all_vids[other_idx];
                    let mut shared_vids = 0usize;
                    for &uv in other_vids {
                        if tf_vids.contains(&uv) {
                            shared_vids += 1;
                        }
                    }
                    if shared_vids >= 2 {
                        continue;
                    }
                }
            }

            // Fast polygon-vs-plane check using `other_nf`'s actual vertices on `other_pl`:
            // Skip adjacent mesh faces that do not straddle `pl` beyond `r0` and only touch `pl`
            // at <= 1 vertex or along an already-shared Stage 1a mesh edge.
            let mut pos_count = 0usize;
            let mut neg_count = 0usize;
            on_plane_vids_buf.clear();
            let mut v_cursor = 0usize;
            for ring_3d in &other_nf.loops_3d {
                for &pt in ring_3d {
                    let vid = nf_all_vids[other_idx][v_cursor];
                    v_cursor += 1;
                    let h = pl.normal.dot(pt) - pl.d;
                    if h > r0 {
                        pos_count += 1;
                    } else if h < -r0 {
                        neg_count += 1;
                    } else if !on_plane_vids_buf.contains(&vid) {
                        on_plane_vids_buf.push(vid);
                    }
                }
            }
            let strictly_straddles = pos_count > 0 && neg_count > 0;
            if !strictly_straddles {
                if on_plane_vids_buf.len() <= 1 {
                    continue;
                }
                if on_plane_vids_buf.len() == 2 && r0 <= 1e-4 * diagonal {
                    let va = on_plane_vids_buf[0].min(on_plane_vids_buf[1]);
                    let vb = on_plane_vids_buf[0].max(on_plane_vids_buf[1]);
                    if (va as usize) < vert_adj.len() {
                        let already_shared_edge = vert_adj[va as usize].iter().any(|&e_id| {
                            let e = &edges[e_id];
                            e.alive && e.v0 == va && e.v1 == vb && e.planes.contains(&p_id)
                        });
                        if already_shared_edge {
                            continue;
                        }
                    }
                }
            }

            // Also verify at least one target face on `p_id` overlaps `other_nf`'s AABB
            // and has vertices straddling or touching `other_pl` within `near_tol`
            let near_tol = r0.max(1e-7);
            let any_target_active = on_plane_faces.iter().any(|&tf_idx| {
                let tf = &norm_faces[tf_idx];
                if !aabb_overlap_3d(
                    tf.min_pt,
                    tf.max_pt,
                    other_nf.min_pt,
                    other_nf.max_pt,
                    r0,
                ) {
                    return false;
                }
                let mut has_pos = false;
                let mut has_neg = false;
                for ring_3d in &tf.loops_3d {
                    for &pt in ring_3d {
                        let h = other_pl.normal.dot(pt) - other_pl.d;
                        if h >= -near_tol {
                            has_pos = true;
                        }
                        if h <= near_tol {
                            has_neg = true;
                        }
                        if has_pos && has_neg {
                            return true;
                        }
                    }
                }
                false
            });
            if !any_target_active {
                continue;
            }

            if inject_face_plane_chords_3d(
                other_nf,
                other_pl,
                pl,
                p_id,
                on_plane_faces,
                &norm_faces,
                r0,
                r_init,
                options.winding_rule,
                &mut verts,
                &mut edges,
                &mut vert_xy_buckets,
                &mut vert_adj,
                x_low,
                y_low,
                x_span_inv,
                y_span_inv,
            ) {
                plane_active_1b[p_id] = true;
                plane_active_1b[other_nf.plane_id] = true;
            }
        }
    }

    // Active-zone localization for Stage 2 (`consolidate_3d_complex`):
    // Prevent healing on sections of the input that are clean 2-manifold and uninvolved in the op.
    let mut vert_active: Vec<bool> = if r0 > 1e-4 * diagonal || body_count < 2 {
        vec![true; verts.len()]
    } else {
        let mut active = vec![false; verts.len()];
        for v_idx in num_stage1a_verts..verts.len() {
            active[v_idx] = true;
        }
        for (p_id, on_plane) in faces_on_plane.iter().enumerate() {
            let multi_body_or_unclosed = on_plane.len() > 1
                && (!closed_solid[norm_faces[on_plane[0]].body_index]
                    || on_plane
                        .iter()
                        .any(|&fi| norm_faces[fi].body_index != norm_faces[on_plane[0]].body_index));
            if plane_active_1b[p_id] || multi_body_or_unclosed {
                for &nf_idx in on_plane {
                    for &vid in &nf_all_vids[nf_idx] {
                        let r = resolve_vert_3d(&mut verts, vid) as usize;
                        active[r] = true;
                    }
                }
            }
        }
        for (nf_idx, &near_other) in face_near_other_vox.iter().enumerate() {
            if near_other {
                for &vid in &nf_all_vids[nf_idx] {
                    let r = resolve_vert_3d(&mut verts, vid) as usize;
                    active[r] = true;
                }
            }
        }
        let min_clean_len_sq = 4.0 * r_max * r_max;
        for (e_idx, e) in edges.iter().enumerate() {
            if !e.alive {
                continue;
            }
            let u = e.v0 as usize;
            let v = e.v1 as usize;
            if e_idx >= num_stage1a_edges {
                active[u] = true;
                active[v] = true;
                continue;
            }
            let is_clean_2manifold = if e.face_windings.len() == 2 {
                let (f0, s0) = e.face_windings[0];
                let (f1, s1) = e.face_windings[1];
                norm_faces[f0].body_index == norm_faces[f1].body_index
                    && s0 * norm_faces[f0].orient_sign + s1 * norm_faces[f1].orient_sign == 0
                    && verts[u].pos.sub(verts[v].pos).norm_sq() > min_clean_len_sq
            } else {
                false
            };
            if !is_clean_2manifold {
                active[u] = true;
                active[v] = true;
            }
        }
        // Expand active set by 1 hop along Stage 1a edges
        let seed_active = active.clone();
        for e in &edges[..num_stage1a_edges] {
            if !e.alive {
                continue;
            }
            let u = e.v0 as usize;
            let v = e.v1 as usize;
            if seed_active[u] || seed_active[v] {
                active[u] = true;
                active[v] = true;
            }
        }
        for (v_idx, &is_act) in active.iter().enumerate() {
            if !is_act {
                verts[v_idx].dirty_proj = false;
            }
        }
        active
    };

    // Stage 2: Coupled 3D 0-Stratum & 1-Stratum Fixpoint Consolidation
    consolidate_3d_complex(
        &mut verts,
        &mut edges,
        &planes,
        r0,
        r_init,
        r_max,
        &mut vert_active,
        &mut vert_xy_buckets,
        &mut vert_adj,
        x_low,
        y_low,
        x_span_inv,
        y_span_inv,
    );

    // Resolve Stage 1a outer vertex IDs after Stage 2 consolidation
    for ring in &mut nf_outer_vids {
        for vid in ring.iter_mut() {
            *vid = resolve_vert_3d(&mut verts, *vid);
        }
    }

    // Stage 3a: Planar 2D Face Patch Extraction (`∂₂`) on each canonical carrier plane
    let mut edges_by_plane: Vec<Vec<usize>> = vec![Vec::new(); planes.len()];
    for (e_id, e) in edges.iter().enumerate() {
        if !e.alive || e.v0 == e.v1 {
            continue;
        }
        for &p_id in &e.planes {
            edges_by_plane[p_id].push(e_id);
        }
    }

    let mut patches: Vec<FacePatch3D> = Vec::new();
    let mut fast_dir_edges: Vec<(usize, i32)> = Vec::with_capacity(8);
    for (p_id, pl) in planes.iter().enumerate() {
        let on_plane = &faces_on_plane[p_id];
        let plane_edges = &edges_by_plane[p_id];
        if on_plane.is_empty() || plane_edges.len() < 3 {
            continue;
        }

        // Passive Plane Fast Path:
        // If `p_id` has 1 simple face (or multiple simple faces of a single closed body on an
        // uninvolved plane `!plane_active_1b[p_id]`) and all boundary vertices and edges are unsplit
        // by Stage 1b / Stage 2, emit each `FacePatch3D` directly without 2D arrangement extraction.
        let can_try_passive = if on_plane.len() == 1 {
            let nf_idx = on_plane[0];
            let nf = &norm_faces[nf_idx];
            let k = nf_outer_vids[nf_idx].len();
            nf.loops_3d.len() == 1 && (k == 3 || k == 4) && plane_edges.len() == k && nf.area_2d > pl.area_eps
        } else {
            closed_solid[norm_faces[on_plane[0]].body_index]
                && !plane_active_1b[p_id]
                && r0 <= 1e-4 * diagonal
                && on_plane.iter().all(|&fi| {
                    let nf = &norm_faces[fi];
                    let k = nf_outer_vids[fi].len();
                    nf.body_index == norm_faces[on_plane[0]].body_index
                        && nf.loops_3d.len() == 1
                        && (k == 3 || k == 4)
                        && nf.area_2d > pl.area_eps
                })
                && {
                    let expected_he: usize = on_plane.iter().map(|&fi| nf_outer_vids[fi].len()).sum();
                    let mut actual_he = 0usize;
                    let mut all_from_plane = true;
                    for &e_id in plane_edges {
                        let c = edges[e_id]
                            .face_windings
                            .iter()
                            .filter(|&&(fi, _)| norm_faces[fi].plane_id == p_id)
                            .count();
                        if c == 0 {
                            all_from_plane = false;
                            break;
                        }
                        actual_he += c;
                    }
                    all_from_plane && actual_he == expected_he
                }
        };

        if can_try_passive && options.winding_rule.apply(1.0) {
            let start_patches_len = patches.len();
            let mut all_faces_ok = true;
            for &nf_idx in on_plane {
                let nf = &norm_faces[nf_idx];
                if nf.orient_sign == 0 {
                    all_faces_ok = false;
                    break;
                }
                let orig_vids = &nf_outer_vids[nf_idx];
                let k = orig_vids.len();
                let mut distinct_alive = true;
                for i in 0..k {
                    let vi = orig_vids[i] as usize;
                    if !verts[vi].alive {
                        distinct_alive = false;
                        break;
                    }
                    for j in (i + 1)..k {
                        if orig_vids[i] == orig_vids[j] {
                            distinct_alive = false;
                            break;
                        }
                    }
                    if !distinct_alive {
                        break;
                    }
                }
                if !distinct_alive {
                    all_faces_ok = false;
                    break;
                }

                fast_dir_edges.clear();
                for i in 0..k {
                    let u = orig_vids[i];
                    let v = orig_vids[(i + 1) % k];
                    let (a, b, sign) = if u < v { (u, v, 1) } else { (v, u, -1) };
                    let mut matched_eid = None;
                    for &e_id in plane_edges {
                        let e = &edges[e_id];
                        if e.v0 == a && e.v1 == b && e.face_windings.contains(&(nf_idx, sign)) {
                            matched_eid = Some(e_id);
                            break;
                        }
                    }
                    if let Some(e_id) = matched_eid {
                        fast_dir_edges.push((e_id, sign));
                    } else {
                        all_faces_ok = false;
                        break;
                    }
                }
                if !all_faces_ok {
                    break;
                }

                if k == 3 {
                    let p0 = pl.project_2d(verts[orig_vids[0] as usize].rep);
                    let p1 = pl.project_2d(verts[orig_vids[1] as usize].rep);
                    let p2 = pl.project_2d(verts[orig_vids[2] as usize].rep);
                    let area = 0.5 * cross_2d(p0, p1, p2);
                    if area > pl.area_eps {
                        let sample_2d = Point2D {
                            x: (p0.x + p1.x + p2.x) * (1.0 / 3.0),
                            y: (p0.y + p1.y + p2.y) * (1.0 / 3.0),
                        };
                        let mut delta_w = vec![0i32; body_count];
                        delta_w[nf.body_index] = nf.orient_sign;
                        let surface_faces = if kinds[nf.body_index] == BodyKind::Surface {
                            vec![(nf_idx, nf.orient_sign)]
                        } else {
                            Vec::new()
                        };
                        patches.push(FacePatch3D {
                            plane_id: p_id,
                            merged_planes: vec![p_id],
                            directed_edges: fast_dir_edges.clone(),
                            outer_vids: orig_vids.clone(),
                            holes_vids: Vec::new(),
                            sample_2d,
                            area_2d: area,
                            delta_w,
                            surface_faces,
                            alive: true,
                        });
                    } else {
                        all_faces_ok = false;
                        break;
                    }
                } else {
                    let p0 = pl.project_2d(verts[orig_vids[0] as usize].rep);
                    let p1 = pl.project_2d(verts[orig_vids[1] as usize].rep);
                    let p2 = pl.project_2d(verts[orig_vids[2] as usize].rep);
                    let p3 = pl.project_2d(verts[orig_vids[3] as usize].rep);
                    let a012 = 0.5 * cross_2d(p0, p1, p2);
                    let a023 = 0.5 * cross_2d(p0, p2, p3);
                    let a013 = 0.5 * cross_2d(p0, p1, p3);
                    let a123 = 0.5 * cross_2d(p1, p2, p3);
                    let sample_and_area = if a012 > pl.area_eps && a023 > pl.area_eps {
                        let sample = if a012 >= a023 {
                            Point2D {
                                x: (p0.x + p1.x + p2.x) * (1.0 / 3.0),
                                y: (p0.y + p1.y + p2.y) * (1.0 / 3.0),
                            }
                        } else {
                            Point2D {
                                x: (p0.x + p2.x + p3.x) * (1.0 / 3.0),
                                y: (p0.y + p2.y + p3.y) * (1.0 / 3.0),
                            }
                        };
                        Some((sample, a012 + a023))
                    } else if a013 > pl.area_eps && a123 > pl.area_eps {
                        let sample = if a013 >= a123 {
                            Point2D {
                                x: (p0.x + p1.x + p3.x) * (1.0 / 3.0),
                                y: (p0.y + p1.y + p3.y) * (1.0 / 3.0),
                            }
                        } else {
                            Point2D {
                                x: (p1.x + p2.x + p3.x) * (1.0 / 3.0),
                                y: (p1.y + p2.y + p3.y) * (1.0 / 3.0),
                            }
                        };
                        Some((sample, a013 + a123))
                    } else {
                        None
                    };
                    if let Some((sample_2d, area)) = sample_and_area {
                        let mut delta_w = vec![0i32; body_count];
                        delta_w[nf.body_index] = nf.orient_sign;
                        let surface_faces = if kinds[nf.body_index] == BodyKind::Surface {
                            vec![(nf_idx, nf.orient_sign)]
                        } else {
                            Vec::new()
                        };
                        patches.push(FacePatch3D {
                            plane_id: p_id,
                            merged_planes: vec![p_id],
                            directed_edges: fast_dir_edges.clone(),
                            outer_vids: orig_vids.clone(),
                            holes_vids: Vec::new(),
                            sample_2d,
                            area_2d: area,
                            delta_w,
                            surface_faces,
                            alive: true,
                        });
                    } else {
                        all_faces_ok = false;
                        break;
                    }
                }
            }
            if all_faces_ok {
                continue;
            }
            patches.truncate(start_patches_len);
        }

        extract_plane_face_patches_3d(
            p_id,
            pl,
            plane_edges,
            on_plane,
            &norm_faces,
            &verts,
            &edges,
            kinds,
            options.winding_rule,
            &mut patches,
        );
    }

    Some(Arrangement3D {
        body_count,
        planes,
        norm_faces,
        faces_by_body,
        body_min,
        body_max,
        verts,
        edges,
        patches,
        center,
        diagonal,
        r0,
        body_closed,
        all_bodies_closed,
        solid_bodies_closed,
        body_kinds: kinds.to_vec(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{probe_block, probe_canopy};

    fn quad(pts: [[f64; 3]; 4]) -> Face3D {
        Face3D::from_outer(&pts)
    }

    fn build_default(bodies: &[&[Face3D]], kinds: &[BodyKind]) -> Arrangement3D {
        build(bodies, kinds, KernelOptions::default()).expect("non-empty input")
    }

    #[test]
    fn closed_solid_stays_closed_next_to_an_open_surface() {
        let block = probe_block();
        // The probe canopy crosses the block. The second canopy's low rim is exactly the top
        // edge y = 0, z = 3 of the block, so the two bodies share an input edge.
        let sharing_an_edge = vec![quad([
            [0.0, 0.0, 3.0],
            [10.0, 0.0, 3.0],
            [10.0, 10.0, 5.0],
            [0.0, 10.0, 5.0],
        ])];
        for canopy in [probe_canopy().faces, sharing_an_edge] {
            let arr = build_default(
                &[&canopy, &block.faces],
                &[BodyKind::Surface, BodyKind::Solid],
            );
            assert_eq!(arr.body_closed, vec![false, true]);
            assert!(!arr.all_bodies_closed);
            assert!(arr.solid_bodies_closed);
        }
    }

    #[test]
    fn two_closed_solids_sharing_an_edge_are_each_closed_but_not_all_closed() {
        // The strict all-bodies flag (read by Stage 4) still trips on shared input edges.
        let a = Solid3D::from_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let b = Solid3D::from_box([1.0, 1.0, 0.0], [2.0, 2.0, 1.0]);
        let arr = build_default(&[&a.faces, &b.faces], &[BodyKind::Solid, BodyKind::Solid]);
        assert_eq!(arr.body_closed, vec![true, true]);
        assert!(!arr.all_bodies_closed);
        assert!(!arr.solid_bodies_closed);
    }

    /// A tilted canopy over `[-1, 11]^2` on `z = 10 + slope (x - 5)`: it crosses the lid of the
    /// 10 x 10 x 10 block at x = 5, so for any slope > 0 half the block's top is under the canopy.
    fn tilted_canopy_over_the_lid(slope: f64) -> Surface3D {
        let z = |x: f64| 10.0 + slope * (x - 5.0);
        Surface3D::new(vec![quad([
            [-1.0, -1.0, z(-1.0)],
            [11.0, -1.0, z(11.0)],
            [11.0, 11.0, z(11.0)],
            [-1.0, 11.0, z(-1.0)],
        ])])
    }

    // Slope 4e-5: the normals agree to 1 - 8e-10 (inside the old angular cutoff), but the canopy is
    // 2e-4 off the lid at the panels, about 1e4 r0.
    const GLANCING_SLOPE: f64 = 4e-5;

    #[test]
    fn canopy_glancing_off_the_lid_by_more_than_r0_is_clipped_not_snapped() {
        let block = Solid3D::from_box([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let canopy = tilted_canopy_over_the_lid(GLANCING_SLOPE);
        let res = surface_clip::clip_surface_by_solid(&canopy, &block, KernelOptions::default());
        // Inside: x in [0, 5] x y in [0, 10] (z < 10 there). The slope stretches area by 1e-9.
        assert!(
            (res.inside.total_area - 50.0).abs() < 1e-6,
            "inside {} (on boundary {}, outside {})",
            res.inside.total_area,
            res.on_boundary.total_area,
            res.outside.total_area
        );
        assert!((res.outside.total_area - 94.0).abs() < 1e-6, "outside {}", res.outside.total_area);
        assert_eq!(res.on_boundary.total_area, 0.0);
    }

    #[test]
    fn canopy_glancing_off_the_lid_by_more_than_r0_splits_off_the_wedge_above_it() {
        let block = Solid3D::from_box([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let canopy = tilted_canopy_over_the_lid(GLANCING_SLOPE);
        let (front, back) =
            shell_clip::split_solid_by_shell(&block, &canopy, KernelOptions::default());
        // Front (above the canopy): the wedge over x in [0, 5], height slope (5 - x), depth 10.
        let wedge = GLANCING_SLOPE * 12.5 * 10.0;
        assert!(
            (front.result.total_volume - wedge).abs() < 1e-3 * wedge,
            "front {} vs wedge {}",
            front.result.total_volume,
            wedge
        );
        assert!((back.result.total_volume - (1000.0 - wedge)).abs() < 1e-9 * 1000.0);
        assert_eq!(front.result.unmatched_half_edge_count, 0);
        assert_eq!(back.result.unmatched_half_edge_count, 0);
    }

    #[test]
    fn small_face_inside_a_unit_box_keeps_its_area() {
        // A 3e-6 square: edges ~170 x the default r0 (1e-8 * diag), area 9e-12.
        let block = Solid3D::from_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let (x0, s) = (0.5, 3e-6);
        let face = quad([
            [x0, x0, 0.5],
            [x0 + s, x0, 0.5],
            [x0 + s, x0 + s, 0.5],
            [x0, x0 + s, 0.5],
        ]);
        let area = face.area();
        let res = surface_clip::clip_surface_by_solid(
            &Surface3D::new(vec![face]),
            &block,
            KernelOptions::default(),
        );
        let total = res.inside.total_area + res.outside.total_area + res.on_boundary.total_area;
        assert!((total - area).abs() <= 1e-9 * area, "total {total} vs {area}");
        assert!((res.inside.total_area - area).abs() <= 1e-9 * area, "inside {}", res.inside.total_area);
        let face_area: f64 = res.inside.faces.iter().map(|f| f.area()).sum();
        let tri_area: f64 = res
            .inside
            .triangles
            .iter()
            .map(|[a, b, c]| 0.5 * b.sub(*a).cross(c.sub(*a)).norm())
            .sum();
        assert!((face_area - area).abs() <= 1e-9 * area, "face area {face_area}");
        assert!((tri_area - area).abs() <= 1e-9 * area, "triangle area {tri_area}");
    }

    #[test]
    fn disjoint_closed_solids_are_all_closed() {
        let a = Solid3D::from_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let b = Solid3D::from_box([0.5, 0.5, 0.5], [2.0, 2.0, 2.0]);
        let arr = build_default(&[&a.faces, &b.faces], &[BodyKind::Solid, BodyKind::Solid]);
        assert_eq!(arr.body_closed, vec![true, true]);
        assert!(arr.all_bodies_closed);
        assert!(arr.solid_bodies_closed);
    }
}
