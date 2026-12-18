//! Shell clipping: cut a solid by an open shell (a canopy) into the part in front of the shell and
//! the part behind it.
//!
//! The solid and the shell go through the full cell pipeline ([`build_cell_complex_3d`]) as body 0
//! (`Solid`) and body 1 (`Surface`). Flap pruning trims the shell outside the solid; the radial sort
//! builds volume cells. Each cell is then labelled by the solid's winding (inside or not) and by the
//! shell side read from the shell patches that bound it.

use super::*;

/// A side of a shell: `Front` is where its face normals point, `Back` the other side. `Front`
/// orders before `Back`.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ShellSide {
    Front,
    Back,
}

/// One side of a solid cut by a shell.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ShellClipResult3D {
    /// Watertight: `unmatched_half_edge_count == 0` for a closed input solid.
    pub result: BRepResult3D,
    /// Shell area inside the solid that separates nothing: pieces with the same cell on both sides
    /// and pieces that end or float inside the solid. When non-zero, a `PartialCut` diagnostic
    /// carries the same area.
    pub uncut_shell_area: f64,
    pub diagnostics: Vec<Diagnostic>,
}

/// Cut `solid` by `shell` into `(front, back)`. Both come from the same cells, so they share their
/// cut faces exactly.
pub fn split_solid_by_shell(
    solid: &Solid3D,
    shell: &Surface3D,
    options: KernelOptions,
) -> (ShellClipResult3D, ShellClipResult3D) {
    split_solid_faces_by_shell(&solid.faces, &shell.faces, options)
}

const SOLID: usize = 0;
const SHELL: usize = 1;

/// [`split_solid_by_shell`] on face slices (lets the WASM layer skip a copy).
pub(crate) fn split_solid_faces_by_shell(
    solid: &[Face3D],
    shell: &[Face3D],
    options: KernelOptions,
) -> (ShellClipResult3D, ShellClipResult3D) {
    let Some(cells) = build_cell_complex_3d(
        &[solid, shell],
        &[BodyKind::Solid, BodyKind::Surface],
        options,
    ) else {
        return Default::default();
    };
    let mut labels = label_cells(&cells, options.winding_rule);
    attach_enclosed_cells(&cells, &mut labels, options);
    labels.diagnostics.extend(untouched_components(&cells, &labels, options));
    let side = |side: ShellSide| {
        let keep: Vec<bool> = labels
            .cell
            .iter()
            .map(|l| l.is_some_and(|l| l.inside && l.side == side))
            .collect();
        ShellClipResult3D {
            result: cells.extract(&keep, options),
            uncut_shell_area: labels.uncut.area,
            diagnostics: labels.diagnostics.clone(),
        }
    };
    (side(ShellSide::Front), side(ShellSide::Back))
}

/// What a volume cell is, relative to the solid and the shell.
#[derive(Copy, Clone, Debug, PartialEq)]
pub(crate) struct CellLabel {
    /// The solid's winding number passes the winding rule.
    pub(crate) inside: bool,
    pub(crate) side: ShellSide,
}

pub(crate) struct ShellLabels {
    /// Indexed like `CellComplex3D::cell_winding`: `Some` for labelled cell roots.
    pub(crate) cell: Vec<Option<CellLabel>>,
    /// Per cell root: the cell it is a hole in, when its boundary is a separate component nested
    /// inside that cell (a cavity's material side). Such a root takes the enclosing cell's side.
    pub(crate) enclosing: Vec<Option<usize>>,
    pub(crate) uncut: Uncut,
    /// Area-weighted side votes per cell: `[front, back]`.
    pub(crate) votes: Vec<[f64; 2]>,
    pub(crate) diagnostics: Vec<Diagnostic>,
}

/// Label every cell by the solid's winding and by the shell side read from the shell patches that
/// bound it.
///
/// A shell patch (`delta_w[SHELL] != 0`) whose two sides are different cells votes, weighted by
/// its area: its front coface (canonical `+N`) is on the shell's `Front` when the shell face agrees
/// with the canonical normal (`delta_w[SHELL] > 0`), else on its `Back`; the back coface gets the
/// other side. This holds for shell pieces merged into a solid face's patch too. A patch with the
/// same cell on both sides separated nothing: its area counts as uncut when that cell is inside.
pub(crate) fn label_cells(cells: &CellComplex3D, rule: WindingRule) -> ShellLabels {
    let num_cf = cells.cell_winding.len();
    let mut votes: Vec<[f64; 2]> = vec![[0.0; 2]; num_cf]; // [front, back]
    // The patches behind each vote, for MisorientedShell sources.
    let mut voters: Vec<[Vec<usize>; 2]> = vec![[Vec::new(), Vec::new()]; num_cf];
    let mut diagnostics = Vec::new();
    let inside = |cf: usize| {
        cells.cell_winding[cf]
            .as_ref()
            .is_some_and(|w| rule.apply(w[SOLID]))
    };
    let mut uncut = Uncut::default();
    for (f_idx, patch) in cells.patches.iter().enumerate() {
        // Check `alive` first: Stage 3b-0 leaves merged-away patches dead with an empty `delta_w`.
        if !patch.alive {
            continue;
        }
        let ds = patch.delta_w[SHELL];
        if ds == 0 {
            continue;
        }
        let (r_front, r_back) = cells.patch_cells[f_idx];
        // A collapsed patch still votes, with the area of a snap-radius square.
        let area = patch.area_2d.max(cells.r0 * cells.r0);
        if r_front == r_back {
            if inside(r_front) {
                uncut.add(cells, f_idx);
            }
            continue;
        }
        let (front_side, back_side) = if ds > 0 { (0, 1) } else { (1, 0) };
        votes[r_front][front_side] += area;
        votes[r_back][back_side] += area;
        voters[r_front][front_side].push(f_idx);
        voters[r_back][back_side].push(f_idx);
    }

    let cell = (0..num_cf)
        .map(|cf| {
            cells.cell_winding[cf].as_ref()?;
            let [front, back] = votes[cf];
            if front > 0.0 && back > 0.0 {
                diagnostics.push(misoriented_shell(cells, &voters[cf], front, back));
            }
            // front == back == 0: no shell patch bounds the cell. It stays on Back (see
            // `untouched_components`).
            let side = if front > back {
                ShellSide::Front
            } else {
                ShellSide::Back
            };
            Some(CellLabel {
                inside: inside(cf),
                side,
            })
        })
        .collect();

    // Shell pieces that end inside the solid were removed by flap pruning: they bound no cell.
    for &f_idx in &cells.pruned {
        let patch = &cells.patches[f_idx];
        if patch.delta_w[SHELL] != 0
            && patch.delta_w[SOLID] == 0
            && rule.apply(solid_winding_at_patch(cells, f_idx).round())
        {
            uncut.add(cells, f_idx);
        }
    }

    if uncut.area > 0.0 {
        diagnostics.push(Diagnostic {
            code: DiagnosticCode::PartialCut,
            sources: uncut.sources.iter().copied().collect(),
            measure: Some(uncut.area),
        });
    }
    ShellLabels {
        enclosing: vec![None; num_cf],
        cell,
        uncut,
        votes,
        diagnostics,
    }
}

/// Give each cell root that no shell patch bounds, and whose boundary is a separate component
/// nested in another cell (the material around a cavity), the side of that enclosing cell.
///
/// Such a root is the unbounded side of its own boundary component, so on its own it has a
/// negative volume. The radial sort cannot connect it to the cell around it; this finds that cell
/// as the smallest bounded cell with the same windings that contains a point just off the
/// component, on the root's side.
fn attach_enclosed_cells(cells: &CellComplex3D, labels: &mut ShellLabels, options: KernelOptions) {
    let n = labels.cell.len();
    let unvoted: Vec<usize> = (0..n)
        .filter(|&cf| labels.cell[cf].is_some_and(|l| l.inside) && labels.votes[cf] == [0.0, 0.0])
        .collect();
    if unvoted.is_empty() {
        return;
    }
    let extract_one = |cf: usize| {
        let mut keep = vec![false; n];
        keep[cf] = true;
        cells.extract(&keep, options)
    };
    // Bounded candidate cells, extracted lazily: (cell, solid, volume).
    let mut bounded: Option<Vec<(usize, Solid3D, f64)>> = None;
    for cf in unvoted {
        if extract_one(cf).total_volume >= 0.0 {
            continue; // A bounded cell: a component of its own.
        }
        let Some(p) = point_beside_cell(cells, cf) else { continue };
        let bounded = bounded.get_or_insert_with(|| {
            (0..n)
                .filter(|&c| labels.cell[c].is_some())
                .filter_map(|c| {
                    let r = extract_one(c);
                    (r.total_volume > 0.0).then_some((c, r.solid, r.total_volume))
                })
                .collect()
        });
        let enclosing = bounded
            .iter()
            .filter(|(c, _, _)| *c != cf && cells.cell_winding[*c] == cells.cell_winding[cf])
            .filter(|(_, solid, _)| solid_winding_number(p, solid).round() != 0.0)
            .min_by(|a, b| a.2.total_cmp(&b.2));
        if let Some(&(c, _, _)) = enclosing {
            labels.enclosing[cf] = Some(c);
            let side = labels.cell[c].map_or(ShellSide::Back, |l| l.side);
            if let Some(l) = labels.cell[cf].as_mut() {
                l.side = side;
            }
        }
    }
}

/// A world point just off one of the patches bounding cell `cf`, on the cell's side.
fn point_beside_cell(cells: &CellComplex3D, cf: usize) -> Option<Point3D> {
    let (f_idx, front) = cells.patches.iter().enumerate().find_map(|(f, patch)| {
        let (r_front, r_back) = cells.patch_cells[f];
        (patch.alive && r_front != r_back && (r_front == cf || r_back == cf))
            .then_some((f, r_front == cf))
    })?;
    let patch = &cells.patches[f_idx];
    let plane = &cells.planes[patch.plane_id];
    let offset = 0.5 * cells.r0 * if front { 1.0 } else { -1.0 };
    Some(
        plane
            .unproject_3d(patch.sample_2d.x, patch.sample_2d.y)
            .add(plane.normal.scale(offset))
            .add(cells.center),
    )
}

/// Shell patches inside the solid that separate nothing.
#[derive(Default)]
pub(crate) struct Uncut {
    pub(crate) area: f64,
    sources: std::collections::BTreeSet<SourceRef>,
    /// Where each uncut patch is.
    at: Vec<UncutAt>,
}

/// Where an uncut shell patch is.
#[derive(Copy, Clone, Debug, PartialEq)]
enum UncutAt {
    /// The cell it lies in (on both sides), when it is still alive.
    Cell(usize),
    /// Its sample point in world coordinates, when flap pruning removed it.
    Point(Point3D),
}

impl Uncut {
    fn add(&mut self, cells: &CellComplex3D, f_idx: usize) {
        let patch = &cells.patches[f_idx];
        self.area += patch.area_2d;
        self.at.push(if patch.alive {
            UncutAt::Cell(cells.patch_cells[f_idx].0)
        } else {
            // The complex is centred on `center`; extracted solids are not.
            UncutAt::Point(
                cells.planes[patch.plane_id]
                    .unproject_3d(patch.sample_2d.x, patch.sample_2d.y)
                    .add(cells.center),
            )
        });
        for &(nf, _) in &patch.surface_faces {
            self.sources.insert(cells.norm_faces[nf].source_ref());
        }
    }
}

/// One `UntouchedComponent` per inside cell that no shell piece touches: no shell patch bounds it
/// and no uncut shell piece lies in it.
fn untouched_components(
    cells: &CellComplex3D,
    labels: &ShellLabels,
    options: KernelOptions,
) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    for (cf, label) in labels.cell.iter().enumerate() {
        if !label.is_some_and(|l| l.inside)
            || labels.votes[cf] != [0.0, 0.0]
            || labels.enclosing[cf].is_some()
        {
            continue;
        }
        if labels.uncut.at.contains(&UncutAt::Cell(cf)) {
            continue;
        }
        // The cell with the cavities nested in it.
        let keep: Vec<bool> = (0..labels.cell.len())
            .map(|c| c == cf || labels.enclosing[c] == Some(cf))
            .collect();
        let cell = cells.extract(&keep, options);
        let holds_uncut_piece = labels.uncut.at.iter().any(|&at| match at {
            UncutAt::Point(p) => solid_winding_number(p, &cell.solid).round() != 0.0,
            UncutAt::Cell(_) => false,
        });
        if holds_uncut_piece {
            continue;
        }
        out.push(Diagnostic {
            code: DiagnosticCode::UntouchedComponent,
            sources: cell_solid_faces(cells, cf),
            measure: Some(cell.total_volume),
        });
    }
    out
}

/// The solid's input faces that bound cell `cf`, sorted.
fn cell_solid_faces(cells: &CellComplex3D, cf: usize) -> Vec<SourceRef> {
    let mut faces = std::collections::BTreeSet::new();
    for (f_idx, patch) in cells.patches.iter().enumerate() {
        let (r_front, r_back) = cells.patch_cells[f_idx];
        if !patch.alive || patch.delta_w[SOLID] == 0 || (r_front != cf && r_back != cf) {
            continue;
        }
        for nf in &cells.norm_faces {
            if nf.body_index == SOLID
                && nf.plane_id == patch.plane_id
                && loops_winding_2d(patch.sample_2d, &nf.loops_2d) != 0
            {
                faces.insert(nf.source_ref());
            }
        }
    }
    faces.into_iter().collect()
}

/// The solid's (unrounded) winding number at a patch's sample point.
fn solid_winding_at_patch(cells: &CellComplex3D, f_idx: usize) -> f64 {
    let patch = &cells.patches[f_idx];
    let sample = cells.planes[patch.plane_id].unproject_3d(patch.sample_2d.x, patch.sample_2d.y);
    let solid = cells.norm_faces.iter().filter(|nf| nf.body_index == SOLID);
    winding_at(sample, solid, &cells.planes, &patch.merged_planes)
}

/// A cell whose bounding shell patches vote for both sides. `voters` are the `[front, back]`
/// voting patches; the side with less area loses (ties go to Back, as in [`label_cells`]), and
/// its faces are listed first.
fn misoriented_shell(
    cells: &CellComplex3D,
    voters: &[Vec<usize>; 2],
    front: f64,
    back: f64,
) -> Diagnostic {
    let (loser, winner, measure) = if front > back {
        (&voters[1], &voters[0], back)
    } else {
        (&voters[0], &voters[1], front)
    };
    let mut sources: Vec<SourceRef> = Vec::new();
    for side in [loser, winner] {
        let mut faces: Vec<SourceRef> = side
            .iter()
            .flat_map(|&p| &cells.patches[p].surface_faces)
            .map(|&(nf, _)| &cells.norm_faces[nf])
            .filter(|nf| nf.body_index == SHELL)
            .map(NormalizedInputFace::source_ref)
            .collect();
        faces.sort();
        faces.dedup();
        faces.retain(|f| !sources.contains(f));
        sources.extend(faces);
    }
    Diagnostic {
        code: DiagnosticCode::MisorientedShell,
        sources,
        measure: Some(measure),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{
        probe_block, probe_canopy, reversed, sweep_up, tent_canopy, tilted_quad,
    };

    /// L-shaped block, 4 high: footprint area 64, volume 256.
    fn l_block() -> Solid3D {
        Solid3D::from_extruded_polygon(
            &[[0.0, 0.0], [10.0, 0.0], [10.0, 4.0], [4.0, 4.0], [4.0, 10.0], [0.0, 10.0]],
            &[],
            0.0,
            4.0,
        )
    }

    fn assert_close(actual: f64, expected: f64, tol: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= tol,
            "{what}: {actual} vs expected {expected}"
        );
    }

    #[test]
    fn probe_canopy_splits_the_block_into_two_watertight_halves() {
        let (front, back) =
            split_solid_by_shell(&probe_block(), &probe_canopy(), KernelOptions::default());
        assert_close(front.result.total_volume, 250.0 / 7.0, 1e-9, "front volume");
        assert_close(back.result.total_volume, 1850.0 / 7.0, 1e-9, "back volume");
        assert_close(
            front.result.total_volume + back.result.total_volume,
            300.0,
            1e-9,
            "volume sum",
        );
        for half in [&front, &back] {
            assert_eq!(half.result.unmatched_half_edge_count, 0);
            assert_close(half.uncut_shell_area, 0.0, 0.0, "uncut shell area");
            assert!(half.diagnostics.is_empty());
        }
    }

    #[test]
    fn halves_share_their_cut_and_do_not_overlap() {
        let opts = KernelOptions::default();
        let (front, back) = split_solid_by_shell(&probe_block(), &probe_canopy(), opts);
        let overlap = intersect_3d(&front.result.solid, &back.result.solid, opts);
        assert_close(overlap.total_volume, 0.0, 1e-9, "intersect(front, back) volume");
        // Gluing the halves back gives the block.
        let glued = union_3d(&front.result.solid, &back.result.solid, opts);
        assert_close(glued.total_volume, 300.0, 1e-9, "union volume");
        assert_eq!(glued.unmatched_half_edge_count, 0);
    }

    #[test]
    fn flipping_the_shell_swaps_the_sides() {
        let opts = KernelOptions::default();
        let canopy = probe_canopy();
        let flipped = Surface3D::new(canopy.faces.iter().map(reversed).collect());
        let (front, _) = split_solid_by_shell(&probe_block(), &flipped, opts);
        assert_close(front.result.total_volume, 1850.0 / 7.0, 1e-9, "flipped front");
    }

    fn assert_matches_sweep(block: &Solid3D, canopy: &Surface3D, what: &str) {
        let opts = KernelOptions::default();
        let (front, back) = split_solid_by_shell(block, canopy, opts);
        let sweep = sweep_up(canopy, 20.0);
        let below = difference_3d(block, &sweep, opts);
        let above = intersect_3d(block, &sweep, opts);
        assert!(below.total_volume > 1.0 && above.total_volume > 1.0, "{what}: degenerate case");
        assert_close(back.result.total_volume, below.total_volume, 1e-9, what);
        assert_close(front.result.total_volume, above.total_volume, 1e-9, what);
        assert_close(front.result.total_surface_area, above.total_surface_area, 1e-9, what);
        assert_close(back.result.total_surface_area, below.total_surface_area, 1e-9, what);
        assert_eq!(front.result.unmatched_half_edge_count, 0, "{what}");
        assert_eq!(back.result.unmatched_half_edge_count, 0, "{what}");
    }

    fn block_solid(height: f64) -> Solid3D {
        Solid3D::from_box([0.0, 0.0, 0.0], [10.0, 10.0, height])
    }

    fn codes(d: &[Diagnostic]) -> Vec<DiagnosticCode> {
        d.iter().map(|d| d.code).collect()
    }

    #[test]
    fn mixed_face_winding_is_reported_as_a_misoriented_shell() {
        // Tent whose crest clears the lid: the space under it is one cell bounded by both
        // faces. Flipping the right face makes the two faces disagree about that cell. The block
        // stops at x = 9, so the flipped face bounds less of the cell and loses the vote.
        let mut canopy = tent_canopy(3.0, 5.5);
        canopy.faces[1] = reversed(&canopy.faces[1]);
        let block = Solid3D::from_box([0.0, 0.0, 0.0], [9.0, 10.0, 4.0]);
        let (front, back) = split_solid_by_shell(&block, &canopy, KernelOptions::default());
        for half in [&front, &back] {
            let mis: Vec<&Diagnostic> = half
                .diagnostics
                .iter()
                .filter(|d| d.code == DiagnosticCode::MisorientedShell)
                .collect();
            assert_eq!(mis.len(), 1, "{:?}", half.diagnostics);
            // The losing (flipped) face first.
            let faces: Vec<u32> = mis[0].sources.iter().map(|s| s.face).collect();
            assert_eq!(faces, vec![1, 0]);
            assert!(mis[0].sources.iter().all(|s| s.body == SHELL as u32));
            assert!(mis[0].measure.is_some_and(|m| m > 0.0));
            assert_eq!(half.result.unmatched_half_edge_count, 0);
        }
        // Still a partition of the block.
        assert_close(
            front.result.total_volume + back.result.total_volume,
            360.0,
            1e-9,
            "volume sum",
        );
    }

    #[test]
    fn a_consistently_oriented_tent_has_no_diagnostics() {
        let (front, back) =
            split_solid_by_shell(&block_solid(4.0), &tent_canopy(3.0, 5.5), KernelOptions::default());
        assert!(front.diagnostics.is_empty() && back.diagnostics.is_empty());
    }

    /// A flat canopy on the block's lid plane z = 3, overhanging on all sides. Normal up.
    fn lid_canopy() -> Surface3D {
        Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, 3.0, 0.0)])
    }

    #[test]
    fn a_canopy_lying_on_the_lid_puts_the_block_on_back() {
        let (front, back) =
            split_solid_by_shell(&probe_block(), &lid_canopy(), KernelOptions::default());
        assert_close(back.result.total_volume, 300.0, 1e-9, "back volume");
        assert_close(front.result.total_volume, 0.0, 0.0, "front volume");
        assert_eq!(back.result.unmatched_half_edge_count, 0);
        assert!(back.diagnostics.is_empty(), "{:?}", back.diagnostics);
        // Pointing the canopy down puts the block in front of it.
        let down = Surface3D::new(lid_canopy().faces.iter().map(reversed).collect());
        let (front, back) = split_solid_by_shell(&probe_block(), &down, KernelOptions::default());
        assert_close(front.result.total_volume, 300.0, 1e-9, "front volume (canopy down)");
        assert_close(back.result.total_volume, 0.0, 0.0, "back volume (canopy down)");
    }

    #[test]
    fn a_canopy_partly_on_the_lid_agrees_with_its_sloped_part() {
        // Slope z = 2 + (x + 1) / 5 from x = -1 up to the lid at x = 4, then flat on the
        // lid to x = 11. The wedge above the slope inside the block is 1.6 * 10 = 16.
        let canopy = Surface3D::new(vec![
            Face3D::from_outer(&[
                [-1.0, -1.0, 2.0],
                [4.0, -1.0, 3.0],
                [4.0, 11.0, 3.0],
                [-1.0, 11.0, 2.0],
            ]),
            Face3D::from_outer(&[
                [4.0, -1.0, 3.0],
                [11.0, -1.0, 3.0],
                [11.0, 11.0, 3.0],
                [4.0, 11.0, 3.0],
            ]),
        ]);
        let (front, back) = split_solid_by_shell(&probe_block(), &canopy, KernelOptions::default());
        assert_close(front.result.total_volume, 16.0, 1e-9, "front volume");
        assert_close(back.result.total_volume, 284.0, 1e-9, "back volume");
        for half in [&front, &back] {
            assert_eq!(half.result.unmatched_half_edge_count, 0);
            assert!(half.diagnostics.is_empty(), "{:?}", half.diagnostics);
        }
    }

    /// A low tent (rims 2, crest 3, inside a block 4 high) whose two faces stop `gap / 2` short
    /// of the crest line x = 5.
    fn tent_with_crest_gap(gap: f64) -> Surface3D {
        let (xl, xr) = (5.0 - gap / 2.0, 5.0 + gap / 2.0);
        let zl = 2.0 + (xl + 1.0) / 6.0;
        let zr = 2.0 + (11.0 - xr) / 6.0;
        Surface3D::new(vec![
            Face3D::from_outer(&[
                [-1.0, -1.0, 2.0],
                [xl, -1.0, zl],
                [xl, 11.0, zl],
                [-1.0, 11.0, 2.0],
            ]),
            Face3D::from_outer(&[
                [xr, -1.0, zr],
                [11.0, -1.0, 2.0],
                [11.0, 11.0, 2.0],
                [xr, 11.0, zr],
            ]),
        ])
    }

    #[test]
    fn shell_faces_that_do_not_meet_cut_nothing() {
        let (front, back) =
            split_solid_by_shell(&block_solid(4.0), &tent_with_crest_gap(0.1), KernelOptions::default());
        // No cut through the gap: the block comes back whole on Back, with a PartialCut.
        assert_close(back.result.total_volume, 400.0, 1e-9, "back volume");
        assert_close(front.result.total_volume, 0.0, 0.0, "front volume");
        assert_eq!(back.result.unmatched_half_edge_count, 0);
        for half in [&front, &back] {
            assert_eq!(codes(&half.diagnostics), vec![DiagnosticCode::PartialCut]);
        }
    }

    #[test]
    fn a_closed_tent_inside_the_block_cuts_it() {
        let (front, back) =
            split_solid_by_shell(&block_solid(4.0), &tent_with_crest_gap(0.0), KernelOptions::default());
        assert!(front.result.total_volume > 1.0 && back.result.total_volume > 1.0);
        assert_close(front.result.total_volume + back.result.total_volume, 400.0, 1e-9, "sum");
        assert!(back.diagnostics.is_empty(), "{:?}", back.diagnostics);
    }

    #[test]
    fn a_gap_within_the_snap_tolerance_is_closed() {
        let opts = KernelOptions { snap_tolerance: Some(1e-3), ..KernelOptions::default() };
        let (front, back) = split_solid_by_shell(&block_solid(4.0), &tent_with_crest_gap(5e-4), opts);
        assert!(front.result.total_volume > 1.0 && back.result.total_volume > 1.0);
        assert!(back.diagnostics.is_empty(), "{:?}", back.diagnostics);
    }

    #[test]
    fn a_gap_just_wider_than_the_snap_tolerance_cuts_nothing() {
        // 0.0025 is more than r0 = 0.001, so the faces are not joined and the canopy cuts nothing.
        let opts = KernelOptions { snap_tolerance: Some(1e-3), ..KernelOptions::default() };
        let (front, back) = split_solid_by_shell(&block_solid(4.0), &tent_with_crest_gap(0.0025), opts);
        assert_close(front.result.total_volume, 0.0, 0.0, "front volume");
        assert_close(back.result.total_volume, 400.0, 1e-9, "back volume");
    }

    #[test]
    fn overlapping_coplanar_canopy_faces_cut_cleanly() {
        let canopy = Surface3D::new(vec![
            tilted_quad(-1.0, 5.05, -1.0, 11.0, 2.0, 0.0),
            tilted_quad(4.95, 11.0, -1.0, 11.0, 2.0, 0.0),
        ]);
        let (front, back) = split_solid_by_shell(&block_solid(4.0), &canopy, KernelOptions::default());
        assert_close(front.result.total_volume, 200.0, 1e-9, "front volume");
        assert_close(back.result.total_volume, 200.0, 1e-9, "back volume");
        for half in [&front, &back] {
            assert_eq!(half.result.unmatched_half_edge_count, 0);
            assert!(half.diagnostics.is_empty(), "{:?}", half.diagnostics);
        }
    }

    #[test]
    fn surface_clipping_ignores_shell_orientation() {
        // The misoriented tent of the MisorientedShell test, through clip_surface: same pieces
        // as the consistent tent (areas, counts, sources) and no diagnostics.
        let opts = KernelOptions::default();
        let block = Solid3D::from_box([0.0, 0.0, 0.0], [9.0, 10.0, 4.0]);
        let good = tent_canopy(3.0, 5.5);
        let mut mixed = good.clone();
        mixed.faces[1] = reversed(&mixed.faces[1]);
        let a = clip_surface_by_solid(&good, &block, opts);
        let b = clip_surface_by_solid(&mixed, &block, opts);
        assert!(b.diagnostics.is_empty(), "{:?}", b.diagnostics);
        for (pa, pb, what) in [
            (&a.inside, &b.inside, "inside"),
            (&a.outside, &b.outside, "outside"),
            (&a.on_boundary, &b.on_boundary, "on boundary"),
        ] {
            assert_close(pb.total_area, pa.total_area, 1e-9, what);
            assert_eq!(pb.faces.len(), pa.faces.len(), "{what}");
            assert_eq!(pb.source, pa.source, "{what}");
        }
        assert!(a.inside.total_area > 1.0);
        // The gap tent too: clip_surface reports nothing shell-specific.
        let gap = clip_surface_by_solid(&tent_with_crest_gap(0.1), &block_solid(4.0), opts);
        assert!(gap.diagnostics.is_empty(), "{:?}", gap.diagnostics);
    }

    #[test]
    fn matches_the_sweep_cross_check() {
        assert_matches_sweep(&probe_block(), &probe_canopy(), "probe tilted");
        assert_matches_sweep(&l_block(), &tent_canopy(3.0, 5.5), "tent over L block");
    }

    fn partial_cut_measure(r: &ShellClipResult3D) -> Option<f64> {
        let d: Vec<&Diagnostic> =
            r.diagnostics.iter().filter(|d| d.code == DiagnosticCode::PartialCut).collect();
        assert!(d.len() <= 1, "one PartialCut at most: {:?}", r.diagnostics);
        d.first().map(|d| d.measure.expect("PartialCut carries an area"))
    }

    #[test]
    fn a_shell_inside_the_block_that_separates_nothing_leaves_it_whole_with_partial_cut() {
        let shell = Surface3D::new(vec![tilted_quad(2.0, 8.0, 2.0, 8.0, 1.5, 0.0)]);
        let (front, back) = split_solid_by_shell(&probe_block(), &shell, KernelOptions::default());
        assert_close(front.result.total_volume, 0.0, 0.0, "front volume");
        assert_close(back.result.total_volume, 300.0, 1e-9, "back volume");
        assert_eq!(back.result.unmatched_half_edge_count, 0);
        for half in [&front, &back] {
            assert_close(half.uncut_shell_area, 36.0, 1e-9, "uncut shell area");
            assert_close(partial_cut_measure(half).unwrap(), 36.0, 1e-9, "PartialCut area");
            assert_eq!(half.diagnostics.len(), 1, "{:?}", half.diagnostics);
            assert_eq!(half.diagnostics[0].sources, vec![SourceRef { body: 1, face: 0 }]);
        }
    }

    #[test]
    fn a_canopy_with_a_piece_ending_mid_block_cuts_only_where_it_separates() {
        // The probe canopy cuts the block; a tent-end panel hangs from it into the block down to
        // z = 1 (x in [2, 6], y = 5) and separates nothing. A shelf enters through the panel x = 0
        // at z = 1 and ends at x = 4.
        let z = |x: f64| 2.0 + 0.14 * x;
        let mut shell = probe_canopy();
        shell.faces.push(Face3D::from_outer(&[
            [2.0, 5.0, 1.0],
            [6.0, 5.0, 1.0],
            [6.0, 5.0, z(6.0)],
            [2.0, 5.0, z(2.0)],
        ]));
        shell.faces.push(tilted_quad(-1.0, 4.0, -1.0, 11.0, 1.0, 0.0));
        // Hanging panel: integral of (1 + 0.14 x) over [2, 6] = 6.24; shelf inside: 4 x 10.
        let pruned = 6.24 + 40.0;
        let (front, back) = split_solid_by_shell(&probe_block(), &shell, KernelOptions::default());
        assert_close(front.result.total_volume, 250.0 / 7.0, 1e-9, "front volume");
        assert_close(back.result.total_volume, 1850.0 / 7.0, 1e-9, "back volume");
        for half in [&front, &back] {
            assert_eq!(half.result.unmatched_half_edge_count, 0);
            assert_close(half.uncut_shell_area, pruned, 1e-9, "uncut shell area");
            assert_close(partial_cut_measure(half).unwrap(), pruned, 1e-9, "PartialCut area");
            let mut faces: Vec<u32> =
                half.diagnostics[0].sources.iter().map(|s| s.face).collect();
            faces.dedup();
            assert_eq!(faces, vec![1, 2], "PartialCut sources: the hanging panel and the shelf");
        }
    }

    #[test]
    fn a_solid_component_the_shell_never_reaches_stays_whole_on_back() {
        let opts = KernelOptions::default();
        let mut solid = probe_block();
        let far_box = Solid3D::from_box([20.0, 0.0, 0.0], [30.0, 10.0, 4.0]);
        solid.faces.extend(far_box.faces.iter().cloned());
        let (front, back) = split_solid_by_shell(&solid, &probe_canopy(), opts);
        assert_close(front.result.total_volume, 250.0 / 7.0, 1e-9, "front volume");
        assert_close(back.result.total_volume, 1850.0 / 7.0 + 400.0, 1e-9, "back volume");
        for half in [&front, &back] {
            assert_eq!(half.result.unmatched_half_edge_count, 0);
            assert_close(half.uncut_shell_area, 0.0, 0.0, "uncut shell area");
            assert_eq!(half.diagnostics.len(), 1, "{:?}", half.diagnostics);
            let d = &half.diagnostics[0];
            assert_eq!(d.code, DiagnosticCode::UntouchedComponent);
            assert_close(d.measure.unwrap(), 400.0, 1e-9, "UntouchedComponent volume");
            // The far box's six faces come after the block's six.
            let faces: Vec<SourceRef> = (6..12).map(|face| SourceRef { body: 0, face }).collect();
            assert_eq!(d.sources, faces);
        }
    }

    /// A 10 x 10 x 10 box with a 2 x 2 x 2 cavity at `[4, 6] x [4, 6] x [z0, z0 + 2]`.
    fn box_with_cavity(z0: f64) -> Solid3D {
        let mut solid = Solid3D::from_box([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let cavity = Solid3D::from_box([4.0, 4.0, z0], [6.0, 6.0, z0 + 2.0]);
        solid.faces.extend(cavity.faces.iter().map(reversed));
        solid
    }

    #[test]
    fn a_cavity_the_shell_does_not_touch_goes_with_the_material_around_it() {
        let opts = KernelOptions::default();
        // Flat shell at z = 5, normal up: the cavity (z in [7, 9]) is on Front.
        let shell = Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, 5.0, 0.0)]);
        let (front, back) = split_solid_by_shell(&box_with_cavity(7.0), &shell, opts);
        assert_close(front.result.total_volume, 492.0, 1e-9, "front volume");
        assert_close(back.result.total_volume, 500.0, 1e-9, "back volume");
        // A cavity below the cut goes with Back.
        let (front2, back2) = split_solid_by_shell(&box_with_cavity(1.0), &shell, opts);
        assert_close(front2.result.total_volume, 500.0, 1e-9, "front volume (cavity below)");
        assert_close(back2.result.total_volume, 492.0, 1e-9, "back volume (cavity below)");
        for half in [&front, &back, &front2, &back2] {
            assert_eq!(half.result.unmatched_half_edge_count, 0);
            assert!(half.diagnostics.is_empty(), "{:?}", half.diagnostics);
        }
        // A box the shell never reaches, with a cavity: one UntouchedComponent of its material.
        let mut solid = box_with_cavity(7.0);
        let far = Solid3D::from_box([20.0, 0.0, 0.0], [24.0, 4.0, 4.0]);
        let far_cavity = Solid3D::from_box([21.0, 1.0, 1.0], [22.0, 2.0, 2.0]);
        solid.faces.extend(far.faces.iter().cloned());
        solid.faces.extend(far_cavity.faces.iter().map(reversed));
        let (front, back) = split_solid_by_shell(&solid, &shell, opts);
        assert_close(front.result.total_volume, 492.0, 1e-9, "front volume (far box)");
        assert_close(back.result.total_volume, 500.0 + 63.0, 1e-9, "back volume (far box)");
        let untouched: Vec<f64> = back
            .diagnostics
            .iter()
            .filter(|d| d.code == DiagnosticCode::UntouchedComponent)
            .map(|d| d.measure.unwrap())
            .collect();
        assert_eq!(untouched.len(), 1, "{:?}", back.diagnostics);
        assert_close(untouched[0], 63.0, 1e-9, "UntouchedComponent volume");
    }

    /// Connected pieces of a solid (faces linked by shared vertices).
    fn component_count(solid: &Solid3D) -> usize {
        let key = |p: &Point3D| {
            ((p.x * 1e6).round() as i64, (p.y * 1e6).round() as i64, (p.z * 1e6).round() as i64)
        };
        let n = solid.faces.len();
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(parent: &mut [usize], i: usize) -> usize {
            if parent[i] != i {
                parent[i] = find(parent, parent[i]);
            }
            parent[i]
        }
        let mut owner = std::collections::HashMap::new();
        for (i, f) in solid.faces.iter().enumerate() {
            for p in f.outer.iter().chain(f.holes.iter().flatten()) {
                let j = *owner.entry(key(p)).or_insert(i);
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                parent[a] = b;
            }
        }
        (0..n).filter(|&i| find(&mut parent, i) == i).count()
    }

    #[test]
    fn a_folded_canopy_crossing_a_tall_block_several_times_decides_each_cell() {
        // A zigzag over x, normals up: it dips below the bottom at x = 2 and x = 8 and rises above
        // the lid (z = 4) at x = 5, so it crosses the block four times.
        let profile = [(-1.0, 2.0), (2.0, -1.0), (5.0, 5.0), (8.0, -1.0), (11.0, 2.0)];
        let shell = Surface3D::new(
            profile
                .windows(2)
                .map(|w| {
                    let ((x0, z0), (x1, z1)) = (w[0], w[1]);
                    Face3D::from_outer(&[[x0, -1.0, z0], [x1, -1.0, z1], [x1, 11.0, z1], [x0, 11.0, z0]])
                })
                .collect(),
        );
        let block = Solid3D::from_box([0.0, 0.0, 0.0], [10.0, 10.0, 4.0]);
        let (front, back) = split_solid_by_shell(&block, &shell, KernelOptions::default());
        // Above: two pockets left and right of the peak. Below: the peak's inside, plus the
        // corners at x = 0 and x = 10 under the rims.
        assert_eq!(component_count(&front.result.solid), 2, "front cells");
        assert_eq!(component_count(&back.result.solid), 3, "back cells");
        assert_close(front.result.total_volume + back.result.total_volume, 400.0, 1e-9, "sum");
        assert!(front.diagnostics.is_empty() && back.diagnostics.is_empty());
        assert_matches_sweep(&block, &shell, "zigzag over a tall block");
    }
}
