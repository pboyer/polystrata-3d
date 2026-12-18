//! Fixtures shared by the unit tests of the clip operations (test-only).

use super::*;

/// The probe block: a 10 x 10 x 3 box.
pub(crate) fn probe_block() -> Solid3D {
    Solid3D::from_box([0.0, 0.0, 0.0], [10.0, 10.0, 3.0])
}

/// A planar quad over `[x0,x1] x [y0,y1]` on the plane `z = z0 + slope * x`, normal facing up.
pub(crate) fn tilted_quad(x0: f64, x1: f64, y0: f64, y1: f64, z0: f64, slope: f64) -> Face3D {
    let z = |x: f64| z0 + slope * x;
    Face3D::from_outer(&[
        [x0, y0, z(x0)],
        [x1, y0, z(x1)],
        [x1, y1, z(x1)],
        [x0, y1, z(x0)],
    ])
}

/// The probe canopy: the plane `z = 2 + 0.14 x`, overhanging the block by 1 on every side, normal
/// up. It enters the block through the panel x = 0 and leaves through the lid at x = 50/7.
pub(crate) fn probe_canopy() -> Surface3D {
    Surface3D::new(vec![tilted_quad(-1.0, 11.0, -1.0, 11.0, 2.0, 0.14)])
}

/// A tent over `[-1, 11]^2`: crest along y at x = 5, height `crest`, rims `rim` at x = -1 and
/// x = 11. Normals up.
pub(crate) fn tent_canopy(rim: f64, crest: f64) -> Surface3D {
    Surface3D::new(vec![
        Face3D::from_outer(&[
            [-1.0, -1.0, rim],
            [5.0, -1.0, crest],
            [5.0, 11.0, crest],
            [-1.0, 11.0, rim],
        ]),
        Face3D::from_outer(&[
            [5.0, -1.0, crest],
            [11.0, -1.0, rim],
            [11.0, 11.0, rim],
            [5.0, 11.0, crest],
        ]),
    ])
}

/// `face` (outer loop only) with its loop reversed: same place, opposite normal.
pub(crate) fn reversed(face: &Face3D) -> Face3D {
    let rev: Vec<[f64; 3]> = face.outer.iter().rev().map(|p| [p.x, p.y, p.z]).collect();
    Face3D::from_outer(&rev)
}

/// The solid swept from a heightfield shell (normals up) straight up to `top`: the shell
/// reversed as its bottom, vertical panels on the shell's boundary edges, and a flat lid.
pub(crate) fn sweep_up(shell: &Surface3D, top: f64) -> Solid3D {
    let key = |p: Point3D| ((p.x * 1e6).round() as i64, (p.y * 1e6).round() as i64);
    let mut directed = Vec::new();
    for f in &shell.faces {
        for i in 0..f.outer.len() {
            directed.push((f.outer[i], f.outer[(i + 1) % f.outer.len()]));
        }
    }
    let boundary: Vec<(Point3D, Point3D)> = directed
        .iter()
        .copied()
        .filter(|&(a, b)| {
            !directed
                .iter()
                .any(|&(c, d)| key(c) == key(b) && key(d) == key(a))
        })
        .collect();
    let mut faces: Vec<Face3D> = shell
        .faces
        .iter()
        .map(|f| {
            let rev: Vec<[f64; 3]> = f.outer.iter().rev().map(|p| [p.x, p.y, p.z]).collect();
            Face3D::from_outer(&rev)
        })
        .collect();
    for &(a, b) in &boundary {
        faces.push(Face3D::from_outer(&[
            [a.x, a.y, a.z],
            [b.x, b.y, b.z],
            [b.x, b.y, top],
            [a.x, a.y, top],
        ]));
    }
    // Lid: chain the boundary edges into one CCW loop (seen from above).
    let mut lid = vec![boundary[0].0];
    let mut cur = boundary[0].1;
    while key(cur) != key(lid[0]) {
        lid.push(cur);
        cur = boundary
            .iter()
            .find(|&&(a, _)| key(a) == key(cur))
            .unwrap()
            .1;
    }
    let lid: Vec<[f64; 3]> = lid.iter().map(|p| [p.x, p.y, top]).collect();
    faces.push(Face3D::from_outer(&lid));
    Solid3D::new(faces)
}

/// One quad at z = 0 over `[0,10]^2`, normal up.
pub(crate) fn bottom() -> Surface3D {
    Surface3D::new(vec![tilted_quad(0.0, 10.0, 0.0, 10.0, 0.0, 0.0)])
}

/// The same area as [`bottom`], drawn as two Subregions: `[0,5] x [0,10]` and `[5,10] x [0,10]`.
pub(crate) fn split_bottom() -> Surface3D {
    Surface3D::new(vec![
        tilted_quad(0.0, 5.0, 0.0, 10.0, 0.0, 0.0),
        tilted_quad(5.0, 10.0, 0.0, 10.0, 0.0, 0.0),
    ])
}

/// A quad on the plane x = `x` over `[y0,y1] x [z0,z1]`, normal +x.
pub(crate) fn panel_x(x: f64, y0: f64, y1: f64, z0: f64, z1: f64) -> Face3D {
    Face3D::from_outer(&[[x, y0, z0], [x, y1, z0], [x, y1, z1], [x, y0, z1]])
}
