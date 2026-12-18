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
