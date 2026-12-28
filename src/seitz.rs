//! Fractional Seitz operations shared by the core validator and representation theory.

use crate::mathfunc::{Mat3I, mat_multiply_matrix_i3_checked};

/// A space-group operation $$\{R|\mathbf{t}\}$$ with optional time reversal.
///
/// The translation $$\mathbf{t}$$ is stored in **fractional coordinates**
/// (each component in $$[0, 1)$$ after normalisation).
#[derive(Debug, Clone)]
pub struct SeitzOp {
    /// 3×3 integer rotation matrix
    pub rot: Mat3I,
    /// Fractional translation (each component ∈ [0, 1))
    pub trans: [f64; 3],
    /// Whether this operation includes time reversal θ
    pub timerev: bool,
}

impl SeitzOp {
    /// Create from rotation + translation + timerev.
    pub fn new(rot: Mat3I, trans: [f64; 3], timerev: bool) -> Self {
        // Normalise translations to [0, 1)
        let t = [
            trans[0] - trans[0].floor(),
            trans[1] - trans[1].floor(),
            trans[2] - trans[2].floor(),
        ];
        // Handle -0.0
        let t = [
            if t[0] < 0.0 { t[0] + 1.0 } else { t[0] },
            if t[1] < 0.0 { t[1] + 1.0 } else { t[1] },
            if t[2] < 0.0 { t[2] + 1.0 } else { t[2] },
        ];
        SeitzOp {
            rot,
            trans: t,
            timerev,
        }
    }
}

/// Compose two Seitz operations: `g1 ∘ g2` means apply g2 first, then g1.
///
/// $$\{R_1|\mathbf{t}_1\} \circ \{R_2|\mathbf{t}_2\}
///   = \{R_1 R_2 \mid \mathbf{t}_1 + R_1 \mathbf{t}_2\}$$
///
/// Time reversal composes with XOR: anti∘anti = unitary, anti∘unitary = anti, etc.
///
/// Returns `(result, lattice_shift)` where `lattice_shift` is the integer
/// part of the translation (discarded during normalisation).
///
/// # Panics
/// Panics for unrepresentable rotations or lattice shifts. Use
/// [`checked_compose_seitz`] for independently supplied operations.
pub fn compose_seitz(g1: &SeitzOp, g2: &SeitzOp) -> (SeitzOp, [i32; 3]) {
    checked_compose_seitz(g1, g2).expect("representable Seitz product")
}

/// Return `None` instead of overflowing an integer or saturating a lattice shift.
pub fn checked_compose_seitz(g1: &SeitzOp, g2: &SeitzOp) -> Option<(SeitzOp, [i32; 3])> {
    let rot = mat_multiply_matrix_i3_checked(&g1.rot, &g2.rot).ok()?;
    let mut trans = [0.0; 3];
    let mut lattice = [0; 3];
    for (i, row) in g1.rot.iter().enumerate() {
        let raw = g1.trans[i]
            + f64::from(row[0]) * g2.trans[0]
            + f64::from(row[1]) * g2.trans[1]
            + f64::from(row[2]) * g2.trans[2];
        let floor = raw.floor();
        if !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&floor) {
            return None;
        }
        lattice[i] = floor as i32;
        trans[i] = raw - floor;
        if trans[i] == 1.0 {
            trans[i] = 0.0;
            lattice[i] = lattice[i].checked_add(1)?;
        }
    }
    Some((
        SeitzOp {
            rot,
            trans,
            timerev: g1.timerev ^ g2.timerev,
        },
        lattice,
    ))
}
