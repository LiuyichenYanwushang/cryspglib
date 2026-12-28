//! Wigner's co-representation test and character-table construction.
//!
//! # Theory
//!
//! A magnetic space group $$\mathcal{M} = H \cup a_0 H$$ where $$H$$ is the
//! unitary subgroup, $$a_0 = \mathcal{T} g_0$$ is an anti-unitary coset
//! representative.  Given a non-magnetic irrep $$\Delta$$ of $$H$$ at
//! wave-vector $$\mathbf{k}$$, the Wigner indicator is
//!
//! $$
//! W = \frac{1}{|H_{\mathbf{k}}|}
//!     \sum_{h \in H_{\mathbf{k}}} \chi\big((a_0 h)^2\big)
//! $$
//!
//! The summand $$(a_0 h)^2$$ is a **unitary** operation (product of two
//! anti-unitary operations) and must be evaluated using **full Seitz
//! symbols** $$\{R|\mathbf{t}\}$$, not just rotation matrices.
//!
//! ## Bloch phase convention
//!
//! At wave-vector $$\mathbf{k} = (k_x,k_y,k_z)/k_d$$ in reciprocal lattice
//! units, a lattice translation $$\mathbf{L} \in \mathbb{Z}^3$$ contributes
//! a phase factor $$e^{+2\pi i\,\mathbf{k}\cdot\mathbf{L}}$$.  When a
//! computed Seitz operation $$\{R|\mathbf{t}_{\text{comp}}\}$$ differs from
//! the stored database operation $$\{R|\mathbf{t}_{\text{stored}}\}$$ by a
//! lattice vector $$\mathbf{L} = \mathbf{t}_{\text{comp}} - \mathbf{t}_{\text{stored}}$$,
//! the character must be multiplied by this phase.
//!
//! # References
//!
//! - Wigner (1959), *Group Theory*, Chapter 26
//! - Bradley & Cracknell (1972), *The Mathematical Theory of Symmetry in Solids*
//! - Bilbao Crystallographic Server, *Co-representations of Magnetic Space Groups*

use super::corep::CorepType;
use super::types::{CharacterViewError, KVector, validate_spinor_operation_indices};
use crate::SymmetryOps;
use crate::exact::Phase;
use crate::mathfunc::{
    Mat3, Mat3I, mat_get_determinant_d3, mat_get_determinant_i3, mat_get_determinant_i3_wide,
    mat_inverse_matrix_d3, mat_multiply_matrix_d3, mat_multiply_matrix_i3_checked,
    mat_transpose_matrix_d3, mat_transpose_matrix_i3,
};
use num_complex::Complex64;

/// Error returned when Wigner's test cannot classify a co-representation
/// as A, B, or C.
#[derive(Debug, Clone, PartialEq)]
pub struct WignerClassificationError {
    pub reason: String,
    pub wigner_value: Option<f64>,
}

impl WignerClassificationError {
    pub fn new(reason: impl Into<String>) -> Self {
        Self {
            reason: reason.into(),
            wigner_value: None,
        }
    }

    pub fn with_value(reason: impl Into<String>, w: f64) -> Self {
        Self {
            reason: reason.into(),
            wigner_value: Some(w),
        }
    }
}

impl std::fmt::Display for WignerClassificationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(w) = self.wigner_value {
            write!(f, "{} (W = {:.6})", self.reason, w)
        } else {
            write!(f, "{}", self.reason)
        }
    }
}

// ── Diagnostic counters for SU(2) central-element relation ──────────────────

use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

// ── Diagnostic counters for setting-transform origin solving ─────────────────

/// find_setting_transform was called
static XF_CALLED: AtomicUsize = AtomicUsize::new(0);
/// At least one valid (T,s) was found
static XF_FOUND: AtomicUsize = AtomicUsize::new(0);
/// Identity basis (T=I) worked
static XF_IDENTITY: AtomicUsize = AtomicUsize::new(0);
/// Non-identity basis (T≠I) worked
static XF_NON_IDENTITY: AtomicUsize = AtomicUsize::new(0);
/// Origin s is non-zero (|s| > 1e-8)
static XF_NONZERO_ORIGIN: AtomicUsize = AtomicUsize::new(0);
/// Multiple valid transforms found (ambiguous)
static XF_AMBIGUOUS: AtomicUsize = AtomicUsize::new(0);

pub fn read_xf_counters() -> (usize, usize, usize, usize, usize, usize) {
    (
        XF_CALLED.load(Ordering::Relaxed),
        XF_FOUND.load(Ordering::Relaxed),
        XF_IDENTITY.load(Ordering::Relaxed),
        XF_NON_IDENTITY.load(Ordering::Relaxed),
        XF_NONZERO_ORIGIN.load(Ordering::Relaxed),
        XF_AMBIGUOUS.load(Ordering::Relaxed),
    )
}

/// u_sq ≈ u_k  (same lift, no central element)
static SU2_REL_SAME: AtomicUsize = AtomicUsize::new(0);
/// u_sq ≈ -u_k (differs by Ebar = [-1,0,0,0])
static SU2_REL_EBAR: AtomicUsize = AtomicUsize::new(0);
/// u_sq not related to ±u_k (should never happen)
static SU2_REL_NONE: AtomicUsize = AtomicUsize::new(0);

pub static H2S_OK: AtomicUsize = AtomicUsize::new(0);
pub static H2S_AMBIGUOUS: AtomicUsize = AtomicUsize::new(0);
pub static H2S_MISSING: AtomicUsize = AtomicUsize::new(0);

/// Reset the SU(2) relation counters.
pub fn reset_su2_rel_counters() {
    SU2_REL_SAME.store(0, Ordering::Relaxed);
    SU2_REL_EBAR.store(0, Ordering::Relaxed);
    SU2_REL_NONE.store(0, Ordering::Relaxed);
}

/// Count direct antiunitary squares −U² relative to the parent lift: (same, ebar, unrelated).
pub fn read_su2_rel_counters() -> (usize, usize, usize) {
    (
        SU2_REL_SAME.load(Ordering::Relaxed),
        SU2_REL_EBAR.load(Ordering::Relaxed),
        SU2_REL_NONE.load(Ordering::Relaxed),
    )
}

/// G→H spin frame parity for signed-permutation setting transforms.
///
/// When the spatial coordinate transform has det(P) = -1, spin (axial vector)
/// transforms under Q = det(P)·P ≠ P.  For a rotation R in G frame:
///
/// ```text
/// R' = P·R·P⁻¹          (spatial transform to H frame)
/// U_G→H = U_Q · U_G(R) · U_Q*   (spin lift in H frame)
/// ε(R) = sign(U_H(R') · U_G→H)  (G→H parity, ±1)
/// ```
///
/// This function computes ε(R) for a single rotation.  The Q matrix must
/// be a signed-permutation with det=1 (so it represents a proper rotation).
///
/// Returns `None` if either spin table lacks the rotation.
/// SU(2) lift of a signed-permutation matrix Q (det=1, entries ∈ {0,±1}).
/// Returns the unit quaternion [u0, u1, u2, u3] representing this rotation.
fn signed_perm_to_quat(q: &[[i32; 3]; 3]) -> Option<[f64; 4]> {
    let tr = q[0][0] + q[1][1] + q[2][2];
    let cos_half = ((tr + 1) as f64 / 4.0).sqrt();
    let sin_half = (1.0 - cos_half * cos_half).sqrt();
    let axis: [f64; 3] = if tr == -1 {
        // 180°: use first non-zero column of Q+I
        let mut ax = [0.0f64; 3];
        for (j, _) in q[0].iter().enumerate() {
            let v = if j == 0 {
                [q[0][j] as f64 + 1.0, q[1][j] as f64, q[2][j] as f64]
            } else if j == 1 {
                [q[0][j] as f64, q[1][j] as f64 + 1.0, q[2][j] as f64]
            } else {
                [q[0][j] as f64, q[1][j] as f64, q[2][j] as f64 + 1.0]
            };
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if n > 0.5 {
                ax = [v[0] / n, v[1] / n, v[2] / n];
                break;
            }
        }
        let n = (ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]).sqrt();
        if n < 0.5 {
            return None;
        }
        [ax[0] / n, ax[1] / n, ax[2] / n]
    } else if tr == 3 {
        [0.0, 0.0, 1.0]
    } else {
        let ax_x = (q[2][1] - q[1][2]) as f64;
        let ax_y = (q[0][2] - q[2][0]) as f64;
        let ax_z = (q[1][0] - q[0][1]) as f64;
        let n = (ax_x * ax_x + ax_y * ax_y + ax_z * ax_z).sqrt();
        if n < 0.5 {
            return None;
        }
        [ax_x / n, ax_y / n, ax_z / n]
    };
    Some([
        cos_half,
        sin_half * axis[0],
        sin_half * axis[1],
        sin_half * axis[2],
    ])
}

fn compute_signed_perm_spin_parity(
    q: &[[i32; 3]; 3],      // Q = det(P)·P (proper rotation)
    sq_rot: &[[i32; 3]; 3], // b² rotation in G/MSG frame
    g_spin_rots: &[i32],    // G spin table (9 per op)
    g_spin_su2: &[f64],     // G spin SU(2) (4 per op)
    h_spin_rots: &[i32],    // H spin table
    h_spin_su2: &[f64],     // H spin SU(2)
) -> Option<f64> {
    let n_g = g_spin_rots.len() / 9;
    let n_h = h_spin_rots.len() / 9;

    // 1. Find U_G(sq_rot) in G spin table
    let g_idx = (0..n_g).find(|&i| {
        let off = i * 9;
        g_spin_rots[off..off + 9]
            == [
                sq_rot[0][0],
                sq_rot[0][1],
                sq_rot[0][2],
                sq_rot[1][0],
                sq_rot[1][1],
                sq_rot[1][2],
                sq_rot[2][0],
                sq_rot[2][1],
                sq_rot[2][2],
            ]
    })?;
    let u_g = &[
        g_spin_su2[g_idx * 4],
        g_spin_su2[g_idx * 4 + 1],
        g_spin_su2[g_idx * 4 + 2],
        g_spin_su2[g_idx * 4 + 3],
    ];
    let qr = mat_multiply_matrix_i3_checked(q, sq_rot).ok()?;
    let r_h = mat_multiply_matrix_i3_checked(&qr, &mat_transpose_matrix_i3(q)).ok()?;

    // 2. Find U_H(R') in H spin table
    let h_idx = (0..n_h).find(|&i| {
        let off = i * 9;
        h_spin_rots[off..off + 9]
            == [
                r_h[0][0], r_h[0][1], r_h[0][2], r_h[1][0], r_h[1][1], r_h[1][2], r_h[2][0],
                r_h[2][1], r_h[2][2],
            ]
    })?;
    let u_h = &[
        h_spin_su2[h_idx * 4],
        h_spin_su2[h_idx * 4 + 1],
        h_spin_su2[h_idx * 4 + 2],
        h_spin_su2[h_idx * 4 + 3],
    ];

    let u_q = signed_perm_to_quat(q)?;

    // Transform G lift: U_G→H = U_Q · U_G · U_Q⁻¹
    let u_q_inv = quat_conj(&u_q);
    let t1 = su2_compose(&u_q, u_g);
    let u_g_to_h = su2_compose(&t1, &u_q_inv);

    // Compare with H lift
    su2_lift_relation(&u_g_to_h, u_h).map(|rel| match rel {
        LiftRelation::Same => 1.0,
        LiftRelation::EBar => -1.0,
    })
}

fn signed_permutation_axial_frame(
    setting_xf: Option<&SettingTransform>,
) -> Option<([[i32; 3]; 3], [f64; 4])> {
    let p = if let Some(transform) = setting_xf {
        let mut p = [[0i32; 3]; 3];
        for (row_index, row) in transform.basis.iter().enumerate() {
            let mut nonzero = 0usize;
            for (column_index, &value) in row.iter().enumerate() {
                if !value.is_finite() || (value - value.round()).abs() > 1.0e-8 {
                    return None;
                }
                let value = value.round() as i32;
                if !matches!(value, -1..=1) {
                    return None;
                }
                nonzero += usize::from(value != 0);
                p[row_index][column_index] = value;
            }
            if nonzero != 1 {
                return None;
            }
        }
        if (0..3).any(|column| (0..3).filter(|&row| p[row][column] != 0).count() != 1) {
            return None;
        }
        p
    } else {
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    };
    let determinant = mat_get_determinant_i3(&p);
    if determinant != 1 && determinant != -1 {
        return None;
    }
    let q = if determinant == -1 {
        p.map(|row| row.map(|value| -value))
    } else {
        p
    };
    Some((q, signed_perm_to_quat(&q)?))
}

fn spin_lift_for_spatial_rotation(
    rotation: &Mat3I,
    spin_rotations: &[i32],
    spin_lifts: &[f64],
) -> Option<[f64; 4]> {
    if !spin_rotations.len().is_multiple_of(9) || spin_lifts.len() != spin_rotations.len() / 9 * 4 {
        return None;
    }
    let candidates_for = |target: &Mat3I| {
        (0..spin_rotations.len() / 9)
            .filter(|&index| {
                spin_rotations[index * 9..(index + 1) * 9]
                    == [
                        target[0][0],
                        target[0][1],
                        target[0][2],
                        target[1][0],
                        target[1][1],
                        target[1][2],
                        target[2][0],
                        target[2][1],
                        target[2][2],
                    ]
            })
            .collect::<Vec<_>>()
    };
    let mut candidates = candidates_for(rotation);
    if candidates.is_empty() {
        if rotation.as_flattened().contains(&i32::MIN) {
            return None;
        }
        let axial = rotation.map(|row| row.map(|value| -value));
        candidates = candidates_for(&axial);
    }
    let first = *candidates.first()?;
    let reference: [f64; 4] = spin_lifts[first * 4..first * 4 + 4].try_into().ok()?;
    if candidates.iter().copied().all(|index| {
        let candidate: Option<[f64; 4]> = spin_lifts[index * 4..index * 4 + 4].try_into().ok();
        candidate.is_some_and(|candidate| su2_lift_relation(&reference, &candidate).is_some())
    }) {
        Some(reference)
    } else {
        None
    }
}

fn rotation_in_parent_frame(
    h_rotation: &Mat3I,
    setting_xf: Option<&SettingTransform>,
) -> Option<Mat3I> {
    let Some(transform) = setting_xf else {
        return Some(*h_rotation);
    };
    let basis_inverse = mat_inverse_matrix_d3(&transform.basis, 1.0e-10).ok()?;
    let mut transformed = [[0.0; 3]; 3];
    for (row, transformed_row) in transformed.iter_mut().enumerate() {
        for (column, value) in transformed_row.iter_mut().enumerate() {
            *value = (0..3)
                .flat_map(|left| {
                    (0..3).map(move |right| {
                        basis_inverse[row][left]
                            * h_rotation[left][right] as f64
                            * transform.basis[right][column]
                    })
                })
                .sum();
        }
    }
    let mut parent = [[0i32; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            let rounded = transformed[row][column].round();
            if (transformed[row][column] - rounded).abs() > 1.0e-8
                || rounded < i32::MIN as f64
                || rounded > i32::MAX as f64
            {
                return None;
            }
            parent[row][column] = rounded as i32;
        }
    }
    matches!(mat_get_determinant_i3_wide(&parent), -1 | 1).then_some(parent)
}

fn normalized_vec3(vector: [f64; 3]) -> Option<[f64; 3]> {
    let norm = vector.iter().map(|value| value * value).sum::<f64>().sqrt();
    (norm > 1.0e-10 && norm.is_finite()).then(|| vector.map(|value| value / norm))
}

fn cross3(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    [
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    ]
}

fn dot3(left: [f64; 3], right: [f64; 3]) -> f64 {
    left.iter().zip(right).map(|(a, b)| a * b).sum()
}

fn frame_from_axes(primary: [f64; 3], secondary: Option<[f64; 3]>) -> Option<Mat3> {
    let x = normalized_vec3(primary)?;
    let seed = secondary.unwrap_or_else(|| {
        let axis = x
            .iter()
            .enumerate()
            .min_by(|left, right| left.1.abs().total_cmp(&right.1.abs()))
            .map(|(axis, _)| axis)
            .unwrap_or(0);
        let mut seed = [0.0; 3];
        seed[axis] = 1.0;
        seed
    });
    let projection = dot3(seed, x);
    let y = normalized_vec3([
        seed[0] - projection * x[0],
        seed[1] - projection * x[1],
        seed[2] - projection * x[2],
    ])?;
    let z = normalized_vec3(cross3(x, y))?;
    Some([[x[0], y[0], z[0]], [x[1], y[1], z[1]], [x[2], y[2], z[2]]])
}

fn rotation_from_frames(source: &Mat3, target: &Mat3) -> Mat3 {
    let source_transpose = [
        [source[0][0], source[1][0], source[2][0]],
        [source[0][1], source[1][1], source[2][1]],
        [source[0][2], source[1][2], source[2][2]],
    ];
    mat_multiply_matrix_d3(target, &source_transpose)
}

fn quaternion_from_proper_rotation(rotation: &Mat3) -> Option<[f64; 4]> {
    let determinant = mat_get_determinant_d3(rotation);
    if !determinant.is_finite() || (determinant - 1.0).abs() > 1.0e-7 {
        return None;
    }
    let trace = rotation[0][0] + rotation[1][1] + rotation[2][2];
    let quaternion = if trace > 0.0 {
        let scale = (trace + 1.0).sqrt() * 2.0;
        [
            0.25 * scale,
            (rotation[2][1] - rotation[1][2]) / scale,
            (rotation[0][2] - rotation[2][0]) / scale,
            (rotation[1][0] - rotation[0][1]) / scale,
        ]
    } else if rotation[0][0] > rotation[1][1] && rotation[0][0] > rotation[2][2] {
        let scale = (1.0 + rotation[0][0] - rotation[1][1] - rotation[2][2]).sqrt() * 2.0;
        [
            (rotation[2][1] - rotation[1][2]) / scale,
            0.25 * scale,
            (rotation[0][1] + rotation[1][0]) / scale,
            (rotation[0][2] + rotation[2][0]) / scale,
        ]
    } else if rotation[1][1] > rotation[2][2] {
        let scale = (1.0 + rotation[1][1] - rotation[0][0] - rotation[2][2]).sqrt() * 2.0;
        [
            (rotation[0][2] - rotation[2][0]) / scale,
            (rotation[0][1] + rotation[1][0]) / scale,
            0.25 * scale,
            (rotation[1][2] + rotation[2][1]) / scale,
        ]
    } else {
        let scale = (1.0 + rotation[2][2] - rotation[0][0] - rotation[1][1]).sqrt() * 2.0;
        [
            (rotation[1][0] - rotation[0][1]) / scale,
            (rotation[0][2] + rotation[2][0]) / scale,
            (rotation[1][2] + rotation[2][1]) / scale,
            0.25 * scale,
        ]
    };
    let norm = quaternion
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    (norm > 1.0e-10 && norm.is_finite()).then(|| quaternion.map(|value| value / norm))
}

fn spin_frame_candidate_is_global(
    candidate: &[f64; 4],
    paired_lifts: &[([f64; 4], [f64; 4])],
) -> bool {
    let inverse = quat_conj(candidate);
    paired_lifts.iter().all(|(parent, h)| {
        let transported = su2_compose(&su2_compose(candidate, parent), &inverse);
        su2_lift_relation(&transported, h).is_some()
    })
}

fn solve_global_spin_frame(paired_lifts: &[([f64; 4], [f64; 4])]) -> Option<[f64; 4]> {
    let axes = paired_lifts
        .iter()
        .filter_map(|(parent, h)| {
            Some((
                normalized_vec3([parent[1], parent[2], parent[3]])?,
                normalized_vec3([h[1], h[2], h[3]])?,
            ))
        })
        .collect::<Vec<_>>();
    for first in 0..axes.len() {
        for second in first + 1..axes.len() {
            if dot3(axes[first].0, axes[second].0).abs() > 1.0 - 1.0e-7
                || dot3(axes[first].1, axes[second].1).abs() > 1.0 - 1.0e-7
            {
                continue;
            }
            let source_frame = frame_from_axes(axes[first].0, Some(axes[second].0))?;
            for first_sign in [-1.0, 1.0] {
                for second_sign in [-1.0, 1.0] {
                    let target_frame = frame_from_axes(
                        axes[first].1.map(|value| first_sign * value),
                        Some(axes[second].1.map(|value| second_sign * value)),
                    )?;
                    let candidate = quaternion_from_proper_rotation(&rotation_from_frames(
                        &source_frame,
                        &target_frame,
                    ))?;
                    if spin_frame_candidate_is_global(&candidate, paired_lifts) {
                        return Some(candidate);
                    }
                }
            }
        }
    }
    if let Some((source_axis, target_axis)) = axes.first().copied() {
        let source_frame = frame_from_axes(source_axis, None)?;
        for sign in [-1.0, 1.0] {
            let target_frame = frame_from_axes(target_axis.map(|value| sign * value), None)?;
            let candidate = quaternion_from_proper_rotation(&rotation_from_frames(
                &source_frame,
                &target_frame,
            ))?;
            if spin_frame_candidate_is_global(&candidate, paired_lifts) {
                return Some(candidate);
            }
        }
    }
    let identity = [1.0, 0.0, 0.0, 0.0];
    spin_frame_candidate_is_global(&identity, paired_lifts).then_some(identity)
}

/// Transport a parent-space-group spin lift into the unitary subgroup's
/// data-Hall spin frame.
///
/// The sign of the returned lift is intentionally unspecified: it cancels in
/// `U_a^-1 U_h U_a`.  What is proved here is the global adjoint frame.  Every
/// H spin lift must agree, up to the double-group centre, with the transformed
/// parent lift of the same spatial operation; a per-operation sign guess is
/// never accepted.
pub(crate) fn parent_spin_lift_in_h_frame(
    parent_operation: &SeitzOp,
    context: &SpinLiftContext,
    setting_xf: Option<&SettingTransform>,
) -> Result<[f64; 4], &'static str> {
    let (h_rotations, _h_translations, h_lifts) = context.h;
    let (g_rotations, _g_translations, g_lifts) = context.g;
    if h_rotations.len() % 9 != 0
        || h_lifts.len() != h_rotations.len() / 9 * 4
        || g_rotations.len() % 9 != 0
        || g_lifts.len() != g_rotations.len() / 9 * 4
    {
        return Err("spin lift tables have inconsistent lengths");
    }
    // Build the complete parent/H lift correspondence first.  For general
    // crystallographic basis changes the fractional matrix need not itself be
    // orthogonal, so the Cartesian spin frame is solved from these pinned
    // adjoint actions rather than guessed from the basis coefficients.
    let mut paired_lifts = Vec::with_capacity(h_rotations.len() / 9);
    for h_index in 0..h_rotations.len() / 9 {
        let h_rotation = [
            [
                h_rotations[h_index * 9],
                h_rotations[h_index * 9 + 1],
                h_rotations[h_index * 9 + 2],
            ],
            [
                h_rotations[h_index * 9 + 3],
                h_rotations[h_index * 9 + 4],
                h_rotations[h_index * 9 + 5],
            ],
            [
                h_rotations[h_index * 9 + 6],
                h_rotations[h_index * 9 + 7],
                h_rotations[h_index * 9 + 8],
            ],
        ];
        let parent_rotation = rotation_in_parent_frame(&h_rotation, setting_xf)
            .ok_or("an H rotation could not be transformed to the parent frame")?;
        let parent_lift = spin_lift_for_spatial_rotation(&parent_rotation, g_rotations, g_lifts)
            .ok_or("an H rotation has no unique parent spin lift")?;
        let h_lift: [f64; 4] = h_lifts[h_index * 4..h_index * 4 + 4]
            .try_into()
            .map_err(|_| "an H spin lift has invalid width")?;
        paired_lifts.push((parent_lift, h_lift));
    }

    // Matching only twofold rotations up to sign leaves their axes unoriented.
    let oriented = setting_xf.map_or(Some([1., 0., 0., 0.]), |xf| {
        let mut axes = mat_transpose_matrix_d3(&xf.basis);
        let hand = mat_get_determinant_d3(&xf.basis).signum();
        for axis in &mut axes {
            *axis = normalized_vec3(*axis)?.map(|x| hand * x);
        }
        if (0..3).any(|i| dot3(axes[i], axes[(i + 1) % 3]).abs() > 1e-8) {
            return None;
        }
        quaternion_from_proper_rotation(&mat_transpose_matrix_d3(&axes))
    });
    let u_q = oriented
        .filter(|lift| spin_frame_candidate_is_global(lift, &paired_lifts))
        .or_else(|| solve_global_spin_frame(&paired_lifts))
        .ok_or("parent and unitary spin tables do not share one global adjoint frame")?;
    let u_q_inverse = quat_conj(&u_q);
    let transport = |lift: &[f64; 4]| su2_compose(&su2_compose(&u_q, lift), &u_q_inverse);

    let parent_lift = spin_lift_for_spatial_rotation(&parent_operation.rot, g_rotations, g_lifts)
        .ok_or("antiunitary spatial rotation has no unique parent spin lift")?;
    Ok(transport(&parent_lift))
}

/// Negate a Pauli coefficient vector (multiply by Ebar).
#[inline]
fn neg_pauli(v: &[f64; 4]) -> [f64; 4] {
    [-v[0], -v[1], -v[2], -v[3]]
}

/// Complex conjugate in Pauli convention: U = u0*I + i(u1*sx + u2*sy + u3*sz).
/// U* = u0*I + i((-u1)*sx + u2*sy + (-u3)*sz).
#[inline]
pub(crate) fn conj_pauli(v: &[f64; 4]) -> [f64; 4] {
    [v[0], -v[1], v[2], -v[3]]
}

/// Quaternion conjugate (inverse for unit quaternion): [u0, -u1, -u2, -u3].
#[inline]
fn quat_conj(v: &[f64; 4]) -> [f64; 4] {
    [v[0], -v[1], -v[2], -v[3]]
}

/// ΘU = J U* K = U J K, so (ΘU)² = (U J)(U J)* = −U².
#[inline]
fn antiunitary_square_pauli(u: &[f64; 4]) -> [f64; 4] {
    let j = [0.0, 0.0, 1.0, 0.0];
    let uj = su2_compose(&j, u);
    su2_compose(&conj_pauli(&uj), &uj)
}

/// Kernel for antiunitary square in spinor Wigner test.
#[derive(Debug, Clone, Copy)]
pub enum SquareKernel {
    /// Old: U^2 (treats antiunitary as ordinary unitary square)
    OldU2,
    /// J-left: (J U*)(J U*)* with J = i*sigma_y.
    JLeft,
}

impl SquareKernel {
    pub fn apply(&self, u: &[f64; 4]) -> [f64; 4] {
        match self {
            SquareKernel::OldU2 => su2_compose(u, u),
            SquareKernel::JLeft => antiunitary_square_pauli(u),
        }
    }
}

/// Find a Seitz operation in a spin database, preferring full Seitz match.
/// Returns `(index, is_minus_r_fallback)`.
#[cfg(test)]
pub(crate) fn find_spin_in_db(op: &SeitzOp, spin_seitz: &[SeitzOp]) -> Option<(usize, bool)> {
    // 1. Full Seitz match
    if let Some(idx) = spin_seitz
        .iter()
        .position(|s| same_seitz_mod_lattice(op, s))
    {
        return Some((idx, false));
    }
    // 2. Unique rotation match
    let rot_matches: Vec<usize> = spin_seitz
        .iter()
        .enumerate()
        .filter_map(|(i, s)| if s.rot == op.rot { Some(i) } else { None })
        .collect();
    if rot_matches.len() == 1 {
        return Some((rot_matches[0], false));
    }
    // 3. -R fallback
    let r_minus: Mat3I = [
        [-op.rot[0][0], -op.rot[0][1], -op.rot[0][2]],
        [-op.rot[1][0], -op.rot[1][1], -op.rot[1][2]],
        [-op.rot[2][0], -op.rot[2][1], -op.rot[2][2]],
    ];
    let minus_matches: Vec<usize> = spin_seitz
        .iter()
        .enumerate()
        .filter_map(|(i, s)| if s.rot == r_minus { Some(i) } else { None })
        .collect();
    if minus_matches.len() == 1 {
        return Some((minus_matches[0], true));
    }
    None
}

/// Infer the central parity eta_ebar = chi(Ebar) / chi(E) for a spinor irrep.
///
/// Looks for both identity lifts (`E = [1,0,0,0]` and `Ebar = [-1,0,0,0]`) in
/// `spin_lg_op_indices`.  If both are present, returns eta = chi(Ebar)/chi(E),
/// which is +1.0 for single-valued and -1.0 for genuine spinor irreps.
/// Returns `None` if one or both lifts are missing from the LG character table.
pub fn infer_eta_ebar(
    spin_chars: &[f64],
    spin_lg_op_indices: &[u16],
    h_spin_seitz: &[SeitzOp],
    h_spin_su2: &[f64],
) -> Option<f64> {
    let id_rot: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let u_e = [1.0, 0.0, 0.0, 0.0];
    let u_ebar = [-1.0, 0.0, 0.0, 0.0];

    let mut chi_e: Option<f64> = None;
    let mut chi_ebar: Option<f64> = None;

    for (local, &global) in spin_lg_op_indices.iter().enumerate() {
        let si = global as usize;
        let sop = h_spin_seitz.get(si)?;
        if sop.rot != id_rot {
            continue;
        }
        let u = spin_su2_at(h_spin_su2, si)?;

        if su2_same_up_to_sign(&u, &u_e) == Some(false) {
            chi_e = spin_chars.get(local).copied();
        }
        if su2_same_up_to_sign(&u, &u_ebar) == Some(false) {
            chi_ebar = spin_chars.get(local).copied();
        }
    }

    match (chi_e, chi_ebar) {
        (Some(e), Some(eb)) if e.abs() > 1e-9 => {
            let eta = eb / e;
            if (eta - 1.0).abs() < 1e-6 {
                Some(1.0)
            } else if (eta + 1.0).abs() < 1e-6 {
                Some(-1.0)
            } else {
                None
            }
        }
        _ => None,
    }
}

/// Spin-lift context for the Wigner test on spinor irreps.
///
/// For black-white (Type III) magnetic space groups $$\mathcal{M} = H \cup a_0 H$$,
/// the anti-unitary representative $$a_0 = \mathcal{T} g_0$$ has spatial part
/// $$g_0 \in G \setminus H$$ where $$G$$ is the parent space group.  Its SU(2)
/// lift therefore lives in $$G$$'s double group, not $$H$$'s.
///
/// This struct bundles both sets of spin operations so [`wigner_classify_spinor`]
/// can use $$H$$'s lifts for canonical little-group mapping and $$G$$'s lifts
/// for $$a_0$$ lookup.
#[derive(Debug, Clone)]
pub struct SpinLiftContext {
    /// H's spin ops (unitary subgroup): (rotations 9/op, translations 3/op, su2 4/op)
    pub h: (&'static [i32], &'static [f64], &'static [f64]),
    /// G's spin ops (parent spatial group): (rotations 9/op, translations 3/op, su2 4/op)
    /// Same as `h` for grey (Type II) and ordinary (Type I) groups.
    pub g: (&'static [i32], &'static [f64], &'static [f64]),
    /// SG number of H (1-230), for looking up ISOTROPY setting data.
    pub sg: u8,
}

/// Symmetry-operation inputs shared by Wigner classification paths.
#[derive(Debug, Clone, Copy)]
pub struct WignerGroupContext<'a> {
    /// Unitary magnetic-operation indices belonging to the little group.
    pub unitary_indices: &'a [usize],
    /// Spinor paths use the raw MSG frame; scalar paths require the same frame as H and k.
    pub magnetic_ops: &'a [SeitzOp],
    /// Complete H Hall table; spinor callers may also supply the full raw MSG unitary projection.
    pub unitary_ops: &'a [SeitzOp],
    /// Index of the selected antiunitary coset representative.
    pub antiunitary_representative: usize,
}

/// Spinor character data and its rational wave vector.
#[derive(Debug, Clone, Copy)]
pub struct SpinorWignerInput<'a> {
    /// Real character components in little-group order.
    pub characters_real: &'a [f64],
    /// One imaginary component per index, including explicit zeros for real characters.
    pub characters_imag: &'a [f64],
    /// One distinct global H spin-operation index per complex little-group character.
    pub operation_indices: &'a [u16],
    /// Rational reciprocal wave vector in H's Hall setting, with positive denominator.
    pub k_vector: KVector,
}

macro_rules! debug_log {
    ($($arg:tt)*) => {
        #[cfg(feature = "debug-corep")]
        eprintln!($($arg)*);
    };
}

pub use crate::seitz::{SeitzOp, checked_compose_seitz, compose_seitz};

/// Common denominator of all translations in the pinned crystallographic
/// operation tables used by the irrep/corep pipeline.
///
/// The conversion from the public `f64` operation surface to this grid is a
/// checked input boundary.  All multiplication, inversion, conjugation, and
/// canonical reduction below is integer arithmetic.
pub const EXACT_SEITZ_TRANSLATION_DENOMINATOR: i32 = 12;

/// A Seitz operation whose translation is an unwrapped numerator over 12.
///
/// Unlike [`SeitzOp`], `translation_numerator` is deliberately not reduced
/// modulo the conventional cell.  This lets a product retain the lattice
/// translation that must contribute a Bloch phase when it is reduced back to
/// a canonical Hall representative.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExactSeitzOp {
    pub rot: Mat3I,
    pub translation_numerator: [i32; 3],
    pub timerev: bool,
}

/// Exact result of reducing a raw product to a canonical Hall operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExactSeitzReduction {
    /// Index in the supplied canonical operation table.
    pub op_index: usize,
    /// Integer conventional-cell translation `L` in
    /// `raw = {E|L} canonical[op_index]`.
    pub lattice_shift: [i32; 3],
}

/// Exact spatial reduction together with the double-group central element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExactDoubleSeitzReduction {
    pub spatial: ExactSeitzReduction,
    /// `Same` for the canonical lift and `EBar` for its negative.
    pub spin_central: LiftRelation,
}

/// Failure at the checked f64→exact boundary or during exact reduction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ExactSeitzError {
    NonFiniteTranslation,
    TranslationOffTwelfthGrid,
    NonUnimodularRotation,
    ArithmeticOverflow,
    MissingCanonicalMatch,
    AmbiguousCanonicalMatch,
    InvalidSpinLiftTable,
    UnrelatedSpinLift,
}

impl std::fmt::Display for ExactSeitzError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let message = match self {
            Self::NonFiniteTranslation => "Seitz translation is non-finite",
            Self::TranslationOffTwelfthGrid => {
                "Seitz translation is not on the pinned denominator-12 grid"
            }
            Self::NonUnimodularRotation => "Seitz rotation is not unimodular",
            Self::ArithmeticOverflow => "exact Seitz arithmetic overflowed",
            Self::MissingCanonicalMatch => "raw Seitz operation has no canonical Hall match",
            Self::AmbiguousCanonicalMatch => {
                "raw Seitz operation has more than one canonical Hall match"
            }
            Self::InvalidSpinLiftTable => "canonical SU(2) lift table has invalid width",
            Self::UnrelatedSpinLift => "composed SU(2) lift is not the canonical lift up to sign",
        };
        f.write_str(message)
    }
}

impl std::error::Error for ExactSeitzError {}

fn seitz_i32(value: i128) -> Result<i32, ExactSeitzError> {
    i32::try_from(value).map_err(|_| ExactSeitzError::ArithmeticOverflow)
}

fn wide_dot(row: &[i32; 3], column: &[i32; 3]) -> i128 {
    row.iter()
        .zip(column)
        .map(|(&a, &b)| i128::from(a) * i128::from(b))
        .sum()
}

impl ExactSeitzOp {
    /// Convert a materialized database operation to the exact denominator-12
    /// domain.  The tolerance is used only to recognize the pinned decimal
    /// serialization of thirds; it is never used in group algebra.
    pub fn try_from_seitz(operation: &SeitzOp) -> Result<Self, ExactSeitzError> {
        let mut translation_numerator = [0i32; 3];
        for (target, &value) in translation_numerator.iter_mut().zip(&operation.trans) {
            if !value.is_finite() {
                return Err(ExactSeitzError::NonFiniteTranslation);
            }
            let scaled = value * EXACT_SEITZ_TRANSLATION_DENOMINATOR as f64;
            let rounded = scaled.round();
            if !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&rounded) {
                return Err(ExactSeitzError::ArithmeticOverflow);
            }
            if (scaled - rounded).abs() > 2.0e-8 {
                return Err(ExactSeitzError::TranslationOffTwelfthGrid);
            }
            *target = rounded as i32;
        }
        let determinant = mat_get_determinant_i3_wide(&operation.rot);
        if determinant != 1 && determinant != -1 {
            return Err(ExactSeitzError::NonUnimodularRotation);
        }
        Ok(Self {
            rot: operation.rot,
            translation_numerator,
            timerev: operation.timerev,
        })
    }

    /// Compose without reducing the translation modulo the conventional cell.
    pub fn compose_raw(&self, right: &Self) -> Result<Self, ExactSeitzError> {
        let columns = mat_transpose_matrix_i3(&right.rot);
        let mut rot = [[0; 3]; 3];
        let mut translation_numerator = [0; 3];
        for (i, row) in self.rot.iter().enumerate() {
            for (j, column) in columns.iter().enumerate() {
                rot[i][j] = seitz_i32(wide_dot(row, column))?;
            }
            let rotated = wide_dot(row, &right.translation_numerator);
            translation_numerator[i] =
                seitz_i32(i128::from(self.translation_numerator[i]) + rotated)?;
        }
        Ok(Self {
            rot,
            translation_numerator,
            timerev: self.timerev ^ right.timerev,
        })
    }

    /// Invert without reducing the translation.
    pub fn inverse_raw(&self) -> Result<Self, ExactSeitzError> {
        let inverse_transpose = inverse_transpose_unimodular(&self.rot)
            .ok_or(ExactSeitzError::NonUnimodularRotation)?;
        let mut inverse = [[0; 3]; 3];
        let mut translation_numerator = [0; 3];
        for (i, row) in inverse.iter_mut().enumerate() {
            for (entry, column) in row.iter_mut().zip(&inverse_transpose) {
                *entry = seitz_i32(column[i])?;
            }
            translation_numerator[i] = seitz_i32(-wide_dot(row, &self.translation_numerator))?;
        }
        Ok(Self {
            rot: inverse,
            translation_numerator,
            timerev: self.timerev,
        })
    }
}

/// Convert a complete canonical operation table to the exact grid.
pub fn exact_seitz_table(operations: &[SeitzOp]) -> Result<Vec<ExactSeitzOp>, ExactSeitzError> {
    operations
        .iter()
        .map(ExactSeitzOp::try_from_seitz)
        .collect()
}

/// Reduce an unwrapped exact operation to a unique canonical representative.
pub fn reduce_exact_seitz(
    raw: &ExactSeitzOp,
    canonical: &[ExactSeitzOp],
) -> Result<ExactSeitzReduction, ExactSeitzError> {
    let mut result = None;
    for (op_index, operation) in canonical.iter().enumerate() {
        if raw.rot != operation.rot || raw.timerev != operation.timerev {
            continue;
        }
        let mut lattice_shift = [0i32; 3];
        let mut matches = true;
        for (axis, shift) in lattice_shift.iter_mut().enumerate() {
            let difference = i128::from(raw.translation_numerator[axis])
                - i128::from(operation.translation_numerator[axis]);
            let denominator = i128::from(EXACT_SEITZ_TRANSLATION_DENOMINATOR);
            if difference % denominator != 0 {
                matches = false;
                break;
            }
            *shift = seitz_i32(difference / denominator)?;
        }
        if !matches {
            continue;
        }
        if result.is_some() {
            return Err(ExactSeitzError::AmbiguousCanonicalMatch);
        }
        result = Some(ExactSeitzReduction {
            op_index,
            lattice_shift,
        });
    }
    result.ok_or(ExactSeitzError::MissingCanonicalMatch)
}

/// Compute `a⁻¹ h a` exactly and reduce it once to the canonical table.
pub fn conjugate_and_reduce_exact_seitz(
    a: &SeitzOp,
    h: &SeitzOp,
    canonical: &[SeitzOp],
) -> Result<ExactSeitzReduction, ExactSeitzError> {
    let a = ExactSeitzOp::try_from_seitz(a)?;
    let h = ExactSeitzOp::try_from_seitz(h)?;
    let canonical = exact_seitz_table(canonical)?;
    let raw = a.inverse_raw()?.compose_raw(&h)?.compose_raw(&a)?;
    reduce_exact_seitz(&raw, &canonical)
}

/// Compose two spatial operations and their pinned SU(2) lifts, then reduce
/// to the canonical double-group operation.
pub fn compose_and_reduce_exact_double_seitz(
    left: &SeitzOp,
    left_lift: &[f64; 4],
    right: &SeitzOp,
    right_lift: &[f64; 4],
    canonical: &[SeitzOp],
    canonical_lifts: &[f64],
) -> Result<ExactDoubleSeitzReduction, ExactSeitzError> {
    if canonical_lifts.len() != canonical.len().saturating_mul(4) {
        return Err(ExactSeitzError::InvalidSpinLiftTable);
    }
    let left = ExactSeitzOp::try_from_seitz(left)?;
    let right = ExactSeitzOp::try_from_seitz(right)?;
    let canonical_exact = exact_seitz_table(canonical)?;
    let raw = left.compose_raw(&right)?;
    let spatial = reduce_exact_seitz(&raw, &canonical_exact)?;
    // In the +iσ convention Hamilton(b, a) represents U(a) U(b).
    let composed_lift = su2_compose(right_lift, left_lift);
    let start = spatial.op_index * 4;
    let target_lift: [f64; 4] = canonical_lifts[start..start + 4]
        .try_into()
        .map_err(|_| ExactSeitzError::InvalidSpinLiftTable)?;
    let spin_central = su2_lift_relation(&composed_lift, &target_lift)
        .ok_or(ExactSeitzError::UnrelatedSpinLift)?;
    Ok(ExactDoubleSeitzReduction {
        spatial,
        spin_central,
    })
}

/// Square a Seitz operation: g² = g ∘ g.
///
/// For $$g = \{R|\mathbf{t}\}$$:
/// $$g^2 = \{R^2 \mid \mathbf{t} + R\mathbf{t}\}$$
pub fn square_seitz(g: &SeitzOp) -> (SeitzOp, [i32; 3]) {
    compose_seitz(g, g)
}

// ── Convert MagneticOps → Vec<SeitzOp> ──────────────────────────────────────

/// Convert `SymmetryOps` to a `Vec<SeitzOp>`.
pub fn ops_to_seitz(ops: &SymmetryOps) -> Vec<SeitzOp> {
    (0..ops.len())
        .map(|i| SeitzOp::new(ops[i].rotation, ops[i].translation, ops[i].time_reversal))
        .collect()
}

// ── Little group filter ──────────────────────────────────────────────────────

/// Filter magnetic operations to those that preserve the wave-vector.
///
/// For a **unitary** operation $$\{R|\mathbf{t}\}$$, the condition is
/// $$R^{-T}\mathbf{k} \equiv \mathbf{k} \pmod{\text{reciprocal lattice}}$$.
///
/// For an **anti-unitary** operation $$a = \mathcal{T}\{R|\mathbf{t}\}$$,
/// time reversal sends $$\mathbf{k} \to -\mathbf{k}$$, so the condition is
/// $$-R^{-T}\mathbf{k} \equiv \mathbf{k} \pmod{\text{reciprocal lattice}}$$.
///
/// In terms of integer components with denominator $$k_d$$:
///
/// ```text
/// unitary:     (R⁻ᵀ·k - k) ∈ reciprocal lattice
/// antiunitary: (-R⁻ᵀ·k - k) ∈ reciprocal lattice
/// ```
///
/// For centered conventional cells, integer components alone are not
/// sufficient: the reciprocal shift must also have integer phase against
/// every pure translation in the unitary translation subgroup.
pub fn filter_little_group(kx: i8, ky: i8, kz: i8, kd: i8, ops: &SymmetryOps) -> Vec<usize> {
    filter_little_group_with_transform(kx, ky, kz, kd, ops, None, None)
}

/// Filter operations that preserve the k-vector.
///
/// When `canonical_pure_translations` is provided (from the canonical H Hall
/// setting), the k-preservation phase check uses the FULL translation subgroup.
/// This is essential for centered groups (F/I/C/A) where the MSG-derived pure
/// translations may be only a subset, causing antiunitary ops to incorrectly
/// pass the filter.
pub fn filter_little_group_with_transform(
    kx: i8,
    ky: i8,
    kz: i8,
    kd: i8,
    ops: &SymmetryOps,
    setting_xf: Option<&SettingTransform>,
    canonical_pure_translations: Option<&[[f64; 3]]>,
) -> Vec<usize> {
    if kd == 0 {
        return (0..ops.len()).collect();
    }

    // ── Atomic transform validation ──────────────────────────────────────
    // Before building the transformed op list, verify that the setting
    // transform is valid for ALL operations.  If any single operation fails
    // to transform (non-integer rotation), reject the entire transform and
    // fall back to the raw MSG-frame coordinates.  This prevents mixed-frame
    // little groups where some ops are in Hall frame and others in MSG frame.
    if let Some(xf) = setting_xf {
        let all_ok = ops.operations.iter().all(|op| {
            xf.transform_rotation(&op.rotation).is_some()
                && xf
                    .transform_translation(&op.rotation, &op.translation)
                    .is_some()
        });
        if !all_ok {
            // Transform is not universally valid — use MSG frame.
            debug_log!("  LG filter: setting transform invalid, using MSG frame");
            return filter_little_group_with_transform(
                kx,
                ky,
                kz,
                kd,
                ops,
                None,
                canonical_pure_translations,
            );
        }
    }

    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let transformed: Vec<(Mat3I, [f64; 3], bool)> = ops
        .operations
        .iter()
        .map(|op| {
            if let Some(xf) = setting_xf {
                // SAFETY: validated above that all ops transform successfully.
                let rot = xf.transform_rotation(&op.rotation).unwrap();
                let trans = xf
                    .transform_translation(&op.rotation, &op.translation)
                    .unwrap();
                (rot, trans, op.time_reversal)
            } else {
                (op.rotation, op.translation, op.time_reversal)
            }
        })
        .collect();

    // Use canonical H translation subgroup when available (centered groups).
    // The MSG-derived pure translations may be a subset, causing weaker
    // k-preservation filtering that incorrectly admits antiunitary ops.
    let pure_translations: Vec<[f64; 3]> = match canonical_pure_translations {
        Some(t) => t.to_vec(),
        None => transformed
            .iter()
            .filter(|(rotation, _, time_reversal)| !time_reversal && *rotation == identity)
            .map(|(_, translation, _)| *translation)
            .collect(),
    };

    (0..ops.len())
        .filter(|&i| {
            seitz_preserves_k(
                &transformed[i].0,
                transformed[i].2,
                &pure_translations,
                kx,
                ky,
                kz,
                kd,
            )
        })
        .collect()
}

fn inverse_transpose_unimodular(r: &Mat3I) -> Option<[[i128; 3]; 3]> {
    let det = mat_get_determinant_i3_wide(r);
    if det != 1 && det != -1 {
        return None;
    }
    let r = r.map(|row| row.map(i128::from));
    let cofactors = [
        [
            r[1][1] * r[2][2] - r[1][2] * r[2][1],
            -(r[1][0] * r[2][2] - r[1][2] * r[2][0]),
            r[1][0] * r[2][1] - r[1][1] * r[2][0],
        ],
        [
            -(r[0][1] * r[2][2] - r[0][2] * r[2][1]),
            r[0][0] * r[2][2] - r[0][2] * r[2][0],
            -(r[0][0] * r[2][1] - r[0][1] * r[2][0]),
        ],
        [
            r[0][1] * r[1][2] - r[0][2] * r[1][1],
            -(r[0][0] * r[1][2] - r[0][2] * r[1][0]),
            r[0][0] * r[1][1] - r[0][1] * r[1][0],
        ],
    ];
    Some(cofactors.map(|row| row.map(|value| value * det)))
}

fn seitz_preserves_k(
    r: &Mat3I,
    time_reversal: bool,
    pure_translations: &[[f64; 3]],
    kx: i8,
    ky: i8,
    kz: i8,
    kd: i8,
) -> bool {
    if kd == 0 {
        return true;
    }
    let Some(reciprocal_rotation) = inverse_transpose_unimodular(r) else {
        return false;
    };
    let kd_i = i128::from(kd);
    let k = [kx, ky, kz].map(i128::from);
    let sign = if time_reversal { -1 } else { 1 };
    let mut reciprocal_shift = [0i128; 3];
    for i in 0..3 {
        let transformed = sign
            * (reciprocal_rotation[i][0] * k[0]
                + reciprocal_rotation[i][1] * k[1]
                + reciprocal_rotation[i][2] * k[2]);
        let delta = transformed - k[i];
        if delta % kd_i != 0 {
            return false;
        }
        reciprocal_shift[i] = delta / kd_i;
    }

    pure_translations.iter().all(|translation| {
        let phase: f64 = reciprocal_shift
            .iter()
            .zip(translation)
            .map(|(&shift, &t)| {
                // Preserve centering parity even when the reciprocal shift exceeds 2^53.
                let d = EXACT_SEITZ_TRANSLATION_DENOMINATOR;
                if (t * f64::from(d)).fract() == 0.0 {
                    (shift % i128::from(d)) as f64 * t
                } else {
                    shift as f64 * t
                }
            })
            .sum();
        (phase - phase.round()).abs() < 1e-8
    })
}

// ── Lattice arithmetic helpers ──────────────────────────────────────────────

/// Multiply a 3×3 integer matrix by a 3D integer vector.
#[inline]
pub fn mat_vec_i32(r: &Mat3I, v: &[i32; 3]) -> [i32; 3] {
    [
        r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2],
        r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2],
        r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2],
    ]
}

/// Add two [i32; 3] vectors.
#[inline]
pub fn add3(a: &[i32; 3], b: &[i32; 3]) -> [i32; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

// ── Seitz matching ───────────────────────────────────────────────────────────

/// Result of matching a computed Seitz operation to a stored one.
#[derive(Clone, Copy)]
pub struct SeitzMatch {
    /// Index of the matching operation in the stored list.
    pub op_index: usize,
    /// Lattice shift: $$\mathbf{L} = \mathbf{t}_{\text{comp}} - \mathbf{t}_{\text{stored}}$$
    /// (integer vector, may be non-zero when composed translation wraps
    /// around the unit cell).
    pub lattice_shift: [i32; 3],
}

/// Find a stored Seitz operation matching the given rotation and translation.
///
/// Matches by **rotation matrix first**, then finds the stored operation
/// whose translation differs from the computed one by a lattice vector.
///
/// For non-symmorphic groups, multiple operations can share the same
/// rotation but have different translations.  The first one whose
/// translation difference is integer (component-wise) is returned.
pub fn find_seitz(rot: &Mat3I, trans: &[f64; 3], ops: &[SeitzOp]) -> Option<SeitzMatch> {
    for (idx, op) in ops.iter().enumerate() {
        if op.rot[0][0] != rot[0][0]
            || op.rot[0][1] != rot[0][1]
            || op.rot[0][2] != rot[0][2]
            || op.rot[1][0] != rot[1][0]
            || op.rot[1][1] != rot[1][1]
            || op.rot[1][2] != rot[1][2]
            || op.rot[2][0] != rot[2][0]
            || op.rot[2][1] != rot[2][1]
            || op.rot[2][2] != rot[2][2]
        {
            continue;
        }

        // Same rotation — check if translations differ by an integer vector
        let d0 = trans[0] - op.trans[0];
        let d1 = trans[1] - op.trans[1];
        let d2 = trans[2] - op.trans[2];

        let l0 = d0.round();
        let l1 = d1.round();
        let l2 = d2.round();

        if (d0 - l0).abs() < SEITZ_TRANS_TOL
            && (d1 - l1).abs() < SEITZ_TRANS_TOL
            && (d2 - l2).abs() < SEITZ_TRANS_TOL
            && [l0, l1, l2]
                .iter()
                .all(|v| (f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(v))
        {
            return Some(SeitzMatch {
                op_index: idx,
                lattice_shift: [l0 as i32, l1 as i32, l2 as i32],
            });
        }
    }
    None
}

/// Compute the Bloch phase factor for a lattice shift at wave-vector k.
///
/// $$\phi = e^{+2\pi i\,\mathbf{k}\cdot\mathbf{L}}$$
///
/// where $$\mathbf{k} = (k_x,k_y,k_z)/k_d$$ in reciprocal lattice units and
/// $$\mathbf{L}$$ is an integer lattice vector. This raw interface treats a zero
/// denominator as unity. For checked exact arithmetic use [`KVector::translation_phase`].
pub fn bloch_phase(kx: i8, ky: i8, kz: i8, kd: i8, lattice: &[i32; 3]) -> Complex64 {
    let turns = [kx, ky, kz]
        .into_iter()
        .zip(lattice)
        .map(|(k, &l)| i128::from(k) * i128::from(l))
        .sum();
    Phase::from_turns(turns, i128::from(kd))
        .unwrap_or(Phase::ONE)
        .to_complex()
}

/// Compute the Bloch phase for a general translation, including fractional
/// centering and nonsymmorphic shifts between equivalent operation
/// representatives.
pub fn bloch_phase_f64(kx: i8, ky: i8, kz: i8, kd: i8, translation: &[f64; 3]) -> Complex64 {
    if kd == 0 {
        return Complex64::new(1.0, 0.0);
    }
    let theta = 2.0
        * std::f64::consts::PI
        * (kx as f64 * translation[0] + ky as f64 * translation[1] + kz as f64 * translation[2])
        / (kd as f64);
    Complex64::new(theta.cos(), theta.sin())
}

// ── Wigner test ──────────────────────────────────────────────────────────────

fn check_wigner_selection(
    characters: &[f64],
    indices: &[usize],
    magnetic_ops: &[SeitzOp],
    unitary_ops: &[SeitzOp],
    k_vector: KVector,
    representative: Option<usize>,
) -> Result<Vec<ExactSeitzOp>, WignerClassificationError> {
    if k_vector.denominator <= 0 {
        return Err(WignerClassificationError::new(
            "Wigner k-vector denominator must be positive",
        ));
    }
    if unitary_ops.is_empty() || characters.iter().any(|x| !x.is_finite()) {
        return Err(WignerClassificationError::new(
            "empty H operation table or non-finite Wigner character",
        ));
    }
    if let Some(index) = unitary_ops.iter().position(|op| op.timerev) {
        return Err(WignerClassificationError::new(format!(
            "H operation {index} must be unitary"
        )));
    }
    let [kx, ky, kz] = k_vector.numerators;
    let translations: Vec<_> = unitary_ops
        .iter()
        .filter(|op| op.rot == [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        .map(|op| op.trans)
        .collect();
    let preserves = |op: &SeitzOp| {
        seitz_preserves_k(
            &op.rot,
            op.timerev,
            &translations,
            kx,
            ky,
            kz,
            k_vector.denominator,
        )
    };
    // The representative form needs all unitary columns but only one antiunitary column.
    if let Some(index) = representative {
        let a0 = magnetic_ops.get(index).ok_or_else(|| {
            WignerClassificationError::new(format!(
                "antiunitary representative index {index} is out of range"
            ))
        })?;
        if !a0.timerev || !preserves(a0) {
            return Err(WignerClassificationError::new(
                "antiunitary representative must have time reversal and preserve k",
            ));
        }
    }
    let antiunitary = representative.is_none();
    let role = if antiunitary {
        "antiunitary"
    } else {
        "unitary"
    };
    let mut seen = vec![false; magnetic_ops.len()];
    for &index in indices {
        let op = magnetic_ops.get(index).ok_or_else(|| {
            WignerClassificationError::new(format!(
                "{role} operation index {index} is out of range"
            ))
        })?;
        if op.timerev != antiunitary {
            return Err(WignerClassificationError::new(format!(
                "magnetic operation {index} must be {role}"
            )));
        }
        if seen[index] {
            return Err(WignerClassificationError::new(format!(
                "duplicate {role} operation index {index}"
            )));
        }
        seen[index] = true;
    }
    if magnetic_ops
        .iter()
        .enumerate()
        .any(|(i, op)| op.timerev == antiunitary && seen[i] != preserves(op))
    {
        return Err(WignerClassificationError::new(format!(
            "{role} indices do not match the supplied little-group operations"
        )));
    }
    let exact_h = exact_seitz_table(unitary_ops).map_err(|error| {
        WignerClassificationError::new(format!(
            "unitary Hall table cannot enter exact Seitz arithmetic: {error}"
        ))
    })?;
    let inverse = if antiunitary {
        Some(
            ExactSeitzOp::try_from_seitz(&magnetic_ops[indices[0]])
                .and_then(|b| b.inverse_raw())
                .map_err(|error| {
                    WignerClassificationError::new(format!(
                        "cannot invert the antiunitary coset representative: {error}"
                    ))
                })?,
        )
    } else {
        None
    };
    // Cell changes may repeat or omit centering copies, but each b₀⁻¹b must be in Hₖ.
    let mut multiplicities = std::collections::HashMap::new();
    for op in unitary_ops.iter().filter(|op| preserves(op)) {
        multiplicities.insert(op.rot, 0usize);
    }
    for &index in indices {
        let member = ExactSeitzOp::try_from_seitz(&magnetic_ops[index])
            .and_then(|op| match inverse {
                Some(inv) => inv.compose_raw(&op),
                None => Ok(op),
            })
            .and_then(|op| reduce_exact_seitz(&op, &exact_h))
            .map_err(|error| {
                WignerClassificationError::new(format!(
                    "{role} operation {index} does not belong to the Seitz coset of H: {error}"
                ))
            })?;
        let count = multiplicities
            .get_mut(&exact_h[member.op_index].rot)
            .ok_or_else(|| {
                WignerClassificationError::new(format!(
                    "{role} operation {index} is outside the rotational coset"
                ))
            })?;
        *count += 1;
    }
    let mut counts = multiplicities.into_values();
    let expected = counts.next().unwrap_or_default();
    if expected == 0 || counts.any(|n| n != expected) {
        return Err(WignerClassificationError::new(format!(
            "incomplete {role} rotational coset"
        )));
    }
    Ok(exact_h)
}

/// Compute the Wigner test sum and classify the corep type.
///
/// # Mathematical definition
///
/// $$
/// W = \frac{1}{|H_{\mathbf{k}}|}
///     \sum_{h \in H_{\mathbf{k}}} \chi\big((a_0 h)^2\big)
/// $$
///
/// where $$(a_0 h)^2$$ is computed using **full Seitz arithmetic**:
///
/// 1. $$g_0 h = \{R_0 R_h \mid \mathbf{t}_0 + R_0 \mathbf{t}_h\}$$ (spatial part of a₀h)
/// 2. $$(g_0 h)^2 = g_0 h \circ g_0 h$$ (Seitz composition)
/// 3. Look up the result in $$H$$'s operation list, with Bloch phase for
///    any lattice shift
///
/// # Arguments
///
/// * `h_chars` — character table of H's irrep Δ (real-valued for PIR irreps)
/// * `unitary_mag_indices` — which magnetic ops are unitary AND in the little group
/// * `mag_seitz` — magnetic ops as SeitzOps (for computing a₀ and h)
/// * `h_seitz` — unitary subgroup H's ops as SeitzOps (for looking up (a₀h)²)
/// * `a0_idx` — index (into mag_seitz) of the anti-unitary coset representative
/// * `kx, ky, kz, kd` — wave-vector components for Bloch phase
///
/// # Classification
///
/// | W | Type | Dimension |
/// |---|------|-----------|
/// | ≈ +1 | A | d (same as H irrep) |
/// | ≈ -1 | B | 2d (Kramers doubling) |
/// | ≈ 0  | C | 2d (paired with conjugate) |
pub fn wigner_classify(
    h_chars: &[f64],
    group: WignerGroupContext<'_>,
    k_vector: KVector,
) -> Result<CorepType, WignerClassificationError> {
    let WignerGroupContext {
        unitary_indices: unitary_mag_indices,
        magnetic_ops: mag_seitz,
        unitary_ops: h_seitz,
        antiunitary_representative: a0_idx,
    } = group;
    let [kx, ky, kz] = k_vector.numerators;
    let kd = k_vector.denominator;
    if unitary_mag_indices.is_empty() {
        return Err(WignerClassificationError::new(
            "unitary little group is empty; Wigner indicator is undefined",
        ));
    }
    if h_chars.len() != h_seitz.len() {
        return Err(WignerClassificationError::new(format!(
            "character table length {} does not match unitary little-group order {}",
            h_chars.len(),
            h_seitz.len()
        )));
    }
    let exact_h = check_wigner_selection(
        h_chars,
        unitary_mag_indices,
        mag_seitz,
        h_seitz,
        k_vector,
        Some(a0_idx),
    )?;
    let a0 = &mag_seitz[a0_idx];
    let exact_a0 = ExactSeitzOp::try_from_seitz(a0).map_err(|error| {
        WignerClassificationError::new(format!(
            "antiunitary representative cannot enter exact Seitz arithmetic: {error}"
        ))
    })?;

    let mut w_sum = Complex64::ZERO;

    for &h_mag_idx in unitary_mag_indices {
        let h = &mag_seitz[h_mag_idx];

        let exact_h_op = ExactSeitzOp::try_from_seitz(h).map_err(|error| {
            WignerClassificationError::new(format!(
                "unitary operation index {h_mag_idx} cannot enter exact Seitz arithmetic: {error}"
            ))
        })?;
        let raw_square = exact_a0
            .compose_raw(&exact_h_op)
            .and_then(|product| product.compose_raw(&product))
            .map_err(|error| {
                WignerClassificationError::new(format!(
                    "exact square of (a0·h) failed for unitary operation index {h_mag_idx}: {error}"
                ))
            })?;
        let reduced = reduce_exact_seitz(&raw_square, &exact_h).map_err(|error| {
            WignerClassificationError::new(format!(
                "exact square of (a0·h) for unitary operation index {h_mag_idx} is absent from the unitary little group or is ambiguous: {error}"
            ))
        })?;
        debug_assert!(reduced.op_index < h_chars.len());

        let phase = bloch_phase(kx, ky, kz, kd, &reduced.lattice_shift);
        let contrib = h_chars[reduced.op_index] * phase;
        w_sum += contrib;
        debug_log!(
            "    wigner: h[{}]→H[{}] L={:?} ph={:.2} χ={:.2} → {:.2}",
            h_mag_idx,
            reduced.op_index,
            reduced.lattice_shift,
            phase,
            h_chars[reduced.op_index],
            contrib
        );
    }

    let n = unitary_mag_indices.len() as f64;
    let w = w_sum / n;

    // Strict classification: W must be quantized to 0, +1, or -1.
    debug_log!(
        "DEBUG wigner_classify: w_sum={:.4} n_unitary={} W={:.4} k=({},{},{})/{}",
        w_sum,
        unitary_mag_indices.len(),
        w,
        kx,
        ky,
        kz,
        kd
    );
    let tol = 1e-6;
    if w.im.abs() >= tol || !w.im.is_finite() {
        return Err(WignerClassificationError::new(
            "Wigner indicator has a non-real Bloch phase sum",
        ));
    }
    if (w.re - 1.0).abs() < tol {
        Ok(CorepType::A)
    } else if (w.re + 1.0).abs() < tol {
        Ok(CorepType::B)
    } else if w.norm() < tol {
        Ok(CorepType::C)
    } else {
        Err(WignerClassificationError::with_value(
            "Wigner indicator is non-quantized; expected 0, +1, or -1",
            w.re,
        ))
    }
}

// ── CIR-based Wigner test ───────────────────────────────────────────────────

/// Wigner test using CIR (complex) character tables.
///
/// For compound PIR irreps like Z1Z4 = Z1 ⊕ Z4, the underlying CIR
/// irreps Z1, Z4 are complex and may individually give Type C under
/// the antiunitary operation, even though the combined PIR gives Type A.
///
/// This function classifies one CIR component using a selected antiunitary
/// representative. Callers that already have the full antiunitary little-group
/// coset should prefer [`wigner_classify_cir_direct`].
///
/// A component-based caller should:
/// 1. Check `irrep.cir_component_count() > 0`
/// 2. Loop over components, call this function for each
/// 3. If any component gives Type C, the overall corep is Type C
///
/// $$ W = \frac{1}{|H|} \sum_{h \in H} \chi_{\text{CIR}}((a_0 h)^2) $$
///
/// where $$\chi_{\text{CIR}}$$ is complex-valued.  W is complex; we
/// classify by $$|W| < 0.01$$ → Type C, Re(W) > 0 → Type A, else Type B.
pub fn wigner_classify_cir(
    cir_chars: &[f64], // (re, im) pairs for one CIR component
    group: WignerGroupContext<'_>,
    k_vector: KVector,
) -> Result<CorepType, WignerClassificationError> {
    let WignerGroupContext {
        unitary_indices: unitary_mag_indices,
        magnetic_ops: mag_seitz,
        unitary_ops: h_seitz,
        antiunitary_representative: a0_idx,
    } = group;
    let [kx, ky, kz] = k_vector.numerators;
    let kd = k_vector.denominator;
    if unitary_mag_indices.is_empty() {
        return Err(WignerClassificationError::new(
            "unitary little group is empty; Wigner indicator is undefined",
        ));
    }
    let (pairs, remainder) = cir_chars.as_chunks::<2>();
    if !remainder.is_empty() || pairs.len() != h_seitz.len() {
        return Err(WignerClassificationError::new(format!(
            "CIR character count {} does not match unitary little-group order {}",
            cir_chars.len() / 2,
            h_seitz.len()
        )));
    }
    let exact_h = check_wigner_selection(
        cir_chars,
        unitary_mag_indices,
        mag_seitz,
        h_seitz,
        k_vector,
        Some(a0_idx),
    )?;
    let a0 = &mag_seitz[a0_idx];
    let exact_a0 = ExactSeitzOp::try_from_seitz(a0).map_err(|error| {
        WignerClassificationError::new(format!(
            "antiunitary representative cannot enter exact Seitz arithmetic: {error}"
        ))
    })?;
    let mut w_sum = Complex64::new(0.0, 0.0);
    #[cfg(feature = "debug-corep")]
    let mut n_plus = 0u32;
    #[cfg(feature = "debug-corep")]
    let mut n_minus = 0u32;

    for &h_mag_idx in unitary_mag_indices {
        let h = &mag_seitz[h_mag_idx];
        let exact_h_op = ExactSeitzOp::try_from_seitz(h).map_err(|error| {
            WignerClassificationError::new(format!(
                "unitary operation index {h_mag_idx} cannot enter exact Seitz arithmetic: {error}"
            ))
        })?;
        let raw_square = exact_a0
            .compose_raw(&exact_h_op)
            .and_then(|product| product.compose_raw(&product))
            .map_err(|error| {
                WignerClassificationError::new(format!(
                    "exact square of (a0·h) failed for unitary operation index {h_mag_idx}: {error}"
                ))
            })?;
        let reduced = reduce_exact_seitz(&raw_square, &exact_h).map_err(|error| {
            WignerClassificationError::new(format!(
                "exact square of (a0·h) for unitary operation index {h_mag_idx} is absent from the unitary little group or is ambiguous: {error}"
            ))
        })?;
        let phase = bloch_phase(kx, ky, kz, kd, &reduced.lattice_shift);
        let [re, im] = pairs[reduced.op_index];
        let chi = Complex64::new(re, im);
        w_sum += chi * phase;
        // Phase parity stats
        #[cfg(feature = "debug-corep")]
        if phase.re > 0.5 {
            n_plus += 1;
        } else if phase.re < -0.5 {
            n_minus += 1;
        }
        debug_log!(
            "    cir: h[{}]→H[{}] Lz_par={} ph={:.2} χ={:.2} → {:.2}",
            h_mag_idx,
            reduced.op_index,
            ((reduced.lattice_shift[2] % 2) + 2) % 2,
            phase,
            chi,
            chi * phase
        );
    }

    debug_log!("    phase stats: +={} -={}", n_plus, n_minus);
    let n = unitary_mag_indices.len() as f64;
    let w = w_sum / n;
    debug_log!(
        "DEBUG wigner_classify_cir: W=({:.8},{:.8}) |W|={:.4} k=({},{},{})/{}",
        w.re,
        w.im,
        w.norm(),
        kx,
        ky,
        kz,
        kd
    );

    let tol = 1e-6;
    if (w.re - 1.0).abs() < tol && w.im.abs() < tol {
        Ok(CorepType::A)
    } else if (w.re + 1.0).abs() < tol && w.im.abs() < tol {
        Ok(CorepType::B)
    } else if w.norm() < tol {
        Ok(CorepType::C)
    } else {
        Err(WignerClassificationError::with_value(
            "Non-quantized Wigner indicator; expected 0, +1, or -1",
            w.norm(),
        ))
    }
}

struct DirectCirInput<'a> {
    characters: &'a [[f64; 2]],
    antiunitary_indices: &'a [usize],
    magnetic_ops: &'a [SeitzOp],
    unitary_ops: &'a [SeitzOp],
    exact_h: Vec<ExactSeitzOp>,
    k_vector: KVector,
}

impl<'a> DirectCirInput<'a> {
    fn new(
        cir_chars: &'a [f64],
        antiunitary_indices: &'a [usize],
        magnetic_ops: &'a [SeitzOp],
        unitary_ops: &'a [SeitzOp],
        k_vector: KVector,
    ) -> Result<Self, WignerClassificationError> {
        if antiunitary_indices.is_empty() {
            return Err(WignerClassificationError::new(
                "antiunitary little-group coset is empty",
            ));
        }
        let (characters, remainder) = cir_chars.as_chunks::<2>();
        if unitary_ops.is_empty() || !remainder.is_empty() || characters.len() != unitary_ops.len()
        {
            return Err(WignerClassificationError::new(
                "CIR character pairs must match the nonempty H operation table",
            ));
        }
        let exact_h = check_wigner_selection(
            cir_chars,
            antiunitary_indices,
            magnetic_ops,
            unitary_ops,
            k_vector,
            None,
        )?;
        Ok(Self {
            characters,
            antiunitary_indices,
            magnetic_ops,
            unitary_ops,
            exact_h,
            k_vector,
        })
    }

    fn antiunitary(&self) -> impl Iterator<Item = (usize, &SeitzOp)> {
        self.antiunitary_indices
            .iter()
            .map(move |&index| (index, &self.magnetic_ops[index]))
    }

    fn character(&self, index: usize) -> Complex64 {
        let [re, im] = self.characters[index];
        Complex64::new(re, im)
    }
}

/// Wigner test evaluated directly over the antiunitary little-group coset.
///
/// This is algebraically equivalent to the `a0 * H` form used by
/// [`wigner_classify_cir`]. The first selected operation checks coset membership
/// only; each summand uses the supplied representative's unwrapped square.
///
/// The caller supplies the complete antiunitary little-group coset in the
/// chosen cell convention, with the selected operations, `h_seitz` and `k_vector`
/// in a common frame. `cir_chars` contains one (real, imaginary) pair per H
/// operation; H may include operations outside the little group. The selection
/// must cover the supplied k-preserving antiunitary columns and the rotational
/// coset. This low-level interface cannot authenticate the source UNI.
pub fn wigner_classify_cir_direct(
    cir_chars: &[f64],
    antiunitary_mag_indices: &[usize],
    mag_seitz: &[SeitzOp],
    h_seitz: &[SeitzOp],
    k_vector: KVector,
) -> Result<CorepType, WignerClassificationError> {
    let input = DirectCirInput::new(
        cir_chars,
        antiunitary_mag_indices,
        mag_seitz,
        h_seitz,
        k_vector,
    )?;
    let [kx, ky, kz] = input.k_vector.numerators;
    let kd = input.k_vector.denominator;

    let mut sum = Complex64::ZERO;
    for (b_idx, b) in input.antiunitary() {
        let exact_b = ExactSeitzOp::try_from_seitz(b).map_err(|error| {
            WignerClassificationError::new(format!(
                "antiunitary operation {b_idx} cannot enter exact Seitz arithmetic: {error}"
            ))
        })?;
        let raw_square = exact_b.compose_raw(&exact_b).map_err(|error| {
            WignerClassificationError::new(format!(
                "exact square of antiunitary operation {b_idx} failed: {error}"
            ))
        })?;
        let reduced = reduce_exact_seitz(&raw_square, &input.exact_h).map_err(|error| {
            WignerClassificationError::new(format!(
                "exact square of antiunitary operation {b_idx} is absent from the unitary little group or is ambiguous: {error}"
            ))
        })?;
        let phase = bloch_phase(kx, ky, kz, kd, &reduced.lattice_shift);
        sum += input.character(reduced.op_index) * phase;
    }

    let w = sum / input.antiunitary_indices.len() as f64;
    debug_log!(
        "DEBUG wigner_classify_cir_direct: W=({:.8},{:.8}) |W|={:.4} k=({},{},{})/{}",
        w.re,
        w.im,
        w.norm(),
        kx,
        ky,
        kz,
        kd
    );

    let tol = 1e-6;
    if (w.re - 1.0).abs() < tol && w.im.abs() < tol {
        Ok(CorepType::A)
    } else if (w.re + 1.0).abs() < tol && w.im.abs() < tol {
        Ok(CorepType::B)
    } else if w.norm() < tol {
        Ok(CorepType::C)
    } else {
        Err(WignerClassificationError::with_value(
            "Non-quantized direct antiunitary-coset Wigner indicator; expected 0, +1, or -1",
            w.norm(),
        ))
    }
}

// ── Phase 1: Setting-transform oracle (2026-06-19) ─────────────────────────

/// A basis-origin transformation between coordinate frames.
///
/// Convention (matching `magnetic_spacegroup.rs`):
///
/// ```text
/// x_hall = T · x_msg + s
/// R_hall = T · R_msg · T⁻¹
/// t_hall = s - R_hall·s + T·t_msg   (mod Z³)
/// ```
#[derive(Debug, Clone)]
pub struct SettingTransform {
    pub basis: Mat3,
    pub origin: [f64; 3],
}

impl SettingTransform {
    pub fn identity() -> Self {
        SettingTransform {
            basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            origin: [0.0; 3],
        }
    }

    /// Compose two transforms: `self` (A→B) followed by `other` (B→C),
    /// giving A→C.  The formula follows from `x_B = P_1·x_A + s_1` and
    /// `x_C = P_2·x_B + s_2`:
    ///
    /// ```text
    /// P_total = P_2 · P_1
    /// s_total = P_2 · s_1 + s_2   (mod Z³)
    /// ```
    ///
    /// Translation components are taken modulo 1 since they represent
    /// origin shifts in fractional coordinates.
    pub fn then(&self, other: &SettingTransform) -> SettingTransform {
        let p1 = self.basis;
        let s1 = self.origin;
        let p2 = other.basis;
        let s2 = other.origin;
        // P_total = P_2 · P_1
        let basis = mat_multiply_matrix_d3(&p2, &p1);
        // s_total = P_2 · s_1 + s_2 (mod Z³)
        let mut origin = [0.0f64; 3];
        for i in 0..3 {
            let ps: f64 = (0..3).map(|j| p2[i][j] * s1[j]).sum();
            origin[i] = (ps + s2[i]) % 1.0;
            if origin[i] < 0.0 {
                origin[i] += 1.0;
            }
        }
        SettingTransform { basis, origin }
    }

    /// Apply the forward transform to a rotation matrix.
    /// Returns `None` when the setting-transform basis is not invertible, or
    /// when the transform does not produce an integer rotation (i.e. the
    /// setting transform is invalid for this MSG frame).
    pub fn transform_rotation(&self, r_msg: &Mat3I) -> Option<Mat3I> {
        let t = self.basis;
        let t_inv = mat_inverse_matrix_d3(&t, 1e-10).ok()?;
        let mut transformed = [[0.0f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                transformed[i][j] = (0..3)
                    .flat_map(|a| (0..3).map(move |b| t[i][a] * r_msg[a][b] as f64 * t_inv[b][j]))
                    .sum();
            }
        }
        let mut result = [[0i32; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let rounded = transformed[i][j].round();
                if !(f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&rounded)
                    || (transformed[i][j] - rounded).abs() > 1e-8
                {
                    return None;
                }
                result[i][j] = rounded as i32;
            }
        }
        Some(result)
    }

    /// Transform a translation modulo the destination cell.
    pub fn transform_translation(&self, r_msg: &Mat3I, t_msg: &[f64; 3]) -> Option<[f64; 3]> {
        self.transform_seitz(r_msg, t_msg).map(|(_, t)| t)
    }

    /// Transform (R|t), reducing the translation modulo the destination cell.
    /// Returns `None` for a failed rotation transform or non-finite translation.
    pub fn transform_seitz(&self, rot: &Mat3I, trans: &[f64; 3]) -> Option<(Mat3I, [f64; 3])> {
        let (rotation, translation) = self.transform_seitz_unreduced(rot, trans)?;
        Some((rotation, translation.map(|v| v.rem_euclid(1.0))))
    }

    /// Transform a representative without discarding its integer translation.
    /// `t' = s − R' s + T t` uses the supplied origin, not a freshly reduced one.
    /// Returns `None` for a failed rotation transform or non-finite translation.
    pub fn transform_seitz_unreduced(
        &self,
        rot: &Mat3I,
        trans: &[f64; 3],
    ) -> Option<(Mat3I, [f64; 3])> {
        let rotation = self.transform_rotation(rot)?;
        let s = self.origin;
        let translation = std::array::from_fn(|i| {
            let rs: f64 = (0..3).map(|j| f64::from(rotation[i][j]) * s[j]).sum();
            let tt: f64 = (0..3).map(|j| self.basis[i][j] * trans[j]).sum();
            s[i] - rs + tt
        });
        translation
            .iter()
            .all(|t| t.is_finite())
            .then_some((rotation, translation))
    }
}

/// Multiply two 3×3 i32 matrices: C = A·B.
fn mat_multiply_3i_3i(a: &[[i32; 3]; 3], b: &[[i32; 3]; 3]) -> [[i32; 3]; 3] {
    let mut c = [[0i32; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    c
}

/// Inverse of a signed-permutation 3×3 matrix (det=±1, integer entries).
fn mat_inverse_3i(m: &[[i32; 3]; 3]) -> [[i32; 3]; 3] {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    // For signed permutations, inverse = (1/det) * transpose of cofactor matrix.
    // Since det = ±1 and entries are integers, the inverse is also integer.
    let inv_det = det; // det = ±1
    let mut inv = [[0i32; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let a = m[(j + 1) % 3][(i + 1) % 3] * m[(j + 2) % 3][(i + 2) % 3]
                - m[(j + 1) % 3][(i + 2) % 3] * m[(j + 2) % 3][(i + 1) % 3];
            inv[i][j] = inv_det * a;
        }
    }
    inv
}

/// Enumerate all 48 signed-permutation 3×3 matrices.
///
/// Each matrix has exactly one non-zero entry per row and column, with value ±1.
/// These are the orthogonal unimodular matrices — the only 3×3 integer matrices
/// with determinant ±1 whose inverse is also integer and whose rows are orthogonal.
pub fn enumerate_signed_permutations() -> Vec<[[i32; 3]; 3]> {
    let mut results = Vec::with_capacity(48);
    let signs = [
        [1, 1, 1],
        [1, 1, -1],
        [1, -1, 1],
        [1, -1, -1],
        [-1, 1, 1],
        [-1, 1, -1],
        [-1, -1, 1],
        [-1, -1, -1],
    ];
    let perms: [[usize; 3]; 6] = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    for sign in &signs {
        for perm in &perms {
            let mut m = [[0i32; 3]; 3];
            for (row, &col) in perm.iter().enumerate() {
                m[row][col] = sign[row];
            }
            results.push(m);
        }
    }
    results
}

/// All unimodular 3×3 integer matrices with entries in {-1, 0, 1}.
///
/// Includes the 48 signed-permutations plus crystallographic shear
/// transformations (GL(3,Z) shears).  These are needed for Hall-setting
/// pairs that differ by more than axis permutation, e.g. monoclinic
/// unique-axis conversions (Hall 73↔72 for P2/c).
/// Cached unimodular bases — computed once, reused across all
/// `find_setting_transform` calls.  Avoids generating 6,960 matrices
/// per call (the main performance regression noted by codex review).
static UNIMODULAR_BASES: OnceLock<Vec<[[i32; 3]; 3]>> = OnceLock::new();

pub fn enumerate_unimodular_bases() -> &'static Vec<[[i32; 3]; 3]> {
    UNIMODULAR_BASES.get_or_init(compute_unimodular_bases)
}

fn compute_unimodular_bases() -> Vec<[[i32; 3]; 3]> {
    // Start with the 48 signed-permutations.
    let mut results = enumerate_signed_permutations();
    let seen: std::collections::HashSet<[[i32; 3]; 3]> = results.iter().copied().collect();
    // Generate all matrices with entries in {-1, 0, 1} and determinant ±1.
    let vals = [-1i32, 0, 1];
    for a00 in &vals {
        for a01 in &vals {
            for a02 in &vals {
                for a10 in &vals {
                    for a11 in &vals {
                        for a12 in &vals {
                            for a20 in &vals {
                                for a21 in &vals {
                                    for a22 in &vals {
                                        let m = [
                                            [*a00, *a01, *a02],
                                            [*a10, *a11, *a12],
                                            [*a20, *a21, *a22],
                                        ];
                                        if seen.contains(&m) {
                                            continue;
                                        }
                                        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                                            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                                            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
                                        if det == 1 || det == -1 {
                                            results.push(m);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    results
}

/// Find all setting transforms `(T, s)` that satisfy:
///
/// ```text
/// x_hall = T · x_msg + s
/// R_hall = T · R_msg · T⁻¹
/// t_hall = s - R_hall·s + T·t_msg   (mod Z³)
/// ```
///
/// Returns all valid `(T, s)` pairs.  If the rotation multisets already match
/// without any basis change, the identity `T=I` is tried with origin solving.
pub fn find_setting_transform(
    msg_rots: &[[[i32; 3]; 3]],
    msg_trans: &[[f64; 3]],
    hall_rots: &[[[i32; 3]; 3]],
    hall_trans: &[[f64; 3]],
) -> Vec<SettingTransform> {
    XF_CALLED.fetch_add(1, Ordering::Relaxed);
    let mut results = Vec::new();
    let validate_xf = |xf: &SettingTransform| -> bool {
        msg_rots.iter().zip(msg_trans.iter()).all(|(r, tm)| {
            let Some(xf_r) = xf.transform_rotation(r) else {
                return false;
            };
            let Some(xf_t) = xf.transform_translation(r, tm) else {
                return false;
            };
            hall_rots.iter().zip(hall_trans.iter()).any(|(hr, ht)| {
                *hr == xf_r && {
                    let d0 = xf_t[0] - ht[0];
                    let d1 = xf_t[1] - ht[1];
                    let d2 = xf_t[2] - ht[2];
                    (d0 - d0.round()).abs() < SEITZ_TRANS_TOL
                        && (d1 - d1.round()).abs() < SEITZ_TRANS_TOL
                        && (d2 - d2.round()).abs() < SEITZ_TRANS_TOL
                }
            })
        })
    };

    // The alternate-origin Hall pairs selected by the generated ISO-IR data
    // use eighth-cell fractions (quarters and 3/8 are the common cases). The
    // linear solver below assumes a greedy one-to-one pairing of equal
    // rotations; that pairing is underdetermined for centered settings and
    // can reject a perfectly valid origin. Keep this small exact grid as a
    // deterministic fallback for the identity-basis case.
    let identity_grid_origin = || -> Option<[f64; 3]> {
        let denominator = 8.0;
        for ix in 0..8 {
            for iy in 0..8 {
                for iz in 0..8 {
                    let origin = [
                        ix as f64 / denominator,
                        iy as f64 / denominator,
                        iz as f64 / denominator,
                    ];
                    let xf = SettingTransform {
                        basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                        origin,
                    };
                    if validate_xf(&xf) {
                        return Some(origin);
                    }
                }
            }
        }
        None
    };

    // Try identity basis first.
    if rotation_multiset_eq(msg_rots, hall_rots) {
        if let Some(s) = solve_origin_for_t(
            &[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            msg_rots,
            msg_trans,
            hall_rots,
            hall_trans,
        ) {
            let xf = SettingTransform {
                basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                origin: s,
            };
            if validate_xf(&xf) {
                XF_FOUND.fetch_add(1, Ordering::Relaxed);
                XF_IDENTITY.fetch_add(1, Ordering::Relaxed);
                let origin_nz = s[0].abs() > 1e-8 || s[1].abs() > 1e-8 || s[2].abs() > 1e-8;
                if origin_nz {
                    XF_NONZERO_ORIGIN.fetch_add(1, Ordering::Relaxed);
                }
                results.push(xf);
                return results;
            }
        }
        if let Some(s) = identity_grid_origin() {
            XF_FOUND.fetch_add(1, Ordering::Relaxed);
            XF_IDENTITY.fetch_add(1, Ordering::Relaxed);
            if s.iter().any(|value| value.abs() > 1e-8) {
                XF_NONZERO_ORIGIN.fetch_add(1, Ordering::Relaxed);
            }
            results.push(SettingTransform {
                basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                origin: s,
            });
            return results;
        }
        // Identity basis matches rotations but either origin solving or the
        // full Seitz-set validation failed. Let the loop try other bases.
    }

    // Use enumerate_unimodular_bases() instead of signed-permutations only.
    // GL(3,Z) shear matrices (e.g. [[-1,0,-1],[0,-1,0],[0,0,-1]] for
    // monoclinic Hall 73→72) have entries in {-1,0,1} and det=±1, and
    // are included in this expanded candidate pool.
    for t in enumerate_unimodular_bases() {
        let t_inv = mat_inverse_3i(t);
        let xf_rots: Vec<[[i32; 3]; 3]> = msg_rots
            .iter()
            .map(|r| {
                let tmp = mat_multiply_3i_3i(t, r);
                mat_multiply_3i_3i(&tmp, &t_inv)
            })
            .collect();
        if !rotation_multiset_eq(&xf_rots, hall_rots) {
            continue;
        }
        if let Some(s) = solve_origin_for_t(t, msg_rots, msg_trans, hall_rots, hall_trans) {
            let xf = SettingTransform {
                basis: t.map(|row| row.map(|value| value as f64)),
                origin: s,
            };
            if !validate_xf(&xf) {
                continue;
            }
            XF_NON_IDENTITY.fetch_add(1, Ordering::Relaxed);
            let origin_nz = s[0].abs() > 1e-8 || s[1].abs() > 1e-8 || s[2].abs() > 1e-8;
            if origin_nz {
                XF_NONZERO_ORIGIN.fetch_add(1, Ordering::Relaxed);
            }
            results.push(xf);
        }
    }
    // If no candidate passed the origin solver, try zero-origin with full
    // Seitz-set validation.  This catches Hall pairs where the rotation
    // multisets match (same SG, same axis convention) but the origin solver
    // fails due to identity-row consistency not being checked (see
    // solve_origin_for_t).  For these cases, a zero origin may be correct
    // if the only difference is trivial axis permutation.
    if results.is_empty() {
        // Check if rotations already match (no permutation needed).
        if rotation_multiset_eq(msg_rots, hall_rots) {
            let xf = SettingTransform::identity();
            if validate_xf(&xf) {
                results.push(xf);
            }
        }
        // Use enumerate_unimodular_bases() for the same reason as above:
        // GL(3,Z) shears are needed for monoclinic unique-axis conversions.
        for t in enumerate_unimodular_bases() {
            let t_inv = mat_inverse_3i(t);
            let xf_rots: Vec<[[i32; 3]; 3]> = msg_rots
                .iter()
                .map(|r| {
                    let tmp = mat_multiply_3i_3i(t, r);
                    mat_multiply_3i_3i(&tmp, &t_inv)
                })
                .collect();
            if !rotation_multiset_eq(&xf_rots, hall_rots) {
                continue;
            }
            let xf = SettingTransform {
                basis: t.map(|row| row.map(|value| value as f64)),
                origin: [0.0; 3],
            };
            if validate_xf(&xf) {
                results.push(xf);
            }
        }
    }

    if !results.is_empty() {
        XF_FOUND.fetch_add(1, Ordering::Relaxed);
    }
    if results.len() > 1 {
        XF_AMBIGUOUS.fetch_add(1, Ordering::Relaxed);
    }
    results
}

/// For a given basis T, solve the origin s from the translation equations:
///
/// ```text
/// (I - R_hall) · s  ≡  t_hall - T·t_msg   (mod Z³)
/// ```
///
/// Builds a rotation correspondence (msg_idx → hall_idx) via greedy matching,
/// then solves the over-determined modulo-1 linear system by Gaussian
/// elimination over ℝ³ followed by a modulo-consistency check.
fn solve_origin_for_t(
    t: &[[i32; 3]; 3],
    msg_rots: &[[[i32; 3]; 3]],
    msg_trans: &[[f64; 3]],
    hall_rots: &[[[i32; 3]; 3]],
    hall_trans: &[[f64; 3]],
) -> Option<[f64; 3]> {
    // Build greedy rotation correspondence.
    let t_inv = mat_inverse_3i(t);
    let mut hall_used = vec![false; hall_rots.len()];
    let mut pairs: Vec<(usize, usize)> = Vec::new(); // (msg_idx, hall_idx)

    for (mi, mr) in msg_rots.iter().enumerate() {
        let tmp = mat_multiply_3i_3i(t, mr);
        let xf_r = mat_multiply_3i_3i(&tmp, &t_inv);
        let pos = hall_rots
            .iter()
            .enumerate()
            .position(|(j, hr)| *hr == xf_r && !hall_used[j]);
        if let Some(hi) = pos {
            hall_used[hi] = true;
            pairs.push((mi, hi));
        }
    }
    if pairs.is_empty() {
        return None;
    }

    // Collect scalar equations  A·s ≡ b (mod 1).
    // Each operation pair gives up to 3 independent scalar rows.
    let mut eqs: Vec<([f64; 3], f64)> = Vec::with_capacity(3 * pairs.len());

    for &(msg_idx, hall_idx) in &pairs {
        let rh = hall_rots[hall_idx];
        let a_row0 = [1.0 - rh[0][0] as f64, -rh[0][1] as f64, -rh[0][2] as f64];
        let a_row1 = [-rh[1][0] as f64, 1.0 - rh[1][1] as f64, -rh[1][2] as f64];
        let a_row2 = [-rh[2][0] as f64, -rh[2][1] as f64, 1.0 - rh[2][2] as f64];

        let th = hall_trans[hall_idx];
        let tm = msg_trans[msg_idx];
        let tt: [f64; 3] = [
            t[0][0] as f64 * tm[0] + t[0][1] as f64 * tm[1] + t[0][2] as f64 * tm[2],
            t[1][0] as f64 * tm[0] + t[1][1] as f64 * tm[1] + t[1][2] as f64 * tm[2],
            t[2][0] as f64 * tm[0] + t[2][1] as f64 * tm[1] + t[2][2] as f64 * tm[2],
        ];
        let b = [th[0] - tt[0], th[1] - tt[1], th[2] - tt[2]];

        // Only keep rows where A is not trivially zero (R ≠ I for that row).
        // For the identity rotation, A = 0 and we get 0 ≡ b, which is a
        // consistency condition rather than a constraint on s.
        let keep_row =
            |a: &[f64; 3]| a[0].abs() > 1e-12 || a[1].abs() > 1e-12 || a[2].abs() > 1e-12;
        if keep_row(&a_row0) {
            eqs.push((a_row0, b[0]));
        }
        if keep_row(&a_row1) {
            eqs.push((a_row1, b[1]));
        }
        if keep_row(&a_row2) {
            eqs.push((a_row2, b[2]));
        }
    }

    if eqs.is_empty() {
        // No non-trivial constraints — any origin works.
        return Some([0.0; 3]);
    }

    // Gaussian elimination over ℝ (augmented matrix: [A | b]).
    let mut aug: Vec<[f64; 4]> = eqs.iter().map(|(a, b)| [a[0], a[1], a[2], *b]).collect();
    let mut pivot_row = 0usize;

    for col in 0..3 {
        // Find pivot.
        let best = aug
            .iter()
            .enumerate()
            .skip(pivot_row)
            .find_map(|(row, values)| (values[col].abs() > 1e-12).then_some(row));
        let pr = match best {
            Some(r) => r,
            None => continue,
        };
        aug.swap(pivot_row, pr);

        // Normalize pivot row.
        let pv = aug[pivot_row][col];
        for value in aug[pivot_row].iter_mut().skip(col) {
            *value /= pv;
        }

        // Eliminate other rows.
        let pivot = aug[pivot_row];
        for (r, row) in aug.iter_mut().enumerate() {
            if r == pivot_row {
                continue;
            }
            let factor = row[col];
            if factor.abs() < 1e-12 {
                continue;
            }
            for (value, &pivot_value) in row.iter_mut().zip(&pivot).skip(col) {
                *value -= factor * pivot_value;
            }
        }
        pivot_row += 1;
    }

    // Read solution: for each column 0..2, if there's a pivot row with a 1,
    // read s[col] from the RHS; otherwise set to 0.
    let mut s = [0.0f64; 3];
    for col in 0..3 {
        let pr = (0..pivot_row).find(|&r| (aug[r][col] - 1.0).abs() < 1e-12);
        if let Some(r) = pr {
            s[col] = aug[r][3];
        }
        // else: free variable, keep 0
    }

    // Verify: for every original equation, (A·s - b) must be integer.
    for (a, b) in &eqs {
        let residual = a[0] * s[0] + a[1] * s[1] + a[2] * s[2] - b;
        let frac = residual - residual.round();
        if frac.abs() > 1e-8 {
            return None;
        }
    }

    // Normalize s to [0, 1).
    for value in &mut s {
        *value = (*value % 1.0 + 1.0) % 1.0;
        if value.abs() < 1e-10 {
            *value = 0.0;
        }
        if (*value - 1.0).abs() < 1e-10 {
            *value = 0.0;
        }
    }

    Some(s)
}

/// Compare two rotation multisets for equality (order-independent).
pub fn rotation_multiset_eq(a: &[[[i32; 3]; 3]], b: &[[[i32; 3]; 3]]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut b_used = vec![false; b.len()];
    for ra in a {
        let mut found = false;
        for (j, rb) in b.iter().enumerate() {
            if !b_used[j] && ra == rb {
                b_used[j] = true;
                found = true;
                break;
            }
        }
        if !found {
            return false;
        }
    }
    true
}

/// Verify that `h_seitz` operation ordering matches the CIR character table.
/// Prints all operations with their characters for manual inspection.
#[cfg(test)]
pub fn debug_char_order(cir_chars: &[f64], h_seitz: &[SeitzOp], _label: &str) {
    debug_log!("=== Character order check: {} ===", _label);
    for (i, op) in h_seitz.iter().enumerate() {
        let _re = cir_chars.get(2 * i).copied().unwrap_or(999.0);
        let _im = cir_chars.get(2 * i + 1).copied().unwrap_or(999.0);
        let _is_id = op.rot[0][0] == 1
            && op.rot[0][1] == 0
            && op.rot[0][2] == 0
            && op.rot[1][0] == 0
            && op.rot[1][1] == 1
            && op.rot[1][2] == 0
            && op.rot[2][0] == 0
            && op.rot[2][1] == 0
            && op.rot[2][2] == 1
            && op.trans[0].abs() < 0.01
            && op.trans[1].abs() < 0.01
            && op.trans[2].abs() < 0.01;
        debug_log!(
            "  H[{}]: R=[{},{},{};{},{},{};{},{},{}] t=({:.3},{:.3},{:.3}) chi=({:.3},{:.3}){}",
            i,
            op.rot[0][0],
            op.rot[0][1],
            op.rot[0][2],
            op.rot[1][0],
            op.rot[1][1],
            op.rot[1][2],
            op.rot[2][0],
            op.rot[2][1],
            op.rot[2][2],
            op.trans[0],
            op.trans[1],
            op.trans[2],
            _re,
            _im,
            if _is_id { " ← ID" } else { "" },
        );
    }
}

/// Diagnostic: unwrapped Seitz square without intermediate normalization.
/// Computes (g₀h)² directly from raw translations, then compares
/// with the normalized+matched result.  Used to debug phase parity.
pub fn debug_unwrapped_square(
    h_mag_idx: usize,
    group: WignerGroupContext<'_>,
    k_vector: KVector,
) -> Result<(), WignerClassificationError> {
    let a0_idx = group.antiunitary_representative;
    let mag_seitz = group.magnetic_ops;
    let h_seitz = group.unitary_ops;
    let [kx, ky, kz] = k_vector.numerators;
    let kd = k_vector.denominator;
    if kd <= 0 {
        return Err(WignerClassificationError::new(
            "Wigner k-vector denominator must be positive",
        ));
    }
    let a0 = mag_seitz.get(a0_idx).ok_or_else(|| {
        WignerClassificationError::new("diagnostic a0 operation index is out of range")
    })?;
    let h = mag_seitz.get(h_mag_idx).ok_or_else(|| {
        WignerClassificationError::new("diagnostic H operation index is out of range")
    })?;
    if !a0.timerev || h.timerev {
        return Err(WignerClassificationError::new(
            "diagnostic operations have incorrect unitary/antiunitary roles",
        ));
    }

    // Step 1: g₀h raw (no normalization)
    let rc = mat_multiply_matrix_i3_checked(&a0.rot, &h.rot)
        .map_err(|_| WignerClassificationError::new("diagnostic rotation product overflow"))?;
    let r0_th = mat_vec_f64(&a0.rot, &h.trans);
    let tc_raw = [
        a0.trans[0] + r0_th[0],
        a0.trans[1] + r0_th[1],
        a0.trans[2] + r0_th[2],
    ];

    // Step 2: (g₀h)² raw
    let rsq = mat_multiply_matrix_i3_checked(&rc, &rc)
        .map_err(|_| WignerClassificationError::new("diagnostic rotation square overflow"))?;
    let rc_tc = mat_vec_f64(&rc, &tc_raw);
    let tsq_raw = [
        tc_raw[0] + rc_tc[0],
        tc_raw[1] + rc_tc[1],
        tc_raw[2] + rc_tc[2],
    ];

    debug_log!("=== unwrapped square: h[{}] ===", h_mag_idx);
    debug_log!("  a0: R={:?}, t={:?}", a0.rot, a0.trans);
    debug_log!("  h : R={:?}, t={:?}", h.rot, h.trans);
    debug_log!("  g0h raw: R={:?}, t={:?}", rc, tc_raw);
    debug_log!("  sq raw : R={:?}, t={:?}", rsq, tsq_raw);

    // Normalize for matching
    let (tsq_mod, _l_reduce) = reduce01_with_lattice(&tsq_raw);
    debug_log!("  sq mod : t={:?}, L_reduce={:?}", tsq_mod, _l_reduce);

    if let Some(m) = find_seitz(&rsq, &tsq_mod, h_seitz) {
        let stored_t = &h_seitz[m.op_index].trans;
        // Direct lattice difference: tsq_raw - stored_t
        let l_direct = [
            (tsq_raw[0] - stored_t[0]).round() as i32,
            (tsq_raw[1] - stored_t[1]).round() as i32,
            (tsq_raw[2] - stored_t[2]).round() as i32,
        ];
        let _lz_par = ((l_direct[2] % 2) + 2) % 2;
        let _phase = bloch_phase(kx, ky, kz, kd, &l_direct);

        debug_log!("  matched H[{}]: t_stored={:?}", m.op_index, stored_t);
        debug_log!(
            "  L_direct={:?} Lz_par={} phase={:.2}",
            l_direct,
            _lz_par,
            _phase
        );
        debug_log!(
            "  m.lattice_shift={:?} (from normalized match)",
            m.lattice_shift
        );
    } else {
        debug_log!("  NOT FOUND in h_seitz");
    }
    Ok(())
}

/// Diagnostic: direct anti-coset Wigner sum.
/// Uses ALL antiunitary little-group ops b directly (not a₀h construction).
/// If this gives different phase parity than wigner_classify_cir,
/// the a₀h construction is wrong.
pub fn wigner_direct_anti_coset(
    cir_chars: &[f64],
    anti_lg_indices: &[usize],
    mag_seitz: &[SeitzOp],
    h_seitz: &[SeitzOp],
    k_vector: KVector,
) -> Result<Complex64, WignerClassificationError> {
    let input = DirectCirInput::new(cir_chars, anti_lg_indices, mag_seitz, h_seitz, k_vector)?;
    let [kx, ky, kz] = input.k_vector.numerators;
    let kd = input.k_vector.denominator;
    let mut sum = Complex64::ZERO;
    #[cfg(feature = "debug-corep")]
    let mut n_plus = 0u32;
    #[cfg(feature = "debug-corep")]
    let mut n_minus = 0u32;

    for (b_idx, b) in input.antiunitary() {
        let (sq, mut total_lattice) = checked_compose_seitz(b, b).ok_or_else(|| {
            WignerClassificationError::new(format!("unrepresentable direct square b[{b_idx}]²"))
        })?;
        let m = find_seitz(&sq.rot, &sq.trans, input.unitary_ops).ok_or_else(|| {
            WignerClassificationError::new(format!(
                "direct antiunitary square b[{b_idx}]² was not found in H"
            ))
        })?;

        for (term, shift) in total_lattice.iter_mut().zip(m.lattice_shift) {
            *term = term.checked_add(shift).ok_or_else(|| {
                WignerClassificationError::new(format!("lattice shift overflow in b[{b_idx}]²"))
            })?;
        }
        let phase = bloch_phase(kx, ky, kz, kd, &total_lattice);
        let chi = input.character(m.op_index);
        let contrib = chi * phase;
        sum += contrib;

        #[cfg(feature = "debug-corep")]
        if phase.re > 0.5 {
            n_plus += 1;
        } else if phase.re < -0.5 {
            n_minus += 1;
        }

        debug_log!(
            "  direct: b[{}]^2→H[{}] L={:?} ph={:.2} χ={:.2} → {:.2}",
            b_idx,
            m.op_index,
            total_lattice,
            phase,
            chi,
            contrib
        );
    }
    let w = sum / input.antiunitary_indices.len() as f64;
    debug_log!("  direct anti stats: +={} -={} W={:.4}", n_plus, n_minus, w);
    Ok(w)
}

/// Input, frame, or square-reduction failure of the direct spinor Wigner test.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DirectAntiFailure {
    MissingSpinData,
    OriginSolveFailed,
    InvalidWaveVector,
    InvalidOperation,
    WrongOperationRole,
    DuplicateOperation,
    IncompleteLittleGroup,
    ArithmeticOverflow,
    IndexOutOfRange,
    CharacterTableMismatch,
    SpinTableMismatch,
    SettingTransformFailed,
    SquareNotInSpinTable,
    SquareOutsideLittleGroup,
    SquareTranslationMismatch,
    AntiunitarySpinLookup,
    AntiunitarySu2Missing,
    SquareSu2Missing,
    Su2LiftMismatch,
    NonQuantized,
}

impl DirectAntiFailure {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::MissingSpinData => "missing_spin_data",
            Self::OriginSolveFailed => "origin_solve_failed",
            Self::InvalidWaveVector => "invalid_wave_vector",
            Self::InvalidOperation => "invalid_operation",
            Self::WrongOperationRole => "wrong_operation_role",
            Self::DuplicateOperation => "duplicate_operation",
            Self::IncompleteLittleGroup => "incomplete_little_group",
            Self::ArithmeticOverflow => "arithmetic_overflow",
            Self::IndexOutOfRange => "index_out_of_range",
            Self::CharacterTableMismatch => "character_table_mismatch",
            Self::SpinTableMismatch => "spin_table_mismatch",
            Self::SettingTransformFailed => "setting_transform_failed",
            Self::SquareNotInSpinTable => "square_not_in_spin_table",
            Self::SquareOutsideLittleGroup => "square_outside_little_group",
            Self::SquareTranslationMismatch => "square_translation_mismatch",
            Self::AntiunitarySpinLookup => "antiunitary_spin_lookup",
            Self::AntiunitarySu2Missing => "antiunitary_su2_missing",
            Self::SquareSu2Missing => "square_su2_missing",
            Self::Su2LiftMismatch => "su2_lift_mismatch",
            Self::NonQuantized => "non_quantized",
        }
    }
}

/// How b² was matched to the H spin table.
/// 0=Exact (Seitz mod Z³), 1=Centering, 2=RotationOnly
pub type SpinMatchKind = u8;
pub const MATCH_EXACT: SpinMatchKind = 0;
pub const MATCH_CENTERING: SpinMatchKind = 1;
pub const MATCH_ROTATION_ONLY: SpinMatchKind = 2;

/// Per-term trace record for diagnosing non-quantized Wigner sums.
///
/// Each antiunitary coset element b ∈ a₀H produces one term in the Wigner sum:
/// χ((a₀b)²) with SU(2) central parity and Bloch phase.
#[derive(Debug, Clone)]
pub struct PerTermTrace {
    /// Index of this b in `mag_seitz`
    pub b_idx: usize,
    /// Rotation of b (in MSG frame)
    pub b_rot: Mat3I,
    /// Translation of b (in MSG frame)
    pub b_trans: [f64; 3],
    /// Rotation of b² = (a₀b)² (in Hall frame after setting transform)
    pub sq_rot: Mat3I,
    /// Translation of b² (reduced to [0,1))
    pub sq_trans: [f64; 3],
    /// Raw b² translation before reduction to [0,1)
    pub sq_trans_raw: [f64; 3],
    /// Translation of the matched H spin table entry
    pub sq_spin_trans: [f64; 3],
    /// Lattice difference: sq_raw - sq_spin_trans (rounded)
    pub trans_delta: [f64; 3],
    /// How the match was obtained
    pub match_kind: SpinMatchKind,
    /// Index of b² rotation in H spin table
    pub sq_spin_idx: usize,
    /// Local index in spin_lg_op_indices (for character lookup)
    pub sq_local_idx: usize,
    /// Spin character χ₀ at sq_local_idx (real part)
    pub chi0_re: f64,
    /// Spin character χ₀ at sq_local_idx (imag part, 0 if real-only)
    pub chi0_im: f64,
    /// True when −U_b² in H's frame is the negative of the matched H lift.
    pub central: bool,
    /// Bloch phase (real part)
    pub phase_re: f64,
    /// Bloch phase (imag part)
    pub phase_im: f64,
    /// Final term contribution = (central ? -χ₀ : χ₀) * exp(iφ) (real part)
    pub contrib_re: f64,
    /// Final term contribution (imag part)
    pub contrib_im: f64,
    /// Total translation used for Bloch phase (lattice + spin match shift)
    pub bloch_total_trans: [f64; 3],
    /// SU(2) lift of b: U_b = [a, b, c, d]
    pub u_b: [f64; 4],
    /// -U_b² (after neg_pauli, the actual value used for central parity)
    pub u_b_sq_actual: [f64; 4],
    /// SU(2) lift of b² in G spin table
    pub u_sq_g: [f64; 4],
}

static HALL_TO_SPIN_ORIGINS: OnceLock<[Option<[f64; 3]>; 231]> = OnceLock::new();
static HALL_TRANSLATION_LATTICES: OnceLock<Vec<Vec<[f64; 3]>>> = OnceLock::new();
const SEITZ_TRANS_TOL: f64 = 1e-5;

fn hall_to_spin_origin_for_sg(sg: u8) -> Option<[f64; 3]> {
    HALL_TO_SPIN_ORIGINS
        .get_or_init(build_hall_to_spin_origins)
        .get(sg as usize)
        .copied()
        .flatten()
}

fn build_hall_to_spin_origins() -> [Option<[f64; 3]>; 231] {
    let mut origins = [None; 231];
    for sg in 1u8..=230 {
        origins[sg as usize] = solve_hall_to_spin_origin_for_sg(sg);
    }
    origins
}

fn solve_hall_to_spin_origin_for_sg(sg: u8) -> Option<[f64; 3]> {
    let hall = *super::generated_data::SG_DATA_HALL.get(sg as usize)? as usize;
    if hall == 0 {
        return None;
    }

    let hall_ops = SymmetryOps::from_database(hall).ok()?;
    let (spin_rots, spin_trans, _) = super::types::IrrepRecord::spin_ops_for_sg(sg);
    let spin_seitz = build_spin_seitz(spin_rots, spin_trans);
    if hall_ops.is_empty() || spin_seitz.is_empty() {
        return None;
    }

    let mut pairs: Vec<(SeitzOp, SeitzOp)> = Vec::new();
    if spin_seitz.len() <= hall_ops.len()
        && spin_seitz.iter().enumerate().all(|(i, spin)| {
            hall_ops
                .operations
                .get(i)
                .is_some_and(|hall| hall.rotation == spin.rot)
        })
    {
        for (i, spin) in spin_seitz.iter().enumerate() {
            let hall = &hall_ops.operations[i];
            pairs.push((
                SeitzOp::new(hall.rotation, hall.translation, false),
                spin.clone(),
            ));
        }
    } else {
        let mut used = vec![false; hall_ops.len()];
        for spin in &spin_seitz {
            if let Some((idx, hall)) = hall_ops
                .operations
                .iter()
                .enumerate()
                .find(|(idx, hall)| !used[*idx] && hall.rotation == spin.rot)
            {
                used[idx] = true;
                pairs.push((
                    SeitzOp::new(hall.rotation, hall.translation, false),
                    spin.clone(),
                ));
            }
        }
    }

    if pairs.is_empty() {
        return None;
    }

    let centering_shifts = centering_shifts_for_sg(sg);
    let denom = 24.0;
    let mut best = None;
    let mut best_score = 0usize;

    for ix in 0..24 {
        for iy in 0..24 {
            for iz in 0..24 {
                let origin = [ix as f64 / denom, iy as f64 / denom, iz as f64 / denom];
                let score = pairs
                    .iter()
                    .filter(|(hall, spin)| {
                        let transformed = apply_spin_origin_shift(hall.rot, hall.trans, origin);
                        translation_delta_in_lattice(
                            &[
                                transformed[0] - spin.trans[0],
                                transformed[1] - spin.trans[1],
                                transformed[2] - spin.trans[2],
                            ],
                            centering_shifts,
                        )
                    })
                    .count();
                if score > best_score {
                    best_score = score;
                    best = Some(origin);
                    if score == pairs.len() {
                        return best;
                    }
                }
            }
        }
    }

    if best_score == pairs.len() {
        best
    } else {
        None
    }
}

fn build_hall_translation_lattices() -> Vec<Vec<[f64; 3]>> {
    let mut lattices = vec![Vec::new(); 231];
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

    for (sg, lattice) in lattices.iter_mut().enumerate().skip(1) {
        let Some(&hall) = super::generated_data::SG_DATA_HALL.get(sg) else {
            continue;
        };
        if hall == 0 {
            continue;
        }
        let Ok(hall_ops) = SymmetryOps::from_database(hall as usize) else {
            continue;
        };

        let mut shifts = Vec::new();
        for op in hall_ops
            .operations
            .iter()
            .filter(|op| op.rotation == identity)
        {
            let shift = normalize_translation(op.translation);
            if !shifts
                .iter()
                .any(|existing| translations_equal_mod_one(existing, &shift))
            {
                shifts.push(shift);
            }
        }
        *lattice = shifts;
    }

    lattices
}

fn normalize_frac(value: f64) -> f64 {
    let mut x = value % 1.0;
    if x < 0.0 {
        x += 1.0;
    }
    if x.abs() < 1e-10 || (x - 1.0).abs() < 1e-10 {
        0.0
    } else {
        x
    }
}

fn normalize_translation(trans: [f64; 3]) -> [f64; 3] {
    [
        normalize_frac(trans[0]),
        normalize_frac(trans[1]),
        normalize_frac(trans[2]),
    ]
}

fn translations_equal_mod_one(a: &[f64; 3], b: &[f64; 3]) -> bool {
    (0..3).all(|k| {
        let d = normalize_frac(a[k] - b[k]);
        d < SEITZ_TRANS_TOL || (d - 1.0).abs() < SEITZ_TRANS_TOL
    })
}

fn apply_spin_origin_shift(rot: Mat3I, trans: [f64; 3], origin: [f64; 3]) -> [f64; 3] {
    let mut t = trans;
    for i in 0..3 {
        let d: f64 = (0..3)
            .map(|j| {
                let delta = if i == j { 1.0 } else { 0.0 };
                (delta - rot[i][j] as f64) * origin[j]
            })
            .sum();
        t[i] = normalize_frac(t[i] - d);
    }
    t
}

fn translation_delta_in_lattice(delta: &[f64; 3], centering_shifts: &[[f64; 3]]) -> bool {
    let mut shifts: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0]];
    for &cs in centering_shifts {
        if cs.iter().all(|&x| x.abs() < 1e-12) {
            continue;
        }
        let n = shifts.len();
        let cs_norm = [
            ((cs[0] % 1.0) + 1.0) % 1.0,
            ((cs[1] % 1.0) + 1.0) % 1.0,
            ((cs[2] % 1.0) + 1.0) % 1.0,
        ];
        for i in 0..n {
            shifts.push([
                (shifts[i][0] + cs_norm[0]) % 1.0,
                (shifts[i][1] + cs_norm[1]) % 1.0,
                (shifts[i][2] + cs_norm[2]) % 1.0,
            ]);
        }
    }

    let frac = [
        ((delta[0] % 1.0) + 1.0) % 1.0,
        ((delta[1] % 1.0) + 1.0) % 1.0,
        ((delta[2] % 1.0) + 1.0) % 1.0,
    ];
    shifts.iter().any(|s| {
        (0..3).all(|k| {
            let d = (frac[k] - s[k]).abs();
            d < SEITZ_TRANS_TOL || (d - 1.0).abs() < SEITZ_TRANS_TOL
        })
    })
}

fn check_spinor_indices(
    indices: &[usize],
    expected: &[usize],
    magnetic_ops: &[SeitzOp],
    antiunitary: bool,
) -> Result<(), DirectAntiFailure> {
    let mut seen = vec![false; magnetic_ops.len()];
    for &index in indices {
        let op = magnetic_ops
            .get(index)
            .ok_or(DirectAntiFailure::IndexOutOfRange)?;
        if op.timerev != antiunitary {
            return Err(DirectAntiFailure::WrongOperationRole);
        }
        if seen[index] {
            return Err(DirectAntiFailure::DuplicateOperation);
        }
        seen[index] = true;
    }
    if indices.len() != expected.len() || expected.iter().any(|&i| !seen[i]) {
        return Err(DirectAntiFailure::IncompleteLittleGroup);
    }
    Ok(())
}

fn matches_unitary_table(operations: &[SeitzOp], reference: &[SeitzOp]) -> bool {
    if operations.len() != reference.iter().filter(|op| !op.timerev).count() {
        return false;
    }
    let mut seen = vec![false; reference.len()];
    for op in operations {
        let Some(index) = reference
            .iter()
            .position(|other| !other.timerev && same_seitz_mod_lattice(op, other))
        else {
            return false;
        };
        if seen[index] {
            return false;
        }
        seen[index] = true;
    }
    true
}

struct SpinorLittleGroup {
    hall: Vec<SeitzOp>,
    unitary: Vec<usize>,
    antiunitary: Vec<usize>,
}

impl SpinorLittleGroup {
    fn select(
        magnetic_ops: &[SeitzOp],
        setting: Option<&SettingTransform>,
        k: KVector,
        translations: &[[f64; 3]],
    ) -> Result<Self, DirectAntiFailure> {
        let [kx, ky, kz] = k.numerators;
        let mut hall = Vec::with_capacity(magnetic_ops.len());
        let mut unitary = Vec::new();
        let mut antiunitary = Vec::new();
        for (index, op) in magnetic_ops.iter().enumerate() {
            if !matches!(mat_get_determinant_i3_wide(&op.rot), -1 | 1)
                || op.trans.iter().any(|value| !value.is_finite())
            {
                return Err(DirectAntiFailure::InvalidOperation);
            }
            // A change of cell can collapse distinct raw MSG representatives in the Hall frame.
            if magnetic_ops[..index]
                .iter()
                .any(|other| other.timerev == op.timerev && same_seitz_mod_lattice(other, op))
            {
                return Err(DirectAntiFailure::DuplicateOperation);
            }
            let (rot, trans) = match setting {
                Some(xf) => xf
                    .transform_seitz(&op.rot, &op.trans)
                    .ok_or(DirectAntiFailure::SettingTransformFailed)?,
                None => (op.rot, op.trans),
            };
            if !matches!(mat_get_determinant_i3_wide(&rot), -1 | 1) {
                return Err(DirectAntiFailure::SettingTransformFailed);
            }
            hall.push(SeitzOp {
                rot,
                trans,
                timerev: op.timerev,
            });
            if seitz_preserves_k(&rot, op.timerev, translations, kx, ky, kz, k.denominator) {
                if op.timerev {
                    antiunitary.push(index);
                } else {
                    unitary.push(index);
                }
            }
        }
        Ok(Self {
            hall,
            unitary,
            antiunitary,
        })
    }

    fn check_coset(&self, magnetic_ops: &[SeitzOp]) -> Result<(), DirectAntiFailure> {
        let &a0 = self
            .antiunitary
            .first()
            .ok_or(DirectAntiFailure::IncompleteLittleGroup)?;
        if self.unitary.len() != self.antiunitary.len() {
            return Err(DirectAntiFailure::IncompleteLittleGroup);
        }
        let mut matched = vec![false; magnetic_ops.len()];
        for &index in &self.unitary {
            let (product, _) = checked_compose_seitz(&magnetic_ops[a0], &magnetic_ops[index])
                .ok_or(DirectAntiFailure::ArithmeticOverflow)?;
            let mut candidates = self
                .antiunitary
                .iter()
                .copied()
                .filter(|&i| same_seitz_mod_lattice(&magnetic_ops[i], &product));
            let hit = candidates
                .next()
                .ok_or(DirectAntiFailure::IncompleteLittleGroup)?;
            if matched[hit] || candidates.next().is_some() {
                return Err(DirectAntiFailure::DuplicateOperation);
            }
            matched[hit] = true;
        }
        Ok(())
    }
}

/// Classify a spinor from the complete magnetic operation table and all antiunitary little-group indices.
pub fn wigner_classify_spinor_direct_anti(
    ctx: &SpinLiftContext,
    input: SpinorWignerInput<'_>,
    anti_lg_indices: &[usize],
    mag_seitz: &[SeitzOp],
    setting_xf: Option<&SettingTransform>,
) -> Result<CorepType, WignerClassificationError> {
    wigner_classify_spinor_direct_anti_diagnostic(
        ctx,
        input,
        anti_lg_indices,
        mag_seitz,
        setting_xf,
        None,
    )
    .map_err(|e| WignerClassificationError::new(format!("direct anti path failed: {e:?}")))
}

/// The same classification with a typed failure and optional trace in the supplied index order.
pub fn wigner_classify_spinor_direct_anti_diagnostic(
    ctx: &SpinLiftContext,
    input: SpinorWignerInput<'_>,
    anti_lg_indices: &[usize],
    mag_seitz: &[SeitzOp],
    setting_xf: Option<&SettingTransform>,
    trace: Option<&mut Vec<PerTermTrace>>,
) -> Result<CorepType, DirectAntiFailure> {
    classify_spinor_coset(
        ctx,
        input,
        mag_seitz,
        setting_xf,
        Some(anti_lg_indices),
        None,
        trace,
    )
}

fn classify_spinor_coset(
    ctx: &SpinLiftContext,
    input: SpinorWignerInput<'_>,
    mag_seitz: &[SeitzOp],
    setting_xf: Option<&SettingTransform>,
    selected_anti: Option<&[usize]>,
    group: Option<WignerGroupContext<'_>>,
    mut trace: Option<&mut Vec<PerTermTrace>>,
) -> Result<CorepType, DirectAntiFailure> {
    let SpinorWignerInput {
        characters_real: spin_chars_real,
        characters_imag: spin_chars_imag,
        operation_indices: spin_lg_op_indices,
        k_vector,
    } = input;
    let [kx, ky, kz] = k_vector.numerators;
    let kd = k_vector.denominator;
    let (h_spin_rots, h_spin_trans, h_spin_su2) = ctx.h;
    let (g_spin_rots, g_spin_trans, g_spin_su2) = ctx.g;

    if kd <= 0 {
        return Err(DirectAntiFailure::InvalidWaveVector);
    }
    if h_spin_rots.is_empty() || g_spin_rots.is_empty() {
        return Err(DirectAntiFailure::MissingSpinData);
    }
    if !spin_table_is_well_formed(h_spin_rots, h_spin_trans, h_spin_su2)
        || !spin_table_is_well_formed(g_spin_rots, g_spin_trans, g_spin_su2)
    {
        return Err(DirectAntiFailure::SpinTableMismatch);
    }
    if spin_lg_op_indices.is_empty()
        || spin_chars_real.len() != spin_lg_op_indices.len()
        || spin_chars_imag.len() != spin_lg_op_indices.len()
        || spin_chars_real
            .iter()
            .chain(spin_chars_imag)
            .any(|x| !x.is_finite())
    {
        return Err(DirectAntiFailure::CharacterTableMismatch);
    }
    let h_spin_seitz = build_spin_seitz(h_spin_rots, h_spin_trans);
    let global_to_local = validate_spinor_operation_indices(spin_lg_op_indices, h_spin_seitz.len())
        .map_err(|error| match error {
            CharacterViewError::DuplicateOperationIndex => DirectAntiFailure::DuplicateOperation,
            _ => DirectAntiFailure::IndexOutOfRange,
        })?;

    // Data-Hall → spin-table origin shift. Spin ops are rotation-reordered
    // into `SG_DATA_HALL[sg]` order but retain Bilbao/spin translations, so
    // the origin has to be solved from Hall ops vs spin ops, not taken from
    // `isotropy_origin` subgroup records.
    let origin = hall_to_spin_origin_for_sg(ctx.sg).ok_or(DirectAntiFailure::OriginSolveFailed)?;
    let to_bilbao =
        |rot: Mat3I, trans: [f64; 3]| -> [f64; 3] { apply_spin_origin_shift(rot, trans, origin) };

    let centering_shifts = centering_shifts_for_sg(ctx.sg);
    let little = SpinorLittleGroup::select(mag_seitz, setting_xf, k_vector, centering_shifts)?;
    if let Some(indices) = selected_anti {
        check_spinor_indices(indices, &little.antiunitary, mag_seitz, true)?;
    }
    if let Some(group) = group {
        check_spinor_indices(group.unitary_indices, &little.unitary, mag_seitz, false)?;
        let a0 = group.antiunitary_representative;
        if !mag_seitz
            .get(a0)
            .ok_or(DirectAntiFailure::IndexOutOfRange)?
            .timerev
            || group.unitary_ops.iter().any(|op| op.timerev)
        {
            return Err(DirectAntiFailure::WrongOperationRole);
        }
        if !little.antiunitary.contains(&a0) {
            return Err(DirectAntiFailure::IncompleteLittleGroup);
        }
        if !matches_unitary_table(group.unitary_ops, &h_spin_seitz)
            && !matches_unitary_table(group.unitary_ops, mag_seitz)
        {
            return Err(DirectAntiFailure::SpinTableMismatch);
        }
    }
    little.check_coset(mag_seitz)?;
    if h_spin_rots.len() != super::types::IrrepRecord::spin_ops_for_sg(ctx.sg).0.len() {
        return Err(DirectAntiFailure::SpinTableMismatch);
    }
    let mut identity = None;
    for (i, op) in h_spin_seitz.iter().enumerate() {
        let preserves = seitz_preserves_k(&op.rot, false, centering_shifts, kx, ky, kz, kd);
        if global_to_local[i].is_some() != preserves {
            return Err(DirectAntiFailure::IncompleteLittleGroup);
        }
        if preserves && !little.unitary.iter().any(|&j| little.hall[j].rot == op.rot) {
            return Err(DirectAntiFailure::IncompleteLittleGroup);
        }
        if op.rot == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
            && op
                .trans
                .iter()
                .all(|x| (x - x.round()).abs() < SEITZ_TRANS_TOL)
            && spin_su2_at(h_spin_su2, i).is_some_and(|lift| {
                su2_lift_relation(&lift, &[1., 0., 0., 0.]) == Some(LiftRelation::Same)
            })
        {
            if identity.is_some() {
                return Err(DirectAntiFailure::DuplicateOperation);
            }
            identity = global_to_local[i];
        }
    }
    let id = identity.ok_or(DirectAntiFailure::SpinTableMismatch)?;
    let dimension = spin_chars_real[id];
    if dimension < 1.0
        || (dimension - dimension.round()).abs() > 1e-8
        || spin_chars_imag[id].abs() > 1e-8
    {
        return Err(DirectAntiFailure::CharacterTableMismatch);
    }
    // The raw unitary subgroup and H can have different centering multiplicities.
    for &i in &little.unitary {
        let op = &little.hall[i];
        let h = SeitzOp::new(op.rot, to_bilbao(op.rot, op.trans), false);
        if !spin_lg_op_indices
            .iter()
            .any(|&j| same_seitz_mod_lattice(&h, &h_spin_seitz[usize::from(j)]))
        {
            return Err(DirectAntiFailure::IncompleteLittleGroup);
        }
    }
    let anti_lg_indices = selected_anti.unwrap_or(&little.antiunitary);
    let n_anti = anti_lg_indices.len();
    let axial_frame = signed_permutation_axial_frame(setting_xf);
    let mut w_sum = Complex64::ZERO;
    for &b_idx in anti_lg_indices {
        let b = &mag_seitz[b_idx];
        let b_rot = little.hall[b_idx].rot;
        let b_trans = little.hall[b_idx].trans;
        let b_bilbao = SeitzOp::new(b_rot, to_bilbao(b_rot, b_trans), true);
        let (sq, lattice_sq) = checked_compose_seitz(&b_bilbao, &b_bilbao)
            .ok_or(DirectAntiFailure::ArithmeticOverflow)?;

        // b² ∈ H₀ by group theory: b ∈ M_k ⇒ b² ∈ H_k ⇒ R_{b²} ∈ H₀.
        // Use LG-first matching to avoid picking a non-LG candidate.
        let (sq_spin_idx, sq_in_lg, match_kind) =
            match find_sq_spin_lg_first(&sq, &h_spin_seitz, spin_lg_op_indices, centering_shifts) {
                Some(v) => v,
                None => {
                    // Detailed diagnostic for primitive-group translation failures
                    {
                        static CNT: AtomicUsize = AtomicUsize::new(0);
                        let n = CNT.fetch_add(1, Ordering::Relaxed);
                        if n < 5 {
                            eprintln!("=== SQ_FAIL_DETAIL #{n}: SG{} ===", ctx.sg);
                            eprintln!(
                                "  b(before to_bilbao): rot={:?} trans=[{:.6},{:.6},{:.6}]",
                                b_rot, b_trans[0], b_trans[1], b_trans[2]
                            );
                            eprintln!(
                                "  b_bilbao: rot={:?} trans=[{:.6},{:.6},{:.6}]",
                                b_bilbao.rot,
                                b_bilbao.trans[0],
                                b_bilbao.trans[1],
                                b_bilbao.trans[2]
                            );
                            eprintln!(
                                "  sq: rot={:?} trans=[{:.6},{:.6},{:.6}]",
                                sq.rot, sq.trans[0], sq.trans[1], sq.trans[2]
                            );
                            // Show matching spin ops
                            eprintln!("  Spin ops with matching rot:");
                            let lg_ix: Vec<usize> =
                                spin_lg_op_indices.iter().map(|&x| x as usize).collect();
                            for (si, sop) in h_spin_seitz.iter().enumerate() {
                                if sop.rot == sq.rot {
                                    let in_lg = lg_ix.contains(&si);
                                    eprintln!(
                                        "    [{}] trans=[{:.6},{:.6},{:.6}] in_lg={}",
                                        si, sop.trans[0], sop.trans[1], sop.trans[2], in_lg
                                    );
                                }
                            }
                            eprintln!("  centering_shifts={:.6?}", centering_shifts);
                            eprintln!("  spin_origin={:.6?}", origin);
                            // Show how to_bilbao transforms b
                            let tb = to_bilbao(b_rot, b_trans);
                            eprintln!("  to_bilbao(b): [{:.6},{:.6},{:.6}]", tb[0], tb[1], tb[2]);
                        }
                    }
                    debug_log!(
                        "  SPINOR_DIRECT_ANTI fail: b[{}]² rot={:?} not in H spin ops",
                        b_idx,
                        sq.rot
                    );
                    return Err(DirectAntiFailure::SquareNotInSpinTable);
                }
            };

        let sq_local_idx = if sq_in_lg {
            global_to_local[sq_spin_idx].ok_or(DirectAntiFailure::SquareOutsideLittleGroup)?
        } else {
            debug_log!(
                "  SPINOR_DIRECT_ANTI fail: b[{}]² spin[{}] not in LG idxs",
                b_idx,
                sq_spin_idx
            );
            return Err(DirectAntiFailure::SquareOutsideLittleGroup);
        };
        let sq_spin = h_spin_seitz
            .get(sq_spin_idx)
            .ok_or(DirectAntiFailure::SquareNotInSpinTable)?;
        let spin_match_shift = [
            sq.trans[0] - sq_spin.trans[0],
            sq.trans[1] - sq_spin.trans[1],
            sq.trans[2] - sq_spin.trans[2],
        ];

        // SU(2) lift of b (rotation-only lookup in G spin ops — b may have
        // improper rotation from G \ H for Type III).
        //
        // IMPORTANT: G spin table is in the PARENT G's coordinate frame.
        // The MSG embedding is also in G's frame (MSG ops come from
        // get_spacegroup_operations with parent's Hall number).
        // Therefore G lookup must use the UNTRANSFORMED b.rot, NOT the
        // H-Hall-transformed b_rot.  The setting transform maps MSG→H,
        // but G spin is not in H's frame.
        let u_b = spin_lift_for_spatial_rotation(&b.rot, g_spin_rots, g_spin_su2)
            .ok_or(DirectAntiFailure::AntiunitarySpinLookup)?;

        // Θ² = −1; compute the square in G before comparing it with the actual H lift.
        let u_b_sq = neg_pauli(&su2_compose(&u_b, &u_b));
        let b_sq_rot_ms_g = mat_multiply_matrix_i3_checked(&b.rot, &b.rot)
            .map_err(|_| DirectAntiFailure::ArithmeticOverflow)?;
        let u_sq_g = spin_lift_for_spatial_rotation(&b_sq_rot_ms_g, g_spin_rots, g_spin_su2)
            .ok_or(DirectAntiFailure::SquareNotInSpinTable)?;
        // U_b² vs canonical U_{b²} in the G spin table.
        // Since u_b_sq = -U_b² (neg_pauli at :1842 accounts for Θ²=-1):
        //   LiftRelation::Same: -U_b² = +U_{b²} → U_b² = -U_{b²}
        //     → spatial square IS Ē → Θ² already compensated → central=false
        //   LiftRelation::EBar: -U_b² = -U_{b²} → U_b² = +U_{b²}
        //     → spatial square is NOT Ē → Θ² contributes alone → central=true
        let mut central = match su2_lift_relation(&u_b_sq, &u_sq_g) {
            Some(LiftRelation::Same) => {
                SU2_REL_SAME.fetch_add(1, Ordering::Relaxed);
                false
            }
            Some(LiftRelation::EBar) => {
                SU2_REL_EBAR.fetch_add(1, Ordering::Relaxed);
                true
            }
            None => {
                SU2_REL_NONE.fetch_add(1, Ordering::Relaxed);
                return Err(DirectAntiFailure::Su2LiftMismatch);
            }
        };
        // The character uses this H representative, not G's independently signed section.
        let u_sq_h =
            spin_su2_at(h_spin_su2, sq_spin_idx).ok_or(DirectAntiFailure::SquareSu2Missing)?;
        if u_sq_g[0].abs() > 1e-8 {
            // A nonzero SU(2) trace fixes the relative sign in any Cartesian frame.
            if (u_sq_g[0].abs() - u_sq_h[0].abs()).abs() > 1e-8 {
                return Err(DirectAntiFailure::Su2LiftMismatch);
            }
            central ^= u_sq_g[0] * u_sq_h[0] < 0.;
        } else if (143..=194).contains(&ctx.sg) {
            // A fourfold parent cannot have a trigonal/hexagonal index-two H with its non-Cartesian setting.
            return Err(DirectAntiFailure::Su2LiftMismatch);
        } else if let Some((q, _)) = axial_frame {
            let parity = compute_signed_perm_spin_parity(
                &q,
                &b_sq_rot_ms_g,
                g_spin_rots,
                g_spin_su2,
                sq_spin.rot.as_flattened(),
                &u_sq_h,
            )
            .ok_or(DirectAntiFailure::Su2LiftMismatch)?;
            central ^= parity < 0.0;
        } else {
            // Fourfold G and these H use identity spin frames: P maps the axial eigenline, not general spins.
            let p = &setting_xf
                .ok_or(DirectAntiFailure::SettingTransformFailed)?
                .basis;
            let [_, x, y, z] = u_b_sq;
            let axis = crate::mathfunc::mat_multiply_matrix_vector_d3(p, &[x, y, z]);
            let hand = mat_get_determinant_d3(p).signum();
            let [x, y, z] = normalized_vec3(axis).ok_or(DirectAntiFailure::Su2LiftMismatch)?;
            central = su2_lift_relation(&[0., hand * x, hand * y, hand * z], &u_sq_h)
                .ok_or(DirectAntiFailure::Su2LiftMismatch)?
                == LiftRelation::EBar;
        }

        // Bloch phase includes both square reduction and the shift required
        // to match the canonical spin-table representative.
        let total_translation = [
            lattice_sq[0] as f64 + spin_match_shift[0],
            lattice_sq[1] as f64 + spin_match_shift[1],
            lattice_sq[2] as f64 + spin_match_shift[2],
        ];
        let phase = bloch_phase_f64(kx, ky, kz, kd, &total_translation);

        let chi0 = Complex64::new(spin_chars_real[sq_local_idx], spin_chars_imag[sq_local_idx]);
        let chi = if central { -chi0 } else { chi0 };
        let contrib = chi * phase;

        // Record per-term trace if the caller requested diagnostics
        if let Some(t) = trace.as_mut() {
            t.push(PerTermTrace {
                b_idx,
                b_rot: b.rot,
                b_trans: b.trans,
                sq_rot: sq.rot,
                sq_trans: sq.trans,
                sq_trans_raw: [
                    sq.trans[0] + lattice_sq[0] as f64,
                    sq.trans[1] + lattice_sq[1] as f64,
                    sq.trans[2] + lattice_sq[2] as f64,
                ],
                sq_spin_trans: sq_spin.trans,
                trans_delta: [
                    sq.trans[0] + lattice_sq[0] as f64 - sq_spin.trans[0],
                    sq.trans[1] + lattice_sq[1] as f64 - sq_spin.trans[1],
                    sq.trans[2] + lattice_sq[2] as f64 - sq_spin.trans[2],
                ],
                match_kind,
                sq_spin_idx,
                sq_local_idx,
                chi0_re: chi0.re,
                chi0_im: chi0.im,
                central,
                phase_re: phase.re,
                phase_im: phase.im,
                contrib_re: contrib.re,
                contrib_im: contrib.im,
                bloch_total_trans: total_translation,
                u_b,
                u_b_sq_actual: u_b_sq,
                u_sq_g,
            });
        }

        w_sum += contrib;
    }

    let w = w_sum / (n_anti as f64);

    // Tolerance for Wigner sum quantization checks.
    // 1e-5 is tight enough to reject true non-quantized results (W≥0.167)
    // while accommodating floating-point accumulation from irrational
    // character values (e.g. √3/2 ≈ 0.866) summed over ≤24 terms.
    // Wigner criterion: the normalised sum W = (1/|H|) Σ χ((a₀h)²)
    // must be 0 (type C), +1 (type A), or -1 (type B) for any irrep.
    // The ±dim branches are INCORRECT — W is independent of dimension.
    // See e.g. arXiv:2211.10740.
    let tol = 1e-5;
    if (w.re - 1.0).abs() < tol && w.im.abs() < tol {
        Ok(CorepType::A)
    } else if (w.re + 1.0).abs() < tol && w.im.abs() < tol {
        Ok(CorepType::B)
    } else if w.norm() < tol {
        Ok(CorepType::C)
    } else {
        Err(DirectAntiFailure::NonQuantized)
    }
}

// ── Internal helpers ────────────────────────────────────────────────────────

/// f64 vector: R · v
fn mat_vec_f64(r: &Mat3I, v: &[f64; 3]) -> [f64; 3] {
    [
        r[0][0] as f64 * v[0] + r[0][1] as f64 * v[1] + r[0][2] as f64 * v[2],
        r[1][0] as f64 * v[0] + r[1][1] as f64 * v[1] + r[1][2] as f64 * v[2],
        r[2][0] as f64 * v[0] + r[2][1] as f64 * v[1] + r[2][2] as f64 * v[2],
    ]
}

/// Normalize translation to [0,1) and return discarded integer shift.
fn reduce01_with_lattice(t: &[f64; 3]) -> ([f64; 3], [i32; 3]) {
    let mut tr = [0.0f64; 3];
    let mut l = [0i32; 3];
    for i in 0..3 {
        let fl = t[i].floor();
        l[i] = fl as i32;
        tr[i] = t[i] - fl;
        if tr[i] < 0.0 {
            tr[i] += 1.0;
            l[i] -= 1;
        }
    }
    (tr, l)
}

/// Build the strict index map from final-Hall `h_seitz` order to PIR operation order.
///
/// This is the only scalar character-operation pairing helper. Both operation
/// universes must be complete and equal-sized; rotations must match exactly
/// and fractional translations must match directly within
/// `SEITZ_TRANS_TOL`. Integer-lattice shifts and rotation-only matches are
/// intentionally rejected because they can carry a different Bloch phase.
pub fn build_h_to_irrep_op_map(
    h_seitz: &[SeitzOp],
    irrep_rots: &[i32],
    irrep_trans: &[f64],
) -> Option<Vec<usize>> {
    let n_ops = h_seitz.len();
    if n_ops == 0 || !irrep_rots.len().is_multiple_of(9) {
        return None;
    }
    let n_ir_ops = irrep_rots.len() / 9;
    let expected_trans_len = n_ir_ops.checked_mul(3)?;
    if n_ir_ops == 0 || n_ops != n_ir_ops || irrep_trans.len() != expected_trans_len {
        return None;
    }
    let mut used = vec![false; n_ir_ops];
    let mut map = Vec::with_capacity(n_ops);
    for h in h_seitz {
        let mut found = None;
        for (ir_idx, is_used) in used.iter_mut().enumerate() {
            let roff = ir_idx * 9;
            let toff = ir_idx * 3;
            let rotation_matches = irrep_rots[roff..roff + 9]
                == [
                    h.rot[0][0],
                    h.rot[0][1],
                    h.rot[0][2],
                    h.rot[1][0],
                    h.rot[1][1],
                    h.rot[1][2],
                    h.rot[2][0],
                    h.rot[2][1],
                    h.rot[2][2],
                ];
            let translation_matches = (0..3)
                .all(|axis| (h.trans[axis] - irrep_trans[toff + axis]).abs() < SEITZ_TRANS_TOL);
            if rotation_matches && translation_matches {
                if found.is_some() || *is_used {
                    return None;
                }
                found = Some(ir_idx);
            }
        }
        let ir_idx = found?;
        used[ir_idx] = true;
        map.push(ir_idx);
    }
    if used.iter().all(|matched| *matched) {
        Some(map)
    } else {
        None
    }
}

/// Pure translations from the Hall setting used by the generated irrep data.
///
/// The centering type is not enough here: the selected Hall setting may permute
/// conventional axes, so e.g. an A-centered ITA number can appear as a
/// `(1/2, 1/2, 0)` pure translation in the data-Hall coordinates. Derive the
/// finite translation lattice from the actual Hall operations instead.
fn centering_shifts_for_sg(sg: u8) -> &'static [[f64; 3]] {
    HALL_TRANSLATION_LATTICES
        .get_or_init(build_hall_translation_lattices)
        .get(sg as usize)
        .map(Vec::as_slice)
        .unwrap_or(&[])
}

/// Find the spin op index for a computed Seitz square `sq`, preferring
/// candidates **inside** `spin_lg_op_indices` over the full database.
///
/// Priority:
/// 1. Full Seitz match (rotation + translation mod lattice) inside LG candidates
/// 2. Centering-equivalent: translation differs by a lattice vector
///    (including centered-cell vectors like 1/2,1/2,1/2).
///
/// Rotation-only fallback is INTENTIONALLY REMOVED per codex review:
/// same rotation with different translations are different group elements.
pub(crate) fn find_sq_spin_lg_first(
    sq: &SeitzOp,
    h_spin_seitz: &[SeitzOp],
    spin_lg_op_indices: &[u16],
    centering_shifts: &[[f64; 3]],
) -> Option<(usize, bool, SpinMatchKind)> {
    let lg_cands: Vec<usize> = spin_lg_op_indices.iter().map(|&x| x as usize).collect();

    // 1. Full Seitz match (translation mod Z³) inside LG
    for &si in &lg_cands {
        if let Some(sop) = h_spin_seitz.get(si)
            && sop.rot == sq.rot
        {
            let delta = [
                sq.trans[0] - sop.trans[0],
                sq.trans[1] - sop.trans[1],
                sq.trans[2] - sop.trans[2],
            ];
            if translation_delta_in_lattice(&delta, centering_shifts) {
                return Some((si, true, MATCH_EXACT));
            }
        }
    }

    // 2. No match.  Log first few failures for diagnosis.
    {
        static CNT: AtomicUsize = AtomicUsize::new(0);
        let n = CNT.fetch_add(1, Ordering::Relaxed);
        if n < 20 {
            let best = lg_cands
                .iter()
                .filter_map(|&si| h_spin_seitz.get(si))
                .filter(|s| s.rot == sq.rot)
                .map(|s| {
                    let d = [
                        sq.trans[0] - s.trans[0],
                        sq.trans[1] - s.trans[1],
                        sq.trans[2] - s.trans[2],
                    ];
                    (
                        s.trans,
                        d,
                        (d[0] - d[0].round()).abs()
                            + (d[1] - d[1].round()).abs()
                            + (d[2] - d[2].round()).abs(),
                    )
                })
                .min_by(|a, b| a.2.partial_cmp(&b.2).unwrap());
            if let Some((sp_trans, delta, err)) = best {
                eprintln!(
                    "  SQ_FAIL #{n}: sq_rot={:?} sq_t=[{:.12}, {:.12}, {:.12}] sp_t=[{:.12}, {:.12}, {:.12}] d=[{:.12}, {:.12}, {:.12}] err={:.2e}",
                    sq.rot,
                    sq.trans[0],
                    sq.trans[1],
                    sq.trans[2],
                    sp_trans[0],
                    sp_trans[1],
                    sp_trans[2],
                    delta[0],
                    delta[1],
                    delta[2],
                    err
                );
            } else {
                eprintln!(
                    "  SQ_FAIL #{n}: sq_rot={:?} sq_t=[{:.12}, {:.12}, {:.12}] NO rotation match in LG (n_lg={})",
                    sq.rot,
                    sq.trans[0],
                    sq.trans[1],
                    sq.trans[2],
                    lg_cands.len()
                );
            }
        }
    }
    None
}

// ── Spinor (double-group) operations ───────────────────────────────────────
//
// Bilbao spin.dat SU(2) convention (verified by scripts/test_su2_closure.py,
// 229/229 SGs pass at 100% closure):
//
//   rot[9] trans[3] amp[4] phase[4]/π
//   U_ij = amp[ij] · exp(iπ · phase[ij])
//
// Converted at generation time to real Pauli coefficients [u₀,u₁,u₂,u₃]:
//
//   U = u₀·I + i(u₁·σx + u₂·σy + u₃·σz)
//     = [[u₀ + iu₃,    u₂ + iu₁],
//        [-u₂ + iu₁,    u₀ - iu₃]]
//
// For crystallographic point groups the coefficients take values only
// from {0, ±½, ±1/√2, ±√3/2, ±1}; the irrational coefficients are decimal approximations.
//
// Composition follows quaternion multiplication (isomorphic to SU(2)):
//   (u₀,u)·(v₀,v) = (u₀v₀ − u·v,  u₀v + v₀u + u×v)

/// Hamilton product: for `U(q) = q₀ I + i q·σ`, `U(su2_compose(a, b)) = U(b) U(a)`.
pub fn su2_compose(a: &[f64; 4], b: &[f64; 4]) -> [f64; 4] {
    let [u0, u1, u2, u3] = *a;
    let [v0, v1, v2, v3] = *b;
    // Quaternion multiply: (u₀, u₁, u₂, u₃) · (v₀, v₁, v₂, v₃)
    [
        u0 * v0 - u1 * v1 - u2 * v2 - u3 * v3,
        u0 * v1 + u1 * v0 + u2 * v3 - u3 * v2,
        u0 * v2 - u1 * v3 + u2 * v0 + u3 * v1,
        u0 * v3 + u1 * v2 - u2 * v1 + u3 * v0,
    ]
}

/// Check if two SU(2) Pauli coefficient vectors match up to sign (central element Ē).
///
/// Both `a` and `b` are `[u₀, u₁, u₂, u₃]` Pauli coefficients. The central
/// element of SU(2) is Ē = -I = [-1, 0, 0, 0], so `a = ±b` iff the unit-vector
/// dot product is ±1.
///
/// Returns `Some(false)` if a ≈ b, `Some(true)` if a ≈ -b (central differs),
/// `None` if they are unrelated.
/// Relationship between two SU(2) lifts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LiftRelation {
    /// U_a = +U_b (same lift, no central element Ē)
    Same,
    /// U_a = -U_b (opposite lift, Ē = nontrivial central element)
    EBar,
}

/// Compare two SU(2) lifts.  Returns `None` if the lifts are unrelated
/// (cos ≠ ±1), or `Some(LiftRelation)` indicating whether they are the
/// same lift or differ by the central element Ē = -I.
pub fn su2_lift_relation(a: &[f64; 4], b: &[f64; 4]) -> Option<LiftRelation> {
    let dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    let na = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2] + a[3] * a[3]).sqrt();
    let nb = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2] + b[3] * b[3]).sqrt();
    if na < 1e-10 || nb < 1e-10 {
        return None;
    }
    let cos = dot / (na * nb);
    if (cos - 1.0).abs() < 1e-6 {
        Some(LiftRelation::Same)
    } else if (cos + 1.0).abs() < 1e-6 {
        Some(LiftRelation::EBar)
    } else {
        None
    }
}

/// Compare `U_a^-1 U_h U_a` with a canonical target lift.
///
/// The result is invariant under `U_a -> -U_a`, which is why an
/// antiunitary spatial lift transported only up to the double-group centre is
/// sufficient for partner-character construction.
pub(crate) fn conjugated_spin_lift_relation(
    a_lift: &[f64; 4],
    h_lift: &[f64; 4],
    target_lift: &[f64; 4],
) -> Option<LiftRelation> {
    let inverse = quat_conj(a_lift);
    // The pinned Bilbao coefficients use U = u0 I + i u.sigma, whereas
    // `su2_compose(left, right)` is Hamilton-quaternion composition and thus
    // materializes the matrix product U(right) U(left) in that convention.
    // Reverse the coefficient arguments so this follows the same
    // a^-1 h a order as `conjugate_and_reduce_exact_seitz`.
    let conjugated = su2_compose(&su2_compose(a_lift, h_lift), &inverse);
    su2_lift_relation(&conjugated, target_lift)
}

/// Legacy wrapper.  Prefer [`su2_lift_relation`].
/// Returns `Some(false)` for [`LiftRelation::Same`] and `Some(true)` for [`LiftRelation::EBar`].
pub fn su2_same_up_to_sign(a: &[f64; 4], b: &[f64; 4]) -> Option<bool> {
    su2_lift_relation(a, b).map(|r| match r {
        LiftRelation::Same => false,
        LiftRelation::EBar => true,
    })
}

// ── Spinor (double-group) Wigner test ──────────────────────────────────────
//
// For spinor irreps, each spatial operation {R|t} has two lifts in the
// double group: g and Ēg where Ē = 2π rotation = −1.  The character of
// the double-group element (a₀h)² is:
//
//   χ((a₀h)²) = {  χ(g_k)  if U_sq ≈ U_k
//                { −χ(g_k)  if U_sq ≈ −U_k  (central element Ē appears)
//
// where U_sq = (U_{a₀} U_h)² computed via Pauli-coefficient quaternion
// multiplication, and U_k is the canonical SU(2) lift of the spatial
// operation (a₀h)².

/// Extract a Seitz operation from the spin-op flat arrays.
fn spin_seitz_at(idx: usize, spin_op_rots: &[i32], spin_op_trans: &[f64]) -> Option<SeitzOp> {
    if 9 * idx + 8 >= spin_op_rots.len() || 3 * idx + 2 >= spin_op_trans.len() {
        return None;
    }
    let r = [
        [
            spin_op_rots[9 * idx],
            spin_op_rots[9 * idx + 1],
            spin_op_rots[9 * idx + 2],
        ],
        [
            spin_op_rots[9 * idx + 3],
            spin_op_rots[9 * idx + 4],
            spin_op_rots[9 * idx + 5],
        ],
        [
            spin_op_rots[9 * idx + 6],
            spin_op_rots[9 * idx + 7],
            spin_op_rots[9 * idx + 8],
        ],
    ];
    let t = [
        spin_op_trans[3 * idx],
        spin_op_trans[3 * idx + 1],
        spin_op_trans[3 * idx + 2],
    ];
    Some(SeitzOp::new(r, t, false))
}

/// Extract Pauli coefficients `[u₀,u₁,u₂,u₃]` from the spin-op flat array.
pub fn spin_su2_at(spin_op_su2: &[f64], idx: usize) -> Option<[f64; 4]> {
    spin_op_su2.as_chunks::<4>().0.get(idx).copied()
}

/// Check if two Seitz ops match modulo lattice translations.
fn same_seitz_mod_lattice(a: &SeitzOp, b: &SeitzOp) -> bool {
    if a.rot != b.rot {
        return false;
    }
    for i in 0..3 {
        let d = a.trans[i] - b.trans[i];
        if !d.is_finite() || (d - d.round()).abs() > SEITZ_TRANS_TOL {
            return false;
        }
    }
    true
}

/// Build the legacy mapping from H_ops (spglib order) to spin-op index.
///
/// Strategy:
/// 1. Full Seitz matching (rotation + translation via `same_seitz_mod_lattice`)
///    — disambiguates g vs Ēg lifts at BZ-boundary k-points.
/// 2. Fallback: rotation-only, but only when exactly one candidate exists in
///    `spin_lg_op_indices`.  Multiple candidates with the same rotation but
///    different translations are UNRESOLVED → return None (caller skips).
///
/// Test diagnostics only; final characters require [`build_h_to_spin_map_exact`].
#[cfg(test)]
pub(crate) fn build_h_to_spin_map(
    h_seitz: &[SeitzOp],
    spin_seitz: &[SeitzOp],
    spin_lg_op_indices: &[u16],
) -> Vec<Option<usize>> {
    let allowed: Vec<usize> = spin_lg_op_indices.iter().map(|&x| x as usize).collect();

    let mut map = Vec::with_capacity(h_seitz.len());
    for h in h_seitz {
        // 1. Full Seitz matching
        let full = allowed.iter().copied().find(|&si| {
            spin_seitz
                .get(si)
                .is_some_and(|sop| same_seitz_mod_lattice(h, sop))
        });
        if let Some(si) = full {
            H2S_OK.fetch_add(1, Ordering::Relaxed);
            map.push(Some(si));
            continue;
        }

        // 2. Rotation-only fallback — only when uniquely resolved
        let rots: Vec<usize> = allowed
            .iter()
            .copied()
            .filter(|&si| spin_seitz.get(si).is_some_and(|sop| sop.rot == h.rot))
            .collect();

        if rots.len() == 1 {
            H2S_OK.fetch_add(1, Ordering::Relaxed);
            map.push(Some(rots[0]));
        } else if rots.len() > 1 {
            H2S_AMBIGUOUS.fetch_add(1, Ordering::Relaxed);
            map.push(None);
        } else {
            H2S_MISSING.fetch_add(1, Ordering::Relaxed);
            map.push(None);
        }
    }
    map
}

/// Build the operation map used by final spinor character output.
///
/// Unlike the diagnostic map, this deliberately accepts only the same
/// representative: rotations must be equal and every translation component
/// must agree within [`SEITZ_TRANS_TOL`].  Integer lattice shifts are not
/// equivalent here because they carry a Bloch phase.  Candidates are limited
/// to `spin_lg_op_indices`; a missing or ambiguous match is represented by
/// `None` and must be rejected by the caller before constructing characters.
pub(crate) fn build_h_to_spin_map_exact(
    h_seitz: &[SeitzOp],
    spin_seitz: &[SeitzOp],
    spin_lg_op_indices: &[u16],
) -> Vec<Option<usize>> {
    let allowed: Vec<usize> = spin_lg_op_indices
        .iter()
        .map(|&index| index as usize)
        .collect();

    h_seitz
        .iter()
        .map(|h| {
            let candidates: Vec<usize> = allowed
                .iter()
                .copied()
                .filter(|&spin_index| {
                    spin_seitz.get(spin_index).is_some_and(|spin| {
                        spin.rot == h.rot
                            && spin
                                .trans
                                .iter()
                                .zip(h.trans)
                                .all(|(spin_t, h_t)| (spin_t - h_t).abs() < SEITZ_TRANS_TOL)
                    })
                })
                .collect();
            match candidates.as_slice() {
                [candidate] => Some(*candidate),
                _ => None,
            }
        })
        .collect()
}

/// One proven transport from a stored spin-character representative to a
/// target Hall representative of the same spatial operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SpinCharacterBinding {
    /// Position in the selected-arm spin character row.
    pub source_index: usize,
    /// Unwrapped translation numerator `L/12` in
    /// `target = {E|L/12} source`.
    pub translation_numerator: [i32; 3],
}

/// Bind target Hall operations to stored spin-character representatives while
/// retaining the Bloch translation phase.
///
/// A candidate is accepted only when its rotation is identical and the exact
/// translation difference belongs to the translation subgroup of the supplied
/// Hall operation table.  This admits centered conventional-cell vectors and
/// integer lattice shifts, but never a rotation-only guess.  Missing or
/// ambiguous columns remain `None` for the caller to reject.
#[cfg(test)]
pub(crate) fn build_phase_aligned_spin_character_map(
    targets: &[SeitzOp],
    sources: &[SeitzOp],
    hall_operations: &[SeitzOp],
) -> Vec<Option<SpinCharacterBinding>> {
    build_phase_aligned_spin_character_candidates(targets, sources, hall_operations)
        .into_iter()
        .map(|candidates| match candidates.as_slice() {
            [binding] => Some(*binding),
            _ => None,
        })
        .collect()
}

/// Return every translation-lattice candidate for each target column.
///
/// Exact representative matches take precedence.  Multiple exact matches are
/// preserved so callers reject structurally duplicated rows.  When no exact
/// representative exists, callers may accept multiple lattice-equivalent
/// candidates only after proving that their phase-transported representation
/// values agree.
pub(crate) fn build_phase_aligned_spin_character_candidates(
    targets: &[SeitzOp],
    sources: &[SeitzOp],
    hall_operations: &[SeitzOp],
) -> Vec<Vec<SpinCharacterBinding>> {
    let exact_targets = match exact_seitz_table(targets) {
        Ok(operations) => operations,
        Err(_) => return vec![Vec::new(); targets.len()],
    };
    let exact_sources = match exact_seitz_table(sources) {
        Ok(operations) => operations,
        Err(_) => return vec![Vec::new(); targets.len()],
    };
    let exact_hall = match exact_seitz_table(hall_operations) {
        Ok(operations) => operations,
        Err(_) => return vec![Vec::new(); targets.len()],
    };
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mut translation_residues = exact_hall
        .iter()
        .filter(|operation| operation.rot == identity && !operation.timerev)
        .map(|operation| {
            operation
                .translation_numerator
                .map(|value| value.rem_euclid(EXACT_SEITZ_TRANSLATION_DENOMINATOR))
        })
        .collect::<Vec<_>>();
    translation_residues.sort_unstable();
    translation_residues.dedup();
    if !translation_residues.contains(&[0, 0, 0]) {
        return vec![Vec::new(); targets.len()];
    }

    exact_targets
        .iter()
        .map(|target| {
            if target.timerev {
                return Vec::new();
            }
            let candidates = exact_sources
                .iter()
                .enumerate()
                .filter_map(|(source_index, source)| {
                    if source.timerev || source.rot != target.rot {
                        return None;
                    }
                    let translation_numerator = [
                        target.translation_numerator[0] - source.translation_numerator[0],
                        target.translation_numerator[1] - source.translation_numerator[1],
                        target.translation_numerator[2] - source.translation_numerator[2],
                    ];
                    let residue = translation_numerator
                        .map(|value| value.rem_euclid(EXACT_SEITZ_TRANSLATION_DENOMINATOR));
                    translation_residues
                        .binary_search(&residue)
                        .is_ok()
                        .then_some(SpinCharacterBinding {
                            source_index,
                            translation_numerator,
                        })
                })
                .collect::<Vec<_>>();
            let direct = candidates
                .iter()
                .copied()
                .filter(|binding| binding.translation_numerator == [0, 0, 0])
                .collect::<Vec<_>>();
            match direct.as_slice() {
                [_] => return direct,
                [] => {}
                _ => return direct,
            }
            candidates
        })
        .collect()
}

/// Build a `Vec<SeitzOp>` from the spin-op flat arrays (public for testing).
pub fn build_spin_seitz(spin_op_rots: &[i32], spin_op_trans: &[f64]) -> Vec<SeitzOp> {
    let n = (spin_op_rots.len() / 9).min(spin_op_trans.len() / 3);
    (0..n)
        .filter_map(|i| spin_seitz_at(i, spin_op_rots, spin_op_trans))
        .collect()
}

fn spin_table_is_well_formed(rotations: &[i32], translations: &[f64], su2: &[f64]) -> bool {
    rotations.len().is_multiple_of(9)
        && translations.len() == rotations.len() / 3
        && su2.len() == (rotations.len() / 9) * 4
        && translations.iter().all(|t| t.is_finite())
        && su2
            .as_chunks::<4>()
            .0
            .iter()
            .all(|lift| (lift.iter().map(|x| x * x).sum::<f64>() - 1.0).abs() <= 1e-8)
}

/// **DIAGNOSTIC ONLY — not an authoritative Wigner test.**
///
/// Bilbao spin.dat may contain extra character-like values at some k-points.
/// These values are NOT guaranteed to be term-by-term Wigner summands
/// χ((a₀h)²).  Counterexample: for a spin-½ grey group with a₀ = Θ,
/// the h = E term must be χ(Θ²) = χ(Ē) = -1, yet the stored extra value
/// can be 0 (see SG3 A3 at k=(½,0,½)).
///
/// This function only checks whether the raw sum accidentally gives a
/// quantized value (0, ±1, or ±|H|).  It must NOT be used as the primary
/// spinor Wigner test — use [`wigner_classify_spinor`] instead.
pub fn diagnostic_imag_sum(imag: &[f64]) -> f64 {
    imag.iter().sum()
}

/// Test a complete spinor little group. `None` derives the antiunitary indices in H's Hall frame.
/// Explicit selections must contain every qualifying original MSG index once, in any order.
/// A missing antiunitary coset is not a Wigner classification.
pub fn wigner_classify_spinor(
    ctx: &SpinLiftContext,
    input: SpinorWignerInput<'_>,
    group: WignerGroupContext<'_>,
    setting_xf: Option<&SettingTransform>,
    anti_lg_indices: Option<&[usize]>,
) -> Result<CorepType, WignerClassificationError> {
    classify_spinor_coset(
        ctx,
        input,
        group.magnetic_ops,
        setting_xf,
        anti_lg_indices,
        Some(group),
        None,
    )
    .map_err(|e| WignerClassificationError::new(format!("spinor direct anti path failed: {e:?}")))
}

// ── Type A intertwiner + matrix utilities ────────────────────────────────────

include!("wigner_extra.rs");

// ── Character table construction ─────────────────────────────────────────────

/// Build the magnetic co-representation character table.
///
/// # Character formulas
///
/// **Type A** (dimension = d):
/// - Unitary: $$\tilde{\chi}(h) = \chi_i(h)$$
/// - Anti-unitary: $$\tilde{\chi}(a_0 h)$$ requires intertwiner U; set to 0 for now
///
/// **Type B** (dimension = 2d, Kramers doubling):
/// - Unitary: $$\tilde{\chi}(h) = 2\chi_i(h)$$
/// - Anti-unitary: $$\tilde{\chi}(a_0 h) = 0$$
///
/// **Type C** (dimension = 2d, paired with conjugate):
/// - Unitary: $$\tilde{\chi}(h) = \chi_i(h) + \chi_{partner}(h)$$
///   (this becomes $2\,\mathrm{Re}[\chi_i(h)]$ only when the caller has
///   proved that the partner is the `a₀` conjugate under direct pure time
///   reversal)
/// - Anti-unitary: $$\tilde{\chi}(a_0 h) = 0$$
///
/// # Parameters
///
/// * `corep_type` — result of [`wigner_classify`]
/// * `mag_ops` — magnetic symmetry operations (for timerev flags)
/// * `mag_lg_indices` — which magnetic ops are in the little group
/// * `op_map` — for each magnetic op, the corresponding H op index (or None)
/// * `h_chars` — H's irrep character table (real-valued for PIR)
/// * `partner_chars` — Type C's operation-aware character table for the
///   paired irrep, supplied by a caller that established the pairing
pub(crate) fn build_corep_chars(
    corep_type: &CorepType,
    mag_ops: &SymmetryOps,
    mag_lg_indices: &[usize],
    op_map: &[Option<usize>],
    h_chars: &[f64],
    partner_chars: Option<&[f64]>, // Type C: character table of paired irrep
    au_chars: Option<&[f64]>,      // for Type A: pre-computed antiunitary chars
) -> Result<Vec<f64>, &'static str> {
    let n_lg = mag_lg_indices.len();
    if mag_lg_indices
        .iter()
        .any(|&index| index >= mag_ops.len() || index >= op_map.len())
    {
        return Err("magnetic little-group operation index is out of range");
    }
    if corep_type == &CorepType::A && au_chars.is_some_and(|chars| chars.len() < n_lg) {
        return Err("Type-A antiunitary character table is shorter than the magnetic little group");
    }
    if corep_type == &CorepType::C && partner_chars.is_none() {
        return Err("Type-C corep requires explicit partner characters");
    }
    let mut chars = vec![0.0; n_lg];

    for (out_idx, &mag_idx) in mag_lg_indices.iter().enumerate() {
        let is_anti = mag_ops[mag_idx].time_reversal;
        let h_idx = op_map[mag_idx];

        match corep_type {
            CorepType::A => {
                if is_anti {
                    if let Some(ac) = au_chars
                        && out_idx < ac.len()
                    {
                        chars[out_idx] = ac[out_idx];
                    }
                } else {
                    let hi = h_idx.ok_or("unitary magnetic operation is missing its H mapping")?;
                    chars[out_idx] = *h_chars
                        .get(hi)
                        .ok_or("H-operation mapping exceeds the character table")?;
                }
            }
            CorepType::B => {
                // Kramers doubling: dimension 2d
                if is_anti {
                    chars[out_idx] = 0.0;
                } else {
                    let hi = h_idx.ok_or("unitary magnetic operation is missing its H mapping")?;
                    chars[out_idx] = 2.0
                        * h_chars
                            .get(hi)
                            .ok_or("H-operation mapping exceeds the character table")?;
                }
            }
            CorepType::C => {
                // Paired with conjugate irrep: dimension 2d
                if is_anti {
                    chars[out_idx] = 0.0;
                } else {
                    let hi = h_idx.ok_or("unitary magnetic operation is missing its H mapping")?;
                    let chi_i = *h_chars
                        .get(hi)
                        .ok_or("H-operation mapping exceeds the character table")?;
                    let pc =
                        partner_chars.ok_or("Type-C corep requires explicit partner characters")?;
                    let chi_partner = *pc
                        .get(hi)
                        .ok_or("partner character table is shorter than the H mapping")?;
                    chars[out_idx] = chi_i + chi_partner;
                }
            }
        }
    }

    Ok(chars)
}

// ── Corep dimension ─────────────────────────────────────────────────────────

/// Dimension of the magnetic co-representation.
///
/// Type A: same as H irrep (d)
/// Type B: doubled (2d, Kramers)
/// Type C: doubled (2d, paired)
pub fn corep_dim(corep_type: &CorepType, h_dim: usize) -> usize {
    match corep_type {
        CorepType::A => h_dim,
        CorepType::B | CorepType::C => h_dim * 2,
    }
}

// ── Tests ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hall_to_spin_origin_solver_covers_every_space_group() {
        assert!(hall_to_spin_origin_for_sg(0).is_none());
        for sg in 1u8..=230 {
            assert!(
                hall_to_spin_origin_for_sg(sg).is_some(),
                "missing Hall-to-spin origin for SG {sg}"
            );
        }
        assert!(hall_to_spin_origin_for_sg(231).is_none());
    }

    fn gamma() -> KVector {
        KVector::new([0, 0, 0], 1)
    }

    fn group<'a>(
        unitary_indices: &'a [usize],
        magnetic_ops: &'a [SeitzOp],
        unitary_ops: &'a [SeitzOp],
        antiunitary_representative: usize,
    ) -> WignerGroupContext<'a> {
        WignerGroupContext {
            unitary_indices,
            magnetic_ops,
            unitary_ops,
            antiunitary_representative,
        }
    }

    fn spinor_input<'a>(
        characters_real: &'a [f64],
        characters_imag: &'a [f64],
        operation_indices: &'a [u16],
    ) -> SpinorWignerInput<'a> {
        SpinorWignerInput {
            characters_real,
            characters_imag,
            operation_indices,
            k_vector: gamma(),
        }
    }

    /// Seitz composition: identity ∘ identity = identity.
    #[test]
    fn test_compose_identity() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.0], false);
        let (result, lattice) = compose_seitz(&id, &id);
        assert_eq!(result.rot, id.rot);
        assert_eq!(result.trans, [0.0, 0.0, 0.0]);
        assert_eq!(lattice, [0, 0, 0]);
        assert!(!result.timerev);
    }

    /// Seitz composition: timerev XOR.
    #[test]
    fn test_compose_timerev() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.0], false);
        let a0 = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.0], true);
        let (r1, _) = compose_seitz(&a0, &id); // anti ∘ unitary = anti
        assert!(r1.timerev);
        let (r2, _) = compose_seitz(&a0, &a0); // anti ∘ anti = unitary
        assert!(!r2.timerev);
        let (r3, _) = compose_seitz(&id, &a0); // unitary ∘ anti = anti
        assert!(r3.timerev);
    }

    /// Seitz composition: translation arithmetic.
    #[test]
    fn test_compose_translation() {
        let g1 = SeitzOp::new([[0, -1, 0], [1, 0, 0], [0, 0, 1]], [0.0, 0.0, 0.5], false);
        let g2 = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.5, 0.0, 0.0], false);
        let (result, lattice) = compose_seitz(&g1, &g2);
        // R = [[0,-1,0],[1,0,0],[0,0,1]]
        // t = [0,0,0.5] + R·[0.5,0,0] = [0,0,0.5] + [0,0.5,0] = [0, 0.5, 0.5]
        assert_eq!(result.trans, [0.0, 0.5, 0.5]);
        assert_eq!(lattice, [0, 0, 0]);
    }

    /// Seitz composition with lattice overflow.
    #[test]
    fn test_compose_lattice_shift() {
        let g1 = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.7, 0.0, 0.0], false);
        let g2 = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.5, 0.0, 0.0], false);
        let (result, lattice) = compose_seitz(&g1, &g2);
        // t = 0.7 + 0.5 = 1.2 → 0.2 with lattice shift [1,0,0]
        assert!((result.trans[0] - 0.2).abs() < 1e-9);
        assert_eq!(lattice, [1, 0, 0]);
    }

    #[test]
    fn exact_seitz_rejects_wrapped_determinants_and_out_of_range_rotations() {
        let invalid = [[65_537, 0, 0], [0, 65_535, 0], [0, 0, 1]];
        let op = SeitzOp::new(invalid, [0.0; 3], false);
        assert_eq!(
            ExactSeitzOp::try_from_seitz(&op),
            Err(ExactSeitzError::NonUnimodularRotation)
        );
        let raw = ExactSeitzOp {
            rot: invalid,
            translation_numerator: [0; 3],
            timerev: false,
        };
        assert_eq!(
            raw.inverse_raw(),
            Err(ExactSeitzError::NonUnimodularRotation)
        );
        assert!(!seitz_preserves_k(&invalid, false, &[], 0, 0, 0, 1));

        let shear = [[1, 65_536, 0], [0, 1, 65_536], [0, 0, 1]];
        let op = ExactSeitzOp::try_from_seitz(&SeitzOp::new(shear, [0.0; 3], false)).unwrap();
        assert_eq!(
            op.compose_raw(&op),
            Err(ExactSeitzError::ArithmeticOverflow)
        );
        assert_eq!(op.inverse_raw(), Err(ExactSeitzError::ArithmeticOverflow));
        assert!(seitz_preserves_k(&shear, false, &[], 1, 0, 0, 2));
    }

    #[test]
    fn wide_reciprocal_shift_keeps_centering_parity() {
        let n = (1 << 29) + 2;
        let shear = [[1, n, 0], [0, 1, n], [0, 0, 1]];
        let centered = [[0.5, 0.0, 0.5]];
        assert!(seitz_preserves_k(&shear, false, &[], 1, 1, 0, 2));
        assert!(!seitz_preserves_k(&shear, false, &centered, 1, 1, 0, 2));
        assert!(seitz_preserves_k(&shear, false, &centered, 1, 0, 0, 2));
    }

    #[test]
    fn exact_seitz_narrows_after_rotation_and_translation_cancellation() {
        let n = i32::MAX - 1;
        let rot = [[n, 1 - n, 0], [n + 1, -n, 0], [0, 0, 1]];
        let op = ExactSeitzOp::try_from_seitz(&SeitzOp {
            rot,
            trans: [178_956_970.0; 3],
            timerev: true,
        })
        .unwrap();
        let inverse = op.inverse_raw().unwrap();
        assert_eq!(inverse.rot, rot);
        assert_eq!(inverse.translation_numerator, [-2_147_483_640; 3]);
        let identity = ExactSeitzOp {
            rot: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation_numerator: [0; 3],
            timerev: false,
        };
        assert_eq!(op.compose_raw(&inverse), Ok(identity));
        assert_eq!(inverse.compose_raw(&op), Ok(identity));
        assert!(seitz_preserves_k(&rot, false, &[], 127, 127, 0, 2));
        assert!(!seitz_preserves_k(&rot, false, &[], 1, 0, 0, 2));
    }

    #[test]
    fn exact_seitz_distinguishes_numerator_overflow_from_a_valid_lattice_shift() {
        let rot = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let outside = SeitzOp {
            rot,
            trans: [178_956_971.0, 0.0, 0.0],
            timerev: false,
        };
        assert_eq!(
            ExactSeitzOp::try_from_seitz(&outside),
            Err(ExactSeitzError::ArithmeticOverflow)
        );
        let raw = ExactSeitzOp {
            rot,
            translation_numerator: [i32::MIN, 0, 0],
            timerev: false,
        };
        assert_eq!(raw.inverse_raw(), Err(ExactSeitzError::ArithmeticOverflow));
        assert_eq!(
            raw.compose_raw(&raw),
            Err(ExactSeitzError::ArithmeticOverflow)
        );
        let canonical = ExactSeitzOp {
            translation_numerator: [4, 0, 0],
            ..raw
        };
        assert_eq!(
            reduce_exact_seitz(&raw, &[canonical])
                .unwrap()
                .lattice_shift,
            [-178_956_971, 0, 0]
        );
    }

    #[test]
    fn exact_reduction_keeps_screw_and_centering_lattice_shifts() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let c2z = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
        let canonical = exact_seitz_table(&[
            SeitzOp::new(identity, [0.0, 0.0, 0.0], false),
            SeitzOp::new(c2z, [0.0, 0.0, 0.5], false),
        ])
        .unwrap();
        let screw = canonical[1];
        let square = screw.compose_raw(&screw).unwrap();
        assert_eq!(square.translation_numerator, [0, 0, 12]);
        assert_eq!(
            reduce_exact_seitz(&square, &canonical).unwrap(),
            ExactSeitzReduction {
                op_index: 0,
                lattice_shift: [0, 0, 1],
            }
        );

        let centered = ExactSeitzOp {
            rot: identity,
            translation_numerator: [6, 6, 0],
            timerev: false,
        };
        let centered_square = centered.compose_raw(&centered).unwrap();
        assert_eq!(
            reduce_exact_seitz(&centered_square, &canonical[..1]).unwrap(),
            ExactSeitzReduction {
                op_index: 0,
                lattice_shift: [1, 1, 0],
            }
        );
    }

    #[test]
    fn exact_antiunitary_conjugation_returns_the_bloch_lattice_shift() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let a0 = SeitzOp::new(identity, [0.0, 0.0, 0.5], true);
        let h = SeitzOp::new(inversion, [0.0, 0.0, 0.0], false);
        let canonical = [SeitzOp::new(identity, [0.0, 0.0, 0.0], false), h.clone()];
        assert_eq!(
            conjugate_and_reduce_exact_seitz(&a0, &h, &canonical).unwrap(),
            ExactSeitzReduction {
                op_index: 1,
                lattice_shift: [0, 0, -1],
            }
        );
        let phase = bloch_phase(0, 0, 1, 2, &[0, 0, -1]);
        assert_eq!(phase.re, -1.0);
        assert!(phase.im.abs() <= 2.0 * f64::EPSILON);
    }

    #[test]
    fn exact_double_reduction_reports_the_ebar_lift() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let c2z = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
        let canonical = [
            SeitzOp::new(identity, [0.0; 3], false),
            SeitzOp::new(c2z, [0.0; 3], false),
        ];
        let lifts = [
            1.0, 0.0, 0.0, 0.0, // +I
            0.0, 0.0, 0.0, 1.0, // +i sigma_z
        ];
        let reduction = compose_and_reduce_exact_double_seitz(
            &canonical[1],
            &[0.0, 0.0, 0.0, 1.0],
            &canonical[1],
            &[0.0, 0.0, 0.0, 1.0],
            &canonical,
            &lifts,
        )
        .unwrap();
        assert_eq!(reduction.spatial.op_index, 0);
        assert_eq!(reduction.spatial.lattice_shift, [0, 0, 0]);
        assert_eq!(reduction.spin_central, LiftRelation::EBar);
    }

    #[test]
    fn exact_double_reduction_respects_order_for_c2z_and_c4z_times_c2x() {
        for (sg, right, product) in [(16, 2, 3), (89, 4, 7)] {
            let (rot, trans, lifts) = crate::irrep::types::IrrepRecord::spin_ops_for_sg(sg);
            let ops = build_spin_seitz(rot, trans);
            let reduction = compose_and_reduce_exact_double_seitz(
                &ops[1],
                &spin_su2_at(lifts, 1).unwrap(),
                &ops[right],
                &spin_su2_at(lifts, right).unwrap(),
                &ops,
                lifts,
            )
            .unwrap();
            assert_eq!(reduction.spatial.op_index, product, "SG{sg}");
            assert_eq!(reduction.spatial.lattice_shift, [0; 3]);
            assert_eq!(reduction.spin_central, LiftRelation::Same);
        }
    }

    #[test]
    fn all_exact_double_products_match_ordered_pauli_matrices() {
        fn pauli(q: [f64; 4]) -> [[Complex64; 2]; 2] {
            // Resolve each ten-decimal spin coefficient before multiplying the matrices.
            let [w, x, y, z] = q.map(|v| match v.abs().to_bits() {
                0x3fe6_a09e_6681_151e => std::f64::consts::FRAC_1_SQRT_2.copysign(v),
                0x3feb_b67a_e85a_702f => (3.0_f64.sqrt() / 2.0).copysign(v),
                _ if matches!(v.abs(), 0.0 | 0.5 | 1.0) => v,
                _ => panic!("unexpected Pauli coefficient {v}"),
            });
            [
                [Complex64::new(w, z), Complex64::new(y, x)],
                [Complex64::new(-y, x), Complex64::new(w, -z)],
            ]
        }
        let mut counts = [0usize; 2];
        for sg in 1..=230 {
            let (rot, trans, lifts) = crate::irrep::types::IrrepRecord::spin_ops_for_sg(sg);
            let ops = build_spin_seitz(rot, trans);
            let numerators: Vec<_> = ops
                .iter()
                .map(|op| op.trans.map(|x| (12.0 * x).round() as i32))
                .collect();
            let index: std::collections::HashMap<_, _> = ops
                .iter()
                .enumerate()
                .map(|(i, op)| ((op.rot, numerators[i]), i))
                .collect();
            assert_eq!(index.len(), ops.len());
            let q = lifts.as_chunks::<4>().0;
            let matrices: Vec<_> = q.iter().copied().map(pauli).collect();
            for (i, left) in ops.iter().enumerate() {
                for (j, right) in ops.iter().enumerate() {
                    let rotation: Mat3I = std::array::from_fn(|a| {
                        std::array::from_fn(|b| {
                            (0..3).map(|p| left.rot[a][p] * right.rot[p][b]).sum()
                        })
                    });
                    let translation: [i32; 3] = std::array::from_fn(|a| {
                        numerators[i][a]
                            + (0..3)
                                .map(|p| left.rot[a][p] * numerators[j][p])
                                .sum::<i32>()
                    });
                    let target = index[&(rotation, translation.map(|x| x.rem_euclid(12)))];
                    let product = compose_and_reduce_exact_double_seitz(
                        left, &q[i], right, &q[j], &ops, lifts,
                    )
                    .unwrap_or_else(|error| panic!("SG{sg}: {i} × {j}: {error}"));
                    assert_eq!(product.spatial.op_index, target);
                    assert_eq!(
                        product.spatial.lattice_shift,
                        translation.map(|x| x.div_euclid(12))
                    );
                    let central = product.spin_central == LiftRelation::EBar;
                    counts[usize::from(central)] += 1;
                    let sign = if central { -1.0 } else { 1.0 };
                    for a in 0..2 {
                        for b in 0..2 {
                            let actual = matrices[i][a][0] * matrices[j][0][b]
                                + matrices[i][a][1] * matrices[j][1][b];
                            assert!(
                                (actual - sign * matrices[target][a][b]).norm() < 1e-12,
                                "SG{sg}: {i} × {j} at ({a},{b})"
                            );
                        }
                    }
                }
            }
        }
        assert_eq!(counts, [176_861, 107_228]);
    }

    #[test]
    fn conjugated_spin_lift_is_invariant_under_central_sign_of_a0() {
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let a0 = [half, 0.0, 0.0, half];
        let negative_a0 = a0.map(|value| -value);
        let h = [0.0, 1.0, 0.0, 0.0];
        let target = su2_compose(&su2_compose(&a0, &h), &quat_conj(&a0));

        assert_eq!(
            conjugated_spin_lift_relation(&a0, &h, &target),
            Some(LiftRelation::Same)
        );
        assert_eq!(
            conjugated_spin_lift_relation(&negative_a0, &h, &target),
            Some(LiftRelation::Same)
        );
        assert_eq!(
            conjugated_spin_lift_relation(&a0, &h, &target.map(|value| -value)),
            Some(LiftRelation::EBar)
        );
    }

    #[test]
    fn conjugated_spin_lift_respects_bilbao_matrix_order() {
        // Real SG149/UNI1312 geometry: the old quaternion argument order
        // produced an unrelated axis, while exact matrix a^-1 h a is -i sx.
        let a0 = [0.5, 0.0, 0.0, -3.0_f64.sqrt() / 2.0];
        let h = [0.0, 0.5, -3.0_f64.sqrt() / 2.0, 0.0];
        let target = [0.0, -1.0, 0.0, 0.0];

        assert_eq!(
            conjugated_spin_lift_relation(&a0, &h, &target),
            Some(LiftRelation::Same)
        );
    }

    #[test]
    fn parent_spin_transport_accepts_underdetermined_trivial_h_frame() {
        static ROTATIONS: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        static TRANSLATIONS: [f64; 3] = [0.0; 3];
        static SU2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let context = SpinLiftContext {
            h: (&ROTATIONS, &TRANSLATIONS, &SU2),
            g: (&ROTATIONS, &TRANSLATIONS, &SU2),
            sg: 1,
        };
        let parent_a0 = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], true);
        let shear = SettingTransform {
            basis: [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            origin: [0.0; 3],
        };

        assert_eq!(
            parent_spin_lift_in_h_frame(&parent_a0, &context, Some(&shear)),
            Ok([1.0, 0.0, 0.0, 0.0])
        );
    }

    #[test]
    fn exact_seitz_boundary_rejects_off_grid_translations() {
        let off_grid = SeitzOp {
            rot: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            trans: [0.1, 0.0, 0.0],
            timerev: false,
        };
        assert_eq!(
            ExactSeitzOp::try_from_seitz(&off_grid),
            Err(ExactSeitzError::TranslationOffTwelfthGrid)
        );
    }

    #[test]
    fn setting_transform_singular_basis_returns_none() {
        let transform = SettingTransform {
            basis: [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
            origin: [0.25, 0.0, 0.0],
        };
        let rotation = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
        let translation = [0.5, 0.0, 0.0];

        assert!(transform.transform_rotation(&rotation).is_none());
        assert!(
            transform
                .transform_translation(&rotation, &translation)
                .is_none()
        );
        assert!(transform.transform_seitz(&rotation, &translation).is_none());
    }

    #[test]
    fn setting_transform_near_singular_basis_returns_none() {
        let transform = SettingTransform {
            basis: [[1e-6, 0.0, 0.0], [0.0, 1e-6, 0.0], [0.0, 0.0, 1e-6]],
            origin: [0.0; 3],
        };
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

        assert!(transform.transform_rotation(&identity).is_none());
    }

    #[test]
    fn setting_transform_nontrivial_valid_control() {
        let transform = SettingTransform {
            basis: [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
            origin: [0.25, 0.0, 0.0],
        };
        let rotation = [[1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let translation = [0.5, 0.0, 0.0];
        let expected_rotation = [[-1, 0, 0], [0, 1, 0], [0, 0, -1]];
        let expected_translation = [0.5, 0.5, 0.0];

        assert_eq!(
            transform.transform_rotation(&rotation),
            Some(expected_rotation)
        );
        assert_eq!(
            transform.transform_translation(&rotation, &translation),
            Some(expected_translation)
        );
        assert_eq!(
            transform.transform_seitz(&rotation, &translation),
            Some((expected_rotation, expected_translation))
        );
    }

    #[test]
    fn setting_transform_keeps_the_removed_lattice_translation() {
        let mut xf = SettingTransform::identity();
        xf.origin = [0.75, -0.5, 0.0];
        let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let t = [0.25, 0., 0.];
        assert_eq!(
            xf.transform_seitz_unreduced(&inversion, &t),
            Some((inversion, [1.75, -1., 0.]))
        );
        assert_eq!(
            xf.transform_seitz(&inversion, &t),
            Some((inversion, [0.75, 0., 0.]))
        );
        assert!(xf.transform_seitz(&inversion, &[f64::NAN; 3]).is_none());
        xf.origin[0] = f64::INFINITY;
        assert!(xf.transform_translation(&inversion, &t).is_none());
        xf.basis[0][0] = 3.0e9;
        let swap = [[0, 1, 0], [1, 0, 0], [0, 0, 1]];
        assert!(xf.transform_rotation(&swap).is_none());
        xf.basis[0][0] = f64::NAN;
        assert!(xf.transform_rotation(&inversion).is_none());
    }

    #[test]
    fn setting_transform_rejects_invalid_identity_origin_candidate() {
        // SG7 Hall 23 and Hall 21 have the same rotation multiset but
        // different glide translations.  A greedy origin solve can pair the
        // rotations and suggest T=I even though the full Seitz sets differ.
        let source = SymmetryOps::from_database(23).unwrap();
        let target = SymmetryOps::from_database(21).unwrap();
        let source_rots: Vec<Mat3I> = source.operations.iter().map(|op| op.rotation).collect();
        let source_trans: Vec<[f64; 3]> =
            source.operations.iter().map(|op| op.translation).collect();
        let target_rots: Vec<Mat3I> = target.operations.iter().map(|op| op.rotation).collect();
        let target_trans: Vec<[f64; 3]> =
            target.operations.iter().map(|op| op.translation).collect();
        let target_seitz = ops_to_seitz(&target);

        let candidates =
            find_setting_transform(&source_rots, &source_trans, &target_rots, &target_trans);
        assert!(!candidates.is_empty());
        assert!(
            candidates
                .iter()
                .all(|candidate| candidate.basis != SettingTransform::identity().basis)
        );
        for candidate in candidates {
            for op in &source.operations {
                let (rotation, translation) = candidate
                    .transform_seitz(&op.rotation, &op.translation)
                    .unwrap();
                assert!(find_seitz(&rotation, &translation, &target_seitz).is_some());
            }
        }
    }

    /// filter_little_group: antiunitary ops use -Rk ≡ k.
    #[test]
    fn test_filter_antiunitary_k() {
        // k = (0, 0, 1)/2 = Z point
        // Anti-unitary op with R = [[0,-1,0],[1,0,0],[0,0,-1]] (4' about 001)
        // R·(0,0,1) = (0,0,-1), so -R·k - k = (0,0,1) - (0,0,1) = (0,0,0) ≡ 0 ✓
        let ops = SymmetryOps::from_parallel_owned(
            vec![
                [[0, -1, 0], [1, 0, 0], [0, 0, -1]],
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            ],
            vec![[0.0; 3], [0.0; 3]],
            vec![true, false],
        )
        .unwrap();
        let lg = filter_little_group(0, 0, 1, 2, &ops);
        assert_eq!(lg.len(), 2, "Both ops should be in Z-point little group");
    }

    /// filter_little_group: antiunitary op that does NOT preserve k.
    #[test]
    fn test_filter_antiunitary_not_in_lg() {
        // k = (1, 0, 0)/8 = generic point on X line
        // Anti-unitary op with R = [[-1,0,0],[0,1,0],[0,0,1]] (mx')
        // -R·k = (1,0,0), -R·k - k = (0,0,0) ≡ 0 → in little group
        // Anti-unitary op with R = [[1,0,0],[0,-1,0],[0,0,-1]]
        // -R·k = (-1,0,0) ≡ (7,0,0) mod 8, -R·k - k = (6,0,0) ≠ 0 → NOT in LG
        let ops = SymmetryOps::from_parallel_owned(
            vec![
                [[-1, 0, 0], [0, 1, 0], [0, 0, 1]],
                [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            ],
            vec![[0.0; 3], [0.0; 3]],
            vec![true, true],
        )
        .unwrap();
        let lg = filter_little_group(1, 0, 0, 8, &ops);
        assert_eq!(lg.len(), 1, "Only mx' should preserve k=(1/8,0,0)");
    }

    /// Simple Wigner test: P1 with only identity.
    #[test]
    fn test_wigner_trivial() {
        // a₀ = θ (anti-unitary identity), h = id
        // (a₀·id)² = id² = id, χ(id)=1.0 → W=1.0 → type A
        let mag_seitz = vec![
            SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.0], false), // id
            SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.0], true),  // θ
        ];
        let h_seitz = vec![SeitzOp::new(
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [0.0, 0.0, 0.0],
            false,
        )];
        let result = wigner_classify(&[1.0], group(&[0], &mag_seitz, &h_seitz, 1), gamma());
        assert_eq!(result, Ok(CorepType::A));
    }

    #[test]
    fn test_scalar_wigner_rejects_empty_and_incomplete_inputs() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let theta = SeitzOp::new(id.rot, [0.0; 3], true);
        let mag = vec![id.clone(), theta];
        let h = vec![id];

        let real_empty = wigner_classify(&[1.0], group(&[], &mag, &h, 1), gamma()).unwrap_err();
        assert!(real_empty.reason.contains("unitary little group is empty"));
        let cir_empty =
            wigner_classify_cir(&[1.0, 0.0], group(&[], &mag, &h, 1), gamma()).unwrap_err();
        assert!(cir_empty.reason.contains("unitary little group is empty"));

        let h_two = vec![
            mag[0].clone(),
            SeitzOp::new([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], [0.0; 3], false),
        ];
        let real_short =
            wigner_classify(&[1.0], group(&[0], &mag, &h_two, 1), gamma()).unwrap_err();
        assert!(real_short.reason.contains("character table length"));
        let cir_short =
            wigner_classify_cir(&[1.0, 0.0], group(&[0], &mag, &h_two, 1), gamma()).unwrap_err();
        assert!(cir_short.reason.contains("CIR character count"));
    }

    #[test]
    fn test_scalar_wigner_rejects_invalid_indices_and_roles() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let theta = SeitzOp::new(id.rot, [0.0; 3], true);
        let mag = vec![id.clone(), theta];
        let h = vec![id];

        for result in [
            wigner_classify(&[1.0], group(&[0], &mag, &h, 2), gamma()),
            wigner_classify(&[1.0], group(&[2], &mag, &h, 1), gamma()),
            wigner_classify(&[1.0], group(&[1], &mag, &h, 1), gamma()),
        ] {
            assert!(result.is_err());
        }
        for result in [
            wigner_classify_cir(&[1.0, 0.0], group(&[0], &mag, &h, 2), gamma()),
            wigner_classify_cir(&[1.0, 0.0], group(&[2], &mag, &h, 1), gamma()),
            wigner_classify_cir(&[1.0, 0.0], group(&[1], &mag, &h, 1), gamma()),
        ] {
            assert!(result.is_err());
        }
    }

    #[test]
    fn test_scalar_wigner_rejects_missing_square_match() {
        let id_rot = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let c4z_rot = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
        let id = SeitzOp::new(id_rot, [0.0; 3], false);
        let mag = vec![id.clone(), SeitzOp::new(c4z_rot, [0.0; 3], true)];
        let h = vec![id];

        let real = wigner_classify(&[1.0], group(&[0], &mag, &h, 1), gamma()).unwrap_err();
        assert!(real.reason.contains("absent from the unitary little group"));
        let cir = wigner_classify_cir(&[1.0, 0.0], group(&[0], &mag, &h, 1), gamma()).unwrap_err();
        assert!(cir.reason.contains("absent from the unitary little group"));
    }

    fn data_hall_seitz(uni: usize) -> (Vec<SeitzOp>, Vec<SeitzOp>) {
        use crate::irrep::corep::{
            identify_unitary_subgroup_with_hall, operations_in_data_hall_frame,
        };

        let info = identify_unitary_subgroup_with_hall(uni).unwrap();
        let ops = SymmetryOps::from_magnetic_database(uni).unwrap();
        let aligned = operations_in_data_hall_frame(&ops, info.msg_to_data.as_ref()).unwrap();
        (ops_to_seitz(&aligned), ops_to_seitz(&info.ops_from_hall))
    }

    #[test]
    fn representative_scalar_and_cir_require_the_complete_finite_unitary_selection() {
        let (mag, h) = data_hall_seitz(9);
        let check = |g, k| {
            assert!(wigner_classify(&[1., 1.], g, k).is_err());
            assert!(wigner_classify_cir(&[1., 0., 1., 0.], g, k).is_err());
        };
        let g = group(&[0, 1], &mag, &h, 2);
        for d in [0, -1, i8::MIN] {
            check(g, KVector::new([0; 3], d));
        }
        for indices in [&[0][..], &[0, 0], &[0, 2], &[0, usize::MAX]] {
            check(group(indices, &mag, &h, 2), gamma());
        }
        let mut bad_h = h.clone();
        bad_h[1].timerev = true;
        check(group(&[0, 1], &mag, &bad_h, 2), gamma());
        assert!(wigner_classify(&[1., f64::NAN], g, gamma()).is_err());
        assert!(wigner_classify_cir(&[1., 0., 1., f64::INFINITY], g, gamma()).is_err());
        assert_eq!(
            wigner_classify(&[1., 1.], group(&[1, 0], &mag[..3], &h, 2), gamma()),
            Ok(CorepType::A)
        );
        let row = [1., 0., 1., 0.];
        for ops in [&mag[..3], &mag[..]] {
            assert!(wigner_classify_cir_direct(&row, &[2], ops, &h, gamma()).is_err());
            assert!(wigner_direct_anti_coset(&row, &[2], ops, &h, gamma()).is_err());
        }
    }

    #[test]
    fn direct_cir_keeps_centering_multiplicity_and_checks_the_little_group() {
        let (mag, h) = data_hall_seitz(22);
        assert_eq!(h.len(), 1);
        assert_eq!(mag[2].rot, mag[3].rot);
        assert_eq!(mag[2].trans, mag[3].trans);
        assert_eq!(
            wigner_classify_cir_direct(&[1., 0.], &[3, 2], &mag, &h, gamma()),
            Ok(CorepType::A)
        );
        let k = KVector::new([0, 1, 1], 2);
        assert!(wigner_classify_cir_direct(&[1., 0.], &[2, 3], &mag, &h, k).is_err());
        assert!(wigner_classify(&[1.], group(&[0, 1], &mag, &h, 2), k).is_err());
    }

    #[test]
    fn direct_cir_uni3_requires_the_anti_translation_at_z() {
        let (mag, h) = data_hall_seitz(3);
        let e = mag.iter().position(|op| !op.timerev).unwrap();
        let b = mag.iter().position(|op| op.timerev).unwrap();
        assert_eq!(mag[e].rot, mag[b].rot);
        assert_eq!(mag[b].trans, [0.0, 0.0, 0.5]);
        let z = KVector::new([0, 0, 1], 2);
        let row = [1.0, 0.0];
        let classify =
            |indices: &[usize], k| wigner_classify_cir_direct(&row, indices, &mag, &h, k);
        assert_eq!(classify(&[b], gamma()), Ok(CorepType::A));
        assert_eq!(classify(&[b], z), Ok(CorepType::B));
        for indices in [&[e][..], &[b, b], &[usize::MAX], &[]] {
            assert!(classify(indices, z).is_err());
            assert!(wigner_direct_anti_coset(&row, indices, &mag, &h, z).is_err());
        }
        for denominator in [0, -2, i8::MIN] {
            let k = KVector::new(z.numerators, denominator);
            assert!(classify(&[b], k).is_err());
            assert!(wigner_direct_anti_coset(&row, &[b], &mag, &h, k).is_err());
        }
    }

    #[test]
    fn wigner_rejects_mixed_translation_cosets_even_when_their_squares_quantize() {
        let (mag, h) = data_hall_seitz(3);
        let z = KVector::new([0, 0, 1], 2);
        let row = [1., 0.];
        let mut mixed = mag;
        mixed.push(SeitzOp::new(h[0].rot, [0.; 3], true));
        for indices in [[1, 2], [2, 1]] {
            assert!(wigner_classify_cir_direct(&row, &indices, &mixed, &h, z).is_err());
            assert!(wigner_direct_anti_coset(&row, &indices, &mixed, &h, z).is_err());
        }
        mixed[1].timerev = false;
        let g = group(&[0, 1], &mixed, &h, 2);
        assert!(wigner_classify(&[1.], g, z).is_err());
        assert!(wigner_classify_cir(&row, g, z).is_err());
    }

    #[test]
    fn direct_cir_checks_the_entire_selection_before_squaring() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let mag = [id.clone(), SeitzOp::new(id.rot, [0.1, 0.0, 0.0], true)];
        let h = [id];
        let classify = |indices: &[usize]| {
            wigner_classify_cir_direct(&[1.0, 0.0], indices, &mag, &h, gamma()).unwrap_err()
        };
        assert!(classify(&[1, 0]).reason.contains("must be antiunitary"));
        assert!(classify(&[1, 1]).reason.contains("duplicate"));
        assert!(classify(&[1, 2]).reason.contains("out of range"));
        let error = wigner_classify_cir_direct(&[1.0, 0.0, 0.0, 0.0], &[1], &mag, &mag, gamma())
            .unwrap_err();
        assert!(error.reason.contains("must be unitary"));
    }

    #[test]
    fn direct_cir_uni21_accepts_centered_v1_with_a_larger_h_table() {
        let (mag, h) = data_hall_seitz(21);
        let v1 = crate::irrep::query::irreps_of(5)
            .iter()
            .find(|ir| !ir.spinor && ir.ml == "V1")
            .unwrap();
        let row = v1.ordinary_scalar_selected_arm_block_trace().unwrap();
        let map = build_h_to_irrep_op_map(&h, v1.pir_rotations(), v1.pir_translations()).unwrap();
        let pairs = map
            .iter()
            .flat_map(|&i| [row.values()[i].re, row.values()[i].im])
            .collect::<Vec<_>>();
        assert_eq!(h.len(), 4);
        assert_eq!(mag[4].rot, mag[7].rot);
        assert_ne!(mag[4].trans, mag[7].trans);
        assert_eq!(
            wigner_classify_cir_direct(&pairs, &[7, 4], &mag, &h, v1.k_vector()),
            Ok(CorepType::A)
        );
    }

    #[test]
    fn direct_anti_coset_rejects_bad_indices_and_characters() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let theta = SeitzOp::new(id.rot, [0.0; 3], true);
        let mag = vec![theta];
        let h = vec![id];

        assert!(wigner_direct_anti_coset(&[1.0, 0.0], &[1], &mag, &h, gamma()).is_err());
        assert!(wigner_direct_anti_coset(&[1.0, 0.0], &[], &mag, &h, gamma()).is_err());
        for row in [&[1.0][..], &[1.0, 0.0, 2.0], &[1.0, f64::NAN]] {
            assert!(wigner_direct_anti_coset(row, &[0], &mag, &h, gamma()).is_err());
            assert!(wigner_classify_cir_direct(row, &[0], &mag, &h, gamma()).is_err());
        }
    }

    #[test]
    fn direct_anti_coset_valid_type_a_control() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let theta = SeitzOp::new(id.rot, [0.0; 3], true);
        let value = wigner_direct_anti_coset(&[1.0, 0.0], &[0], &[theta], &[id], gamma()).unwrap();

        assert!((value.re - 1.0).abs() < 1e-12);
        assert!(value.im.abs() < 1e-12);
    }

    struct SpinorCase {
        ctx: SpinLiftContext,
        input: SpinorWignerInput<'static>,
        mag: Vec<SeitzOp>,
        hall: Vec<SeitzOp>,
        setting: Option<SettingTransform>,
    }

    impl SpinorCase {
        fn new(uni: usize, label: &str) -> Self {
            use crate::irrep::{corep, query::irreps_of, types::IrrepRecord};
            let info = corep::identify_unitary_subgroup_with_hall(uni).unwrap();
            let row = irreps_of(info.sg as u8)
                .iter()
                .find(|r| r.spinor && r.ml == label)
                .unwrap();
            Self {
                ctx: SpinLiftContext {
                    sg: row.sg,
                    h: row.spin_ops(),
                    g: IrrepRecord::spin_ops_for_sg(corep::parent_spatial_sg(uni).unwrap() as u8),
                },
                input: SpinorWignerInput {
                    characters_real: row.characters(),
                    characters_imag: row.spin_character_imag(),
                    operation_indices: row.spin_lg_op_indices(),
                    k_vector: row.k_vector(),
                },
                mag: ops_to_seitz(&corep::get_magnetic_operations(uni).unwrap()),
                hall: ops_to_seitz(&info.ops_from_hall),
                setting: info.msg_to_data,
            }
        }

        fn reject(
            &self,
            input: SpinorWignerInput<'_>,
            unitary: &[usize],
            anti: &[usize],
            a0: usize,
        ) {
            let xf = self.setting.as_ref();
            let mut trace = Vec::new();
            assert!(
                wigner_classify_spinor_direct_anti_diagnostic(
                    &self.ctx,
                    input,
                    anti,
                    &self.mag,
                    xf,
                    Some(&mut trace),
                )
                .is_err()
            );
            assert!(trace.is_empty());
            let err = wigner_classify_spinor_direct_anti(&self.ctx, input, anti, &self.mag, xf)
                .unwrap_err();
            assert_eq!(err.wigner_value, None);
            let group = group(unitary, &self.mag, &self.hall, a0);
            assert!(wigner_classify_spinor(&self.ctx, input, group, xf, Some(anti)).is_err());
        }
    }

    #[test]
    fn spinor_uni3_rejects_wrong_role_denominator_and_invalid_hall_context() {
        let case = SpinorCase::new(3, "Z2");
        let xf = case.setting.as_ref();
        let classify = |group| wigner_classify_spinor(&case.ctx, case.input, group, xf, Some(&[1]));
        let g = group(&[0], &case.mag, &case.hall, 1);
        assert_eq!(classify(g), Ok(CorepType::A));
        for indices in [&[0][..], &[], &[1, 1], &[usize::MAX]] {
            case.reject(case.input, &[0], indices, 1);
        }
        for d in [0, -2, i8::MIN] {
            let bad = SpinorWignerInput {
                k_vector: KVector::new([0, 0, 1], d),
                ..case.input
            };
            case.reject(bad, &[0], &[1], 1);
            assert!(wigner_classify_spinor(&case.ctx, bad, g, xf, None).is_err());
        }
        for unitary in [&[][..], &[0, 0], &[1], &[usize::MAX]] {
            assert!(
                classify(WignerGroupContext {
                    unitary_indices: unitary,
                    ..g
                })
                .is_err()
            );
        }
        assert!(
            classify(WignerGroupContext {
                antiunitary_representative: 0,
                ..g
            })
            .is_err()
        );
        assert!(
            classify(WignerGroupContext {
                unitary_ops: &case.mag,
                ..g
            })
            .is_err()
        );
        assert!(
            classify(WignerGroupContext {
                unitary_ops: &[],
                ..g
            })
            .is_err()
        );
    }

    #[test]
    fn spinor_uni9_checks_membership_before_evaluating_the_first_square() {
        let mut case = SpinorCase::new(9, "A3");
        let mut trace = Vec::new();
        let diag = wigner_classify_spinor_direct_anti_diagnostic(
            &case.ctx,
            case.input,
            &[3, 2],
            &case.mag,
            case.setting.as_ref(),
            Some(&mut trace),
        );
        assert_eq!(diag, Ok(CorepType::C));
        assert_eq!(
            trace
                .iter()
                .map(|t| (t.b_idx, t.contrib_re))
                .collect::<Vec<_>>(),
            [(3, 1.0), (2, -1.0)]
        );
        for indices in [&[2][..], &[3], &[2, 2], &[3, 3], &[2, 1], &[2, 4], &[]] {
            case.reject(case.input, &[0, 1], indices, 2);
        }
        for data in [
            spinor_input(&[1., 0.], &[0., -1.], &[0, 0]),
            spinor_input(&[1., 0.], &[0., -1.], &[0, 2]),
            spinor_input(&[1., 0.], &[0., f64::NAN], &[0, 1]),
            spinor_input(&[1., f64::INFINITY], &[0., -1.], &[0, 1]),
            spinor_input(&[1., 0., 0.], &[0., -1.], &[0, 1]),
            spinor_input(&[1., 0.], &[0., -1., 0.], &[0, 1]),
            spinor_input(&[0., 0.], &[0., -1.], &[0, 1]),
            spinor_input(&[1.], &[0.], &[0]),
        ] {
            case.reject(
                SpinorWignerInput {
                    k_vector: case.input.k_vector,
                    ..data
                },
                &[0, 1],
                &[2, 3],
                2,
            );
        }
        let duplicate_h = [case.hall[0].clone(), case.hall[0].clone()];
        for h in [&case.hall[..1], &duplicate_h] {
            let g = group(&[0, 1], &case.mag, h, 2);
            assert!(
                wigner_classify_spinor(&case.ctx, case.input, g, case.setting.as_ref(), None)
                    .is_err()
            );
        }
        case.mag[3] = case.mag[2].clone();
        case.reject(case.input, &[0, 1], &[2, 3], 2);
        case.mag = vec![case.mag[0].clone(), case.mag[2].clone()];
        case.reject(case.input, &[0], &[1], 1);
    }

    #[test]
    fn spinor_auto_coset_uses_data_hall_translations_and_preserves_raw_indices() {
        for (uni, label, anti, spin_count) in [
            (22, "GM2", [2, 3], 1),
            (41, "R2", [2, 3], 1),
            (751, "R3", [3, 7], 4),
        ] {
            let case = SpinorCase::new(uni, label);
            let xf = case.setting.as_ref();
            let g = group(&[0, 1], &case.mag, &case.hall, anti[0]);
            assert_eq!(case.input.operation_indices.len(), spin_count);
            for selection in [Some(anti.as_slice()), None] {
                assert_eq!(
                    wigner_classify_spinor(&case.ctx, case.input, g, xf, selection),
                    Ok(CorepType::A),
                    "UNI{uni}"
                );
            }
            let raw_h: Vec<_> = case.mag.iter().filter(|op| !op.timerev).cloned().collect();
            let raw = WignerGroupContext {
                unitary_ops: &raw_h,
                ..g
            };
            assert_eq!(
                wigner_classify_spinor(&case.ctx, case.input, raw, xf, None),
                Ok(CorepType::A)
            );
            case.reject(case.input, &[0, 1], &[], anti[0]);
            if uni == 751 {
                case.reject(case.input, &[0, 1], &[2, 3, 6, 7], 3);
                let bad = WignerGroupContext {
                    antiunitary_representative: 2,
                    ..g
                };
                assert!(wigner_classify_spinor(&case.ctx, case.input, bad, xf, None).is_err());
            }
        }
        let case = SpinorCase::new(22, "T2");
        let g = group(&[0, 1], &case.mag, &case.hall, 2);
        assert!(
            wigner_classify_spinor(&case.ctx, case.input, g, case.setting.as_ref(), None).is_err()
        );
    }

    #[test]
    fn time_reversal_square_preserves_the_fourfold_axis_orientation() {
        let half = std::f64::consts::FRAC_1_SQRT_2;
        for sign in [1., -1.] {
            let q = [half, 0., 0., -sign * half];
            let actual = SquareKernel::JLeft.apply(&q);
            assert_eq!(
                su2_lift_relation(&actual, &[0., 0., 0., sign]),
                Some(LiftRelation::Same)
            );
            assert_eq!(actual, neg_pauli(&SquareKernel::OldU2.apply(&q)));
        }
    }

    #[test]
    fn spinor_uni902_parent_square_gauge_cannot_exchange_w3_and_w4() {
        let first = SpinorCase::new(902, "W3");
        let (rot, trans, lifts) = first.ctx.g;
        let mut flipped = lifts.to_vec();
        let c2z = [-1, 0, 0, 0, -1, 0, 0, 0, 1];
        for (r, lift) in rot
            .as_chunks::<9>()
            .0
            .iter()
            .zip(flipped.as_chunks_mut::<4>().0.iter_mut())
        {
            if *r == c2z {
                for x in lift {
                    *x = -*x;
                }
            }
        }
        assert_ne!(flipped, lifts);
        static FLIPPED: OnceLock<Vec<f64>> = OnceLock::new();
        let changed = SpinLiftContext {
            g: (rot, trans, FLIPPED.get_or_init(|| flipped)),
            ..first.ctx.clone()
        };
        let turn = SettingTransform {
            basis: [[1., 0., 0.], [0., -1., 0.], [0., 0., -1.]],
            origin: [0.; 3],
        };
        for (case, expected, turned) in [
            (first, CorepType::B, CorepType::A),
            (SpinorCase::new(902, "W4"), CorepType::A, CorepType::B),
        ] {
            for (xf, target) in [(None, expected), (Some(&turn), turned)] {
                for ctx in [&case.ctx, &changed] {
                    let mut trace = Vec::new();
                    let result = wigner_classify_spinor_direct_anti_diagnostic(
                        ctx,
                        case.input,
                        &[12, 9, 6, 2],
                        &case.mag,
                        xf,
                        Some(&mut trace),
                    );
                    assert_eq!(result, Ok(target), "{xf:?}: {trace:?}");
                    assert_eq!(trace.len(), 4);
                    assert!(trace.iter().all(|t| *t.sq_rot.as_flattened() == c2z));
                }
            }
        }
    }

    #[test]
    fn spinor_uni669_shearing_the_transverse_plane_preserves_the_screw_axis() {
        use crate::irrep::{corep::get_magnetic_operations, types::IrrepRecord};
        let mag = ops_to_seitz(&get_magnetic_operations(669).unwrap());
        let anti = mag
            .iter()
            .enumerate()
            .filter_map(|(i, b)| b.timerev.then_some(i))
            .collect::<Vec<_>>();
        let ctx = SpinLiftContext {
            h: IrrepRecord::spin_ops_for_sg(4),
            g: IrrepRecord::spin_ops_for_sg(76),
            sg: 4,
        };
        let input = SpinorWignerInput {
            k_vector: KVector::new([0, 1, 0], 2),
            ..spinor_input(&[1., 1.], &[0., 0.], &[0, 1])
        };
        // At Y the 2₁ screw squares to +1 (EBar times −1), so χ(2₁)=+1 is allowed.
        for (hand, expected) in [(1., CorepType::B), (-1., CorepType::A)] {
            for shear in [0., 1., -2.] {
                let xf = SettingTransform {
                    basis: [[hand, 0., 0.], [0., 0., 1.], [shear, -1., 0.]],
                    origin: [0.; 3],
                };
                let mut trace = Vec::new();
                let result = wigner_classify_spinor_direct_anti_diagnostic(
                    &ctx,
                    input,
                    &anti,
                    &mag,
                    Some(&xf),
                    Some(&mut trace),
                );
                assert_eq!(result, Ok(expected), "{xf:?}: {trace:?}");
                assert_eq!(trace.len(), 2);
                assert!(
                    trace
                        .iter()
                        .all(|term| (term.contrib_re + hand).abs() < 1e-10)
                );
            }
        }
    }

    #[test]
    fn spinor_uni902_requires_imaginary_characters_even_when_real_parts_vanish() {
        for (label, expected) in [("W3", CorepType::B), ("W4", CorepType::A)] {
            let case = SpinorCase::new(902, label);
            let a = [2, 6, 9, 12];
            let u = [0, 1, 3, 10];
            let g = group(&u, &case.mag, &case.hall, a[0]);
            let xf = case.setting.as_ref();
            assert_eq!(
                wigner_classify_spinor(&case.ctx, case.input, g, xf, None),
                Ok(expected)
            );
            assert_eq!(
                wigner_classify_spinor_direct_anti(&case.ctx, case.input, &a, &case.mag, xf),
                Ok(expected)
            );
            for imag in [&[][..], &[0.0]] {
                case.reject(
                    SpinorWignerInput {
                        characters_imag: imag,
                        ..case.input
                    },
                    &u,
                    &a,
                    a[0],
                );
            }
        }
    }

    #[test]
    fn spinor_wide_rotation_and_basis_do_not_overflow() {
        let mut case = SpinorCase::new(3, "Z2");
        let shear = SettingTransform {
            basis: [[1., 46341., 0.], [0., 1., 0.], [0., 0., 1.]],
            origin: [0.; 3],
        };
        let g = group(&[0], &case.mag, &case.hall, 1);
        assert_eq!(
            wigner_classify_spinor(&case.ctx, case.input, g, Some(&shear), None),
            Ok(CorepType::A)
        );
        assert_eq!(spin_su2_at(case.ctx.h.2, usize::MAX), None);
        case.setting = None;
        case.input.k_vector = gamma();
        for rot in [
            [[1300, 1 - 1300 * 1300, 0], [1, -1300, 0], [0, 0, -1]],
            [[1, i32::MIN, 0], [0, -1, 0], [0, 0, -1]],
            [[1, i32::MAX, 0], [0, 1, 0], [0, 0, 1]],
        ] {
            case.mag[1].rot = rot;
            case.reject(case.input, &[0], &[1], 1);
        }
    }

    #[test]
    fn spinor_direct_anti_rejects_index_and_character_mismatches() {
        static ROTATIONS: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        static TRANSLATIONS: [f64; 3] = [0.0; 3];
        static SU2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let ctx = SpinLiftContext {
            h: (&ROTATIONS, &TRANSLATIONS, &SU2),
            g: (&ROTATIONS, &TRANSLATIONS, &SU2),
            sg: 1,
        };
        let anti = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], true);

        assert_eq!(
            wigner_classify_spinor_direct_anti_diagnostic(
                &ctx,
                spinor_input(&[1.0], &[0.0], &[0]),
                &[1],
                std::slice::from_ref(&anti),
                None,
                None,
            ),
            Err(DirectAntiFailure::IndexOutOfRange)
        );
        assert_eq!(
            wigner_classify_spinor_direct_anti_diagnostic(
                &ctx,
                spinor_input(&[], &[], &[0]),
                &[0],
                std::slice::from_ref(&anti),
                None,
                None,
            ),
            Err(DirectAntiFailure::CharacterTableMismatch)
        );

        let singular = SettingTransform {
            basis: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]],
            origin: [0.0; 3],
        };
        assert_eq!(
            wigner_classify_spinor_direct_anti_diagnostic(
                &ctx,
                spinor_input(&[1.0], &[0.0], &[0]),
                &[0],
                &[anti],
                Some(&singular),
                None,
            ),
            Err(DirectAntiFailure::SettingTransformFailed)
        );
    }

    #[test]
    fn spinor_classifier_rejects_index_contract_violations() {
        static ROTATIONS: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        static TRANSLATIONS: [f64; 3] = [0.0; 3];
        static SU2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let ctx = SpinLiftContext {
            h: (&ROTATIONS, &TRANSLATIONS, &SU2),
            g: (&ROTATIONS, &TRANSLATIONS, &SU2),
            sg: 1,
        };
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let theta = SeitzOp::new(id.rot, [0.0; 3], true);
        let mag = vec![id.clone(), theta];
        let h = vec![id];

        let classify = |spin_indices: &[u16], unitary: &[usize], a0_idx| {
            wigner_classify_spinor(
                &ctx,
                spinor_input(&[1.0], &[0.0], spin_indices),
                group(unitary, &mag, &h, a0_idx),
                None,
                Some(&[1]),
            )
        };

        assert!(classify(&[], &[0], 1).is_err());
        assert!(classify(&[1], &[0], 1).is_err());
        assert!(classify(&[0], &[99], 1).is_err());
        assert!(classify(&[0], &[0], usize::MAX).is_err());
        assert!(classify(&[0], &[1], 1).is_err());
    }

    #[test]
    fn exact_spin_map_rejects_lattice_and_ambiguous_matches() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let h = SeitzOp {
            rot: identity,
            trans: [0.5, 0.0, 0.0],
            timerev: false,
        };
        let exact = SeitzOp {
            rot: identity,
            trans: [0.5 + 1.0e-10, 0.0, 0.0],
            timerev: false,
        };
        assert_eq!(
            build_h_to_spin_map_exact(std::slice::from_ref(&h), std::slice::from_ref(&exact), &[0],),
            vec![Some(0)]
        );

        let integer_shift = SeitzOp {
            rot: identity,
            trans: [1.5, 0.0, 0.0],
            timerev: false,
        };
        assert_eq!(
            build_h_to_spin_map_exact(
                std::slice::from_ref(&h),
                std::slice::from_ref(&integer_shift),
                &[0],
            ),
            vec![None],
            "integer translation differences must not be matched modulo the lattice"
        );

        let different_representative = SeitzOp {
            rot: identity,
            trans: [0.0, 0.0, 0.0],
            timerev: false,
        };
        assert_eq!(
            build_h_to_spin_map_exact(
                std::slice::from_ref(&h),
                std::slice::from_ref(&different_representative),
                &[0],
            ),
            vec![None]
        );

        assert_eq!(
            build_h_to_spin_map_exact(&[h], &[exact.clone(), exact], &[0, 1]),
            vec![None],
            "duplicate exact candidates must be rejected as ambiguous"
        );
    }

    #[test]
    fn phase_aligned_spin_map_retains_centering_and_integer_shifts() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let source = SeitzOp::new(identity, [0.0, 0.0, 0.0], false);
        let centered = SeitzOp::new(identity, [0.5, 0.5, 0.0], false);
        let integer_shifted = SeitzOp {
            rot: identity,
            trans: [1.0, 0.0, 0.0],
            timerev: false,
        };
        let hall = [source.clone(), centered.clone()];

        assert_eq!(
            build_phase_aligned_spin_character_map(
                &[source.clone(), centered, integer_shifted],
                std::slice::from_ref(&source),
                &hall,
            ),
            vec![
                Some(SpinCharacterBinding {
                    source_index: 0,
                    translation_numerator: [0, 0, 0],
                }),
                Some(SpinCharacterBinding {
                    source_index: 0,
                    translation_numerator: [6, 6, 0],
                }),
                Some(SpinCharacterBinding {
                    source_index: 0,
                    translation_numerator: [12, 0, 0],
                }),
            ]
        );
    }

    #[test]
    fn phase_aligned_spin_map_rejects_nonlattice_and_ambiguous_sources() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let source = SeitzOp::new(identity, [0.0, 0.0, 0.0], false);
        let target = SeitzOp::new(identity, [0.25, 0.0, 0.0], false);
        let hall = [source.clone()];
        assert_eq!(
            build_phase_aligned_spin_character_map(
                std::slice::from_ref(&target),
                std::slice::from_ref(&source),
                &hall,
            ),
            vec![None]
        );
        assert_eq!(
            build_phase_aligned_spin_character_map(
                std::slice::from_ref(&source),
                &[source.clone(), source.clone()],
                &hall,
            ),
            vec![None]
        );
    }

    #[test]
    fn scalar_operation_map_requires_direct_full_seitz_bijection() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let h = [
            SeitzOp {
                rot: identity,
                trans: [0.25, 0.0, 0.0],
                timerev: false,
            },
            SeitzOp {
                rot: inversion,
                trans: [0.0, 0.0, 0.0],
                timerev: false,
            },
        ];
        let flat_rotations = |ops: &[SeitzOp]| {
            ops.iter()
                .flat_map(|op| op.rot.iter().flat_map(|row| row.iter().copied()))
                .collect::<Vec<_>>()
        };
        let flat_translations =
            |ops: &[SeitzOp]| ops.iter().flat_map(|op| op.trans).collect::<Vec<_>>();
        let stored = [h[1].clone(), h[0].clone()];
        let mut stored_translations = flat_translations(&stored);
        stored_translations[3] += 1.0e-10;
        assert_eq!(
            build_h_to_irrep_op_map(&h, &flat_rotations(&stored), &stored_translations,),
            Some(vec![1, 0])
        );

        let mut integer_shift = flat_translations(&stored);
        integer_shift[3] += 1.0;
        assert_eq!(
            build_h_to_irrep_op_map(&h, &flat_rotations(&stored), &integer_shift),
            None
        );
        let mut different_fraction = flat_translations(&stored);
        different_fraction[3] = 0.5;
        assert_eq!(
            build_h_to_irrep_op_map(&h, &flat_rotations(&stored), &different_fraction),
            None
        );

        let duplicate_h = [h[0].clone(), h[0].clone()];
        let duplicate_stored = [h[0].clone(), h[0].clone()];
        assert_eq!(
            build_h_to_irrep_op_map(
                &duplicate_h,
                &flat_rotations(&duplicate_stored),
                &flat_translations(&duplicate_stored),
            ),
            None
        );

        assert_eq!(
            build_h_to_irrep_op_map(&h, &flat_rotations(&stored)[..8], &stored_translations),
            None
        );
        assert_eq!(
            build_h_to_irrep_op_map(&h, &flat_rotations(&stored), &stored_translations[..3]),
            None
        );
        assert_eq!(
            build_h_to_irrep_op_map(&h[..1], &flat_rotations(&stored), &stored_translations),
            None
        );
    }

    #[test]
    fn corep_character_builder_rejects_invalid_parallel_indices_and_maps() {
        let id = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let mag_ops = SymmetryOps::from_parallel_owned(
            vec![id, id],
            vec![[0.0; 3], [0.0; 3]],
            vec![false, true],
        )
        .unwrap();

        assert!(
            build_corep_chars(
                &CorepType::A,
                &mag_ops,
                &[2],
                &[Some(0), None],
                &[1.0],
                None,
                Some(&[0.0]),
            )
            .is_err()
        );
        assert!(
            build_corep_chars(&CorepType::A, &mag_ops, &[0], &[], &[1.0], None, None,).is_err()
        );
        assert!(
            build_corep_chars(
                &CorepType::A,
                &mag_ops,
                &[0, 1],
                &[Some(0), None],
                &[1.0],
                None,
                Some(&[]),
            )
            .is_err()
        );

        let valid = build_corep_chars(
            &CorepType::B,
            &mag_ops,
            &[0, 1],
            &[Some(0), None],
            &[1.0],
            None,
            None,
        )
        .unwrap();
        assert_eq!(valid, vec![2.0, 0.0]);

        assert!(
            build_corep_chars(
                &CorepType::C,
                &mag_ops,
                &[0, 1],
                &[Some(0), None],
                &[1.0],
                None,
                None,
            )
            .is_err()
        );
        let valid_type_c = build_corep_chars(
            &CorepType::C,
            &mag_ops,
            &[0, 1],
            &[Some(0), None],
            &[1.0],
            Some(&[2.0]),
            None,
        )
        .unwrap();
        assert_eq!(valid_type_c, vec![3.0, 0.0]);
    }

    #[test]
    fn type_a_character_helper_rejects_invalid_magnetic_indices() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let mag = vec![id.clone()];

        assert!(
            type_a_antiunitary_chars(&mag, &[0], &[1.0], std::slice::from_ref(&id), 1, 0, gamma(),)
                .is_none()
        );
    }

    #[test]
    fn type_a_character_helper_requires_direct_pure_theta_and_exact_inputs() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let id = SeitzOp::new(identity, [0.0; 3], false);
        let theta = SeitzOp::new(identity, [0.0; 3], true);
        let translated_theta = SeitzOp::new(identity, [0.0, 0.0, 0.5], true);
        let h = std::slice::from_ref(&id);

        assert!(
            type_a_antiunitary_chars(
                &[id.clone(), translated_theta],
                &[0, 1],
                &[1.0],
                h,
                1,
                1,
                gamma()
            )
            .is_none()
        );
        assert!(
            type_a_antiunitary_chars(&[id.clone(), theta.clone()], &[0], &[1.0], h, 1, 1, gamma())
                .is_none()
        );
        assert!(
            type_a_antiunitary_chars(
                &[id.clone(), theta.clone()],
                &[0, 1],
                &[1.0],
                h,
                2,
                1,
                gamma()
            )
            .is_none()
        );
        assert!(
            type_a_antiunitary_chars(&[id.clone(), theta.clone()], &[0, 1], &[], h, 1, 1, gamma())
                .is_none()
        );
        assert!(
            type_a_antiunitary_chars(
                &[id.clone(), theta.clone()],
                &[0, 1],
                &[1.0, 2.0],
                h,
                1,
                1,
                gamma()
            )
            .is_none()
        );

        let (antiunitary_chars, u) =
            type_a_antiunitary_chars(&[id.clone(), theta], &[0, 1], &[1.0], h, 1, 1, gamma())
                .expect("direct pure theta should be accepted");
        assert_eq!(antiunitary_chars, vec![0.0, 1.0]);
        assert_eq!(u, Complex64::new(1.0, 0.0));

        let shifted_h = [SeitzOp {
            rot: identity,
            trans: [1.0, 0.0, 0.0],
            timerev: false,
        }];
        assert!(
            type_a_antiunitary_chars(
                &[id, SeitzOp::new(identity, [0.0; 3], true)],
                &[0, 1],
                &[1.0],
                &shifted_h,
                1,
                1,
                gamma(),
            )
            .is_none()
        );
    }

    #[test]
    fn diagnostic_square_rejects_invalid_indices() {
        let id = SeitzOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3], false);
        let theta = SeitzOp::new(id.rot, [0.0; 3], true);
        let mut magnetic_ops = [id.clone(), theta];
        let h = std::slice::from_ref(&id);
        assert!(
            debug_unwrapped_square(0, group(&[0], &magnetic_ops, h, 1), KVector::new([0; 3], 0))
                .is_err()
        );
        magnetic_ops[1].rot[0][1] = i32::MAX;
        assert!(debug_unwrapped_square(0, group(&[0], &magnetic_ops, h, 1), gamma()).is_err());
        assert!(wigner_direct_anti_coset(&[1., 0.], &[1], &magnetic_ops, h, gamma()).is_err());

        assert!(
            debug_unwrapped_square(
                99,
                group(&[], &magnetic_ops, std::slice::from_ref(&id), 1),
                gamma(),
            )
            .is_err()
        );
    }

    #[test]
    fn test_scalar_wigner_known_b_and_c_remain_quantized() {
        let id_rot = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let c4_rot = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
        let c2_rot = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
        let c4_cubed_rot = [[0, 1, 0], [-1, 0, 0], [0, 0, 1]];

        let h_b = vec![
            SeitzOp::new(id_rot, [0.0; 3], false),
            SeitzOp::new(c2_rot, [0.0; 3], false),
        ];
        let mag_b = vec![
            h_b[0].clone(),
            h_b[1].clone(),
            SeitzOp::new(c4_rot, [0.0; 3], true),
        ];
        assert_eq!(
            wigner_classify(&[1.0, -1.0], group(&[0, 1], &mag_b, &h_b, 2), gamma()),
            Ok(CorepType::B)
        );
        assert_eq!(
            wigner_classify_cir(
                &[1.0, 0.0, -1.0, 0.0],
                group(&[0, 1], &mag_b, &h_b, 2),
                gamma(),
            ),
            Ok(CorepType::B)
        );

        let h_c = vec![
            SeitzOp::new(id_rot, [0.0; 3], false),
            SeitzOp::new(c4_rot, [0.0; 3], false),
            SeitzOp::new(c2_rot, [0.0; 3], false),
            SeitzOp::new(c4_cubed_rot, [0.0; 3], false),
        ];
        let mut mag_c = h_c.clone();
        mag_c.push(SeitzOp::new(id_rot, [0.0; 3], true));
        assert_eq!(
            wigner_classify(
                &[2.0, 0.0, -2.0, 0.0],
                group(&[0, 1, 2, 3], &mag_c, &h_c, 4),
                gamma(),
            ),
            Ok(CorepType::C)
        );
        let anti = h_c
            .iter()
            .map(|op| SeitzOp::new(op.rot, op.trans, true))
            .collect::<Vec<_>>();
        let row = [1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0];
        assert_eq!(
            wigner_classify_cir_direct(&row, &[0, 1, 2, 3], &anti, &h_c, gamma()),
            Ok(CorepType::C)
        );
        assert!(wigner_classify_cir_direct(&row, &[0, 1, 0, 3], &anti, &h_c, gamma()).is_err());
    }

    /// Type A: result should not double dimension.
    #[test]
    fn test_corep_dim_type_a() {
        assert_eq!(corep_dim(&CorepType::A, 3), 3);
    }

    /// Type B: Kramers doubling → 2d.
    #[test]
    fn test_corep_dim_type_b() {
        assert_eq!(corep_dim(&CorepType::B, 3), 6);
    }

    /// Type C: paired with conjugate → 2d.
    #[test]
    fn test_corep_dim_type_c() {
        assert_eq!(corep_dim(&CorepType::C, 2), 4);
    }

    /// Wigner type must be independent of which antiunitary op is chosen as a₀.
    #[test]
    fn test_wigner_classification_independent_of_a0() {
        use crate::irrep::corep::identify_unitary_subgroup;

        let uni = 1066usize;
        let mag_ops = crate::SymmetryOps::from_magnetic_database(uni).unwrap();
        let h_sg = identify_unitary_subgroup(uni).unwrap();
        let mag_seitz = ops_to_seitz(&mag_ops);

        let h_ops_raw = crate::SymmetryOps::from_sg(h_sg as u8).unwrap();
        let h_seitz = ops_to_seitz(&h_ops_raw);

        let h_irreps = crate::irrep::query::irreps_of(h_sg as u8);
        for ir in h_irreps.iter().filter(|r| r.k_label() == "Z" && !r.spinor) {
            let mag_lg = filter_little_group(ir.kx, ir.ky, ir.kz, ir.kd, &mag_ops);
            let unitary: Vec<usize> = mag_lg
                .iter()
                .copied()
                .filter(|&i| !mag_ops[i].time_reversal)
                .collect();
            let anti: Vec<usize> = mag_lg
                .iter()
                .copied()
                .filter(|&i| mag_ops[i].time_reversal)
                .collect();

            if anti.len() <= 1 {
                continue;
            }

            let mut types = Vec::new();
            for &a0 in &anti {
                let ty = wigner_classify(
                    ir.characters(),
                    group(&unitary, &mag_seitz, &h_seitz, a0),
                    ir.k_vector(),
                );
                types.push(ty);
            }
            // Only compare successful classifications
            let oks: Vec<_> = types.iter().filter_map(|r| r.as_ref().ok()).collect();
            assert!(
                !oks.is_empty(),
                "no Wigner classification succeeded for {}: {:?}",
                ir.ml,
                types
            );
            assert!(
                oks.iter().all(|&&x| x == *oks[0]),
                "Wigner type depends on a₀ for {}: {:?}",
                ir.ml,
                types
            );
        }
    }

    /// Invariant: ε(I) = +1 for any Q (identity always has parity +1).
    #[test]
    fn test_spin_parity_identity_is_plus_one() {
        // Test with Q = diag(-1,1,-1) (C2y, the SG92 case)
        let q = [[-1i32, 0, 0], [0, 1, 0], [0, 0, -1]];
        let i_rot = [[1i32, 0, 0], [0, 1, 0], [0, 0, 1]];
        // G table: identity lift is (1,0,0,0) = +I
        let g_rots: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        let g_su2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        // H table: identity lift also (1,0,0,0)
        let h_rots: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        let h_su2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let parity = compute_signed_perm_spin_parity(&q, &i_rot, &g_rots, &g_su2, &h_rots, &h_su2)
            .expect("identity parity must be computable");
        assert!(
            (parity - 1.0).abs() < 0.1,
            "ε(I) must be +1, got {}",
            parity
        );
    }

    /// Invariant: U_Q · U_I · U_Q⁻¹ = U_I for any Q.
    #[test]
    fn test_spin_parity_conjugating_identity_gives_identity() {
        // Q = C2y = diag(-1,1,-1): 180° around y → quaternion (0,0,1,0)
        // U_Q · (1,0,0,0) · U_Q⁻¹ = (1,0,0,0) always
        let q = [[-1i32, 0, 0], [0, 1, 0], [0, 0, -1]];
        let i_rot = [[1i32, 0, 0], [0, 1, 0], [0, 0, 1]];
        let g_rots: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        let g_su2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let h_rots: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];
        let h_su2: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let parity = compute_signed_perm_spin_parity(&q, &i_rot, &g_rots, &g_su2, &h_rots, &h_su2)
            .expect("conjugating identity must succeed");
        assert!(
            (parity - 1.0).abs() < 0.1,
            "U_Q·U_I·U_Q⁻¹ = U_I, so ε(I) must be +1"
        );
    }

    /// Invariant: for Q = diag(-1,1,-1) (C2y), C2z in G frame transforms
    /// to C2z in H frame under Q·C2z·Q⁻¹.  With both tables using -k for
    /// C2z, the parity captures whether Q flips the SU(2) lift sign.
    ///
    /// Q=C2y lifts as j=(0,0,1,0).  j·(-k)·conj(j) = +k.  Since H table
    /// also uses -k for C2z, the two differ by sign → ε = -1.
    #[test]
    fn test_spin_parity_c2z_under_c2y() {
        let q = [[-1i32, 0, 0], [0, 1, 0], [0, 0, -1]];
        let c2z = [[-1i32, 0, 0], [0, -1, 0], [0, 0, 1]];
        let g_rots: [i32; 18] = [1, 0, 0, 0, 1, 0, 0, 0, 1, -1, 0, 0, 0, -1, 0, 0, 0, 1];
        let g_su2: [f64; 8] = [
            1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, // -k
        ];
        let h_rots: [i32; 18] = [1, 0, 0, 0, 1, 0, 0, 0, 1, -1, 0, 0, 0, -1, 0, 0, 0, 1];
        let h_su2: [f64; 8] = [
            1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, // -k
        ];
        let parity = compute_signed_perm_spin_parity(&q, &c2z, &g_rots, &g_su2, &h_rots, &h_su2)
            .expect("C2z parity must be computable");
        // j·(-k)·conj(j) = +k.  H table = -k.  Parity = -1.
        assert!(
            (parity - (-1.0)).abs() < 0.1,
            "C2z under C2y: j*(-k)*conj(j)=+k, H_table=-k, parity=-1. Got {}",
            parity
        );
    }

    /// Test: G table C2z = -k, H table C2z = +k.
    /// Q-transformed G lift: j*(-k)*conj(j) = +k.  H lift = +k.
    /// Same lift → ε = +1.
    #[test]
    fn test_spin_parity_c2z_opposite_lift() {
        let q = [[-1i32, 0, 0], [0, 1, 0], [0, 0, -1]];
        let c2z = [[-1i32, 0, 0], [0, -1, 0], [0, 0, 1]];
        let g_rots: [i32; 18] = [1, 0, 0, 0, 1, 0, 0, 0, 1, -1, 0, 0, 0, -1, 0, 0, 0, 1];
        let g_su2: [f64; 8] = [
            1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, // -k
        ];
        // H table: C2z = +k
        let h_rots: [i32; 18] = [1, 0, 0, 0, 1, 0, 0, 0, 1, -1, 0, 0, 0, -1, 0, 0, 0, 1];
        let h_su2: [f64; 8] = [
            1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, // +k
        ];
        let parity = compute_signed_perm_spin_parity(&q, &c2z, &g_rots, &g_su2, &h_rots, &h_su2)
            .expect("C2z parity must be computable");
        // j*(-k)*conj(j) = +k.  H table = +k.  Same → ε = +1.
        assert!(
            (parity - 1.0).abs() < 0.1,
            "C2z opposite lift: Q-transformed=+k, H_table=+k, parity=+1. Got {}",
            parity
        );
    }
}
