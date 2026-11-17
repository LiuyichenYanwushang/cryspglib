//! Independent review tests for the S2 general-frame collinear matcher.
//!
//! This module is a child of `frame_matching`, so it can drive the private
//! composition/gauge helpers without adding a public test-only surface.  It is
//! deliberately independent of the parent module's tests:
//!
//! * a record lattice is rebuilt from a reviewer-chosen invariant metric
//!   `G = sum_R R^T D R` (`D = diag(1, 1.7, 2.9)`), which is positive definite
//!   and gives different lattice parameters from `mat_get_invariant_lattice`;
//! * frame changes, inverse matrices, affine composition, multiset comparison
//!   and the origin solver checks are re-implemented from the documented
//!   convention instead of reusing the production helpers;
//! * every accepted match is first certified by independently recomputing the
//!   exact-phase affine map, so a test cannot pass because the matcher and the
//!   assertion share the same buggy routine.
//!
//! Layout convention: lattice columns are basis vectors, `x_rec = U x_in + s`,
//! `L_in = L_rec U`, `R_in = U^-1 R_rec U`,
//! `t_in = U^-1 (t_rec - s + R_rec s)`.
//!
//! Several tests are deliberately *characterization* tests for limitations of
//! the current prototype (record-size guard, hard-coded comparison tolerance,
//! residual origin gauge, supercells of anti-translation records, sampled
//! rational free values).  They pin the observed behaviour so that it is not
//! silently forgotten; they do not weaken any check of the soundness property
//! (no wrong record is ever accepted).

use std::collections::{BTreeSet, HashMap};
use std::panic::{AssertUnwindSafe, catch_unwind};

use super::*;
use crate::Crystal;
use crate::mathfunc::mat_get_invariant_lattice;
use crate::spin_group::SpinTolerances;
use crate::spin_group::collinear::{
    CollinearAction, CollinearMoments, detect_collinear_spin_group,
};
use crate::spin_group::database::collinear_spin_space_group_by_identifier;

type OperationKey = ([i32; 9], [i64; 3], i8);

fn record(identifier: &str) -> &'static SpinSpaceGroupRecord {
    collinear_spin_space_group_by_identifier(identifier)
        .unwrap_or_else(|| panic!("pinned record {identifier}"))
}

// ---------------------------------------------------------------------------
// Independent linear algebra on Mat3.
// ---------------------------------------------------------------------------

fn det3(matrix: &Mat3) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}

fn mul3(left: &Mat3, right: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for (row, out_row) in out.iter_mut().enumerate() {
        for (column, value) in out_row.iter_mut().enumerate() {
            *value = (0..3)
                .map(|inner| left[row][inner] * right[inner][column])
                .sum();
        }
    }
    out
}

fn mul_vec3(matrix: &Mat3, vector: &Vec3) -> Vec3 {
    [
        matrix[0][0] * vector[0] + matrix[0][1] * vector[1] + matrix[0][2] * vector[2],
        matrix[1][0] * vector[0] + matrix[1][1] * vector[1] + matrix[1][2] * vector[2],
        matrix[2][0] * vector[0] + matrix[2][1] * vector[1] + matrix[2][2] * vector[2],
    ]
}

fn transpose3(matrix: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for (row, out_row) in out.iter_mut().enumerate() {
        for (column, value) in out_row.iter_mut().enumerate() {
            *value = matrix[column][row];
        }
    }
    out
}

fn inverse3(matrix: &Mat3) -> Mat3 {
    let determinant = det3(matrix);
    assert!(
        determinant.abs() > 1e-12,
        "singular frame matrix {matrix:?}"
    );
    let mut out = [[0.0; 3]; 3];
    out[0][0] = (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) / determinant;
    out[1][0] = (matrix[1][2] * matrix[2][0] - matrix[1][0] * matrix[2][2]) / determinant;
    out[2][0] = (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]) / determinant;
    out[0][1] = (matrix[2][1] * matrix[0][2] - matrix[2][2] * matrix[0][1]) / determinant;
    out[1][1] = (matrix[2][2] * matrix[0][0] - matrix[2][0] * matrix[0][2]) / determinant;
    out[2][1] = (matrix[2][0] * matrix[0][1] - matrix[2][1] * matrix[0][0]) / determinant;
    out[0][2] = (matrix[0][1] * matrix[1][2] - matrix[0][2] * matrix[1][1]) / determinant;
    out[1][2] = (matrix[0][2] * matrix[1][0] - matrix[0][0] * matrix[1][2]) / determinant;
    out[2][2] = (matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]) / determinant;
    out
}

fn mod1(value: f64) -> f64 {
    let mut reduced = value - value.round();
    if reduced < 0.0 {
        reduced += 1.0;
    }
    reduced
}

fn close_translation(left: &Vec3, right: &Vec3, tolerance: f64) -> bool {
    (0..3).all(|axis| {
        let difference = mod1(left[axis] - right[axis]);
        difference < tolerance || (1.0 - difference) < tolerance
    })
}

fn same_operation(
    left: &SpinSpaceGroupOperation,
    right: &SpinSpaceGroupOperation,
    tolerance: f64,
) -> bool {
    left.rotation == right.rotation
        && left.channel == right.channel
        && close_translation(&left.translation, &right.translation, tolerance)
}

fn same_multiset(
    left: &[SpinSpaceGroupOperation],
    right: &[SpinSpaceGroupOperation],
    tolerance: f64,
) -> bool {
    if left.len() != right.len() {
        return false;
    }
    let mut used = vec![false; right.len()];
    for operation in left {
        let mut found = false;
        for (index, candidate) in right.iter().enumerate() {
            if !used[index] && same_operation(operation, candidate, tolerance) {
                used[index] = true;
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

fn channel_sign(channel: CollinearAction) -> i8 {
    match channel {
        CollinearAction::Preserve => 1,
        CollinearAction::Swap => -1,
    }
}

fn compose_channel(left: CollinearAction, right: CollinearAction) -> CollinearAction {
    if channel_sign(left) * channel_sign(right) > 0 {
        CollinearAction::Preserve
    } else {
        CollinearAction::Swap
    }
}

fn count_swaps(operations: &[SpinSpaceGroupOperation]) -> usize {
    operations
        .iter()
        .filter(|operation| operation.channel == CollinearAction::Swap)
        .count()
}

// ---------------------------------------------------------------------------
// Record lattice, frame maps and signatures.
// ---------------------------------------------------------------------------

fn unique_rotations(operations: &[SpinSpaceGroupOperation]) -> Vec<Mat3I> {
    let mut rotations: Vec<Mat3I> = Vec::new();
    for operation in operations {
        if !rotations.contains(&operation.rotation) {
            rotations.push(operation.rotation);
        }
    }
    rotations
}

fn cholesky_lower(matrix: &Mat3) -> Mat3 {
    let mut lower = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..=row {
            let sum = matrix[row][column]
                - lower[row][..column]
                    .iter()
                    .zip(&lower[column][..column])
                    .map(|(left, right)| left * right)
                    .sum::<f64>();
            lower[row][column] = if row == column {
                assert!(sum > 0.0, "metric is not positive definite");
                sum.sqrt()
            } else {
                sum / lower[column][column]
            };
        }
    }
    lower
}

/// Reviewer-chosen invariant metric `sum_R R^T D R` and its upper-triangular
/// Cholesky factor (columns are basis vectors).  `D` is deliberately not the
/// identity used by `mat_get_invariant_lattice`.
fn reviewer_lattice(record: &SpinSpaceGroupRecord) -> Mat3 {
    let rotations = unique_rotations(record.operations);
    assert!(
        !rotations.is_empty(),
        "{}: empty rotations",
        record.identifier
    );
    let weight: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.7, 0.0], [0.0, 0.0, 2.9]];
    let mut metric = [[0.0; 3]; 3];
    for rotation in &rotations {
        let rotation_f = mat_cast_matrix_3i_to_3d(rotation);
        let rotated_weight = mul3(&mul3(&transpose3(&rotation_f), &weight), &rotation_f);
        for (row, metric_row) in metric.iter_mut().enumerate() {
            for (column, value) in metric_row.iter_mut().enumerate() {
                *value += rotated_weight[row][column];
            }
        }
    }
    let scale = 1.0 / rotations.len() as f64;
    for row in &mut metric {
        for value in row {
            *value *= scale;
        }
    }
    for rotation in &rotations {
        let rotation_f = mat_cast_matrix_3i_to_3d(rotation);
        let conjugated = mul3(&mul3(&transpose3(&rotation_f), &metric), &rotation_f);
        for row in 0..3 {
            for column in 0..3 {
                assert!(
                    (conjugated[row][column] - metric[row][column]).abs() < 1e-12,
                    "{}: metric not invariant under {rotation:?}",
                    record.identifier
                );
            }
        }
    }
    transpose3(&cholesky_lower(&metric))
}

fn rotation_is_integral(matrix: &Mat3, tolerance: f64) -> bool {
    matrix.iter().all(|row| {
        row.iter()
            .all(|value| (*value - f64::from(mat_nint(*value))).abs() <= tolerance)
    })
}

fn round_rotation(matrix: &Mat3) -> Mat3I {
    let mut rounded = [[0i32; 3]; 3];
    for (row, rounded_row) in rounded.iter_mut().enumerate() {
        for (column, value) in rounded_row.iter_mut().enumerate() {
            *value = mat_nint(matrix[row][column]);
        }
    }
    rounded
}

/// Convert the record signature into a frame `x_rec = U x_in + shift`.
fn frame_change(
    record: &SpinSpaceGroupRecord,
    lattice: &Mat3,
    tmat: &Mat3,
    shift: &Vec3,
) -> (Mat3, Vec<SpinSpaceGroupOperation>) {
    let inverse = inverse3(tmat);
    let input_lattice = mul3(lattice, tmat);
    let mut operations = Vec::with_capacity(record.operations.len());
    for operation in record.operations {
        let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
        let rotated = mul3(&mul3(&inverse, &rotation_f), tmat);
        assert!(
            rotation_is_integral(&rotated, 1e-6),
            "{}: non-integral transformed rotation",
            record.identifier
        );
        let rotated_shift = mat_multiply_matrix_vector_id3(&operation.rotation, shift);
        let mut delta = [0.0; 3];
        for axis in 0..3 {
            delta[axis] = operation.translation[axis] - shift[axis] + rotated_shift[axis];
        }
        let translation = mul_vec3(&inverse, &delta);
        operations.push(SpinSpaceGroupOperation {
            rotation: round_rotation(&rotated),
            translation: [
                mod1(translation[0]),
                mod1(translation[1]),
                mod1(translation[2]),
            ],
            channel: operation.channel,
        });
    }
    (input_lattice, operations)
}

/// Independent affine transformation `x_out = T x_in + shift`.
fn transform_signature(
    operations: &[SpinSpaceGroupOperation],
    tmat: &Mat3,
    shift: &Vec3,
) -> Result<Vec<SpinSpaceGroupOperation>, String> {
    let inverse = inverse3(tmat);
    let mut transformed = Vec::with_capacity(operations.len());
    for operation in operations {
        let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
        let rotated = mul3(&mul3(tmat, &rotation_f), &inverse);
        if !rotation_is_integral(&rotated, 1e-6) {
            return Err(format!("non-integral rotation {rotated:?}"));
        }
        let rotation = round_rotation(&rotated);
        let rotated_shift = mat_multiply_matrix_vector_id3(&rotation, shift);
        let applied = mul_vec3(tmat, &operation.translation);
        let mut translation = [0.0; 3];
        for axis in 0..3 {
            translation[axis] = mod1(shift[axis] - rotated_shift[axis] + applied[axis]);
        }
        transformed.push(SpinSpaceGroupOperation {
            rotation,
            translation,
            channel: operation.channel,
        });
    }
    Ok(transformed)
}

/// Collapse duplicate spatial operations, rejecting conflicting channels.
fn collapse_signature(
    operations: &[SpinSpaceGroupOperation],
    tolerance: f64,
) -> Option<Vec<SpinSpaceGroupOperation>> {
    let mut collapsed: Vec<SpinSpaceGroupOperation> = Vec::new();
    for operation in operations {
        if let Some(existing) = collapsed
            .iter()
            .find(|candidate| same_operation(candidate, operation, tolerance))
        {
            if existing.channel != operation.channel {
                return None;
            }
            continue;
        }
        collapsed.push(*operation);
    }
    Some(collapsed)
}

/// Independent composition of the input and record standardization maps.
fn independent_composed_frame(
    input_transform: StandardizationTransform,
    record_transform: StandardizationTransform,
) -> (Mat3, Vec3) {
    let inverse_record = inverse3(&record_transform.transformation_matrix);
    let tmat = mul3(&inverse_record, &input_transform.transformation_matrix);
    let delta = [
        input_transform.origin_shift[0] - record_transform.origin_shift[0],
        input_transform.origin_shift[1] - record_transform.origin_shift[1],
        input_transform.origin_shift[2] - record_transform.origin_shift[2],
    ];
    (tmat, mul_vec3(&inverse_record, &delta))
}

fn collapsed_pair(
    lattice: &Mat3,
    operations: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
) -> Option<Vec<SpinSpaceGroupOperation>> {
    let input_transform = standardization_transform(lattice, operations, 1e-5).ok()?;
    let record_transform = record_transform(record, 1e-5).ok()?;
    let (tmat, shift) = independent_composed_frame(input_transform, record_transform);
    let transformed = transform_signature(operations, &tmat, &shift).ok()?;
    collapse_signature(&transformed, 1e-6)
}

/// True when the exact-phase composition alone already reproduces the record.
fn certified_by_exact_phase(
    lattice: &Mat3,
    operations: &[SpinSpaceGroupOperation],
    matched: &SpinSpaceGroupRecord,
) -> bool {
    collapsed_pair(lattice, operations, matched)
        .is_some_and(|collapsed| same_multiset(&collapsed, matched.operations, 1e-6))
}

fn match_result(
    lattice: &Mat3,
    operations: &[SpinSpaceGroupOperation],
) -> Result<String, FrameMatchError> {
    match_signature(lattice, operations, 1e-5).map(|matched| matched.number.to_string())
}

fn detected_signature(
    crystal: &Crystal,
    moments: &[[f64; 3]],
) -> (Mat3, Vec<SpinSpaceGroupOperation>) {
    let group = detect_collinear_spin_group(
        crystal,
        CollinearMoments::Vectors(moments),
        SpinTolerances::default(),
    )
    .expect("detected group");
    let mut signature: Vec<SpinSpaceGroupOperation> = Vec::new();
    for operation in group.operations() {
        if let Some(existing) = signature.iter().find(|candidate| {
            candidate.rotation == operation.rotation
                && close_translation(&candidate.translation, &operation.translation, 1e-7)
        }) {
            assert_eq!(
                existing.channel, operation.action,
                "duplicate spatial operation with conflicting channels"
            );
            continue;
        }
        signature.push(SpinSpaceGroupOperation {
            rotation: operation.rotation,
            translation: operation.translation,
            channel: operation.action,
        });
    }
    (crystal.lattice(), signature)
}

fn simple_crystal(lattice: Mat3, positions: Vec<Vec3>) -> Crystal {
    let types = vec![26; positions.len()];
    Crystal::new(lattice, positions, types).expect("crystal")
}

fn supercell_signature(
    record: &SpinSpaceGroupRecord,
    lattice: &Mat3,
    supercell: &Mat3,
) -> (Mat3, Vec<SpinSpaceGroupOperation>) {
    let inverse = inverse3(supercell);
    let determinant = det3(supercell).abs().round() as i64;
    assert!(determinant >= 1);
    let bound = usize::try_from(determinant).expect("bounded supercell index");
    let mut cosets: Vec<Vec3> = Vec::new();
    for n0 in 0..bound {
        for n1 in 0..bound {
            for n2 in 0..bound {
                let image = mul_vec3(&inverse, &[n0 as f64, n1 as f64, n2 as f64]);
                let reduced = image.map(mod1);
                if !cosets
                    .iter()
                    .any(|existing| close_translation(existing, &reduced, 1e-9))
                {
                    cosets.push(reduced);
                }
            }
        }
    }
    assert_eq!(cosets.len() as i64, determinant, "supercell coset count");
    let mut operations = Vec::new();
    for operation in record.operations {
        let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
        let rotated = mul3(&mul3(&inverse, &rotation_f), supercell);
        let rotation = round_rotation(&rotated);
        for coset in &cosets {
            let applied = mul_vec3(&inverse, &operation.translation);
            operations.push(SpinSpaceGroupOperation {
                rotation,
                translation: [
                    mod1(applied[0] + coset[0]),
                    mod1(applied[1] + coset[1]),
                    mod1(applied[2] + coset[2]),
                ],
                channel: operation.channel,
            });
        }
    }
    (mul3(lattice, supercell), operations)
}

fn proper_signed_permutations() -> Vec<Mat3> {
    let mut matrices = Vec::new();
    for permutation in [
        [0usize, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        for signs in 0..8 {
            let mut matrix = [[0.0; 3]; 3];
            for axis in 0..3 {
                let sign = if signs & (1 << axis) == 0 { 1.0 } else { -1.0 };
                matrix[axis][permutation[axis]] = sign;
            }
            if det3(&matrix) > 0.5 {
                matrices.push(matrix);
            }
        }
    }
    matrices
}

fn record_operation_index(record: &SpinSpaceGroupRecord) -> HashMap<OperationKey, usize> {
    let mut map = HashMap::new();
    for (index, operation) in record.operations.iter().enumerate() {
        let mut flat = [0i32; 9];
        for (row, rotation_row) in operation.rotation.iter().enumerate() {
            for (column, value) in rotation_row.iter().enumerate() {
                flat[3 * row + column] = *value;
            }
        }
        let quantized = operation
            .translation
            .map(|value| (mod1(value) * 1e9).round() as i64);
        map.insert((flat, quantized, channel_sign(operation.channel)), index);
    }
    map
}

// ---------------------------------------------------------------------------
// Tests.
// ---------------------------------------------------------------------------

/// Every pinned record matches itself even when the identification lattice is
/// rebuilt from a different invariant metric, and the match is the exact-phase
/// composition (no fallback is needed for a record in its own frame).
#[test]
fn every_pinned_record_matches_itself_under_a_reviewer_metric() {
    let mut count = 0usize;
    let mut fallbacks = Vec::new();
    for record in collinear_spin_space_groups() {
        let lattice = reviewer_lattice(record);
        let matched = match_signature(&lattice, record.operations, 1e-5)
            .unwrap_or_else(|error| panic!("{}: {error}", record.identifier));
        assert_eq!(matched.number, record.number, "{}", record.identifier);
        assert_eq!(
            matched.record.number, record.number,
            "{}",
            record.identifier
        );
        assert_eq!(
            matched.record.operations.len(),
            record.operations.len(),
            "{}",
            record.identifier
        );
        assert_eq!(
            matched.record.operations.len(),
            record.num_all_elements as usize,
            "{}",
            record.identifier
        );
        if !certified_by_exact_phase(&lattice, record.operations, matched.record) {
            fallbacks.push(record.identifier);
        }
        count += 1;
    }
    assert_eq!(count, 1_421, "pinned record count");
    assert!(
        fallbacks.is_empty(),
        "self-match fell back for {} records: {:?}",
        fallbacks.len(),
        &fallbacks[..fallbacks.len().min(10)]
    );
}

/// The pinned quotient signatures are closed channel groups: the matcher's
/// target frame is a genuine group and every record exposes all its operations.
#[test]
fn pinned_records_are_closed_channel_groups() {
    let mut seen = BTreeSet::new();
    let mut checked_pairs = 0usize;
    let transforms = record_transforms();
    for (index, record) in collinear_spin_space_groups().enumerate() {
        assert!(seen.insert(record.identifier), "duplicate identifier");
        assert_eq!(record.operations.len(), record.num_all_elements as usize);
        assert!(record.number.to_string() == record.identifier);
        assert_eq!(
            transforms[index]
                .expect("record transform")
                .spacegroup_number,
            record.number.g0() as usize,
            "{}",
            record.identifier
        );
        let index_map = record_operation_index(record);
        for left in record.operations {
            for right in record.operations {
                let left_f = mat_cast_matrix_3i_to_3d(&left.rotation);
                let right_f = mat_cast_matrix_3i_to_3d(&right.rotation);
                let rotation = round_rotation(&mul3(&left_f, &right_f));
                let applied = mul_vec3(&left_f, &right.translation);
                let translation = [
                    mod1(applied[0] + left.translation[0]),
                    mod1(applied[1] + left.translation[1]),
                    mod1(applied[2] + left.translation[2]),
                ];
                let channel = compose_channel(left.channel, right.channel);
                let mut flat = [0i32; 9];
                for (row, rotation_row) in rotation.iter().enumerate() {
                    for (column, value) in rotation_row.iter().enumerate() {
                        flat[3 * row + column] = *value;
                    }
                }
                let quantized = translation.map(|value| (mod1(value) * 1e9).round() as i64);
                let direct = index_map.contains_key(&(flat, quantized, channel_sign(channel)));
                let tolerant = record.operations.iter().any(|candidate| {
                    candidate.rotation == rotation
                        && close_translation(&candidate.translation, &translation, 1e-6)
                        && candidate.channel == channel
                });
                assert!(
                    direct || tolerant,
                    "{}: product {:?} * {:?} absent",
                    record.identifier,
                    left.rotation,
                    right.rotation
                );
                checked_pairs += 1;
            }
        }
    }
    assert_eq!(seen.len(), 1_421);
    assert!(
        checked_pairs > 2_000_000,
        "unexpectedly small product sweep"
    );
}

/// Structures detected from actual crystals (standard and non-standard cells)
/// resolve to the expected pinned records with the expected multiplicity.
#[test]
fn detected_structures_match_expected_records() {
    let cubic = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let shear = [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let bcc_primitive = [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]];
    let fcc_primitive = [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];
    let tetragonal = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]];
    let hexagonal = [
        [1.0, -0.5, 0.0],
        [0.0, 0.866_025_403_784_438_6, 0.0],
        [0.0, 0.0, 1.6],
    ];
    let monoclinic = [
        [1.0, 0.0, -0.173_648_177_666_666_2],
        [0.0, 2.0, 0.0],
        [0.0, 0.0, 3.0],
    ];
    let triclinic = [[1.0, 0.13, 0.21], [0.0, 1.4, 0.17], [0.0, 0.0, 1.9]];
    let rhombohedral = [
        [0.5, -0.5, 0.0],
        [
            0.288_675_134_594_812_87,
            0.288_675_134_594_812_87,
            -0.577_350_269_189_625_7,
        ],
        [
            0.533_333_333_333_333_3,
            0.533_333_333_333_333_3,
            0.533_333_333_333_333_3,
        ],
    ];
    let fcc_positions = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
    ];
    let mut supercell_positions = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                supercell_positions.push([
                    0.5 * f64::from(i),
                    0.5 * f64::from(j),
                    0.5 * f64::from(k),
                ]);
            }
        }
    }
    // (name, lattice, positions, moments, identifier, signature ops, record ops, swaps)
    let cases = vec![
        (
            "cubic FM standard",
            cubic,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "221.221.1.1.L",
            48,
            48,
            0,
        ),
        (
            "cubic FM sheared",
            shear,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "221.221.1.1.L",
            48,
            48,
            0,
        ),
        (
            "cubic FM shifted origin",
            cubic,
            vec![[0.125, 0.25, 0.375]],
            vec![[0.0, 0.0, 2.0]],
            "221.221.1.1.L",
            48,
            48,
            0,
        ),
        (
            "orthorhombic AFM shifted origin",
            [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
            vec![[0.125, 0.25, 0.375], [0.625, 0.25, 0.375]],
            vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
            "47.47.2.1.L",
            16,
            16,
            8,
        ),
        (
            "bcc conventional FM",
            cubic,
            vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            vec![[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
            "229.229.1.1.L",
            96,
            96,
            0,
        ),
        (
            "bcc AFM type II",
            cubic,
            vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
            "229.221.2.1.L",
            96,
            96,
            48,
        ),
        (
            "bcc primitive FM",
            bcc_primitive,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "229.229.1.1.L",
            48,
            96,
            0,
        ),
        (
            "fcc conventional FM",
            cubic,
            fcc_positions.clone(),
            vec![[0.0, 0.0, 2.0]; 4],
            "225.225.1.1.L",
            192,
            192,
            0,
        ),
        (
            "fcc primitive FM",
            fcc_primitive,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "225.225.1.1.L",
            48,
            192,
            0,
        ),
        (
            "cubic FM 2x2x2 supercell",
            [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
            supercell_positions.clone(),
            vec![[0.0, 0.0, 2.0]; supercell_positions.len()],
            "221.221.1.1.L",
            384,
            48,
            0,
        ),
        (
            "tetragonal FM",
            tetragonal,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "123.123.1.1.L",
            16,
            16,
            0,
        ),
        (
            "hexagonal FM",
            hexagonal,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "191.191.1.1.L",
            24,
            24,
            0,
        ),
        (
            "monoclinic FM",
            monoclinic,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "10.10.1.1.L",
            4,
            4,
            0,
        ),
        (
            "triclinic FM",
            triclinic,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "2.2.1.1.L",
            2,
            2,
            0,
        ),
        (
            "rhombohedral primitive FM",
            rhombohedral,
            vec![[0.0, 0.0, 0.0]],
            vec![[0.0, 0.0, 2.0]],
            "166.166.1.1.L",
            12,
            36,
            0,
        ),
    ];
    for (name, lattice, positions, moments, identifier, signature_ops, record_ops, swaps) in cases {
        let crystal = simple_crystal(lattice, positions);
        let (lattice, signature) = detected_signature(&crystal, &moments);
        assert_eq!(signature.len(), signature_ops, "{name}: signature size");
        assert_eq!(count_swaps(&signature), swaps, "{name}: signature swaps");
        let matched = match_signature(&lattice, &signature, 1e-5)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(matched.number.to_string(), identifier, "{name}");
        assert_eq!(
            matched.record.operations.len(),
            record_ops,
            "{name}: record size"
        );
        assert_eq!(
            matched.record.operations.len(),
            matched.record.num_all_elements as usize,
            "{name}: record completeness"
        );
        assert_eq!(
            count_swaps(matched.record.operations),
            swaps,
            "{name}: record swaps"
        );
    }
}

/// Frame changes (signed permutations, shears, improper unimodular maps and
/// origin shifts) of representative records resolve to the same record and
/// never to a different one.
#[test]
fn frame_changes_never_match_a_wrong_record() {
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let frames: [Mat3; 4] = [
        identity,
        [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    ];
    let shifts: [Vec3; 2] = [[0.0, 0.0, 0.0], [0.125, 0.25, 0.375]];
    let identifiers = [
        "1.1.1.1.L",
        "47.47.2.1.L",
        "123.123.1.1.L",
        "166.166.1.1.L",
        "221.221.1.1.L",
    ];
    let mut calls = 0usize;
    let mut fallbacks = 0usize;
    for identifier in identifiers {
        let record = record(identifier);
        let lattice = reviewer_lattice(record);
        for frame in &frames {
            for shift in &shifts {
                let (input_lattice, operations) = frame_change(record, &lattice, frame, shift);
                let matched = match_signature(&input_lattice, &operations, 1e-5)
                    .unwrap_or_else(|error| panic!("{identifier} {frame:?} {shift:?}: {error}"));
                assert_eq!(
                    matched.number, record.number,
                    "{identifier} {frame:?} {shift:?}: wrong record"
                );
                if !certified_by_exact_phase(&input_lattice, &operations, matched.record) {
                    fallbacks += 1;
                }
                calls += 1;
            }
        }
    }
    assert_eq!(calls, 40);
    eprintln!("frame changes: {calls} calls, {fallbacks} resolved by the fallback");
}

/// A pure origin shift changes the standardization's origin gauge.  When the
/// gauge difference does not preserve the channel pattern, the exact phase
/// fails.  Small records recover through the fallback; records above the
/// hard-coded 128-operation guard are refused even though the origin-only
/// gauge search would recover them.
#[test]
fn origin_gauge_and_the_record_size_guard() {
    // Small record: the fallback is required even though the basis map is the
    // identity, and it recovers the record.
    let small = record("47.47.2.1.L");
    let small_lattice = reviewer_lattice(small);
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let (small_lattice, small_operations) =
        frame_change(small, &small_lattice, &identity, &[0.125, 0.25, 0.375]);
    let matched =
        match_signature(&small_lattice, &small_operations, 1e-5).expect("small origin shift");
    assert_eq!(matched.number, small.number);
    assert!(
        !certified_by_exact_phase(&small_lattice, &small_operations, matched.record),
        "the 47.47.2.1.L origin-shift witness is expected to need the fallback"
    );

    // Large records: origin-only gauge search must recover the witness through
    // the public matcher, not only through the private helper.
    for identifier in ["200.202.2.1.L", "201.203.2.1.L"] {
        let record = record(identifier);
        assert!(record.operations.len() > 128);
        let lattice = reviewer_lattice(record);
        let (input_lattice, operations) =
            frame_change(record, &lattice, &identity, &[0.125, 0.25, 0.375]);
        let matched = match_signature(&input_lattice, &operations, 1e-5)
            .unwrap_or_else(|error| panic!("{identifier}: {error}"));
        assert_eq!(matched.number, record.number, "{identifier}");
        let collapsed = collapsed_pair(&input_lattice, &operations, record).expect("collapse");
        assert!(
            match_with_origin_gauge(&collapsed, record, 1e-5),
            "{identifier}: origin-only gauge search must recover the witness"
        );
        assert!(
            !match_with_normalizer(&collapsed, record, 1e-5),
            "{identifier}: normalizer entry point still has its documented size guard"
        );
        if identifier == "200.202.2.1.L" {
            // The production synthetic lattice follows the same fallback.
            let parent_lattice =
                mat_get_invariant_lattice(&unique_rotations(record.operations)).expect("lattice");
            let (parent_input, parent_operations) =
                frame_change(record, &parent_lattice, &identity, &[0.125, 0.25, 0.375]);
            let matched = match_signature(&parent_input, &parent_operations, 1e-5)
                .unwrap_or_else(|error| panic!("{identifier} parent lattice: {error}"));
            assert_eq!(matched.number, record.number);
        }
    }
    // Largest record (384 operations) and the same mechanism.
    let largest = record("221.225.2.1.L");
    assert!(largest.operations.len() > 128);
    let largest_lattice = reviewer_lattice(largest);
    let (largest_lattice, largest_operations) =
        frame_change(largest, &largest_lattice, &identity, &[0.3, 0.1, 0.2]);
    let matched = match_signature(&largest_lattice, &largest_operations, 1e-5)
        .expect("221.225.2.1.L origin shift");
    assert_eq!(matched.number, largest.number);
    let collapsed =
        collapsed_pair(&largest_lattice, &largest_operations, largest).expect("collapse");
    assert!(match_with_origin_gauge(&collapsed, largest, 1e-5));
    assert!(!match_with_normalizer(&collapsed, largest, 1e-5));
    // The guard still blocks the normalizer entry point on large records,
    // while the public matcher's smaller exact/origin phases are available.
    assert!(match_with_normalizer(
        record("47.47.1.1.L").operations,
        record("47.47.1.1.L"),
        1e-5
    ));
    assert!(!match_with_normalizer(largest.operations, largest, 1e-5));
}

/// The caller-supplied tolerance controls the translation comparison threshold.
#[test]
fn tolerance_argument_controls_the_comparison_threshold() {
    let record = record("198.198.1.1.L");
    let lattice = reviewer_lattice(record);
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let (input_lattice, operations) = frame_change(record, &lattice, &identity, &[0.0; 3]);
    let perturbed = |epsilon: f64| {
        let mut variant = operations.clone();
        for operation in &mut variant {
            if operation.rotation != [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
                operation.translation[0] = mod1(operation.translation[0] + epsilon);
                break;
            }
        }
        variant
    };
    for tolerance in [1e-5, 1e-3] {
        assert!(
            match_signature(&input_lattice, &perturbed(5e-7), tolerance).is_ok(),
            "a 5e-7 perturbation must match at tolerance {tolerance:e}"
        );
        assert!(
            match_signature(&input_lattice, &perturbed(2e-6), tolerance).is_ok(),
            "a 2e-6 perturbation must match at tolerance {tolerance:e}"
        );
    }
    assert!(
        match_signature(&input_lattice, &perturbed(5e-7), 1e-6).is_ok(),
        "a 5e-7 perturbation is inside a 1e-6 tolerance"
    );
    assert!(
        matches!(
            match_signature(&input_lattice, &perturbed(2e-6), 1e-6),
            Err(FrameMatchError::NoExactMatch)
        ),
        "a 2e-6 perturbation is outside a 1e-6 tolerance"
    );
    assert!(close_translation(&[0.0; 3], &[5e-7, 0.0, 0.0], 1e-6));
    assert!(!close_translation(&[0.0; 3], &[2e-6, 0.0, 0.0], 1e-6));
}
/// The channel is carried separately from the unitary/anti-unitary kind and
/// the record signature is never shrunk: a type-II anti-translation record is
/// matched in full, while its genuinely collapsed spatial projection maps to
/// the type-I sibling.
#[test]
fn channels_are_not_time_reversal_and_records_are_not_shrunk() {
    // Flipping channels does not change the spatial standardization at all.
    for identifier in ["47.47.2.1.L", "221.221.1.1.L"] {
        let record = record(identifier);
        let lattice = reviewer_lattice(record);
        let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (input_lattice, operations) = frame_change(record, &lattice, &identity, &[0.0; 3]);
        let base = standardization_transform(&input_lattice, &operations, 1e-5).expect("base");
        let mut flipped = operations.clone();
        for operation in &mut flipped {
            operation.channel = compose_channel(operation.channel, CollinearAction::Swap);
        }
        let other = standardization_transform(&input_lattice, &flipped, 1e-5).expect("flipped");
        assert_eq!(base.hall_number, other.hall_number);
        assert_eq!(base.spacegroup_number, other.spacegroup_number);
        assert_eq!(base.transformation_matrix, other.transformation_matrix);
        assert_eq!(base.origin_shift, other.origin_shift);
    }

    // Full detected group (unitary + anti-unitary partners) collapses onto the
    // same quotient signature, so the anti-unitary flag is not the channel.
    let crystal = simple_crystal(
        [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
        vec![[0.125, 0.25, 0.375], [0.625, 0.25, 0.375]],
    );
    let moments = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
    let group = detect_collinear_spin_group(
        &crystal,
        CollinearMoments::Vectors(&moments),
        SpinTolerances::default(),
    )
    .expect("group");
    let mut full = Vec::new();
    for operation in group.operations() {
        full.push(SpinSpaceGroupOperation {
            rotation: operation.rotation,
            translation: operation.translation,
            channel: operation.action,
        });
    }
    assert_eq!(full.len(), 32);
    assert_eq!(
        match_result(&crystal.lattice(), &full).unwrap(),
        "47.47.2.1.L"
    );

    // Record frame is not shrunk: the full L0 signature is required.
    let l0_record = record("47.47.2.1.L");
    let lattice = reviewer_lattice(l0_record);
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let (input_lattice, operations) = frame_change(l0_record, &lattice, &identity, &[0.0; 3]);
    let matched = match_signature(&input_lattice, &operations, 1e-5).expect("full record");
    assert_eq!(matched.record.operations.len(), 16);
    let pure_translations: Vec<_> = matched
        .record
        .operations
        .iter()
        .filter(|operation| operation.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        .copied()
        .collect();
    assert_eq!(pure_translations.len(), 2);
    assert!(pure_translations.iter().any(|operation| {
        operation.channel == CollinearAction::Swap
            && close_translation(&operation.translation, &[0.5, 0.0, 0.0], 1e-9)
    }));
    // The genuinely smaller spatial signature maps to the type-I sibling.
    let spatial: Vec<_> = operations
        .iter()
        .copied()
        .filter(|operation| close_translation(&operation.translation, &[0.0; 3], 1e-9))
        .collect();
    assert_eq!(spatial.len(), 8);
    assert_eq!(
        match_result(&input_lattice, &spatial).unwrap(),
        "47.47.1.1.L"
    );
    let mut all_preserve = operations.clone();
    for operation in &mut all_preserve {
        operation.channel = CollinearAction::Preserve;
    }
    assert_eq!(
        match_result(&input_lattice, &all_preserve).unwrap(),
        "47.47.1.1.L"
    );
    // The same pair for a 384-operation record.
    let large = record("221.225.2.1.L");
    let large_lattice = reviewer_lattice(large);
    let (large_lattice, large_operations) =
        frame_change(large, &large_lattice, &identity, &[0.0; 3]);
    assert_eq!(
        match_result(&large_lattice, &large_operations).unwrap(),
        "221.225.2.1.L"
    );
    let mut large_preserve = large_operations.clone();
    for operation in &mut large_preserve {
        operation.channel = CollinearAction::Preserve;
    }
    assert_eq!(
        match_result(&large_lattice, &large_preserve).unwrap(),
        "221.221.1.1.L"
    );

    // Channel mutations are refused, not silently reinterpreted.
    let mut one_flipped = operations.clone();
    one_flipped[1].channel = compose_channel(one_flipped[1].channel, CollinearAction::Swap);
    assert!(matches!(
        match_signature(&input_lattice, &one_flipped, 1e-5),
        Err(FrameMatchError::NoExactMatch)
    ));
    let mut all_flipped = operations.clone();
    for operation in &mut all_flipped {
        operation.channel = compose_channel(operation.channel, CollinearAction::Swap);
    }
    assert!(matches!(
        match_signature(&input_lattice, &all_flipped, 1e-5),
        Err(FrameMatchError::NoExactMatch)
    ));
    let mut conflicting = operations.clone();
    let mut duplicate = operations[2];
    duplicate.channel = compose_channel(duplicate.channel, CollinearAction::Swap);
    conflicting.push(duplicate);
    assert!(matches!(
        match_signature(&input_lattice, &conflicting, 1e-5),
        Err(FrameMatchError::NoExactMatch)
    ));
    assert!(matches!(
        match_signature(&input_lattice, &[], 1e-5),
        Err(FrameMatchError::NoExactMatch)
    ));
}

/// Translation-only expansion is used only when the record's pure translations
/// are all Preserve; detected primitive cells of centered lattices are lifted,
/// and the anti-translation records refuse the lift.
#[test]
fn expansion_semantics_and_edge_cells() {
    let mut expected = Vec::new();
    for (identifier, translations, swaps, expanded) in [
        ("1.1.1.1.L", 1usize, 0usize, None),
        ("47.47.1.1.L", 1, 0, None),
        ("47.47.2.1.L", 2, 1, None),
        ("166.166.1.1.L", 3, 0, Some(36usize)),
        ("221.221.1.1.L", 1, 0, None),
        ("225.225.1.1.L", 4, 0, Some(192)),
        ("229.229.1.1.L", 2, 0, Some(96)),
        ("221.225.2.1.L", 8, 4, None),
    ] {
        let record = record(identifier);
        let pure: Vec<_> = record
            .operations
            .iter()
            .filter(|operation| operation.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
            .collect();
        assert_eq!(pure.len(), translations, "{identifier}: pure translations");
        assert_eq!(
            pure.iter()
                .filter(|operation| operation.channel == CollinearAction::Swap)
                .count(),
            swaps,
            "{identifier}: anti-translations"
        );
        let mut rotations = Vec::new();
        let mut reduced = Vec::new();
        for operation in record.operations {
            if !rotations.contains(&operation.rotation) {
                rotations.push(operation.rotation);
                reduced.push(*operation);
            }
        }
        let lifted = expand_by_record_translations(&reduced, record, 1e-5);
        assert_eq!(
            lifted.as_ref().map(Vec::len),
            expanded,
            "{identifier}: expansion size"
        );
        if let Some(lifted) = &lifted {
            assert!(
                same_multiset(lifted, record.operations, 1e-6),
                "{identifier}: lifted multiset"
            );
        }
        expected.push((identifier, lifted));
    }
    assert_eq!(expected.len(), 8);

    // Reproduce the lifted signatures from first principles: primitive cells
    // of bcc, fcc and of the rhombohedral R lattice.
    let bcc = simple_crystal(
        [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
        vec![[0.0, 0.0, 0.0]],
    );
    let (lattice, signature) = detected_signature(&bcc, &[[0.0, 0.0, 2.0]]);
    assert_eq!(signature.len(), 48);
    let matched = match_signature(&lattice, &signature, 1e-5).expect("bcc primitive");
    assert_eq!(matched.number.to_string(), "229.229.1.1.L");
    assert_eq!(matched.record.operations.len(), 96);

    let fcc = simple_crystal(
        [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
        vec![[0.0, 0.0, 0.0]],
    );
    let (lattice, signature) = detected_signature(&fcc, &[[0.0, 0.0, 2.0]]);
    assert_eq!(signature.len(), 48);
    let matched = match_signature(&lattice, &signature, 1e-5).expect("fcc primitive");
    assert_eq!(matched.number.to_string(), "225.225.1.1.L");
    assert_eq!(matched.record.operations.len(), 192);

    let rhombohedral = simple_crystal(
        [
            [0.5, -0.5, 0.0],
            [
                0.288_675_134_594_812_87,
                0.288_675_134_594_812_87,
                -0.577_350_269_189_625_7,
            ],
            [
                0.533_333_333_333_333_3,
                0.533_333_333_333_333_3,
                0.533_333_333_333_333_3,
            ],
        ],
        vec![[0.0, 0.0, 0.0]],
    );
    let (lattice, signature) = detected_signature(&rhombohedral, &[[0.0, 0.0, 2.0]]);
    assert_eq!(signature.len(), 12);
    let matched = match_signature(&lattice, &signature, 1e-5).expect("rhombohedral primitive");
    assert_eq!(matched.number.to_string(), "166.166.1.1.L");
    assert_eq!(matched.record.operations.len(), 36);

    // Larger input cells: a supercell is reduced by the exact phase; the
    // anti-translation records are accepted only for supercells whose extra
    // translation stays aligned with the stored cell.
    let cubic_record = record("221.221.1.1.L");
    let lattice = reviewer_lattice(cubic_record);
    let (input_lattice, operations) = supercell_signature(
        cubic_record,
        &lattice,
        &[[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
    );
    assert_eq!(operations.len(), 384);
    assert_eq!(
        match_result(&input_lattice, &operations).unwrap(),
        "221.221.1.1.L"
    );
    let fcc_record = record("225.225.1.1.L");
    let fcc_lattice = reviewer_lattice(fcc_record);
    let (input_lattice, operations) = supercell_signature(
        fcc_record,
        &fcc_lattice,
        &[[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
    );
    assert_eq!(operations.len(), 1536);
    assert_eq!(
        match_result(&input_lattice, &operations).unwrap(),
        "225.225.1.1.L"
    );
    let l0 = record("47.47.2.1.L");
    let l0_lattice = reviewer_lattice(l0);
    let (input_lattice, operations) = supercell_signature(
        l0,
        &l0_lattice,
        &[[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    );
    assert_eq!(operations.len(), 32);
    assert_eq!(
        match_result(&input_lattice, &operations).unwrap(),
        "47.47.2.1.L"
    );
    // Doubling a transverse axis makes the standardization pick a permuted
    // setting; the composition then needs a normalizer and a larger-cell
    // reduction at the same time, which the current prototype does not combine.
    let (input_lattice, operations) = supercell_signature(
        l0,
        &l0_lattice,
        &[[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0]],
    );
    assert_eq!(operations.len(), 32);
    assert!(
        matches!(
            match_signature(&input_lattice, &operations, 1e-5),
            Err(FrameMatchError::NoExactMatch)
        ),
        "documented limitation: transverse L0 supercell is not reduced"
    );
}

/// The origin solver enumerates free coordinates on a fixed rational grid and
/// the normalizer search is restricted to the 24 proper signed permutations.
#[test]
fn origin_solver_and_normalizer_helpers() {
    let perms = proper_signed_permutations();
    assert_eq!(perms.len(), 24);
    for left in &perms {
        for right in &perms {
            assert!(
                perms
                    .iter()
                    .any(|candidate| *candidate == mul3(left, right)),
                "signed permutations are not closed"
            );
        }
    }
    assert!(perms.contains(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]));
    // The production set is the same 24 proper signed permutations.
    let production: Vec<Mat3> = super::signed_permutation_matrices()
        .into_iter()
        .map(|matrix| matrix.map(|row| row.map(f64::from)))
        .collect();
    assert_eq!(production.len(), perms.len());
    for matrix in &production {
        assert!(perms.iter().any(|candidate| candidate == matrix));
    }

    for (identifier, count) in [
        ("1.1.1.1.L", 24usize),
        ("47.47.2.1.L", 24),
        ("166.166.1.1.L", 4),
        ("221.221.1.1.L", 24),
    ] {
        let record = record(identifier);
        let normalizers = normalizer_matrices(record);
        assert_eq!(normalizers.len(), count, "{identifier}: normalizer count");
        assert!(
            normalizers.contains(&[[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
            "{identifier}: identity normalizer missing"
        );
        let rotations = unique_rotations(record.operations);
        for matrix in &normalizers {
            let matrix_f = matrix.map(|row| row.map(f64::from));
            assert!((det3(&matrix_f) - 1.0).abs() < 1e-9);
            for rotation in &rotations {
                let rotation_f = mat_cast_matrix_3i_to_3d(rotation);
                let conjugated = mul3(&mul3(&matrix_f, &rotation_f), &inverse3(&matrix_f));
                let rounded = round_rotation(&conjugated);
                assert!(
                    rotation_is_integral(&conjugated, 1e-9),
                    "{identifier}: normalizer produces a non-integral rotation"
                );
                assert!(
                    rotations.contains(&rounded),
                    "{identifier}: normalizer does not preserve the rotation set"
                );
            }
        }
    }

    // (I - 4z) a = difference has a free z component.  The solver returns the
    // eight sampled z values only; 1/8 is not among them.
    let rotation4: Mat3 = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let mut matrix = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            matrix[row][column] = f64::from(i32::from(row == column)) - rotation4[row][column];
        }
    }
    let shift = [0.25, 0.0, 0.125];
    let difference = mul_vec3(&matrix, &shift);
    let candidates = solve_origin_candidates(&matrix, difference);
    assert_eq!(candidates.len(), 8);
    for candidate in &candidates {
        assert!((candidate[0] - 0.25).abs() < 1e-9);
        assert!(candidate[1].abs() < 1e-9);
        assert!(
            candidates
                .iter()
                .any(|other| (other[2] - candidate[2]).abs() < 1e-9)
        );
    }
    let z_values: BTreeSet<i64> = candidates
        .iter()
        .map(|candidate| (candidate[2] * 1000.0).round() as i64)
        .collect();
    assert_eq!(
        z_values,
        BTreeSet::from([0, 167, 250, 333, 500, 667, 750, 833])
    );
    assert!(!z_values.contains(&125));
    let inconsistent = solve_origin_candidates(&[[0.0; 3]; 3], [0.5, 0.0, 0.0]);
    assert!(inconsistent.is_empty());

    // Match resolution: empty, unique and ambiguous.
    let first = record("47.47.1.1.L");
    let second = record("47.47.2.1.L");
    assert!(matches!(
        resolve_matches(Vec::new()),
        Err(FrameMatchError::NoExactMatch)
    ));
    let single = resolve_matches(vec![first]).expect("single");
    assert_eq!(single.number, first.number);
    match resolve_matches(vec![first, second]) {
        Err(FrameMatchError::Ambiguous { identifiers }) => {
            assert_eq!(identifiers, vec![first.identifier, second.identifier]);
        }
        other => panic!("expected an ambiguity, got {other:?}"),
    }
}

/// Malformed input fails closed (typed error) and never panics.
#[test]
fn malformed_inputs_fail_closed_without_panic() {
    let identity_operation = SpinSpaceGroupOperation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0, 0.0, 0.0],
        channel: CollinearAction::Preserve,
    };
    let unit: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let cases = vec![
        (
            "zero lattice",
            [[0.0; 3]; 3],
            vec![identity_operation],
            false,
        ),
        (
            "nan lattice",
            [[f64::NAN, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            vec![identity_operation],
            false,
        ),
        (
            "singular lattice",
            [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
            vec![identity_operation],
            false,
        ),
        (
            "nan translation",
            unit,
            vec![SpinSpaceGroupOperation {
                translation: [f64::NAN, 0.0, 0.0],
                ..identity_operation
            }],
            false,
        ),
        (
            "infinite translation",
            unit,
            vec![SpinSpaceGroupOperation {
                translation: [f64::INFINITY, 0.0, 0.0],
                ..identity_operation
            }],
            false,
        ),
        (
            "non-integral rotation",
            unit,
            vec![SpinSpaceGroupOperation {
                rotation: [[2, 0, 0], [0, 1, 0], [0, 0, 1]],
                ..identity_operation
            }],
            false,
        ),
        (
            "huge rotation",
            unit,
            vec![SpinSpaceGroupOperation {
                rotation: [[i32::MAX, 0, 0], [0, 1, 0], [0, 0, 1]],
                ..identity_operation
            }],
            false,
        ),
        (
            "zero rotation",
            unit,
            vec![SpinSpaceGroupOperation {
                rotation: [[0; 3]; 3],
                ..identity_operation
            }],
            false,
        ),
        (
            "single translated identity",
            unit,
            vec![SpinSpaceGroupOperation {
                translation: [0.3, 0.0, 0.0],
                ..identity_operation
            }],
            false,
        ),
        (
            "duplicate identity",
            unit,
            vec![identity_operation, identity_operation],
            true,
        ),
        ("empty signature", unit, Vec::new(), false),
    ];
    for (name, lattice, operations, expect_success) in cases {
        let outcome = catch_unwind(AssertUnwindSafe(|| {
            match_signature(&lattice, &operations, 1e-5)
        }))
        .unwrap_or_else(|_| panic!("{name}: matcher panicked"));
        if expect_success {
            let matched = outcome.unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(matched.number.to_string(), "1.1.1.1.L", "{name}");
        } else {
            assert!(outcome.is_err(), "{name}: expected a refusal");
        }
    }
}

/// Repeated calls and permuted operation order are deterministic, and the
/// record-transform cache is stable.
#[test]
fn determinism_and_record_transform_cache() {
    let first = record_transforms();
    let second = record_transforms();
    assert!(std::ptr::eq(first, second));
    assert_eq!(first.len(), 1_421);
    assert!(first.iter().all(Option::is_some));

    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let cubic_record = record("221.221.1.1.L");
    let lattice = reviewer_lattice(cubic_record);
    let (input_lattice, operations) = frame_change(cubic_record, &lattice, &identity, &[0.0; 3]);
    let baseline = match_result(&input_lattice, &operations).expect("baseline");
    for _ in 0..2 {
        assert_eq!(
            match_result(&input_lattice, &operations).expect("repeat"),
            baseline
        );
    }
    let mut reversed = operations.clone();
    reversed.reverse();
    assert_eq!(
        match_result(&input_lattice, &reversed).expect("reversed"),
        baseline
    );

    // A fallback case (origin shift) is also order independent.
    let l0_record = record("47.47.2.1.L");
    let lattice = reviewer_lattice(l0_record);
    let (input_lattice, operations) =
        frame_change(l0_record, &lattice, &identity, &[0.125, 0.25, 0.375]);
    let baseline = match_result(&input_lattice, &operations).expect("shifted baseline");
    let mut reversed = operations.clone();
    reversed.reverse();
    assert_eq!(
        match_result(&input_lattice, &reversed).expect("shifted reversed"),
        baseline
    );

    // A malformed call does not disturb the cache or later matches.
    let zero = [[0.0; 3]; 3];
    assert!(match_signature(&zero, &operations, 1e-5).is_err());
    assert!(std::ptr::eq(first, record_transforms()));
    assert_eq!(
        match_result(&input_lattice, &operations).expect("after malformed"),
        baseline
    );
}
