//! Database matching in the record's own frame.
//!
//! Standardizing the *spatial projection* alone can shrink a type-II / L0
//! record cell and collapse spin translations.  Instead, both the input
//! signature and a pinned record are mapped to their own standard frames, and
//! the input is transformed directly into the record frame by composing the
//! two affine maps.  The record's stored operations are never collapsed.

use std::sync::OnceLock;

use super::database::{
    SpinSpaceGroupNumber, SpinSpaceGroupOperation, SpinSpaceGroupRecord,
    collinear_spin_space_groups,
};
use super::standardization::{
    StandardizationError, StandardizationTransform, record_transform, standardization_transform,
};
use crate::mathfunc::{
    Mat3, Mat3I, Vec3, mat_cast_matrix_3i_to_3d, mat_dmod1, mat_get_determinant_d3,
    mat_inverse_matrix_d3, mat_multiply_matrix_d3, mat_multiply_matrix_vector_d3,
    mat_multiply_matrix_vector_id3, mat_nint,
};

const STANDARDIZATION_SYMPREC: f64 = 1e-5;
const MATCH_TOLERANCE: f64 = 1e-6;

/// Result of matching a general-frame collinear signature against the pinned
/// database.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FrameMatch {
    pub(crate) number: SpinSpaceGroupNumber,
    pub(crate) record: &'static SpinSpaceGroupRecord,
}

/// Failure modes of general-frame database matching.
#[derive(Debug, thiserror::Error)]
pub(crate) enum FrameMatchError {
    #[error("space-group standardization failed: {0}")]
    Standardization(#[from] StandardizationError),
    #[error("no pinned collinear SSG matches this general-cell signature")]
    NoExactMatch,
    #[error("multiple pinned records match this general-cell signature: {identifiers:?}")]
    Ambiguous { identifiers: Vec<&'static str> },
}

fn translations_close(left: Vec3, right: Vec3, tolerance: f64) -> bool {
    (0..3).all(|axis| {
        let difference = (left[axis] - right[axis]).rem_euclid(1.0);
        difference < tolerance || (1.0 - difference) < tolerance
    })
}

fn operations_close(left: &SpinSpaceGroupOperation, right: &SpinSpaceGroupOperation) -> bool {
    left.rotation == right.rotation
        && left.channel == right.channel
        && translations_close(left.translation, right.translation, MATCH_TOLERANCE)
}

fn transform_affine(
    operations: &[SpinSpaceGroupOperation],
    tmat: &Mat3,
    shift: &Vec3,
    symprec: f64,
) -> Result<Vec<SpinSpaceGroupOperation>, StandardizationError> {
    let inv_tmat = mat_inverse_matrix_d3(tmat, symprec)?;
    let mut transformed = Vec::with_capacity(operations.len());
    for operation in operations {
        let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
        let rotated = mat_multiply_matrix_d3(&mat_multiply_matrix_d3(tmat, &rotation_f), &inv_tmat);
        let mut rotation: Mat3I = [[0; 3]; 3];
        for (row, rotated_row) in rotated.iter().enumerate() {
            for (column, value) in rotated_row.iter().enumerate() {
                let rounded = mat_nint(*value);
                if (*value - f64::from(rounded)).abs() > 1e-6 {
                    return Err(StandardizationError::NonIntegralRotation);
                }
                rotation[row][column] = rounded;
            }
        }
        let rotated_shift = mat_multiply_matrix_vector_id3(&rotation, shift);
        let moved_translation = mat_multiply_matrix_vector_d3(tmat, &operation.translation);
        let translation = [
            mat_dmod1(shift[0] - rotated_shift[0] + moved_translation[0]),
            mat_dmod1(shift[1] - rotated_shift[1] + moved_translation[1]),
            mat_dmod1(shift[2] - rotated_shift[2] + moved_translation[2]),
        ];
        transformed.push(SpinSpaceGroupOperation {
            rotation,
            translation,
            channel: operation.channel,
        });
    }
    Ok(transformed)
}

/// Collapse operations that coincide in the target cell.  A conflicting
/// channel for the same spatial operation is not a valid quotient signature in
/// that cell, so the candidate is rejected instead of merged.
fn collapse_operations(
    operations: &[SpinSpaceGroupOperation],
) -> Option<Vec<SpinSpaceGroupOperation>> {
    let mut collapsed: Vec<SpinSpaceGroupOperation> = Vec::new();
    for operation in operations {
        if let Some(existing) = collapsed
            .iter()
            .find(|existing| operations_close(existing, operation))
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

fn expand_by_record_translations(
    transformed: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
) -> Option<Vec<SpinSpaceGroupOperation>> {
    let identity: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let translations: Vec<SpinSpaceGroupOperation> = record
        .operations
        .iter()
        .copied()
        .filter(|operation| operation.rotation == identity)
        .collect();
    if translations.len() <= 1
        || translations
            .iter()
            .any(|operation| operation.channel != super::collinear::CollinearAction::Preserve)
    {
        return None;
    }
    let mut expanded = transformed.to_vec();
    for _ in 0..2 {
        let mut additions = Vec::new();
        for operation in &expanded {
            for translation in &translations {
                let channel = match (operation.channel, translation.channel) {
                    (
                        super::collinear::CollinearAction::Preserve,
                        super::collinear::CollinearAction::Preserve,
                    )
                    | (
                        super::collinear::CollinearAction::Swap,
                        super::collinear::CollinearAction::Swap,
                    ) => super::collinear::CollinearAction::Preserve,
                    _ => super::collinear::CollinearAction::Swap,
                };
                let candidate = SpinSpaceGroupOperation {
                    rotation: operation.rotation,
                    translation: [
                        mat_dmod1(operation.translation[0] + translation.translation[0]),
                        mat_dmod1(operation.translation[1] + translation.translation[1]),
                        mat_dmod1(operation.translation[2] + translation.translation[2]),
                    ],
                    channel,
                };
                if !expanded
                    .iter()
                    .any(|existing| operations_close(existing, &candidate))
                    && !additions.iter().any(|existing: &SpinSpaceGroupOperation| {
                        operations_close(existing, &candidate)
                    })
                {
                    additions.push(candidate);
                }
            }
        }
        if additions.is_empty() {
            break;
        }
        expanded.extend(additions);
    }
    collapse_operations(&expanded)
}

fn signatures_match(
    transformed: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
) -> bool {
    if transformed.len() != record.operations.len() {
        return false;
    }
    let mut used = vec![false; record.operations.len()];
    for operation in transformed {
        let mut found = false;
        for (index, candidate) in record.operations.iter().enumerate() {
            if used[index] {
                continue;
            }
            if operations_close(operation, candidate) {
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

fn spatial_signatures_match(
    transformed: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
) -> bool {
    if transformed.len() != record.operations.len() {
        return false;
    }
    let mut used = vec![false; record.operations.len()];
    for operation in transformed {
        let mut found = false;
        for (index, candidate) in record.operations.iter().enumerate() {
            if used[index] {
                continue;
            }
            if operation.rotation == candidate.rotation
                && translations_close(
                    operation.translation,
                    candidate.translation,
                    MATCH_TOLERANCE,
                )
            {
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

fn solve_origin_candidates(matrix: &Mat3, difference: Vec3) -> Vec<Vec3> {
    // Solve (I-R) a = difference modulo 1.  RREF over f64; the caller already
    // enumerates integer representatives of the right-hand side.
    let mut rows = [[0.0f64; 4]; 3];
    for row in 0..3 {
        for column in 0..3 {
            rows[row][column] = matrix[row][column];
        }
        rows[row][3] = difference[row];
    }
    let mut pivot_columns: Vec<usize> = Vec::new();
    let mut pivot_row = 0usize;
    for column in 0..3 {
        let mut best = pivot_row;
        for row in pivot_row + 1..3 {
            if rows[row][column].abs() > rows[best][column].abs() {
                best = row;
            }
        }
        if rows[best][column].abs() < 1e-9 {
            continue;
        }
        rows.swap(pivot_row, best);
        let pivot = rows[pivot_row][column];
        for value in &mut rows[pivot_row] {
            *value /= pivot;
        }
        let pivot_row_values = rows[pivot_row];
        for (row_index, row) in rows.iter_mut().enumerate() {
            if row_index == pivot_row {
                continue;
            }
            let factor = row[column];
            for (value, pivot_value) in row.iter_mut().zip(pivot_row_values) {
                *value -= factor * pivot_value;
            }
        }
        pivot_columns.push(column);
        pivot_row += 1;
        if pivot_row == 3 {
            break;
        }
    }
    if rows[pivot_row..].iter().any(|row| row[3].abs() > 1e-7) {
        return Vec::new();
    }
    let mut particular = [0.0; 3];
    for (row, column) in pivot_columns.iter().enumerate() {
        particular[*column] = rows[row][3];
    }
    let free_columns: Vec<usize> = (0..3)
        .filter(|column| !pivot_columns.contains(column))
        .collect();
    let mut basis: Vec<Vec3> = Vec::new();
    for free in &free_columns {
        let mut vector = [0.0; 3];
        vector[*free] = 1.0;
        for (row, column) in pivot_columns.iter().enumerate() {
            vector[*column] = -rows[row][*free];
        }
        basis.push(vector);
    }
    // Enumerate a small rational set for the free directions.
    const FREE_VALUES: [f64; 8] = [
        0.0,
        0.5,
        0.25,
        0.75,
        1.0 / 3.0,
        2.0 / 3.0,
        1.0 / 6.0,
        5.0 / 6.0,
    ];
    let mut candidates = Vec::new();
    let mut indices = vec![0usize; basis.len()];
    loop {
        let mut shift = particular;
        for (index, vector) in basis.iter().enumerate() {
            let value = FREE_VALUES[indices[index]];
            for axis in 0..3 {
                shift[axis] += value * vector[axis];
            }
        }
        candidates.push([
            mat_dmod1(shift[0]),
            mat_dmod1(shift[1]),
            mat_dmod1(shift[2]),
        ]);
        let mut position = 0usize;
        while position < basis.len() {
            indices[position] += 1;
            if indices[position] < FREE_VALUES.len() {
                break;
            }
            indices[position] = 0;
            position += 1;
        }
        if position == basis.len() {
            break;
        }
    }
    candidates
}

fn rotation_key(rotation: Mat3I) -> [i32; 9] {
    let mut flat = [0i32; 9];
    for (row, rotation_row) in rotation.iter().enumerate() {
        for (column, value) in rotation_row.iter().enumerate() {
            flat[3 * row + column] = *value;
        }
    }
    flat
}

fn rotation_multiset_match(left: &[SpinSpaceGroupOperation], right: &SpinSpaceGroupRecord) -> bool {
    if left.len() != right.operations.len() {
        return false;
    }
    let mut left_keys: Vec<_> = left
        .iter()
        .map(|operation| rotation_key(operation.rotation))
        .collect();
    let mut right_keys: Vec<_> = right
        .operations
        .iter()
        .map(|operation| rotation_key(operation.rotation))
        .collect();
    left_keys.sort_unstable();
    right_keys.sort_unstable();
    left_keys == right_keys
}

fn signed_permutation_matrices() -> Vec<Mat3I> {
    let permutations = [
        [0usize, 1, 2],
        [0usize, 2, 1],
        [1usize, 0, 2],
        [1usize, 2, 0],
        [2usize, 0, 1],
        [2usize, 1, 0],
    ];
    let mut matrices = Vec::new();
    for permutation in permutations {
        for signs in 0..8 {
            let mut matrix: Mat3I = [[0; 3]; 3];
            for output_axis in 0..3 {
                let sign = if signs & (1 << output_axis) == 0 {
                    1
                } else {
                    -1
                };
                matrix[output_axis][permutation[output_axis]] = sign;
            }
            let determinant = i64::from(matrix[0][0])
                * (i64::from(matrix[1][1]) * i64::from(matrix[2][2])
                    - i64::from(matrix[1][2]) * i64::from(matrix[2][1]))
                - i64::from(matrix[0][1])
                    * (i64::from(matrix[1][0]) * i64::from(matrix[2][2])
                        - i64::from(matrix[1][2]) * i64::from(matrix[2][0]))
                + i64::from(matrix[0][2])
                    * (i64::from(matrix[1][0]) * i64::from(matrix[2][1])
                        - i64::from(matrix[1][1]) * i64::from(matrix[2][0]));
            if determinant == 1 {
                matrices.push(matrix);
            }
        }
    }
    matrices
}

fn normalizer_matrices(record: &SpinSpaceGroupRecord) -> Vec<Mat3I> {
    let rotations: std::collections::BTreeSet<_> = record
        .operations
        .iter()
        .map(|operation| rotation_key(operation.rotation))
        .collect();
    let mut result = Vec::new();
    for matrix in signed_permutation_matrices() {
        let transposed = [
            [matrix[0][0], matrix[1][0], matrix[2][0]],
            [matrix[0][1], matrix[1][1], matrix[2][1]],
            [matrix[0][2], matrix[1][2], matrix[2][2]],
        ];
        let mut preserves = true;
        for &rotation in &rotations {
            // Rebuild the rotation matrix from its flat key.
            let rotation = [
                [rotation[0], rotation[1], rotation[2]],
                [rotation[3], rotation[4], rotation[5]],
                [rotation[6], rotation[7], rotation[8]],
            ];
            let mut conjugated: Mat3I = [[0; 3]; 3];
            for row in 0..3 {
                for column in 0..3 {
                    let mut sum = 0i64;
                    for inner in 0..3 {
                        sum += i64::from(matrix[row][inner])
                            * (0..3)
                                .map(|middle| {
                                    i64::from(rotation[inner][middle])
                                        * i64::from(transposed[middle][column])
                                })
                                .sum::<i64>();
                    }
                    conjugated[row][column] = sum as i32;
                }
            }
            if !rotations.contains(&rotation_key(conjugated)) {
                preserves = false;
                break;
            }
        }
        if preserves {
            result.push(matrix);
        }
    }
    result
}

fn match_with_normalizer(
    transformed: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
    symprec: f64,
) -> bool {
    if record.operations.len() > 128 {
        return false;
    }
    for matrix in normalizer_matrices(record) {
        let affine = matrix.map(|row| row.map(f64::from));
        let rotated = match transform_affine(transformed, &affine, &[0.0; 3], symprec) {
            Ok(rotated) => rotated,
            Err(_) => continue,
        };
        if match_with_origin_gauge(&rotated, record, symprec) {
            return true;
        }
    }
    false
}

fn origin_shift_candidates(
    transformed: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
) -> Vec<Vec3> {
    let identity: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    if transformed
        .iter()
        .all(|operation| operation.rotation == identity)
    {
        // Origin shifts act trivially on pure translations.
        return Vec::new();
    }
    let mut candidates: Vec<Vec3> = Vec::new();
    fn push_unique(candidates: &mut Vec<Vec3>, shift: Vec3) {
        let duplicate = candidates.iter().any(|existing| {
            (0..3).all(|axis| {
                let delta = (existing[axis] - shift[axis]).rem_euclid(1.0);
                delta < 1e-8 || (1.0 - delta) < 1e-8
            })
        });
        if !duplicate {
            candidates.push(shift);
        }
    }
    for operation in transformed {
        for candidate in record.operations {
            if operation.rotation != candidate.rotation {
                continue;
            }
            let mut matrix: Mat3 = [[0.0; 3]; 3];
            for row in 0..3 {
                for column in 0..3 {
                    matrix[row][column] =
                        f64::from(identity[row][column] - operation.rotation[row][column]);
                }
            }
            let difference = [
                candidate.translation[0] - operation.translation[0],
                candidate.translation[1] - operation.translation[1],
                candidate.translation[2] - operation.translation[2],
            ];
            for n0 in -1..=1 {
                for n1 in -1..=1 {
                    for n2 in -1..=1 {
                        let target = [
                            difference[0] + f64::from(n0),
                            difference[1] + f64::from(n1),
                            difference[2] + f64::from(n2),
                        ];
                        for shift in solve_origin_candidates(&matrix, target) {
                            push_unique(&mut candidates, shift);
                            if candidates.len() > 4096 {
                                return candidates;
                            }
                        }
                    }
                }
            }
        }
    }
    candidates
}

fn match_with_origin_gauge(
    transformed: &[SpinSpaceGroupOperation],
    record: &SpinSpaceGroupRecord,
    symprec: f64,
) -> bool {
    if !rotation_multiset_match(transformed, record) {
        return false;
    }
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut shifts = vec![[0.0; 3]];
    shifts.extend(origin_shift_candidates(transformed, record));
    for shift in shifts {
        let shifted = match transform_affine(transformed, &identity, &shift, symprec) {
            Ok(shifted) => shifted,
            Err(_) => continue,
        };
        let Some(collapsed) = collapse_operations(&shifted) else {
            continue;
        };
        if signatures_match(&collapsed, record) {
            return true;
        }
    }
    false
}

/// Compose `input -> canonical` and `record -> canonical` into
/// `input -> record`.
fn compose_to_record(
    input: StandardizationTransform,
    record: StandardizationTransform,
    symprec: f64,
) -> Result<(Mat3, Vec3), StandardizationError> {
    let inv_record = mat_inverse_matrix_d3(&record.transformation_matrix, symprec)?;
    let tmat = mat_multiply_matrix_d3(&inv_record, &input.transformation_matrix);
    let mut delta = [0.0; 3];
    for ((axis, input_shift), record_shift) in delta
        .iter_mut()
        .zip(input.origin_shift)
        .zip(record.origin_shift)
    {
        *axis = input_shift - record_shift;
    }
    let shift = mat_multiply_matrix_vector_d3(&inv_record, &delta);
    Ok((tmat, shift))
}

fn record_transforms() -> &'static [Option<StandardizationTransform>] {
    static CACHE: OnceLock<Vec<Option<StandardizationTransform>>> = OnceLock::new();
    CACHE.get_or_init(|| {
        collinear_spin_space_groups()
            .map(|record| record_transform(record, STANDARDIZATION_SYMPREC).ok())
            .collect()
    })
}

/// Match a quotient signature in an arbitrary input cell against the pinned
/// database.  `operations` must contain one operation per spatial part (the
/// channel signature, without anti/unitary duplicates).
pub(crate) fn match_signature(
    lattice: &Mat3,
    operations: &[SpinSpaceGroupOperation],
    tolerance: f64,
) -> Result<FrameMatch, FrameMatchError> {
    if operations.is_empty() {
        return Err(FrameMatchError::NoExactMatch);
    }
    let input_transform = standardization_transform(lattice, operations, STANDARDIZATION_SYMPREC)?;
    let transforms = record_transforms();
    let mut exact_matches: Vec<&'static SpinSpaceGroupRecord> = Vec::new();
    let mut fallback_candidates: Vec<(
        &'static SpinSpaceGroupRecord,
        f64,
        Vec<SpinSpaceGroupOperation>,
    )> = Vec::new();
    for (record, transform) in collinear_spin_space_groups().zip(transforms) {
        let Some(record_transform) = transform else {
            continue;
        };
        if record_transform.spacegroup_number != input_transform.spacegroup_number {
            continue;
        }
        let (tmat, shift) = compose_to_record(input_transform, *record_transform, tolerance)?;
        let transformed = transform_affine(operations, &tmat, &shift, tolerance)?;
        let Some(collapsed) = collapse_operations(&transformed) else {
            continue;
        };
        if signatures_match(&collapsed, record) {
            exact_matches.push(record);
        } else {
            fallback_candidates.push((record, mat_get_determinant_d3(&tmat).abs(), collapsed));
        }
    }
    if !exact_matches.is_empty() {
        return resolve_matches(exact_matches);
    }

    let mut matches: Vec<&'static SpinSpaceGroupRecord> = Vec::new();
    for (record, determinant, collapsed) in fallback_candidates {
        let expanded = if determinant < 0.99 {
            expand_by_record_translations(&collapsed, record)
        } else {
            None
        };
        if expanded
            .as_deref()
            .is_some_and(|expanded| signatures_match(expanded, record))
            || match_with_normalizer(&collapsed, record, tolerance)
        {
            matches.push(record);
        }
    }
    resolve_matches(matches)
}

fn resolve_matches(
    matches: Vec<&'static SpinSpaceGroupRecord>,
) -> Result<FrameMatch, FrameMatchError> {
    match matches.as_slice() {
        [] => Err(FrameMatchError::NoExactMatch),
        [record] => Ok(FrameMatch {
            number: record.number,
            record,
        }),
        _ => Err(FrameMatchError::Ambiguous {
            identifiers: matches.iter().map(|record| record.identifier).collect(),
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mathfunc::mat_get_invariant_lattice;
    use crate::spin_group::database::collinear_spin_space_group_by_identifier;

    fn record(identifier: &str) -> &'static SpinSpaceGroupRecord {
        collinear_spin_space_group_by_identifier(identifier).expect("pinned record")
    }

    fn synthetic_lattice(record: &SpinSpaceGroupRecord) -> Mat3 {
        let mut seen = std::collections::BTreeSet::new();
        let mut rotations = Vec::new();
        for operation in record.operations {
            let mut flat = [0i32; 9];
            for (row, rotation_row) in operation.rotation.iter().enumerate() {
                for (column, value) in rotation_row.iter().enumerate() {
                    flat[3 * row + column] = *value;
                }
            }
            if seen.insert(flat) {
                rotations.push(operation.rotation);
            }
        }
        mat_get_invariant_lattice(&rotations).expect("invariant lattice")
    }

    fn inverse_frame(
        operations: &[SpinSpaceGroupOperation],
        tmat: &Mat3,
        shift: &[f64; 3],
    ) -> Vec<SpinSpaceGroupOperation> {
        let tmat_inv = mat_inverse_matrix_d3(tmat, 1e-12).expect("invertible");
        let mut input = Vec::new();
        for operation in operations {
            let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
            let rotated =
                mat_multiply_matrix_d3(&mat_multiply_matrix_d3(&tmat_inv, &rotation_f), tmat);
            let mut rotation = [[0i32; 3]; 3];
            for (row, rotated_row) in rotated.iter().enumerate() {
                for (column, value) in rotated_row.iter().enumerate() {
                    rotation[row][column] = mat_nint(*value);
                }
            }
            let rotated_shift = mat_multiply_matrix_vector_id3(&operation.rotation, shift);
            let mut delta = [0.0; 3];
            for axis in 0..3 {
                delta[axis] = operation.translation[axis] - shift[axis] + rotated_shift[axis];
            }
            let translated = mat_multiply_matrix_vector_d3(&tmat_inv, &delta);
            input.push(SpinSpaceGroupOperation {
                rotation,
                translation: [
                    mat_dmod1(translated[0]),
                    mat_dmod1(translated[1]),
                    mat_dmod1(translated[2]),
                ],
                channel: operation.channel,
            });
        }
        input
    }

    fn detected_signature(
        crystal: &crate::Crystal,
        moments: &[[f64; 3]],
    ) -> (Mat3, Vec<SpinSpaceGroupOperation>) {
        let group = crate::spin_group::collinear::detect_collinear_spin_group(
            crystal,
            crate::spin_group::collinear::CollinearMoments::Vectors(moments),
            crate::spin_group::SpinTolerances::default(),
        )
        .expect("detect");
        let mut signature = Vec::new();
        for operation in group.operations() {
            let existing = signature
                .iter()
                .find(|candidate: &&SpinSpaceGroupOperation| {
                    candidate.rotation == operation.rotation
                        && translations_close(candidate.translation, operation.translation, 1e-7)
                });
            if let Some(existing) = existing {
                assert_eq!(existing.channel, operation.action);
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

    #[test]
    fn detected_bcc_and_fcc_ferromagnets() {
        // bcc conventional cell.
        let bcc = crate::Crystal::new(
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            vec![26, 26],
        )
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]])
        .unwrap();
        let (lattice, signature) = detected_signature(&bcc, &[[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]]);
        let matched = match_signature(&lattice, &signature, 1e-5).expect("bcc match");
        assert_eq!(matched.number.to_string(), "229.229.1.1.L");

        // bcc conventional cell with an antiferromagnetic moment pattern.
        let bcc_afm = crate::Crystal::new(
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            vec![26, 26],
        )
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]])
        .unwrap();
        let afm_moments = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
        let (lattice, signature) = detected_signature(&bcc_afm, &afm_moments);
        let matched = match_signature(&lattice, &signature, 1e-5).expect("bcc AFM match");
        assert_eq!(matched.number.to_string(), "229.221.2.1.L");

        // bcc primitive cell: the same crystal in a smaller cell.
        let bcc_primitive = crate::Crystal::new(
            [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
            vec![[0.0, 0.0, 0.0]],
            vec![26],
        )
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 2.0]])
        .unwrap();
        let (lattice, signature) = detected_signature(&bcc_primitive, &[[0.0, 0.0, 2.0]]);
        let matched = match_signature(&lattice, &signature, 1e-5).expect("bcc primitive match");
        assert_eq!(matched.number.to_string(), "229.229.1.1.L");

        // fcc conventional cell.
        let fcc = crate::Crystal::new(
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 0.5, 0.5],
                [0.5, 0.0, 0.5],
                [0.5, 0.5, 0.0],
            ],
            vec![26; 4],
        )
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 2.0]; 4])
        .unwrap();
        let moments = vec![[0.0, 0.0, 2.0]; 4];
        let (lattice, signature) = detected_signature(&fcc, &moments);
        let matched = match_signature(&lattice, &signature, 1e-5).expect("fcc match");
        assert_eq!(matched.number.to_string(), "225.225.1.1.L");
    }

    #[test]
    fn detected_cubic_ferromagnet_in_nonstandard_cells() {
        let moments = [[0.0, 0.0, 2.0]];
        let cells = [
            (
                "standard",
                [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                vec![[0.0, 0.0, 0.0]],
            ),
            (
                "shear",
                [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                vec![[0.0, 0.0, 0.0]],
            ),
            (
                "shifted",
                [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                vec![[0.125, 0.25, 0.375]],
            ),
        ];
        for (name, lattice, positions) in cells {
            let crystal = crate::Crystal::new(lattice, positions, vec![26])
                .unwrap()
                .with_magnetic(moments.to_vec())
                .unwrap();
            let (lattice, signature) = detected_signature(&crystal, &moments);
            let matched = match_signature(&lattice, &signature, 1e-5)
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(matched.number.to_string(), "221.221.1.1.L", "{name}");
        }
    }

    #[test]
    fn detected_orthorhombic_afm_with_shifted_origin() {
        let positions = vec![[0.125, 0.25, 0.375], [0.625, 0.25, 0.375]];
        let moments = vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
        let crystal = crate::Crystal::new(
            [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
            positions,
            vec![26, 26],
        )
        .unwrap()
        .with_magnetic(moments.clone())
        .unwrap();
        let (lattice, signature) = detected_signature(&crystal, &moments);
        let matched = match_signature(&lattice, &signature, 1e-5).expect("match");
        assert_eq!(matched.number.to_string(), "47.47.2.1.L");
    }

    #[test]
    fn detected_cubic_ferromagnet_in_a_two_by_two_by_two_supercell() {
        let mut positions = Vec::new();
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    positions.push([0.5 * f64::from(i), 0.5 * f64::from(j), 0.5 * f64::from(k)]);
                }
            }
        }
        let moments = vec![[0.0, 0.0, 2.0]; positions.len()];
        let crystal = crate::Crystal::new(
            [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
            positions.clone(),
            vec![26; positions.len()],
        )
        .unwrap()
        .with_magnetic(moments.clone())
        .unwrap();
        let (lattice, signature) = detected_signature(&crystal, &moments);
        let matched = match_signature(&lattice, &signature, 1e-5).expect("match");
        assert_eq!(matched.number.to_string(), "221.221.1.1.L");
    }

    #[test]
    fn representative_records_match_in_nonstandard_frames() {
        let tmat: Mat3 = [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let shift = [0.125, 0.25, 0.0];
        for identifier in [
            "1.1.1.1.L",
            "47.47.2.1.L",
            "146.146.1.1.L",
            "221.221.1.1.L",
            "221.225.2.1.L",
        ] {
            let record = record(identifier);
            let lattice = synthetic_lattice(record);
            let input_lattice = mat_multiply_matrix_d3(&lattice, &tmat);
            let input_operations = inverse_frame(record.operations, &tmat, &shift);
            let matched = match_signature(&input_lattice, &input_operations, 1e-5)
                .unwrap_or_else(|error| panic!("{identifier}: {error}"));
            assert_eq!(matched.number, record.number, "{identifier}");
        }
    }

    #[test]
    fn every_record_matches_itself_in_its_own_frame() {
        let mut count = 0usize;
        for record in collinear_spin_space_groups() {
            let lattice = synthetic_lattice(record);
            let matched = match_signature(&lattice, record.operations, 1e-5)
                .unwrap_or_else(|error| panic!("{}: {error}", record.identifier));
            assert_eq!(matched.number, record.number, "{}", record.identifier);
            count += 1;
        }
        assert_eq!(count, 1_421);
    }
}

#[cfg(test)]
mod independent_tests;
