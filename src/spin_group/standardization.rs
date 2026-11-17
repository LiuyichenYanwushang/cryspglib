//! Internal standardization of collinear quotient signatures for general
//! (non-standard) input cells.
//!
//! The spatial projection of a collinear spin group is a space group.  We
//! reuse the existing ordinary magnetic-space-group identification
//! (`identify_magnetic_space_group_type` on an all-unitary Type-I operation
//! set) to obtain the affine map from the input frame to a standard Hall
//! setting.  The channel labels are unchanged by a spatial basis change; only
//! the spatial rotations/translations are transformed:
//!
//! ```text
//! x_std = T x_in + shift
//! R_std = T R_in T^{-1}
//! t_std = shift - R_std shift + T t_in   (mod 1)
//! ```
//!
//! This module is deliberately private for now; the public API cut-over and
//! database canonicalization land in later stages.

use std::collections::BTreeSet;

use super::database::SpinSpaceGroupOperation;
use crate::SymError;
use crate::magnetic_spacegroup::identify_magnetic_space_group_type;
use crate::mathfunc::{Mat3, Mat3I, Vec3, mat_get_invariant_lattice};
#[cfg(test)]
use crate::mathfunc::{
    mat_cast_matrix_3i_to_3d, mat_dmod1, mat_inverse_matrix_d3, mat_multiply_matrix_d3,
    mat_multiply_matrix_vector_d3, mat_multiply_matrix_vector_id3, mat_nint,
};
use crate::symmetry::MagneticSymmetry;

#[cfg(test)]
const TRANSFORM_EPSILON: f64 = 1e-6;

/// Affine map from the input frame to the framework selected by the ordinary
/// space-group identification of the spatial projection.
#[derive(Debug, Clone, Copy)]
pub(crate) struct StandardizationTransform {
    /// Hall number selected by the ordinary space-group standardization.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) hall_number: usize,
    /// Space-group number of the standardized spatial projection.
    pub(crate) spacegroup_number: usize,
    /// Input-to-standard basis transform `T`.
    pub(crate) transformation_matrix: Mat3,
    /// Input-to-standard origin shift.
    pub(crate) origin_shift: Vec3,
}

/// Failure of the spatial standardization pipeline.
#[derive(Debug, thiserror::Error)]
pub(crate) enum StandardizationError {
    #[error("ordinary space-group standardization failed: {0}")]
    SpaceGroup(#[from] SymError),
    #[error("standardized spin group is empty")]
    Empty,
    #[error("standardized rotation is not integral")]
    NonIntegralRotation,
    #[error("cannot build an invariant identification lattice for the record")]
    InvariantLattice,
}

fn unique_rotations(operations: &[SpinSpaceGroupOperation]) -> Vec<Mat3I> {
    let mut seen: BTreeSet<[i32; 9]> = BTreeSet::new();
    let mut rotations = Vec::new();
    for operation in operations {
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
    rotations
}

fn operation_key(rotation: Mat3I, translation: Vec3) -> ([i32; 9], [i64; 3]) {
    let mut flat = [0i32; 9];
    for (row, rotation_row) in rotation.iter().enumerate() {
        for (column, value) in rotation_row.iter().enumerate() {
            flat[3 * row + column] = *value;
        }
    }
    let q = |value: f64| {
        let normalized = value.rem_euclid(1.0);
        let normalized = if (normalized - 1.0).abs() < 1e-12 {
            0.0
        } else {
            normalized
        };
        (normalized * 1e9).round() as i64
    };
    (
        flat,
        [q(translation[0]), q(translation[1]), q(translation[2])],
    )
}

#[cfg(test)]
fn transform_operation(
    operation: &SpinSpaceGroupOperation,
    tmat: &Mat3,
    inv_tmat: &Mat3,
    shift: &Vec3,
) -> Result<SpinSpaceGroupOperation, StandardizationError> {
    let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
    let rotated = mat_multiply_matrix_d3(&mat_multiply_matrix_d3(tmat, &rotation_f), inv_tmat);
    let mut rotation = [[0i32; 3]; 3];
    for (row, rotated_row) in rotated.iter().enumerate() {
        for (column, value) in rotated_row.iter().enumerate() {
            let rounded = mat_nint(*value);
            if (*value - f64::from(rounded)).abs() > TRANSFORM_EPSILON {
                return Err(StandardizationError::NonIntegralRotation);
            }
            rotation[row][column] = rounded;
        }
    }
    let rotated_shift = mat_multiply_matrix_vector_id3(&rotation, shift);
    let transformed_translation = mat_multiply_matrix_vector_d3(tmat, &operation.translation);
    let mut translation = [0.0; 3];
    for axis in 0..3 {
        translation[axis] =
            mat_dmod1(shift[axis] - rotated_shift[axis] + transformed_translation[axis]);
    }
    Ok(SpinSpaceGroupOperation {
        rotation,
        translation,
        channel: operation.channel,
    })
}

/// Compute the affine map from the input frame to the standard frame selected
/// by ordinary space-group identification.  Only the spatial projection is used
/// here; the channel labels are carried unchanged when operations are later
/// transformed through the returned map.
pub(crate) fn standardization_transform(
    lattice: &Mat3,
    operations: &[SpinSpaceGroupOperation],
    symprec: f64,
) -> Result<StandardizationTransform, StandardizationError> {
    if operations.is_empty() {
        return Err(StandardizationError::Empty);
    }
    let mut magnetic_symmetry = MagneticSymmetry::with_capacity(operations.len());
    let mut seen = BTreeSet::new();
    for operation in operations {
        if seen.insert(operation_key(operation.rotation, operation.translation)) {
            magnetic_symmetry.push(operation.rotation, operation.translation, false);
        }
    }
    let dataset = identify_magnetic_space_group_type(lattice, &magnetic_symmetry, symprec)?;
    Ok(StandardizationTransform {
        hall_number: dataset.hall_number,
        spacegroup_number: crate::spg_database::get_spacegroup_type(dataset.hall_number).number,
        transformation_matrix: dataset.transformation_matrix,
        origin_shift: dataset.origin_shift,
    })
}

/// Apply a standardization transform to a quotient signature.  Distinct input
/// operations may collapse when the target cell is smaller than the input cell;
/// the caller decides whether such a collapse is acceptable for its comparison.
#[cfg(test)]
pub(crate) fn transform_operations(
    operations: &[SpinSpaceGroupOperation],
    transform: StandardizationTransform,
    symprec: f64,
) -> Result<Vec<SpinSpaceGroupOperation>, StandardizationError> {
    let inv_tmat = mat_inverse_matrix_d3(&transform.transformation_matrix, symprec)?;
    operations
        .iter()
        .map(|operation| {
            transform_operation(
                operation,
                &transform.transformation_matrix,
                &inv_tmat,
                &transform.origin_shift,
            )
        })
        .collect()
}

/// Build a lattice metric invariant under the record's point group and obtain
/// the record's standardization transform.  The invariant lattice is a
/// *synthetic identification metric*, not a measured crystal metric.
pub(crate) fn record_transform(
    record: &super::database::SpinSpaceGroupRecord,
    symprec: f64,
) -> Result<StandardizationTransform, StandardizationError> {
    let rotations = unique_rotations(record.operations);
    let lattice =
        mat_get_invariant_lattice(&rotations).ok_or(StandardizationError::InvariantLattice)?;
    standardization_transform(&lattice, record.operations, symprec)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mathfunc::mat_inverse_matrix_d3;
    use crate::spin_group::database::{
        collinear_spin_space_group_by_identifier, collinear_spin_space_groups,
    };

    fn record(identifier: &str) -> &'static super::super::database::SpinSpaceGroupRecord {
        collinear_spin_space_group_by_identifier(identifier).expect("pinned record")
    }

    fn close_ops(a: &SpinSpaceGroupOperation, b: &SpinSpaceGroupOperation) -> bool {
        a.rotation == b.rotation
            && (0..3).all(|axis| {
                let difference = (a.translation[axis] - b.translation[axis]).rem_euclid(1.0);
                difference < 1e-6 || (1.0 - difference) < 1e-6
            })
            && a.channel == b.channel
    }

    fn dedupe(mut operations: Vec<SpinSpaceGroupOperation>) -> Vec<SpinSpaceGroupOperation> {
        operations
            .sort_by_key(|operation| operation_key(operation.rotation, operation.translation));
        let mut output = Vec::new();
        for operation in operations {
            if output
                .last()
                .is_some_and(|last: &SpinSpaceGroupOperation| close_ops(last, &operation))
            {
                continue;
            }
            output.push(operation);
        }
        output
    }

    fn record_lattice(record: &super::super::database::SpinSpaceGroupRecord) -> Mat3 {
        mat_get_invariant_lattice(&unique_rotations(record.operations)).expect("invariant lattice")
    }

    fn sorted_signature(
        mut operations: Vec<SpinSpaceGroupOperation>,
    ) -> Vec<SpinSpaceGroupOperation> {
        operations.sort_by_key(|operation| {
            (
                operation_key(operation.rotation, operation.translation),
                match operation.channel {
                    super::super::collinear::CollinearAction::Preserve => 0i8,
                    super::super::collinear::CollinearAction::Swap => 1i8,
                },
            )
        });
        operations
    }

    fn assert_same_multiset(left: &[SpinSpaceGroupOperation], right: &[SpinSpaceGroupOperation]) {
        let left = sorted_signature(left.to_vec());
        let right = sorted_signature(right.to_vec());
        assert_eq!(left.len(), right.len());
        for (a, b) in left.iter().zip(&right) {
            assert!(
                close_ops(a, b),
                "operation multiset mismatch: {a:?} vs {b:?}"
            );
        }
    }

    #[test]
    fn standard_cubic_record_is_a_fixed_point() {
        let record = record("221.221.1.1.L");
        let transform = record_transform(record, 1e-5).expect("record transform");
        eprintln!(
            "221.221 transform: hall={} sg={} T={:?} shift={:?}",
            transform.hall_number,
            transform.spacegroup_number,
            transform.transformation_matrix,
            transform.origin_shift
        );
        assert_eq!(transform.spacegroup_number, 221);
        let transformed =
            transform_operations(record.operations, transform, 1e-5).expect("transform");
        let standard = dedupe(transformed);
        assert_eq!(standard.len(), record.operations.len());
        assert!(record.operations.iter().all(|operation| {
            standard
                .iter()
                .any(|candidate| close_ops(operation, candidate))
        }));
    }

    #[test]
    fn every_record_has_a_standardization_transform() {
        let mut failures = Vec::new();
        let mut halls: std::collections::BTreeSet<usize> = Default::default();
        for record in collinear_spin_space_groups() {
            match record_transform(record, 1e-5) {
                Ok(transform) => {
                    halls.insert(transform.hall_number);
                }
                Err(error) => failures.push((record.identifier, error.to_string())),
            }
        }
        eprintln!("failures={} halls={}", failures.len(), halls.len());
        for failure in failures.iter().take(10) {
            eprintln!("  {}: {}", failure.0, failure.1);
        }
        assert!(failures.is_empty(), "{} records failed", failures.len());
    }

    #[test]
    fn nonstandard_basis_and_origin_roundtrip() {
        let record = record("221.221.1.1.L");
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let tmat: Mat3 = [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let tmat_inv = mat_inverse_matrix_d3(&tmat, 1e-12).expect("invertible");
        let shift = [0.25, 0.0, 0.0];
        let input_lattice = mat_multiply_matrix_d3(&lattice, &tmat);
        let mut input_ops = Vec::new();
        for operation in record.operations {
            // Standard -> input: x_std = T x_in + shift.
            let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
            let rotated =
                mat_multiply_matrix_d3(&mat_multiply_matrix_d3(&tmat_inv, &rotation_f), &tmat);
            let mut rotation = [[0i32; 3]; 3];
            for (row, rotated_row) in rotated.iter().enumerate() {
                for (column, value) in rotated_row.iter().enumerate() {
                    rotation[row][column] = mat_nint(*value);
                }
            }
            let rotated_shift = mat_multiply_matrix_vector_id3(&operation.rotation, &shift);
            let mut delta = [0.0; 3];
            for axis in 0..3 {
                delta[axis] = operation.translation[axis] - shift[axis] + rotated_shift[axis];
            }
            let translated = mat_multiply_matrix_vector_d3(&tmat_inv, &delta);
            input_ops.push(SpinSpaceGroupOperation {
                rotation,
                translation: [
                    mat_dmod1(translated[0]),
                    mat_dmod1(translated[1]),
                    mat_dmod1(translated[2]),
                ],
                channel: operation.channel,
            });
        }
        let transform =
            standardization_transform(&input_lattice, &input_ops, 1e-5).expect("standardize");
        eprintln!(
            "nonstandard transform: hall={} T={:?} shift={:?}",
            transform.hall_number, transform.transformation_matrix, transform.origin_shift
        );
        let transformed = dedupe(transform_operations(&input_ops, transform, 1e-5).unwrap());
        assert_eq!(transform.spacegroup_number, 221);
        assert_eq!(transformed.len(), record.operations.len());
        assert!(record.operations.iter().all(|operation| {
            transformed
                .iter()
                .any(|candidate| close_ops(operation, candidate))
        }));
    }

    #[test]
    fn nonstandard_frame_roundtrip_for_several_records() {
        let tmat: Mat3 = [[1.0, 0.0, 1.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let tmat_inv = mat_inverse_matrix_d3(&tmat, 1e-12).expect("invertible");
        let shift = [0.125, 0.25, 0.0];
        for identifier in ["1.1.1.1.L", "47.47.2.1.L", "146.146.1.1.L", "221.225.2.1.L"] {
            let record = record(identifier);
            let record_lattice = record_lattice(record);
            let input_lattice = mat_multiply_matrix_d3(&record_lattice, &tmat);
            let record_ops = transform_operations(
                record.operations,
                record_transform(record, 1e-5).expect("record transform"),
                1e-5,
            )
            .expect("transform record");
            let mut input_ops = Vec::new();
            for operation in record.operations {
                // Stored frame -> input frame: x_stored = T x_in + shift.
                let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
                let rotated =
                    mat_multiply_matrix_d3(&mat_multiply_matrix_d3(&tmat_inv, &rotation_f), &tmat);
                let mut rotation = [[0i32; 3]; 3];
                for (row, rotated_row) in rotated.iter().enumerate() {
                    for (column, value) in rotated_row.iter().enumerate() {
                        rotation[row][column] = mat_nint(*value);
                    }
                }
                let rotated_shift = mat_multiply_matrix_vector_id3(&operation.rotation, &shift);
                let mut delta = [0.0; 3];
                for axis in 0..3 {
                    delta[axis] = operation.translation[axis] - shift[axis] + rotated_shift[axis];
                }
                let translated = mat_multiply_matrix_vector_d3(&tmat_inv, &delta);
                input_ops.push(SpinSpaceGroupOperation {
                    rotation,
                    translation: [
                        mat_dmod1(translated[0]),
                        mat_dmod1(translated[1]),
                        mat_dmod1(translated[2]),
                    ],
                    channel: operation.channel,
                });
            }
            let transform =
                standardization_transform(&input_lattice, &input_ops, 1e-5).expect("standardize");
            let input_ops =
                transform_operations(&input_ops, transform, 1e-5).expect("transform input");
            assert_same_multiset(&input_ops, &record_ops);
        }
    }

    #[test]
    fn supercell_signature_standardizes_to_the_smaller_cell() {
        let record = record("221.221.1.1.L");
        // 2x2x2 supercell: input fractional coordinates are half of the standard
        // coordinates, so the primitive translations are 1/2.  The full
        // supercell signature contains 48 rotations x 8 translations.
        let input_lattice = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
        let mut operations = Vec::new();
        for operation in record.operations {
            for n0 in 0..2 {
                for n1 in 0..2 {
                    for n2 in 0..2 {
                        operations.push(SpinSpaceGroupOperation {
                            rotation: operation.rotation,
                            translation: [
                                operation.translation[0] + 0.5 * f64::from(n0),
                                operation.translation[1] + 0.5 * f64::from(n1),
                                operation.translation[2] + 0.5 * f64::from(n2),
                            ],
                            channel: operation.channel,
                        });
                    }
                }
            }
        }
        let transform =
            standardization_transform(&input_lattice, &operations, 1e-5).expect("standardize");
        let transformed = dedupe(transform_operations(&operations, transform, 1e-5).unwrap());
        eprintln!(
            "supercell transform: hall={} T={:?} shift={:?} collapsed={} ",
            transform.hall_number,
            transform.transformation_matrix,
            transform.origin_shift,
            transformed.len()
        );
        assert_eq!(transformed.len(), record.operations.len());
    }
}

#[cfg(test)]
mod independent_tests;
