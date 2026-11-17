//! Independent review tests for the general-cell standardization core.
//!
//! This file is a child module of `standardization` so the reviewer can
//! exercise the private transform helpers without exposing a public test-only
//! API.  It is deliberately independent of the tests already in the parent
//! module: it reconstructs the affine convention from first principles,
//! checks the channel/time-reversal separation, exercises every pinned record,
//! builds larger-cell signatures with a different construction, and pins the
//! known spatial-projection limitations that S2 must design around.
//!
//! Layout convention (see `mathfunc`): `lattice` columns are the basis
//! vectors.  The standardization map is `x_std = T x_in + shift`, therefore
//! `L_in = L_std T`, `R_std = T R_in T^-1` and
//! `t_std = shift - R_std shift + T t_in`.
//!
//! The last three tests are characterization tests for the S1 review: they
//! pin behaviour that is a real limitation of a spatial-projection-only
//! standardization (anti-translation collapse, residual spatial gauge and
//! operation-order dependence of the chosen map).  They should be updated
//! with the S2 fix, not silently deleted to make a build green.

use std::collections::{BTreeMap, BTreeSet};

use super::*;
use crate::mathfunc::{
    mat_get_determinant_d3, mat_get_determinant_i3, mat_inverse_matrix_d3, mat_multiply_matrix_i3,
};
use crate::spg_database::get_spacegroup_type;
use crate::spin_group::collinear::CollinearAction;
use crate::spin_group::database::{
    SpinSpaceGroupOperation, SpinSpaceGroupRecord, collinear_spin_space_group_by_identifier,
    collinear_spin_space_groups,
};

fn record(identifier: &str) -> &'static SpinSpaceGroupRecord {
    collinear_spin_space_group_by_identifier(identifier).expect("pinned record")
}

fn invariant_lattice(record: &SpinSpaceGroupRecord) -> Mat3 {
    mat_get_invariant_lattice(&unique_rotations(record.operations)).expect("invariant lattice")
}

fn close_translation(left: &[f64; 3], right: &[f64; 3], tolerance: f64) -> bool {
    (0..3).all(|axis| {
        let difference = (left[axis] - right[axis]).rem_euclid(1.0);
        difference < tolerance || (1.0 - difference) < tolerance
    })
}

fn same_operation(left: &SpinSpaceGroupOperation, right: &SpinSpaceGroupOperation) -> bool {
    left.rotation == right.rotation
        && close_translation(&left.translation, &right.translation, 1e-6)
        && left.channel == right.channel
}

fn assert_same_operation_multiset(
    left: &[SpinSpaceGroupOperation],
    right: &[SpinSpaceGroupOperation],
    context: &str,
) {
    assert_eq!(left.len(), right.len(), "{context}: length mismatch");
    let mut used = vec![false; right.len()];
    for operation in left {
        let found = right
            .iter()
            .enumerate()
            .position(|(index, candidate)| !used[index] && same_operation(operation, candidate));
        let Some(index) = found else {
            panic!("{context}: no match for {operation:?}");
        };
        used[index] = true;
    }
}

type SpatialKey = ([i32; 9], [i64; 3]);
type ChannelKey = (SpatialKey, i8);

/// Bucket key for detecting duplicate spatial operations after a collapse.
fn spatial_key(operation: &SpinSpaceGroupOperation) -> SpatialKey {
    operation_key(operation.rotation, operation.translation)
}

fn channel_i8(channel: CollinearAction) -> i8 {
    if channel == CollinearAction::Preserve {
        1
    } else {
        -1
    }
}

fn sorted_spatial_multiset(operations: &[SpinSpaceGroupOperation]) -> Vec<SpatialKey> {
    let mut keys: Vec<_> = operations.iter().map(spatial_key).collect();
    keys.sort_unstable();
    keys
}

fn sorted_channel_multiset(operations: &[SpinSpaceGroupOperation]) -> Vec<ChannelKey> {
    let mut keys: Vec<_> = operations
        .iter()
        .map(|operation| (spatial_key(operation), channel_i8(operation.channel)))
        .collect();
    keys.sort_unstable();
    keys
}

fn dedupe_spatial(mut operations: Vec<SpinSpaceGroupOperation>) -> Vec<SpinSpaceGroupOperation> {
    operations.sort_by_key(spatial_key);
    let mut output: Vec<SpinSpaceGroupOperation> = Vec::new();
    for operation in operations {
        if output
            .last()
            .is_some_and(|last| spatial_key(last) == spatial_key(&operation))
        {
            continue;
        }
        output.push(operation);
    }
    output
}

fn has_channel_conflict(operations: &[SpinSpaceGroupOperation]) -> bool {
    let mut first_channel: BTreeMap<SpatialKey, CollinearAction> = BTreeMap::new();
    for operation in operations {
        match first_channel.get(&spatial_key(operation)) {
            Some(channel) if *channel != operation.channel => return true,
            Some(_) => {}
            None => {
                first_channel.insert(spatial_key(operation), operation.channel);
            }
        }
    }
    false
}

fn count_swaps(operations: &[SpinSpaceGroupOperation]) -> usize {
    operations
        .iter()
        .filter(|operation| operation.channel == CollinearAction::Swap)
        .count()
}

fn mat_nint_matrix(matrix: &Mat3) -> Mat3I {
    let mut out = [[0i32; 3]; 3];
    for (row, matrix_row) in matrix.iter().enumerate() {
        for (column, value) in matrix_row.iter().enumerate() {
            out[row][column] = mat_nint(*value);
        }
    }
    out
}

/// Construct the signature in an input frame `x_std = T x_in + shift` from a
/// record whose stored frame is the `x_std` frame.  This is the inverse of the
/// module convention, derived independently:
///
/// `R_in = T^-1 R_std T`, `t_in = T^-1 (t_std - shift + R_std shift)`.
fn build_input_frame(
    record: &SpinSpaceGroupRecord,
    tmat: &Mat3,
    shift: &Vec3,
    lattice: &Mat3,
) -> (Mat3, Vec<SpinSpaceGroupOperation>) {
    let tmat_inv = mat_inverse_matrix_d3(tmat, 1e-12).expect("invertible frame");
    let input_lattice = mat_multiply_matrix_d3(lattice, tmat);
    let mut input_ops = Vec::new();
    for operation in record.operations {
        let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
        let rotated = mat_multiply_matrix_d3(&mat_multiply_matrix_d3(&tmat_inv, &rotation_f), tmat);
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
    (input_lattice, input_ops)
}

/// Inverse of the returned map, derived independently and applied to a
/// transformed signature.  Only meaningful for `|det T| = 1`; a collapsing
/// map is deliberately many-to-one.
fn apply_inverse_affine(
    transform: StandardizationTransform,
    operations: &[SpinSpaceGroupOperation],
) -> Vec<SpinSpaceGroupOperation> {
    let tmat = transform.transformation_matrix;
    let inv = mat_inverse_matrix_d3(&tmat, 1e-12).expect("invertible standardization");
    operations
        .iter()
        .map(|operation| {
            let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
            let rotated = mat_multiply_matrix_d3(&mat_multiply_matrix_d3(&inv, &rotation_f), &tmat);
            let mut rotation = [[0i32; 3]; 3];
            for (row, rotated_row) in rotated.iter().enumerate() {
                for (column, value) in rotated_row.iter().enumerate() {
                    rotation[row][column] = mat_nint(*value);
                }
            }
            let rotated_shift =
                mat_multiply_matrix_vector_id3(&operation.rotation, &transform.origin_shift);
            let mut delta = [0.0; 3];
            for axis in 0..3 {
                delta[axis] = operation.translation[axis] + rotated_shift[axis]
                    - transform.origin_shift[axis];
            }
            let translated = mat_multiply_matrix_vector_d3(&inv, &delta);
            SpinSpaceGroupOperation {
                rotation,
                translation: [
                    mat_dmod1(translated[0]),
                    mat_dmod1(translated[1]),
                    mat_dmod1(translated[2]),
                ],
                channel: operation.channel,
            }
        })
        .collect()
}

fn record_standard(
    record: &SpinSpaceGroupRecord,
) -> (StandardizationTransform, Vec<SpinSpaceGroupOperation>) {
    let transform = record_transform(record, 1e-5).expect("record transform");
    let operations =
        transform_operations(record.operations, transform, 1e-5).expect("record transform ops");
    (transform, operations)
}

fn compose_channels(left: CollinearAction, right: CollinearAction) -> CollinearAction {
    match (left, right) {
        (CollinearAction::Preserve, CollinearAction::Preserve) => CollinearAction::Preserve,
        (CollinearAction::Swap, CollinearAction::Swap) => CollinearAction::Preserve,
        _ => CollinearAction::Swap,
    }
}

fn operation_product(
    left: &SpinSpaceGroupOperation,
    right: &SpinSpaceGroupOperation,
) -> SpinSpaceGroupOperation {
    let rotation = mat_multiply_matrix_i3(&left.rotation, &right.rotation);
    let rotated = mat_multiply_matrix_vector_id3(&left.rotation, &right.translation);
    SpinSpaceGroupOperation {
        rotation,
        translation: [
            mat_dmod1(rotated[0] + left.translation[0]),
            mat_dmod1(rotated[1] + left.translation[1]),
            mat_dmod1(rotated[2] + left.translation[2]),
        ],
        channel: compose_channels(left.channel, right.channel),
    }
}

fn contains_operation(
    operations: &[SpinSpaceGroupOperation],
    needle: &SpinSpaceGroupOperation,
) -> bool {
    operations
        .iter()
        .any(|candidate| same_operation(candidate, needle))
}

/// Check identity, two-sided inverses and a strided sample of products.
fn check_group_law(operations: &[SpinSpaceGroupOperation], pair_stride: usize) -> (usize, usize) {
    let identity = SpinSpaceGroupOperation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        channel: CollinearAction::Preserve,
    };
    let mut failures = if contains_operation(operations, &identity) {
        0
    } else {
        1
    };
    let mut checks = 1usize;
    for operation in operations {
        let inverse_found = operations.iter().any(|candidate| {
            let product = operation_product(operation, candidate);
            product.rotation == identity.rotation
                && close_translation(&product.translation, &[0.0; 3], 1e-6)
                && product.channel == CollinearAction::Preserve
        });
        checks += 1;
        if !inverse_found {
            failures += 1;
        }
    }
    for i in (0..operations.len()).step_by(pair_stride) {
        for j in (0..operations.len()).step_by(pair_stride) {
            let product = operation_product(&operations[i], &operations[j]);
            checks += 1;
            if !contains_operation(operations, &product) {
                failures += 1;
            }
        }
    }
    (checks, failures)
}

/// Derive a supercell signature for a diagonal supercell matrix `S`
/// (`L_super = L_record * S`).  `S^-1 (t + n)` is the supercell-frame
/// translation of the record operation `(R, t)` plus coset representative `n`;
/// integer record-frame translations are channel preserving, so every copy
/// keeps the record channel.
fn build_supercell(
    record: &SpinSpaceGroupRecord,
    supercell: [i32; 3],
    lattice: &Mat3,
) -> (Mat3, Vec<SpinSpaceGroupOperation>) {
    let s: Mat3 = [
        [f64::from(supercell[0]), 0.0, 0.0],
        [0.0, f64::from(supercell[1]), 0.0],
        [0.0, 0.0, f64::from(supercell[2])],
    ];
    let s_inv = mat_inverse_matrix_d3(&s, 1e-12).expect("invertible supercell");
    let input_lattice = mat_multiply_matrix_d3(lattice, &s);
    let mut input_ops = Vec::new();
    for operation in record.operations {
        let rotation_f = mat_cast_matrix_3i_to_3d(&operation.rotation);
        let rotated = mat_multiply_matrix_d3(&mat_multiply_matrix_d3(&s_inv, &rotation_f), &s);
        for n0 in 0..supercell[0] {
            for n1 in 0..supercell[1] {
                for n2 in 0..supercell[2] {
                    let translated = mat_multiply_matrix_vector_d3(
                        &s_inv,
                        &[
                            operation.translation[0] + f64::from(n0),
                            operation.translation[1] + f64::from(n1),
                            operation.translation[2] + f64::from(n2),
                        ],
                    );
                    input_ops.push(SpinSpaceGroupOperation {
                        rotation: mat_nint_matrix(&rotated),
                        translation: [
                            mat_dmod1(translated[0]),
                            mat_dmod1(translated[1]),
                            mat_dmod1(translated[2]),
                        ],
                        channel: operation.channel,
                    });
                }
            }
        }
    }
    (input_lattice, input_ops)
}

#[test]
fn convention_roundtrip_under_independent_frames() {
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let frames: [(Mat3, Vec3); 2] = [
        // Unimodular shear, determinant +1.
        (
            [[1.0, 2.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.125, 0.25, 0.375],
        ),
        // Signed permutation, determinant -1.
        (
            [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
            [0.375, 0.125, 0.5],
        ),
    ];
    // One record per symmetry class, including type-I, type-II orthorhombic
    // and type-II cubic anti-translation records.
    for identifier in [
        "1.1.1.1.L",
        "47.47.1.1.L",
        "47.47.2.1.L",
        "146.146.1.1.L",
        "221.221.1.1.L",
        "221.225.2.1.L",
    ] {
        let record = record(identifier);
        let lattice = invariant_lattice(record);
        let (base_transform, base_standard) = record_standard(record);
        assert_eq!(
            base_transform.spacegroup_number,
            record.number.g0() as usize,
            "{identifier}: parent space-group number"
        );
        for (tmat, shift) in &frames {
            let (input_lattice, input_ops) = build_input_frame(record, tmat, shift, &lattice);
            let transform = standardization_transform(&input_lattice, &input_ops, 1e-5)
                .unwrap_or_else(|error| panic!("{identifier}: standardization failed: {error}"));
            assert_eq!(transform.spacegroup_number, record.number.g0() as usize);
            let transformed = transform_operations(&input_ops, transform, 1e-5)
                .unwrap_or_else(|error| panic!("{identifier}: transform failed: {error}"));
            assert_eq!(
                transformed.len(),
                input_ops.len(),
                "{identifier}: transform must be per-operation"
            );
            assert_same_operation_multiset(
                &transformed,
                &base_standard,
                &format!("{identifier}: frame-independent standard signature"),
            );

            // For a non-collapsing map the independent inverse must recover
            // the exact input multiset.  Collapsing maps are excluded because
            // they are deliberately many-to-one.
            let det = mat_get_determinant_d3(&transform.transformation_matrix).round();
            if det.abs() == 1.0 {
                let recovered = apply_inverse_affine(transform, &transformed);
                assert_same_operation_multiset(
                    &recovered,
                    &input_ops,
                    &format!("{identifier}: inverse affine roundtrip"),
                );
            }
        }
        // The identity frame must reproduce the record's own standardization.
        let (input_lattice, input_ops) = build_input_frame(record, &identity, &[0.0; 3], &lattice);
        let transform = standardization_transform(&input_lattice, &input_ops, 1e-5).unwrap();
        assert_eq!(transform.hall_number, base_transform.hall_number);
        assert_eq!(
            transform.transformation_matrix,
            base_transform.transformation_matrix
        );
        assert_eq!(transform.origin_shift, base_transform.origin_shift);
    }
}

#[test]
fn channels_are_carried_but_never_fed_to_time_reversal() {
    for identifier in ["47.47.2.1.L", "221.225.2.1.L", "47.47.1.1.L"] {
        let record = record(identifier);
        let lattice = invariant_lattice(record);
        let base = standardization_transform(&lattice, record.operations, 1e-5).expect("base");
        let mut flipped = record.operations.to_vec();
        for operation in &mut flipped {
            operation.channel = match operation.channel {
                CollinearAction::Preserve => CollinearAction::Swap,
                CollinearAction::Swap => CollinearAction::Preserve,
            };
        }
        let flipped_transform =
            standardization_transform(&lattice, &flipped, 1e-5).expect("flipped");
        // The channel label is not an MSG time-reversal bit: flipping every
        // channel must not change the ordinary space-group standardization.
        assert_eq!(base.hall_number, flipped_transform.hall_number);
        assert_eq!(base.spacegroup_number, flipped_transform.spacegroup_number);
        assert_eq!(
            base.transformation_matrix,
            flipped_transform.transformation_matrix
        );
        assert_eq!(base.origin_shift, flipped_transform.origin_shift);

        let transformed =
            transform_operations(record.operations, base, 1e-5).expect("transform channel ops");
        assert_eq!(transformed.len(), record.operations.len());
        for (input, output) in record.operations.iter().zip(&transformed) {
            assert_eq!(
                input.channel, output.channel,
                "{identifier}: the affine map must carry the channel unchanged"
            );
        }
        // Before any caller-side dedupe the Swap count is exactly preserved.
        assert_eq!(count_swaps(&transformed), count_swaps(record.operations));
    }
}

#[test]
fn group_consistent_origin_shift_is_compensated() {
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let delta = [1.0e-7, -2.0e-7, 3.0e-7];
    for identifier in ["221.221.1.1.L", "47.47.2.1.L", "221.225.2.1.L"] {
        let record = record(identifier);
        let lattice = invariant_lattice(record);
        let (_, base_standard) = record_standard(record);
        let (input_lattice, input_ops) = build_input_frame(record, &identity, &delta, &lattice);
        let transform =
            standardization_transform(&input_lattice, &input_ops, 1e-5).expect("shifted");
        let transformed = transform_operations(&input_ops, transform, 1e-5).expect("transform");
        assert_same_operation_multiset(
            &transformed,
            &base_standard,
            &format!("{identifier}: origin-shift covariance"),
        );
    }
}

#[test]
fn every_record_standardizes_deterministically_and_completely() {
    let total = collinear_spin_space_groups().len();
    assert_eq!(total, 1_421, "pinned record count");
    let mut halls: BTreeSet<usize> = BTreeSet::new();
    let mut determinant_histogram: BTreeMap<i32, usize> = BTreeMap::new();
    let mut collapsed = 0usize;
    let mut conflicting = 0usize;
    let mut collapsed_types: BTreeMap<(&'static str, &'static str), usize> = BTreeMap::new();
    let mut signature_groups: BTreeMap<Vec<(SpatialKey, i8)>, usize> = BTreeMap::new();
    for record in collinear_spin_space_groups() {
        let first = record_transform(record, 1e-5).unwrap_or_else(|error| {
            panic!("{}: first transform failed: {error}", record.identifier)
        });
        let second = record_transform(record, 1e-5).unwrap_or_else(|error| {
            panic!("{}: second transform failed: {error}", record.identifier)
        });
        // Repeated calls must agree bit for bit, not merely within tolerance.
        assert_eq!(
            first.hall_number, second.hall_number,
            "{}",
            record.identifier
        );
        assert_eq!(
            first.spacegroup_number, second.spacegroup_number,
            "{}",
            record.identifier
        );
        assert_eq!(
            first.transformation_matrix, second.transformation_matrix,
            "{}",
            record.identifier
        );
        assert_eq!(
            first.origin_shift, second.origin_shift,
            "{}",
            record.identifier
        );

        // The spatial projection's ordinary group must be the record's G0.
        assert_eq!(
            first.spacegroup_number,
            record.number.g0() as usize,
            "{}: parent space-group number",
            record.identifier
        );
        assert!(
            (1..=530).contains(&first.hall_number),
            "{}: invalid Hall number {}",
            record.identifier,
            first.hall_number
        );
        assert_eq!(
            get_spacegroup_type(first.hall_number).number,
            first.spacegroup_number,
            "{}: Hall/number inconsistency",
            record.identifier
        );
        halls.insert(first.hall_number);

        let determinant = mat_get_determinant_d3(&first.transformation_matrix);
        assert!(determinant.is_finite(), "{}", record.identifier);
        assert!(
            (determinant - determinant.round()).abs() < 1e-6,
            "{}: non-integral cell index {determinant}",
            record.identifier
        );
        let index = determinant.round() as i32;
        assert_ne!(index, 0, "{}: singular standardization", record.identifier);
        assert!(
            first
                .transformation_matrix
                .iter()
                .flatten()
                .all(|value| value.is_finite()),
            "{}: non-finite transformation",
            record.identifier
        );
        *determinant_histogram.entry(index).or_default() += 1;

        let transformed = transform_operations(record.operations, first, 1e-5)
            .unwrap_or_else(|error| panic!("{}: transform failed: {error}", record.identifier));
        assert_eq!(transformed.len(), record.operations.len());
        for (input, output) in record.operations.iter().zip(&transformed) {
            assert_eq!(input.channel, output.channel);
            assert_eq!(
                mat_get_determinant_i3(&output.rotation).abs(),
                1,
                "{}: transformed rotation is not unimodular",
                record.identifier
            );
            for value in output.translation {
                assert!(
                    value.is_finite(),
                    "{}: non-finite translation",
                    record.identifier
                );
                assert!(
                    (-1e-9..1.0 + 1e-9).contains(&value),
                    "{}: translation {value} outside [0, 1)",
                    record.identifier
                );
            }
        }

        // A standardization with cell index d maps every target spatial
        // operation onto exactly d input operations.  This is independent
        // completeness of the collapse.
        let unique = dedupe_spatial(transformed.clone()).len();
        assert_eq!(
            unique,
            record.operations.len() / index.unsigned_abs() as usize,
            "{}: unique spatial operations after standardization",
            record.identifier
        );

        let mut signature: Vec<(SpatialKey, i8)> = transformed
            .iter()
            .map(|operation| (spatial_key(operation), channel_i8(operation.channel)))
            .collect();
        signature.sort_unstable();
        *signature_groups.entry(signature).or_default() += 1;

        if index.unsigned_abs() > 1 {
            collapsed += 1;
            *collapsed_types
                .entry((record.basis, record.group_type))
                .or_default() += 1;
            assert!(
                has_channel_conflict(&transformed),
                "{}: a collapse must expose the merged channel labels",
                record.identifier
            );
        }
        if has_channel_conflict(&transformed) {
            conflicting += 1;
        }
    }

    eprintln!(
        "standardization: {total} records, {} distinct Hall settings, determinant histogram {:?}, \
         {collapsed} collapsing, {conflicting} with channel conflicts",
        halls.len(),
        determinant_histogram
    );
    assert!(halls.len() >= 200, "unexpectedly narrow Hall coverage");
    // Pinned S1 limitation: the spatial projection is smaller than the
    // magnetic cell exactly for the anti-translation records.  All of them
    // expose channel conflicts after collapse.  S2 must not treat the
    // deduplicated spatial signature as a valid quotient signature.
    let distinct_signatures = signature_groups.len();
    let records_in_collision_groups: usize =
        signature_groups.values().filter(|count| **count > 1).sum();
    eprintln!(
        "lifted standard signatures: {distinct_signatures} distinct, \
         {records_in_collision_groups} records in collision groups; collapsed types {collapsed_types:?}"
    );
    assert_eq!(collapsed, 329, "unexpected collapse count");
    assert_eq!(conflicting, collapsed, "collapse without channel conflict");
    assert_eq!(
        collapsed_types,
        BTreeMap::from([(("L0", "typeII"), 329)]),
        "the spatial projection is smaller only for the anti-translation records"
    );
    // Characterization of the S2 blocker: keeping the duplicate operations and
    // the channels is still not injective because the spatial projection has
    // already forgotten how the channels were attached to the collapsed
    // translations.
    assert_eq!(distinct_signatures, 1_248, "unexpected signature count");
    assert_eq!(
        records_in_collision_groups, 273,
        "unexpected number of records in collision groups"
    );
}

#[test]
fn supercell_cell_reduction_recovers_type_i_records() {
    // (record, diagonal supercell, expected input multiplicity)
    let cases: [(&str, [i32; 3], usize); 5] = [
        ("1.1.1.1.L", [2, 2, 2], 8),
        ("47.47.1.1.L", [2, 2, 2], 8),
        ("47.47.1.1.L", [2, 1, 1], 2),
        ("146.146.1.1.L", [2, 2, 2], 8),
        ("221.221.1.1.L", [2, 2, 2], 8),
    ];
    for (identifier, supercell, multiplicity) in cases {
        let record = record(identifier);
        assert_eq!(record.group_type, "typeI", "{identifier}");
        assert!(
            record
                .operations
                .iter()
                .all(|operation| operation.channel == CollinearAction::Preserve),
            "{identifier}: supercell construction assumes a channel-preserving lattice"
        );
        let lattice = invariant_lattice(record);
        let (input_lattice, input_ops) = build_supercell(record, supercell, &lattice);
        assert_eq!(input_ops.len(), record.operations.len() * multiplicity);
        let transform =
            standardization_transform(&input_lattice, &input_ops, 1e-5).unwrap_or_else(|error| {
                panic!("{identifier}: supercell standardization failed: {error}")
            });
        let index = mat_get_determinant_d3(&transform.transformation_matrix).round();
        assert!(
            (index - f64::from(multiplicity as i32)).abs() < 1e-6,
            "{identifier}: expected cell index {multiplicity}, got {index}"
        );
        let transformed =
            transform_operations(&input_ops, transform, 1e-5).expect("supercell transform");
        assert_eq!(transformed.len(), input_ops.len());
        assert!(!has_channel_conflict(&transformed), "{identifier}");
        let deduped = dedupe_spatial(transformed);
        assert_eq!(deduped.len(), record.operations.len(), "{identifier}");
        assert_same_operation_multiset(
            &deduped,
            record.operations,
            &format!("{identifier}: supercell collapse must recover the record cell"),
        );
    }
}

#[test]
fn spatial_standardization_collapses_anti_translation_cells() {
    // (record, input operations, unique spatial operations, Swap operations)
    let cases: [(&str, usize, usize, usize); 2] =
        [("47.47.2.1.L", 16, 8, 8), ("221.225.2.1.L", 384, 48, 192)];
    for (identifier, expected_input, expected_unique, expected_swaps) in cases {
        let record = record(identifier);
        assert_eq!(record.group_type, "typeII", "{identifier}");
        assert_eq!(record.basis, "L0", "{identifier}");
        let (transform, transformed) = record_standard(record);
        let index = mat_get_determinant_d3(&transform.transformation_matrix).round();
        assert!(index > 1.0, "{identifier}: expected a collapsing map");
        assert_eq!(transformed.len(), expected_input);
        assert_eq!(count_swaps(&transformed), expected_swaps);
        assert!(has_channel_conflict(&transformed), "{identifier}");
        let deduped = dedupe_spatial(transformed);
        assert_eq!(deduped.len(), expected_unique);
        // A naive dedupe silently keeps one representative per spatial part
        // and therefore loses every anti-translation.
        assert_eq!(count_swaps(&deduped), 0, "{identifier}");
    }

    // Distinct pinned records become indistinguishable.  221.225 has an
    // m-type spin translation where 221.226 has a c-type one; 47.65 has a
    // C_a setting where 47.67 has C_e.  Both pairs differ in the stored
    // signatures but collide after the spatial-projection standardization.
    for (first_id, second_id) in [
        ("221.225.2.1.L", "221.226.2.1.L"),
        ("47.65.2.1.L", "47.67.2.1.L"),
    ] {
        let first = record(first_id);
        let second = record(second_id);
        assert_ne!(first.number, second.number);
        assert!(
            first
                .operations
                .iter()
                .any(|operation| !contains_operation(second.operations, operation)),
            "{first_id}/{second_id}: records are not distinct in the stored frame"
        );
        let (_, first_standard) = record_standard(first);
        let (_, second_standard) = record_standard(second);
        assert_same_operation_multiset(
            &first_standard,
            &second_standard,
            &format!("{first_id} vs {second_id}: distinct records must not collide"),
        );
    }
}

#[test]
fn transformed_signatures_obey_the_group_law() {
    for identifier in [
        "1.1.1.1.L",
        "47.47.1.1.L",
        "47.47.2.1.L",
        "146.146.1.1.L",
        "221.221.1.1.L",
        "221.225.2.1.L",
    ] {
        let record = record(identifier);
        let (_, transformed) = record_standard(record);
        // Bound the quadratic sample for the largest record; the smaller
        // records are checked exhaustively.
        let stride = (transformed.len() / 19).max(1);
        let (checks, failures) = check_group_law(&transformed, stride);
        assert!(checks > 0, "{identifier}");
        assert_eq!(
            failures, 0,
            "{identifier}: transformed signature violates the group law"
        );
    }
}

#[test]
fn invalid_inputs_fail_closed() {
    let record = record("221.221.1.1.L");
    let lattice = invariant_lattice(record);
    assert!(matches!(
        standardization_transform(&lattice, &[], 1e-5),
        Err(StandardizationError::Empty)
    ));

    let identity_op = SpinSpaceGroupOperation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        channel: CollinearAction::Preserve,
    };
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut operation = identity_op;
        operation.translation[0] = bad;
        assert!(
            standardization_transform(&lattice, &[operation], 1e-5).is_err(),
            "non-finite translation {bad} must fail closed"
        );
    }
    let mut nan_record = record.operations.to_vec();
    nan_record[0].translation[1] = f64::NAN;
    assert!(standardization_transform(&lattice, &nan_record, 1e-5).is_err());

    let singular_lattice: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]];
    assert!(standardization_transform(&singular_lattice, record.operations, 1e-5).is_err());

    let bogus_rotation = SpinSpaceGroupOperation {
        rotation: [[2, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        channel: CollinearAction::Preserve,
    };
    assert!(standardization_transform(&lattice, &[bogus_rotation], 1e-5).is_err());

    // Invalid symprec values reach the ordinary space-group search and are
    // rejected rather than producing a guessed setting.
    for symprec in [f64::NAN, f64::INFINITY, 0.0, -1.0] {
        assert!(
            standardization_transform(&lattice, record.operations, symprec).is_err(),
            "symprec {symprec} must fail closed"
        );
    }

    let singular_transform = StandardizationTransform {
        hall_number: 1,
        spacegroup_number: 1,
        transformation_matrix: singular_lattice,
        origin_shift: [0.0; 3],
    };
    assert!(transform_operations(record.operations, singular_transform, 1e-5).is_err());

    // `transform_operations` is a pure per-operation transformer; it does not
    // re-validate translations.  This is a caller-side boundary: the public
    // identification layer rejects non-finite translations before matching.
    let transform = record_transform(record, 1e-5).expect("valid transform");
    let mut nan_input = record.operations.to_vec();
    nan_input[0].translation[2] = f64::NAN;
    let propagated = transform_operations(&nan_input, transform, 1e-5).expect("pure transform");
    assert_eq!(propagated.len(), nan_input.len());
    assert!(
        propagated[0].translation.iter().any(|value| value.is_nan()),
        "non-finite input is propagated visibly rather than silently snapped"
    );
}

#[test]
fn operation_order_does_not_change_the_standard_signature() {
    // The returned affine map is not a function of the unordered operation
    // set: the ordinary space-group search may choose a different, point-group
    // equivalent standard orientation/origin.  The *standard signature* is
    // nevertheless invariant, which is what a signature comparison consumes.
    let order_dependent = record("76.4.1.1.L");
    let lattice = invariant_lattice(order_dependent);
    let (base_transform, base_standard) = record_standard(order_dependent);
    let mut reversed = order_dependent.operations.to_vec();
    reversed.reverse();
    let reversed_transform =
        standardization_transform(&lattice, &reversed, 1e-5).expect("reversed transform");
    assert_eq!(
        reversed_transform.hall_number, base_transform.hall_number,
        "76.4.1.1.L: Hall number must not depend on operation order"
    );
    assert!(
        reversed_transform.transformation_matrix != base_transform.transformation_matrix
            || reversed_transform.origin_shift != base_transform.origin_shift,
        "76.4.1.1.L: the chosen standard gauge is expected to differ under reversal"
    );
    let reversed_standard =
        transform_operations(&reversed, reversed_transform, 1e-5).expect("reversed ops");
    assert_same_operation_multiset(
        &reversed_standard,
        &base_standard,
        "76.4.1.1.L: operation order must not change the standard signature",
    );

    // Duplicating operations is removed by the (rotation, translation) dedupe
    // before the ordinary search, so the map must agree bit for bit.
    for (index, record) in collinear_spin_space_groups().enumerate().step_by(20) {
        let lattice = invariant_lattice(record);
        let base = standardization_transform(&lattice, record.operations, 1e-5)
            .unwrap_or_else(|error| panic!("record {index} ({}): {error}", record.identifier));
        let mut duplicated = Vec::with_capacity(record.operations.len() * 2);
        for operation in record.operations {
            duplicated.push(*operation);
            duplicated.push(*operation);
        }
        let duplicated_transform = standardization_transform(&lattice, &duplicated, 1e-5)
            .unwrap_or_else(|error| {
                panic!(
                    "record {index} ({}): duplicated: {error}",
                    record.identifier
                )
            });
        assert_eq!(base.hall_number, duplicated_transform.hall_number);
        assert_eq!(
            base.spacegroup_number,
            duplicated_transform.spacegroup_number
        );
        assert_eq!(
            base.transformation_matrix,
            duplicated_transform.transformation_matrix
        );
        assert_eq!(base.origin_shift, duplicated_transform.origin_shift);
    }
}

#[test]
fn residual_spatial_gauge_can_change_the_channel_pattern() {
    // A pure origin shift of the input can leave the spatial standard
    // signature unchanged while relabelling the channels through the residual
    // origin normalizer of the ordinary space group.  82.81.2.1.L is a
    // concrete pinned witness: the same spatial transform produces the same
    // spatial operations but a different channel assignment.
    let record = record("82.81.2.1.L");
    let lattice = invariant_lattice(record);
    let (base_transform, base_standard) = record_standard(record);
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let shift = [0.125, 0.25, 0.375];
    let (input_lattice, input_ops) = build_input_frame(record, &identity, &shift, &lattice);
    let transform = standardization_transform(&input_lattice, &input_ops, 1e-5)
        .expect("shifted standardization");
    assert_eq!(transform.hall_number, base_transform.hall_number);
    assert_eq!(
        transform.transformation_matrix, base_transform.transformation_matrix,
        "82.81.2.1.L: the spatial basis choice should agree"
    );
    assert_ne!(
        transform.origin_shift, base_transform.origin_shift,
        "82.81.2.1.L: the origin gauge is expected to differ"
    );
    let transformed = transform_operations(&input_ops, transform, 1e-5).expect("transform");
    assert_eq!(
        sorted_spatial_multiset(&transformed),
        sorted_spatial_multiset(&base_standard),
        "82.81.2.1.L: the spatial signature must be unchanged"
    );
    assert_ne!(
        sorted_channel_multiset(&transformed),
        sorted_channel_multiset(&base_standard),
        "82.81.2.1.L: the residual origin normalizer changes the channel pattern"
    );
}

#[test]
fn primitive_cell_input_is_not_expanded_to_the_conventional_cell() {
    // R3m (146) has nine operations in the hexagonal conventional cell:
    // three rotations times the two R-centering translations plus the
    // identity translation.  In the rhombohedral primitive cell the centering
    // vectors are lattice translations, so the primitive signature has three
    // operations.  The standardization maps it into the conventional frame
    // with determinant 1/3, but `transform_operations` does not generate the
    // missing two centering cosets.  S2 must expand by the target Hall
    // centering (or compare in the primitive cell) for this input class.
    let record = record("146.146.1.1.L");
    let lattice = invariant_lattice(record);
    let primitive_to_hex: Mat3 = [
        [2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0],
        [1.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0],
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
    ];
    let (input_lattice, input_ops) =
        build_input_frame(record, &primitive_to_hex, &[0.0; 3], &lattice);
    let unique = dedupe_spatial(input_ops);
    assert_eq!(
        unique.len(),
        3,
        "the primitive-cell signature has one operation per rotation"
    );
    let transform = standardization_transform(&input_lattice, &unique, 1e-5)
        .expect("primitive-cell standardization");
    assert_eq!(transform.spacegroup_number, record.number.g0() as usize);
    let determinant = mat_get_determinant_d3(&transform.transformation_matrix);
    assert!(
        (determinant - 1.0 / 3.0).abs() < 1e-9,
        "expected a 1/3 cell index, got {determinant}"
    );
    let transformed =
        transform_operations(&unique, transform, 1e-5).expect("primitive-cell transform");
    assert_eq!(transformed.len(), 3);
    // The map recovers exactly the zero-translation coset of the conventional
    // record ...
    let zero_translation: Vec<_> = record
        .operations
        .iter()
        .copied()
        .filter(|operation| close_translation(&operation.translation, &[0.0; 3], 1e-9))
        .collect();
    assert_same_operation_multiset(
        &transformed,
        &zero_translation,
        "primitive signature maps to the zero-translation coset",
    );
    // ... and not the full conventional-cell record.
    assert_eq!(transformed.len() * 3, record.operations.len());
    let (_, conventional) = record_standard(record);
    assert_eq!(conventional.len(), record.operations.len());
    assert_ne!(transformed.len(), conventional.len());
}
