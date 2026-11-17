//! Final independent acceptance tests (S4) for general-cell collinear
//! spin-space-group identification.
//!
//! These tests are written from scratch by the final reviewer and use **only
//! the default public API**.  The migration/test-only surface behind
//! `--features test-utils` is deliberately not called here; the feature gate
//! itself is checked at the source level and separately at the compiled
//! artifact level in the review report.
//!
//! The suite covers the acceptance matrix requested for the general-cell API:
//!
//! * standard and genuinely non-standard (sheared / origin-shifted / mirrored)
//!   descriptions, including a non-symmorphic record;
//! * 2x2x2 and 2x2x1 supercells;
//! * bcc/fcc conventional and primitive cells;
//! * the type-II bcc antiferromagnet in a conventional cell, plus a primitive
//!   description that is documented as a possible `NoExactMatch`/`Ambiguous`
//!   refusal;
//! * caller tolerance propagation, the exact accepted upper bound, and
//!   invalid tolerance values;
//! * negative controls (singular cell, mismatched group/crystal, non-finite
//!   group data) that assert no wrong record is ever returned;
//! * the exact documented example, deterministic repeated calls, global spin
//!   rotation and atom relabelling;
//! * an independent audit that the tolerance cap cannot merge distinct
//!   operations of the pinned database records;
//! * a source-level guard that the standard-cell/raw-signature API is not in
//!   the default public surface.
//!
//! Expected identifiers are the pinned `G0.L0.k_index.map_index.L` numbers
//! established by the database and by the fact that a unimodular integer basis
//! change plus an origin shift is a pure re-description of the same crystal.

use std::collections::BTreeMap;
use std::ptr;

use cryspglib::Crystal;
use cryspglib::spin_group::database::{
    collinear_spin_space_group_by_identifier, collinear_spin_space_groups,
};
use cryspglib::spin_group::{
    CollinearAction, CollinearMoments, CollinearSpinGroup, CollinearSsgIdentification,
    DEFAULT_COLLINEAR_IDENTIFICATION_TOLERANCE, MAX_COLLINEAR_IDENTIFICATION_TOLERANCE,
    SpinOperation, SpinSpaceGroupIdentificationError, SpinTolerances, detect_collinear_spin_group,
    identify_collinear_spin_space_group, identify_collinear_spin_space_group_with_tolerance,
    validate_collinear_spin_group,
};

type Mat3 = [[f64; 3]; 3];
type Vec3 = [f64; 3];
type Mat3I = [[i32; 3]; 3];

const CUBIC: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const ORTHORHOMBIC: Mat3 = [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]];
/// Primitive vectors of the bcc lattice (reviewer convention, rows = vectors).
const BCC_PRIMITIVE: Mat3 = [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]];
/// Primitive vectors of the fcc lattice (reviewer convention, rows = vectors).
const FCC_PRIMITIVE: Mat3 = [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];

// ---------------------------------------------------------------------------
// Independent small linear algebra and fixture construction
// ---------------------------------------------------------------------------

fn determinant(matrix: &Mat3) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}

fn multiply(left: &Mat3, right: &Mat3) -> Mat3 {
    let mut product = [[0.0; 3]; 3];
    for (row, product_row) in product.iter_mut().enumerate() {
        for (column, value) in product_row.iter_mut().enumerate() {
            *value = (0..3)
                .map(|inner| left[row][inner] * right[inner][column])
                .sum();
        }
    }
    product
}

fn multiply_vector(matrix: &Mat3, vector: &Vec3) -> Vec3 {
    [
        matrix[0][0] * vector[0] + matrix[0][1] * vector[1] + matrix[0][2] * vector[2],
        matrix[1][0] * vector[0] + matrix[1][1] * vector[1] + matrix[1][2] * vector[2],
        matrix[2][0] * vector[0] + matrix[2][1] * vector[1] + matrix[2][2] * vector[2],
    ]
}

/// Cofactor inverse; the callers only use unimodular integer bases, but the
/// formula is the general 3x3 inverse.
fn inverse(matrix: &Mat3) -> Mat3 {
    let determinant = determinant(matrix);
    assert!(
        determinant.abs() > 1e-12,
        "fixture basis must be invertible, det = {determinant}"
    );
    [
        [
            (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) / determinant,
            (matrix[0][2] * matrix[2][1] - matrix[0][1] * matrix[2][2]) / determinant,
            (matrix[0][1] * matrix[1][2] - matrix[0][2] * matrix[1][1]) / determinant,
        ],
        [
            (matrix[1][2] * matrix[2][0] - matrix[1][0] * matrix[2][2]) / determinant,
            (matrix[0][0] * matrix[2][2] - matrix[0][2] * matrix[2][0]) / determinant,
            (matrix[0][2] * matrix[1][0] - matrix[0][0] * matrix[1][2]) / determinant,
        ],
        [
            (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]) / determinant,
            (matrix[0][1] * matrix[2][0] - matrix[0][0] * matrix[2][1]) / determinant,
            (matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]) / determinant,
        ],
    ]
}

fn build(lattice: Mat3, positions: Vec<Vec3>, types: Vec<i32>, moments: Vec<Vec3>) -> Crystal {
    Crystal::new(lattice, positions, types)
        .expect("fixture crystal")
        .with_magnetic(moments)
        .expect("fixture moments")
}

fn detect_vectors(crystal: &Crystal, moments: &[[f64; 3]]) -> CollinearSpinGroup {
    detect_collinear_spin_group(
        crystal,
        CollinearMoments::Vectors(moments),
        SpinTolerances::default(),
    )
    .expect("collinear detection on a valid fixture")
}

fn detect_signed(crystal: &Crystal, moments: &[f64]) -> CollinearSpinGroup {
    detect_collinear_spin_group(
        crystal,
        CollinearMoments::Signed(moments),
        SpinTolerances::default(),
    )
    .expect("signed collinear detection on a valid fixture")
}

fn identify(
    crystal: &Crystal,
    group: &CollinearSpinGroup,
) -> Result<CollinearSsgIdentification, SpinSpaceGroupIdentificationError> {
    identify_collinear_spin_space_group(crystal, group)
}

fn assert_identifies(crystal: &Crystal, moments: &[[f64; 3]], expected: &str) {
    let group = detect_vectors(crystal, moments);
    match identify(crystal, &group) {
        Ok(identification) => assert_eq!(identification.identifier(), expected),
        Err(error) => panic!("expected {expected}, got error {error:?}"),
    }
}

/// Re-describe a crystal in the cell `L_new = L_old * T` with the origin moved
/// by `shift` in old fractional coordinates:
///
/// ```text
/// x_old = T x_new + shift   =>   x_new = T^{-1} (x_old - shift)
/// ```
///
/// `T` is integer and unimodular, so this is a pure re-description.  The
/// Cartesian frame and the moments are unchanged.
fn redescribe(crystal: &Crystal, basis: [[i32; 3]; 3], shift: Vec3) -> Crystal {
    let basis_f = basis.map(|row| row.map(f64::from));
    let inverse = inverse(&basis_f);
    let lattice = multiply(&crystal.lattice(), &basis_f);
    let positions: Vec<Vec3> = crystal
        .positions()
        .iter()
        .map(|position| {
            let relative = [
                position[0] - shift[0],
                position[1] - shift[1],
                position[2] - shift[2],
            ];
            multiply_vector(&inverse, &relative).map(|value| value.rem_euclid(1.0))
        })
        .collect();
    let mut redescribed =
        Crystal::new(lattice, positions, crystal.types().to_vec()).expect("redescribed crystal");
    if let Some(moments) = crystal.moments() {
        redescribed = redescribed
            .with_magnetic(moments.to_vec())
            .expect("redescribed moments");
    }
    redescribed
}

// ---------------------------------------------------------------------------
// Fixtures
// ---------------------------------------------------------------------------

/// Simple-cubic ferromagnet with a single Fe atom.
fn cubic_ferromagnet() -> Crystal {
    build(
        CUBIC,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    )
}

/// Simple-cubic ferromagnet with the atom at a non-special position.
fn cubic_ferromagnet_shifted() -> Crystal {
    build(
        CUBIC,
        vec![[0.125, 0.25, 0.5]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    )
}

/// Orthorhombic type-II antiferromagnet with a non-special origin.
fn orthorhombic_antiferromagnet() -> Crystal {
    build(
        ORTHORHOMBIC,
        vec![[0.125, 0.25, 0.375], [0.625, 0.25, 0.375]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    )
}

/// C4 altermagnet on a non-symmorphic record, with a non-magnetic marker.
fn c4_altermagnet() -> Crystal {
    build(
        CUBIC,
        vec![[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.0]],
        vec![26, 26, 8],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0], [0.0, 0.0, 0.0]],
    )
}

/// bcc ferromagnet in the conventional cubic cell.
fn bcc_ferromagnet_conventional() -> Crystal {
    build(
        CUBIC,
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
    )
}

/// bcc ferromagnet in a primitive cell.
fn bcc_ferromagnet_primitive() -> Crystal {
    build(
        BCC_PRIMITIVE,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    )
}

/// fcc ferromagnet in the conventional cubic cell.
fn fcc_ferromagnet_conventional() -> Crystal {
    build(
        CUBIC,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
        ],
        vec![26; 4],
        vec![[0.0, 0.0, 2.0]; 4],
    )
}

/// fcc ferromagnet in a primitive cell.
fn fcc_ferromagnet_primitive() -> Crystal {
    build(
        FCC_PRIMITIVE,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    )
}

/// bcc type-II antiferromagnet in the conventional cell.
fn bcc_antiferromagnet_conventional() -> Crystal {
    build(
        CUBIC,
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    )
}

// ---------------------------------------------------------------------------
// Standard and non-standard descriptions
// ---------------------------------------------------------------------------

#[test]
fn standard_cells_identify_to_the_pinned_records() {
    assert_identifies(&cubic_ferromagnet(), &[[0.0, 0.0, 2.0]], "221.221.1.1.L");
    assert_identifies(
        &cubic_ferromagnet_shifted(),
        &[[0.0, 0.0, 2.0]],
        "221.221.1.1.L",
    );
    assert_identifies(
        &orthorhombic_antiferromagnet(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "47.47.2.1.L",
    );
    assert_identifies(
        &c4_altermagnet(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0], [0.0, 0.0, 0.0]],
        "123.47.1.1.L",
    );
}

#[test]
fn sheared_and_origin_shifted_cells_keep_the_number() {
    // A unimodular shear of the orthorhombic description plus a generic origin.
    let sheared = redescribe(
        &orthorhombic_antiferromagnet(),
        [[1, 0, 1], [0, 1, 0], [0, 0, 1]],
        [0.31, 0.17, 0.43],
    );
    assert_identifies(
        &sheared,
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "47.47.2.1.L",
    );

    // A 90-degree (proper) basis rotation of the non-symmorphic altermagnet
    // plus an origin that is not a special position of the record.
    let rotated = redescribe(
        &c4_altermagnet(),
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
        [0.25, 0.125, 0.375],
    );
    assert_identifies(
        &rotated,
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0], [0.0, 0.0, 0.0]],
        "123.47.1.1.L",
    );

    // An improper (det = -1) unimodular re-description is still a pure change
    // of description of the same crystal: a mirror of the cell basis and a
    // generic origin must not change the number.
    let mirrored = redescribe(
        &orthorhombic_antiferromagnet(),
        [[-1, 0, 0], [0, 1, 0], [0, 1, 1]],
        [0.22, 0.09, 0.37],
    );
    assert_identifies(
        &mirrored,
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "47.47.2.1.L",
    );
}

#[test]
fn near_degenerate_cubic_cell_within_standardization_symprec() {
    // The lattice is cubic only within the fixed 1e-5 standardization symprec.
    // A 2e-6 distortion is below that and must still resolve the cubic record;
    // this is a numerical control, not a claim about larger distortions.
    let nearly_cubic = build(
        [[1.0, 0.0, 0.0], [0.0, 1.0 + 2.0e-6, 0.0], [0.0, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    );
    assert_identifies(&nearly_cubic, &[[0.0, 0.0, 2.0]], "221.221.1.1.L");
}

// ---------------------------------------------------------------------------
// Supercells
// ---------------------------------------------------------------------------

#[test]
fn two_by_two_by_two_supercell_identifies_as_the_magnetic_cell() {
    let mut positions = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                positions.push([0.5 * f64::from(i), 0.5 * f64::from(j), 0.5 * f64::from(k)]);
            }
        }
    }
    let moments = vec![[0.0, 0.0, 2.0]; positions.len()];
    let crystal = build(
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
        positions,
        vec![26; 8],
        moments.clone(),
    );
    assert_identifies(&crystal, &moments, "221.221.1.1.L");

    // The same supercell in a sheared description with an origin shift.
    let sheared_supercell =
        redescribe(&crystal, [[1, 1, 0], [0, 1, 0], [0, 0, 1]], [0.1, 0.2, 0.3]);
    assert_identifies(&sheared_supercell, &moments, "221.221.1.1.L");
}

#[test]
fn two_by_two_by_one_supercell_of_the_type_ii_antiferromagnet() {
    // Orthorhombic AFM in a 2a x 2b x c supercell.  The original magnetic
    // atoms sit at (1/8, 1/4, 3/8) and (5/8, 1/4, 3/8) of the doubled cell.
    let mut positions = Vec::new();
    let mut moments = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            positions.push([
                0.0625 + 0.5 * f64::from(i),
                0.125 + 0.5 * f64::from(j),
                0.375,
            ]);
            moments.push([0.0, 0.0, 2.0]);
            positions.push([
                0.3125 + 0.5 * f64::from(i),
                0.125 + 0.5 * f64::from(j),
                0.375,
            ]);
            moments.push([0.0, 0.0, -2.0]);
        }
    }
    let crystal = build(
        [[4.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 4.0]],
        positions,
        vec![26; 8],
        moments.clone(),
    );
    assert_identifies(&crystal, &moments, "47.47.2.1.L");
}

#[test]
fn transverse_anti_translation_supercell_fails_closed_or_identifies() {
    // The documented S2 residual is a transverse (1 x 2 x 1) supercell of the
    // type-II bcc/orthorhombic records.  The contract permits an explicit
    // NoExactMatch/Ambiguous refusal here; a wrong record is not acceptable.
    let crystal = build(
        [[2.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 4.0]],
        vec![
            [0.125, 0.125, 0.375],
            [0.625, 0.125, 0.375],
            [0.125, 0.625, 0.375],
            [0.625, 0.625, 0.375],
        ],
        vec![26; 4],
        vec![
            [0.0, 0.0, 2.0],
            [0.0, 0.0, -2.0],
            [0.0, 0.0, 2.0],
            [0.0, 0.0, -2.0],
        ],
    );
    let moments = [
        [0.0, 0.0, 2.0],
        [0.0, 0.0, -2.0],
        [0.0, 0.0, 2.0],
        [0.0, 0.0, -2.0],
    ];
    let group = detect_vectors(&crystal, &moments);
    let result = identify(&crystal, &group);
    eprintln!("transverse type-II supercell result: {result:?}");
    match result {
        Ok(identification) => assert_eq!(identification.identifier(), "47.47.2.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::Ambiguous { .. }) => {}
        Err(error) => panic!("unexpected transverse-supercell error: {error:?}"),
    }
}

// ---------------------------------------------------------------------------
// Centred lattices and the type-II bcc antiferromagnet
// ---------------------------------------------------------------------------

#[test]
fn bcc_and_fcc_ferromagnets_in_conventional_and_primitive_cells() {
    assert_identifies(
        &bcc_ferromagnet_conventional(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
        "229.229.1.1.L",
    );
    assert_identifies(
        &bcc_ferromagnet_primitive(),
        &[[0.0, 0.0, 2.0]],
        "229.229.1.1.L",
    );
    assert_identifies(
        &fcc_ferromagnet_conventional(),
        &[[0.0, 0.0, 2.0]; 4],
        "225.225.1.1.L",
    );
    assert_identifies(
        &fcc_ferromagnet_primitive(),
        &[[0.0, 0.0, 2.0]],
        "225.225.1.1.L",
    );

    // Non-standard descriptions of the primitive centred cells.
    let bcc_primitive_sheared = redescribe(
        &bcc_ferromagnet_primitive(),
        [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
        [0.125, 0.25, 0.375],
    );
    assert_identifies(&bcc_primitive_sheared, &[[0.0, 0.0, 2.0]], "229.229.1.1.L");
    let fcc_primitive_shifted = redescribe(
        &fcc_ferromagnet_primitive(),
        [[1, 0, 0], [0, 1, 0], [0, 1, 1]],
        [0.2, 0.3, 0.4],
    );
    assert_identifies(&fcc_primitive_shifted, &[[0.0, 0.0, 2.0]], "225.225.1.1.L");
}

#[test]
fn bcc_type_ii_antiferromagnet_conventional_and_primitive_description() {
    assert_identifies(
        &bcc_antiferromagnet_conventional(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "229.221.2.1.L",
    );

    // A sheared + origin-shifted re-description of the conventional cell.
    let sheared = redescribe(
        &bcc_antiferromagnet_conventional(),
        [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
        [0.1, 0.2, 0.3],
    );
    assert_identifies(
        &sheared,
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "229.221.2.1.L",
    );

    // The same magnetic structure in a doubled primitively-described cell
    // (2*a2, a1, a3) with the two bcc lattice points at 0 and a2.  The
    // documented contract allows an explicit NoExactMatch/Ambiguous refusal
    // for a primitive description that loses the spin-translation type.
    // Whatever happens, a wrong record is not acceptable.
    let doubled_primitive = build(
        [[1.0, -1.0, 1.0], [-0.5, 0.5, 0.5], [0.5, 0.5, -0.5]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    );
    let group = detect_vectors(&doubled_primitive, &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]]);
    let primitive_result = identify(&doubled_primitive, &group);
    eprintln!("doubled-primitive type-II bcc description: {primitive_result:?}");
    match primitive_result {
        Ok(identification) => assert_eq!(identification.identifier(), "229.221.2.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::Ambiguous { .. }) => {}
        Err(error) => panic!(
            "undocumented primitive-description failure (must be NoExactMatch/Ambiguous): {error:?}"
        ),
    }
}

// ---------------------------------------------------------------------------
// Tolerance contract
// ---------------------------------------------------------------------------

#[test]
fn caller_tolerance_is_used_not_only_validated() {
    let crystal = cubic_ferromagnet();
    let moments = [[0.0, 0.0, 2.0]];
    let group = detect_vectors(&crystal, &moments);

    // A clean signature identifies at the default, at an intermediate value,
    // and exactly at the documented upper bound.
    for tolerance in [
        DEFAULT_COLLINEAR_IDENTIFICATION_TOLERANCE,
        1e-6,
        MAX_COLLINEAR_IDENTIFICATION_TOLERANCE,
    ] {
        let identification =
            identify_collinear_spin_space_group_with_tolerance(&crystal, &group, tolerance)
                .unwrap_or_else(|error| panic!("tolerance {tolerance:e}: {error:?}"));
        assert_eq!(identification.identifier(), "221.221.1.1.L");
    }

    // Rebuild the same full group through the public validator with every
    // fractional translation shifted by 2e-7.  The certificate is still valid
    // at the default position tolerance, but the identification tolerance must
    // actually control the comparison: 1e-8 and 1e-7 refuse, 1e-6 accepts.
    let offset = 2e-7;
    let perturbed_target: Vec<SpinOperation<CollinearAction>> = group
        .operations()
        .iter()
        .map(|operation| SpinOperation {
            rotation: operation.rotation,
            translation: [
                operation.translation[0] + offset,
                operation.translation[1] + offset,
                operation.translation[2] + offset,
            ],
            action: operation.action,
            kind: operation.kind,
        })
        .collect();
    let perturbed = validate_collinear_spin_group(
        &crystal,
        CollinearMoments::Vectors(&moments),
        &perturbed_target,
        SpinTolerances::default(),
    )
    .expect("the 2e-7 translation offset is below the default position tolerance");
    assert!(matches!(
        identify(&crystal, &perturbed),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
    ));
    assert!(matches!(
        identify_collinear_spin_space_group_with_tolerance(&crystal, &perturbed, 1e-7),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
    ));
    assert_eq!(
        identify_collinear_spin_space_group_with_tolerance(&crystal, &perturbed, 1e-6)
            .expect("1e-6 absorbs the 2e-7 offset")
            .identifier(),
        "221.221.1.1.L"
    );
}

#[test]
fn invalid_tolerances_are_rejected_before_matching() {
    let crystal = cubic_ferromagnet();
    let group = detect_vectors(&crystal, &[[0.0, 0.0, 2.0]]);
    let invalid = [
        0.0,
        -0.0,
        -1e-8,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        MAX_COLLINEAR_IDENTIFICATION_TOLERANCE * 2.0,
        0.5,
        f64::MAX,
    ];
    for tolerance in invalid {
        match identify_collinear_spin_space_group_with_tolerance(&crystal, &group, tolerance) {
            Err(SpinSpaceGroupIdentificationError::InvalidTolerance {
                tolerance: reported,
            }) => {
                if tolerance.is_nan() {
                    assert!(reported.is_nan());
                } else {
                    assert_eq!(reported, tolerance);
                }
            }
            other => panic!("tolerance {tolerance:e} must be InvalidTolerance, got {other:?}"),
        }
    }

    // Validation happens before standardization: an invalid tolerance on a
    // singular cell is still reported as InvalidTolerance, not as a
    // StandardizationFailed or a database hit.
    let singular = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        vec![[0.0, 0.0, 0.0]],
        vec![26],
    )
    .expect("crystal construction");
    assert!(matches!(
        identify_collinear_spin_space_group_with_tolerance(&singular, &group, 0.0),
        Err(SpinSpaceGroupIdentificationError::InvalidTolerance { .. })
    ));
}

// ---------------------------------------------------------------------------
// Negative controls: no wrong record
// ---------------------------------------------------------------------------

#[test]
fn negative_controls_never_return_a_wrong_record() {
    let cubic_group = detect_vectors(&cubic_ferromagnet(), &[[0.0, 0.0, 2.0]]);
    let orthorhombic_group = detect_vectors(
        &orthorhombic_antiferromagnet(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    );
    let altermagnet_group = detect_vectors(
        &c4_altermagnet(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0], [0.0, 0.0, 0.0]],
    );

    // A singular cell cannot supply a standardization lattice.  The failure
    // must be typed, never a database record.
    let singular = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        vec![[0.0, 0.0, 0.0]],
        vec![26],
    )
    .expect("crystal construction");
    match identify(&singular, &cubic_group) {
        Err(SpinSpaceGroupIdentificationError::StandardizationFailed { message }) => {
            assert!(
                message.to_lowercase().contains("standardiz"),
                "unexpected StandardizationFailed message: {message}"
            );
        }
        other => panic!("singular cell must fail standardization, got {other:?}"),
    }

    // Mismatched group/crystal pairs.  The API contract says the crystal
    // supplies the standardization lattice and the group signature determines
    // the record; a caller mismatch may therefore return the group's own
    // record or an explicit error, but must never invent an unrelated record.
    let cubic_nonmagnetic =
        Crystal::new(CUBIC, vec![[0.0, 0.0, 0.0]], vec![26]).expect("nonmagnetic cubic crystal");
    match identify(&cubic_nonmagnetic, &orthorhombic_group) {
        Ok(identification) => assert_eq!(identification.identifier(), "47.47.2.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. })
        | Err(SpinSpaceGroupIdentificationError::Ambiguous { .. }) => {}
        Err(error) => panic!("unexpected mismatch error: {error:?}"),
    }

    let orthorhombic_nonmagnetic = Crystal::new(ORTHORHOMBIC, vec![[0.0, 0.0, 0.0]], vec![26])
        .expect("nonmagnetic orthorhombic crystal");
    match identify(&orthorhombic_nonmagnetic, &cubic_group) {
        Ok(identification) => assert_eq!(identification.identifier(), "221.221.1.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. })
        | Err(SpinSpaceGroupIdentificationError::Ambiguous { .. }) => {}
        Err(error) => panic!("unexpected mismatch error: {error:?}"),
    }

    // A non-symmorphic group against a crystal with the same cubic lattice but
    // a different structure must not be silently re-labelled as the simple
    // cubic ferromagnet.
    match identify(&cubic_nonmagnetic, &altermagnet_group) {
        Ok(identification) => assert_eq!(identification.identifier(), "123.47.1.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. })
        | Err(SpinSpaceGroupIdentificationError::Ambiguous { .. }) => {}
        Err(error) => panic!("unexpected mismatch error: {error:?}"),
    }
}

#[test]
fn non_finite_group_data_is_rejected_without_a_record() {
    let crystal = cubic_ferromagnet();
    let moments = [[0.0, 0.0, 2.0]];
    let group = detect_vectors(&crystal, &moments);

    // Corrupt one fractional translation of an otherwise valid target group.
    // The public validator must reject the non-finite data before a
    // CollinearSpinGroup can reach identification.
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut target: Vec<SpinOperation<CollinearAction>> = group
            .operations()
            .iter()
            .map(|operation| SpinOperation {
                rotation: operation.rotation,
                translation: operation.translation,
                action: operation.action,
                kind: operation.kind,
            })
            .collect();
        target[0].translation[0] = bad;
        assert!(
            validate_collinear_spin_group(
                &crystal,
                CollinearMoments::Vectors(&moments),
                &target,
                SpinTolerances::default(),
            )
            .is_err(),
            "non-finite translation {bad} must not produce a valid group certificate"
        );
    }
}

// ---------------------------------------------------------------------------
// Determinism, spin-axis independence and docs
// ---------------------------------------------------------------------------

#[test]
fn repeated_calls_and_result_accessors_are_deterministic() {
    let crystal = orthorhombic_antiferromagnet();
    let moments = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
    let group = detect_vectors(&crystal, &moments);
    let first = identify(&crystal, &group).expect("identification");
    assert_eq!(first.identifier(), "47.47.2.1.L");
    assert_eq!(first.number.to_string(), "47.47.2.1.L");
    assert_eq!(first.number.g0(), 47);
    assert_eq!(first.number.l0(), 47);
    assert_eq!(first.number.k_index(), 2);
    assert_eq!(first.number.map_index(), 1);
    assert_eq!(first.number.letter(), 'L');
    let pinned = collinear_spin_space_group_by_identifier("47.47.2.1.L").expect("pinned record");
    assert!(ptr::eq(first.record, pinned));
    assert_eq!(first.international_symbol(), pinned.international_symbol);

    // The result is Copy and repeated calls are stable and record-identical.
    let copied = first;
    for _ in 0..3 {
        let again = identify(&crystal, &group).expect("deterministic identification");
        assert_eq!(again.identifier(), copied.identifier());
        assert_eq!(again.number, copied.number);
        assert!(ptr::eq(again.record, copied.record));
    }
}

#[test]
fn global_spin_rotation_and_atom_order_do_not_change_the_number() {
    // Signed moments along the caller's axis versus Cartesian moments along x:
    // the collinear quotient has no oriented axis, so both must identify the
    // same record as the z-axis fixture.
    let signed_group = detect_signed(&cubic_ferromagnet(), &[2.0]);
    assert_eq!(
        identify(&cubic_ferromagnet(), &signed_group)
            .expect("signed identification")
            .identifier(),
        "221.221.1.1.L"
    );
    let x_axis = build(
        CUBIC,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[2.0, 0.0, 0.0]],
    );
    assert_identifies(&x_axis, &[[2.0, 0.0, 0.0]], "221.221.1.1.L");

    // Reversing the atom order (and the matching moments) is a pure relabeling.
    let reversed = build(
        ORTHORHOMBIC,
        vec![[0.625, 0.25, 0.375], [0.125, 0.25, 0.375]],
        vec![26, 26],
        vec![[0.0, 0.0, -2.0], [0.0, 0.0, 2.0]],
    );
    assert_identifies(
        &reversed,
        &[[0.0, 0.0, -2.0], [0.0, 0.0, 2.0]],
        "47.47.2.1.L",
    );
}

#[test]
fn documented_example_and_documented_api_text_agree() {
    // The exact fixture printed in `docs/spin-group.md`.
    let crystal = Crystal::new(
        [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .expect("documented fixture crystal")
    .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]])
    .expect("documented fixture moments");
    let group = detect_signed(&crystal, &[2.0, -2.0]);
    let identification = identify_collinear_spin_space_group(&crystal, &group)
        .expect("documented example must identify");
    assert_eq!(identification.identifier(), "47.47.2.1.L");
    assert_eq!(identification.international_symbol(), "P_a1m1m1m∞m1");

    let contract = include_str!("../docs/spin-group.md");
    assert!(contract.contains("identify_collinear_spin_space_group(&crystal, &group)?;"));
    assert!(contract.contains("MAX_COLLINEAR_IDENTIFICATION_TOLERANCE = 1e-2"));
    assert!(contract.contains("DEFAULT_COLLINEAR_IDENTIFICATION_TOLERANCE = 1e-8"));
    assert!(contract.contains("test-utils"));
    assert!(contract.contains("NoExactMatch"));
    assert!(contract.contains("general-cell") || contract.contains("一般胞"));

    let migration = include_str!("../docs/rustb-spin-group-migration.md");
    assert!(migration.contains("identify_collinear_spin_space_group(&crystal, &group)?;"));
    assert!(migration.contains("test-utils"));
    assert!(migration.contains("NoExactMatch"));

    let readme = include_str!("../README.md");
    assert!(readme.contains("general-cell identification"));
    assert!(readme.contains("test-only"));
}

// ---------------------------------------------------------------------------
// Tolerance-cap safety audit
// ---------------------------------------------------------------------------

#[test]
fn tolerance_cap_cannot_merge_distinct_database_operations() {
    fn cyclic_distance(left: f64, right: f64) -> f64 {
        let difference = (left - right).rem_euclid(1.0);
        difference.min(1.0 - difference)
    }
    fn separation(left: &Vec3, right: &Vec3) -> f64 {
        (0..3)
            .map(|axis| cyclic_distance(left[axis], right[axis]))
            .fold(0.0, f64::max)
    }

    let mut minimum = f64::INFINITY;
    let mut witness = String::new();
    for record in collinear_spin_space_groups() {
        // Group the record's operations by spatial rotation; only operations
        // with the same rotation can be merged by the tolerance comparison.
        let mut by_rotation: BTreeMap<Mat3I, Vec<Vec3>> = BTreeMap::new();
        for operation in record.operations {
            by_rotation
                .entry(operation.rotation)
                .or_default()
                .push(operation.translation);
        }
        for (rotation, translations) in &by_rotation {
            for (left_index, left) in translations.iter().enumerate() {
                for right in translations.iter().skip(left_index + 1) {
                    let distance = separation(left, right);
                    if distance > 1e-12 && distance < minimum {
                        minimum = distance;
                        witness = format!(
                            "{} rotation {rotation:?} translations {left:?} vs {right:?}",
                            record.identifier
                        );
                    }
                }
            }
        }
    }
    assert!(
        minimum.is_finite(),
        "expected at least one same-rotation pair in the pinned database"
    );
    eprintln!(
        "minimum same-rotation translation separation in the pinned release: {minimum:e} ({witness})"
    );
    assert!(
        minimum > 3.0 * MAX_COLLINEAR_IDENTIFICATION_TOLERANCE,
        "tolerance cap {MAX_COLLINEAR_IDENTIFICATION_TOLERANCE:e} is too close to the \
         minimum same-rotation separation {minimum:e}"
    );
}

// ---------------------------------------------------------------------------
// Default feature surface guard
// ---------------------------------------------------------------------------

#[test]
fn standard_cell_and_signature_api_is_not_default_public() {
    let module = include_str!("../src/spin_group/mod.rs");
    let default_start = module
        .find("pub use identification::{")
        .expect("default identification re-export");
    let default_end = default_start
        + module[default_start..]
            .find("};")
            .expect("end of default re-export");
    let default_block = &module[default_start..default_end];
    assert!(!default_block.contains("standard_cell"));
    assert!(!default_block.contains("signature"));
    assert!(
        module.contains("#[cfg(feature = \"test-utils\")]\npub use identification::{"),
        "the test-only re-export block must be feature-gated"
    );

    let source = include_str!("../src/spin_group/identification.rs");
    for name in [
        "identify_collinear_standard_cell",
        "identify_collinear_standard_cell_with_tolerance",
        "identify_collinear_signature",
        "identify_collinear_signature_with_tolerance",
    ] {
        let position = source
            .find(&format!("pub fn {name}"))
            .unwrap_or_else(|| panic!("{name} is missing"));
        assert!(
            source[..position]
                .trim_end()
                .ends_with("#[cfg(feature = \"test-utils\")]"),
            "{name} is not feature-gated"
        );
    }
    for name in [
        "identify_collinear_spin_space_group",
        "identify_collinear_spin_space_group_with_tolerance",
    ] {
        let position = source
            .find(&format!("pub fn {name}"))
            .unwrap_or_else(|| panic!("{name} is missing"));
        assert!(
            !source[..position]
                .trim_end()
                .ends_with("#[cfg(feature = \"test-utils\")]"),
            "{name} must be in the default API"
        );
    }

    let manifest = include_str!("../Cargo.toml");
    assert!(manifest.contains("test-utils = []"));
    for gated_test in [
        include_str!("spin_group_identification.rs"),
        include_str!("spin_group_identification_independent.rs"),
        include_str!("spin_group_cutover_independent.rs"),
        include_str!("spin_group_final_acceptance.rs"),
    ] {
        assert_eq!(
            gated_test.lines().next().unwrap_or("").trim(),
            "#![cfg(feature = \"test-utils\")]"
        );
    }
    let general = include_str!("spin_group_general_identification.rs");
    assert!(!general.contains("identify_collinear_standard_cell"));
    assert!(!general.contains("identify_collinear_signature"));
}
