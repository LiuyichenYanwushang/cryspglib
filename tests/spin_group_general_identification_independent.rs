//! Independent review tests for the S3 general-cell collinear spin-space-group
//! identification API.
//!
//! These tests are written by an independent reviewer against commit `1b03579`
//! and its parent `682989b`.  They use only the **default** public API; the
//! `test-utils`-only standard-cell/signature entry points are exercised in a
//! `#[cfg(feature = "test-utils")]` test at the end, because that is precisely
//! the feature contract under review.
//!
//! The fixtures are built from scratch (lattice, fractional positions, types,
//! moments) rather than reusing the implementation's own integration tests.
//! The expected identifiers were obtained independently from the pinned
//! `G0.L0.k_index.map_index.L` database records (the same records used by the
//! S2 review) and, for the frame-change tests, from the fact that a unimodular
//! integer basis change plus an origin shift is a pure re-description of the
//! same crystal and therefore cannot change its spin-space-group number.
//!
//! Regression tests covered here:
//!
//! * standard / sheared / origin-shifted / supercell cells;
//! * bcc and fcc conventional and primitive cells, and the type-II bcc AFM;
//! * an explicit refusal (never a guess) for a description that loses the
//!   spin-translation part of a centred cell, which is one of the documented
//!   S2 residual limitations;
//! * caller tolerance acceptance, rejection, and actual propagation into
//!   fractional-translation matching;
//! * mismatched/nonmagnetic/singular inputs ("no wrong record");
//! * accessors, determinism and the documented example;
//! * static guards that the standard-cell/raw-signature API stays behind
//!   `test-utils` and that the public docs describe the new entry point.

use cryspglib::Crystal;
use cryspglib::spin_group::database::{
    SpinSpaceGroupNumber, collinear_spin_space_group_by_identifier,
};
use cryspglib::spin_group::{
    CollinearAction, CollinearMoments, CollinearSpinGroup, CollinearSsgIdentification,
    SpinOperation, SpinSpaceGroupIdentificationError, SpinTolerances, detect_collinear_spin_group,
    identify_collinear_spin_space_group, identify_collinear_spin_space_group_with_tolerance,
    validate_collinear_spin_group,
};

type Mat3 = [[f64; 3]; 3];
type Vec3 = [f64; 3];

const CUBIC: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const ORTHORHOMBIC: Mat3 = [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]];
/// Primitive vectors of the bcc lattice.
const BCC_PRIMITIVE: Mat3 = [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]];
/// Primitive vectors of the fcc lattice.
const FCC_PRIMITIVE: Mat3 = [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];

// ---------------------------------------------------------------------------
// Fixtures and helpers
// ---------------------------------------------------------------------------

fn crystal(lattice: Mat3, positions: Vec<Vec3>, types: Vec<i32>, moments: Vec<Vec3>) -> Crystal {
    Crystal::new(lattice, positions, types)
        .expect("crystal")
        .with_magnetic(moments)
        .expect("moments")
}

fn detect_vectors(crystal: &Crystal, moments: &[[f64; 3]]) -> CollinearSpinGroup {
    detect_collinear_spin_group(
        crystal,
        CollinearMoments::Vectors(moments),
        SpinTolerances::default(),
    )
    .expect("collinear detection")
}

fn detect_signed(crystal: &Crystal, moments: &[f64]) -> CollinearSpinGroup {
    detect_collinear_spin_group(
        crystal,
        CollinearMoments::Signed(moments),
        SpinTolerances::default(),
    )
    .expect("collinear detection")
}

fn identify(
    crystal: &Crystal,
    group: &CollinearSpinGroup,
) -> Result<CollinearSsgIdentification, SpinSpaceGroupIdentificationError> {
    identify_collinear_spin_space_group(crystal, group)
}

fn assert_identifies(crystal: &Crystal, moments: &[[f64; 3]], expected: &str) {
    let group = detect_vectors(crystal, moments);
    let identification = identify(crystal, &group)
        .unwrap_or_else(|error| panic!("expected {expected}, got error {error:?}"));
    assert_eq!(identification.identifier(), expected);
    assert_eq!(identification.number.to_string(), expected);
}

fn cubic_ferromagnet() -> Crystal {
    crystal(
        CUBIC,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    )
}

/// Two-atom bcc ferromagnet in the conventional cell.
fn bcc_ferromagnet_conventional() -> Crystal {
    crystal(
        CUBIC,
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
    )
}

/// Two-atom bcc antiferromagnet in the conventional cell (type-II/L0 record).
fn bcc_antiferromagnet_conventional() -> Crystal {
    crystal(
        CUBIC,
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    )
}

fn fcc_ferromagnet_conventional() -> Crystal {
    crystal(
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

/// Two-atom orthorhombic antiferromagnet with a non-special origin.
fn orthorhombic_antiferromagnet_shifted() -> Crystal {
    crystal(
        ORTHORHOMBIC,
        vec![[0.125, 0.25, 0.375], [0.625, 0.25, 0.375]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    )
}

const ORTHORHOMBIC_AFM_MOMENTS: [[f64; 3]; 2] = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];

/// C4 altermagnet: two magnetic atoms at (1/2,0,0) and (0,1/2,0) plus a
/// non-magnetic marker.  It identifies to a non-symmorphic record
/// (`123.47.1.1.L`), so it exercises more than the high-symmetry cubic case.
fn c4_altermagnet() -> Crystal {
    crystal(
        CUBIC,
        vec![[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.0]],
        vec![26, 26, 8],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0], [0.0, 0.0, 0.0]],
    )
}

const C4_MOMENTS: [[f64; 3]; 3] = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0], [0.0, 0.0, 0.0]];

fn matrix_product(left: &Mat3, right: &Mat3) -> Mat3 {
    let mut product = [[0.0; 3]; 3];
    for (row_index, product_row) in product.iter_mut().enumerate() {
        for (column_index, product_value) in product_row.iter_mut().enumerate() {
            *product_value = (0..3)
                .map(|inner| left[row_index][inner] * right[inner][column_index])
                .sum();
        }
    }
    product
}

/// Inverse of a unimodular integer basis change.  `det = +-1`, so the
/// adjugate is the exact inverse up to the floating-point division.
fn inverse_unimodular(basis: &[[i32; 3]; 3]) -> Mat3 {
    let a = basis.map(|row| row.map(f64::from));
    let determinant = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    assert!(
        (determinant.abs() - 1.0).abs() < 1e-12,
        "basis change must be unimodular, det = {determinant}"
    );
    [
        [
            (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / determinant,
            (a[0][2] * a[2][1] - a[0][1] * a[2][2]) / determinant,
            (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / determinant,
        ],
        [
            (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / determinant,
            (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / determinant,
            (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / determinant,
        ],
        [
            (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / determinant,
            (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / determinant,
            (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / determinant,
        ],
    ]
}

/// Re-describe the same crystal in the cell `L_new = L_old * T` with the
/// origin moved by `origin_shift` (old fractional coordinates):
///
/// ```text
/// x_old = T x_new + origin_shift   =>   x_new = T^{-1} (x_old - origin_shift)
/// ```
///
/// `T` is integer and unimodular, so this is a pure change of description.
/// Cartesian magnetic moments are unchanged because the Cartesian frame is
/// unchanged.
fn in_new_description(crystal: &Crystal, basis: [[i32; 3]; 3], origin_shift: Vec3) -> Crystal {
    let inverse = inverse_unimodular(&basis);
    let lattice = matrix_product(&crystal.lattice(), &basis.map(|row| row.map(f64::from)));
    let positions: Vec<Vec3> = crystal
        .positions()
        .iter()
        .map(|position| {
            let relative = [
                position[0] - origin_shift[0],
                position[1] - origin_shift[1],
                position[2] - origin_shift[2],
            ];
            [
                (inverse[0][0] * relative[0]
                    + inverse[0][1] * relative[1]
                    + inverse[0][2] * relative[2])
                    .rem_euclid(1.0),
                (inverse[1][0] * relative[0]
                    + inverse[1][1] * relative[1]
                    + inverse[1][2] * relative[2])
                    .rem_euclid(1.0),
                (inverse[2][0] * relative[0]
                    + inverse[2][1] * relative[1]
                    + inverse[2][2] * relative[2])
                    .rem_euclid(1.0),
            ]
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
// Standard and non-standard cells
// ---------------------------------------------------------------------------

#[test]
fn standard_cells_identify_to_the_expected_records() {
    assert_identifies(&cubic_ferromagnet(), &[[0.0, 0.0, 2.0]], "221.221.1.1.L");
    assert_identifies(
        &orthorhombic_antiferromagnet_shifted(),
        &ORTHORHOMBIC_AFM_MOMENTS,
        "47.47.2.1.L",
    );
    assert_identifies(&c4_altermagnet(), &C4_MOMENTS, "123.47.1.1.L");
}

#[test]
fn unimodular_basis_change_and_origin_shift_preserve_the_number() {
    // Shear of the simple-cubic cell plus a non-special origin.
    let sheared_cubic = in_new_description(
        &cubic_ferromagnet(),
        [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
        [0.1, 0.2, 0.3],
    );
    assert_identifies(&sheared_cubic, &[[0.0, 0.0, 2.0]], "221.221.1.1.L");

    // Shear of the orthorhombic cell, which is a genuinely different metric.
    let sheared_orthorhombic = in_new_description(
        &orthorhombic_antiferromagnet_shifted(),
        [[1, 0, 0], [1, 1, 0], [0, 0, 1]],
        [0.0, 0.0, 0.0],
    );
    assert_identifies(
        &sheared_orthorhombic,
        &ORTHORHOMBIC_AFM_MOMENTS,
        "47.47.2.1.L",
    );

    // Type-II bcc AFM: the L0 spin translation must survive the frame change.
    let sheared_bcc_afm = in_new_description(
        &bcc_antiferromagnet_conventional(),
        [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
        [0.1, 0.2, 0.3],
    );
    assert_identifies(
        &sheared_bcc_afm,
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "229.221.2.1.L",
    );

    // A proper 90-degree basis rotation of the C4 altermagnet.
    let rotated_c4 = in_new_description(
        &c4_altermagnet(),
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
        [0.25, 0.125, 0.375],
    );
    assert_identifies(&rotated_c4, &C4_MOMENTS, "123.47.1.1.L");
}

#[test]
fn supercells_collapse_to_the_magnetic_cell() {
    // 2 x 2 x 2 supercell of the simple-cubic ferromagnet.
    let mut positions = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                positions.push([0.5 * f64::from(i), 0.5 * f64::from(j), 0.5 * f64::from(k)]);
            }
        }
    }
    let moments = vec![[0.0, 0.0, 2.0]; positions.len()];
    let cubic_supercell = crystal(
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
        positions,
        vec![26; 8],
        moments.clone(),
    );
    assert_identifies(&cubic_supercell, &moments, "221.221.1.1.L");

    // 2 x 1 x 1 supercell of the orthorhombic type-II antiferromagnet.  The
    // half-lattice spin translation of the L0 cell becomes a quarter-lattice
    // translation of this description, and the signature must still collapse
    // onto the pinned record.
    let supercell = crystal(
        [[4.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
        vec![
            [0.0625, 0.25, 0.375],
            [0.3125, 0.25, 0.375],
            [0.5625, 0.25, 0.375],
            [0.8125, 0.25, 0.375],
        ],
        vec![26; 4],
        vec![
            [0.0, 0.0, 2.0],
            [0.0, 0.0, -2.0],
            [0.0, 0.0, 2.0],
            [0.0, 0.0, -2.0],
        ],
    );
    assert_identifies(
        &supercell,
        &[
            [0.0, 0.0, 2.0],
            [0.0, 0.0, -2.0],
            [0.0, 0.0, 2.0],
            [0.0, 0.0, -2.0],
        ],
        "47.47.2.1.L",
    );
}

#[test]
fn centred_lattices_in_conventional_and_primitive_cells() {
    assert_identifies(
        &bcc_ferromagnet_conventional(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
        "229.229.1.1.L",
    );
    let bcc_primitive = crystal(
        BCC_PRIMITIVE,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    );
    assert_identifies(&bcc_primitive, &[[0.0, 0.0, 2.0]], "229.229.1.1.L");

    assert_identifies(
        &fcc_ferromagnet_conventional(),
        &[[0.0, 0.0, 2.0]; 4],
        "225.225.1.1.L",
    );
    let fcc_primitive = crystal(
        FCC_PRIMITIVE,
        vec![[0.0, 0.0, 0.0]],
        vec![26],
        vec![[0.0, 0.0, 2.0]],
    );
    assert_identifies(&fcc_primitive, &[[0.0, 0.0, 2.0]], "225.225.1.1.L");

    // The type-II bcc AFM in its conventional cell, and the fcc primitive
    // description with an origin shift that is not a special position.
    assert_identifies(
        &bcc_antiferromagnet_conventional(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "229.221.2.1.L",
    );
    let shifted_fcc_primitive = in_new_description(
        &fcc_primitive,
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [0.125, 0.25, 0.375],
    );
    assert_identifies(&shifted_fcc_primitive, &[[0.0, 0.0, 2.0]], "225.225.1.1.L");
}

// ---------------------------------------------------------------------------
// Explicit refusal of an unsupported description
// ---------------------------------------------------------------------------

#[test]
fn descriptions_that_lose_the_spin_translation_are_explicitly_refused() {
    // A legitimate re-description of the bcc type-II antiferromagnet in a
    // doubled primitive cell: the lattice is generated by 2*a1, a2, a3 and
    // the two atoms sit at 0 and a1 (that is, the conventional body centre).
    // Reconstructing the record would require extending the input signature by
    // a *Swap* spin translation, but the documented fallback only lifts
    // spin-preserving record translations.  The contract promises an explicit
    // refusal (never a guessed number) for this documented S2 limitation.
    let doubled_primitive = crystal(
        [[-1.0, 1.0, 1.0], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
        vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
    );
    let group = detect_vectors(&doubled_primitive, &ORTHORHOMBIC_AFM_MOMENTS);
    match identify(&doubled_primitive, &group) {
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::Ambiguous { .. }) => {}
        other => panic!(
            "expected an explicit NoExactMatch/Ambiguous refusal for the \
             unsupported spin-translation description, got {other:?}"
        ),
    }

    // Negative control: the same physical structure in the conventional cell
    // is identified, so the refusal above is about the lost description, not
    // about the magnetic structure itself.
    assert_identifies(
        &bcc_antiferromagnet_conventional(),
        &[[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]],
        "229.221.2.1.L",
    );
}

// ---------------------------------------------------------------------------
// Tolerance semantics
// ---------------------------------------------------------------------------

#[test]
fn caller_tolerance_is_validated_and_actually_used() {
    let ferromagnet = cubic_ferromagnet();
    let moments = [[0.0, 0.0, 2.0]];
    let group = detect_vectors(&ferromagnet, &moments);

    // The clean signature identifies at the default, at an intermediate
    // tolerance, and exactly at the documented upper bound.
    for tolerance in [
        cryspglib::spin_group::DEFAULT_COLLINEAR_IDENTIFICATION_TOLERANCE,
        1e-6,
        cryspglib::spin_group::MAX_COLLINEAR_IDENTIFICATION_TOLERANCE,
    ] {
        let identification =
            identify_collinear_spin_space_group_with_tolerance(&ferromagnet, &group, tolerance)
                .unwrap_or_else(|error| panic!("tolerance {tolerance:e}: {error:?}"));
        assert_eq!(identification.identifier(), "221.221.1.1.L");
    }

    // Rebuild the same full group through the public validator with every
    // fractional translation shifted by 1e-7.  The perturbed certificate is
    // still a valid group, but the default 1e-8 comparison must reject it and
    // a 1e-5 caller tolerance must accept it: the tolerance really reaches the
    // fractional-translation comparison rather than being validated and then
    // ignored.
    let offset = 1e-7;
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
        &ferromagnet,
        CollinearMoments::Vectors(&moments),
        &perturbed_target,
        SpinTolerances::default(),
    )
    .expect("the 1e-7 translation offset is below the default position tolerance");
    assert!(matches!(
        identify(&ferromagnet, &perturbed),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
    ));
    assert!(matches!(
        identify_collinear_spin_space_group_with_tolerance(&ferromagnet, &perturbed, 1e-9),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
    ));
    assert_eq!(
        identify_collinear_spin_space_group_with_tolerance(&ferromagnet, &perturbed, 1e-5)
            .expect("1e-5 absorbs the 1e-7 offset")
            .identifier(),
        "221.221.1.1.L"
    );

    // Invalid tolerances are rejected before any matching happens.
    let invalid = [
        0.0,
        -0.0,
        -1e-8,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        cryspglib::spin_group::MAX_COLLINEAR_IDENTIFICATION_TOLERANCE * 2.0,
        0.5,
        f64::MAX,
    ];
    for tolerance in invalid {
        match identify_collinear_spin_space_group_with_tolerance(&ferromagnet, &group, tolerance) {
            Err(SpinSpaceGroupIdentificationError::InvalidTolerance {
                tolerance: reported,
            }) => {
                if tolerance.is_nan() {
                    assert!(reported.is_nan());
                } else {
                    assert_eq!(reported, tolerance);
                }
            }
            other => panic!("tolerance {tolerance:e} must be rejected, got {other:?}"),
        }
    }
}

// ---------------------------------------------------------------------------
// Mismatched, nonmagnetic and singular inputs
// ---------------------------------------------------------------------------

#[test]
fn mismatched_inputs_never_yield_a_different_record() {
    // The public API documents that it identifies "a detected collinear spin
    // group in its crystal cell".  It does not cross-check that the group was
    // detected from the supplied crystal (only the group signature determines
    // the record), so a caller error must at worst return the group's own
    // record or an explicit error - never a *different* pinned record.
    let cubic_group = detect_vectors(&cubic_ferromagnet(), &[[0.0, 0.0, 2.0]]);
    let orthorhombic_nonmagnetic =
        Crystal::new(ORTHORHOMBIC, vec![[0.0, 0.0, 0.0]], vec![26]).expect("crystal");
    match identify(&orthorhombic_nonmagnetic, &cubic_group) {
        Ok(identification) => assert_eq!(identification.identifier(), "221.221.1.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. }) => {}
        Err(error) => panic!("unexpected mismatch error: {error:?}"),
    }

    let orthorhombic_group = detect_vectors(
        &orthorhombic_antiferromagnet_shifted(),
        &ORTHORHOMBIC_AFM_MOMENTS,
    );
    let cubic_nonmagnetic = Crystal::new(CUBIC, vec![[0.0, 0.0, 0.0]], vec![26]).expect("crystal");
    match identify(&cubic_nonmagnetic, &orthorhombic_group) {
        Ok(identification) => assert_eq!(identification.identifier(), "47.47.2.1.L"),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
        | Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. }) => {}
        Err(error) => panic!("unexpected mismatch error: {error:?}"),
    }

    // A singular cell cannot be standardized; the failure is typed and
    // explicit instead of being mapped to a database record.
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
}

// ---------------------------------------------------------------------------
// Accessors, determinism and the documented example
// ---------------------------------------------------------------------------

#[test]
fn result_accessors_are_stable_and_deterministic() {
    let antiferromagnet = orthorhombic_antiferromagnet_shifted();
    let group = detect_vectors(&antiferromagnet, &ORTHORHOMBIC_AFM_MOMENTS);
    let identification = identify(&antiferromagnet, &group).expect("identification");
    assert_eq!(identification.identifier(), "47.47.2.1.L");
    assert_eq!(identification.number.to_string(), "47.47.2.1.L");
    assert_eq!(identification.number.g0(), 47);
    assert_eq!(identification.number.l0(), 47);
    assert_eq!(identification.number.k_index(), 2);
    assert_eq!(identification.number.map_index(), 1);
    assert_eq!(identification.number.letter(), 'L');
    assert_eq!(
        SpinSpaceGroupNumber::parse("47.47.2.1.L"),
        Some(identification.number)
    );

    let pinned = collinear_spin_space_group_by_identifier("47.47.2.1.L").expect("pinned record");
    assert!(std::ptr::eq(identification.record, pinned));
    assert_eq!(
        identification.international_symbol(),
        pinned.international_symbol
    );

    // The result is Copy and the second call returns the same record.
    let copied = identification;
    let again = identify(&antiferromagnet, &group).expect("identification is deterministic");
    assert_eq!(again.identifier(), copied.identifier());
    assert_eq!(again.number, copied.number);
    assert!(std::ptr::eq(again.record, copied.record));

    // The documented error text is non-empty and identifies the offending
    // tolerance value.
    let error = identify_collinear_spin_space_group_with_tolerance(&antiferromagnet, &group, 0.0)
        .expect_err("zero tolerance is invalid");
    assert!(
        error
            .to_string()
            .contains("invalid identification tolerance")
    );
}

#[test]
fn documented_example_matches_the_public_api() {
    // This is the exact fixture printed in `docs/spin-group.md`; the example
    // must keep compiling and returning the documented number.
    let crystal = Crystal::new(
        [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .expect("crystal")
    .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]])
    .expect("moments");
    let group = detect_signed(&crystal, &[2.0, -2.0]);
    let identification = identify_collinear_spin_space_group(&crystal, &group).expect("identify");
    assert_eq!(identification.identifier(), "47.47.2.1.L");
    assert_eq!(identification.international_symbol(), "P_a1m1m1m∞m1");
}

// ---------------------------------------------------------------------------
// Static feature-gate and documentation guards
// ---------------------------------------------------------------------------

#[test]
fn default_feature_gate_hides_the_standard_cell_and_signature_api() {
    // The default `pub use` block must not re-export the standard-cell matcher
    // or the raw-signature entry points.  These names may only appear in the
    // separate `#[cfg(feature = "test-utils")]` re-export block.
    let module = include_str!("../src/spin_group/mod.rs");
    let default_block_start = module
        .find("pub use identification::{")
        .expect("default identification re-export block");
    let default_block_end = default_block_start
        + module[default_block_start..]
            .find("};")
            .expect("end of default re-export block");
    let default_block = &module[default_block_start..default_block_end];
    assert!(
        !default_block.contains("standard_cell"),
        "default re-export block still exposes the standard-cell matcher"
    );
    assert!(
        !default_block.contains("signature"),
        "default re-export block still exposes the raw-signature entry points"
    );
    assert!(
        module.contains("#[cfg(feature = \"test-utils\")]\npub use identification::{"),
        "the standard-cell/signature re-export must be feature-gated"
    );

    // Each feature-only public definition must carry the exact feature gate.
    let identification = include_str!("../src/spin_group/identification.rs");
    for name in [
        "identify_collinear_standard_cell",
        "identify_collinear_standard_cell_with_tolerance",
        "identify_collinear_signature",
        "identify_collinear_signature_with_tolerance",
    ] {
        let needle = format!("pub fn {name}");
        let position = identification
            .find(&needle)
            .unwrap_or_else(|| panic!("{name} is missing from identification.rs"));
        assert!(
            identification[..position]
                .trim_end()
                .ends_with("#[cfg(feature = \"test-utils\")]"),
            "{name} is not gated by the test-utils feature"
        );
    }

    // The two general-cell entry points are part of the default API.
    for name in [
        "identify_collinear_spin_space_group",
        "identify_collinear_spin_space_group_with_tolerance",
    ] {
        let needle = format!("pub fn {name}");
        let position = identification
            .find(&needle)
            .unwrap_or_else(|| panic!("{name} is missing from identification.rs"));
        assert!(
            !identification[..position]
                .trim_end()
                .ends_with("#[cfg(feature = \"test-utils\")]"),
            "{name} must remain available in the default build"
        );
    }

    // The four migrated integration test files must be skipped (not fail to
    // compile) when the default test suite is built.
    for source in [
        include_str!("spin_group_identification.rs"),
        include_str!("spin_group_identification_independent.rs"),
        include_str!("spin_group_cutover_independent.rs"),
        include_str!("spin_group_final_acceptance.rs"),
    ] {
        assert_eq!(
            source.lines().next().unwrap_or("").trim(),
            "#![cfg(feature = \"test-utils\")]"
        );
    }
    // The new default integration test must not reach for the feature-only
    // names either.
    let general = include_str!("spin_group_general_identification.rs");
    assert!(!general.contains("identify_collinear_standard_cell"));
    assert!(!general.contains("identify_collinear_signature"));
}

#[test]
fn public_documentation_describes_the_general_cell_entry_point() {
    let contract = include_str!("../docs/spin-group.md");
    assert!(contract.contains("identify_collinear_spin_space_group(&crystal, &group)?;"));
    assert!(!contract.contains("identify_collinear_spin_space_group(&group)"));
    assert!(contract.contains("test-utils"));
    assert!(contract.contains("StandardizationFailed"));
    assert!(contract.contains("MAX_COLLINEAR_IDENTIFICATION_TOLERANCE = 1e-2"));
    assert!(contract.contains("NoExactMatch"));

    let migration = include_str!("../docs/rustb-spin-group-migration.md");
    assert!(migration.contains("identify_collinear_spin_space_group(&crystal, &group)?;"));
    assert!(migration.contains("test-utils"));

    let readme = include_str!("../README.md");
    assert!(readme.contains("general-cell identification"));
    assert!(readme.contains("test-only"));
}

// ---------------------------------------------------------------------------
// `test-utils` feature build
// ---------------------------------------------------------------------------

#[cfg(feature = "test-utils")]
#[test]
fn test_utils_feature_still_exposes_the_standard_cell_and_signature_api() {
    use cryspglib::spin_group::{
        identify_collinear_signature, identify_collinear_signature_with_tolerance,
        identify_collinear_standard_cell, identify_collinear_standard_cell_with_tolerance,
    };

    let ferromagnet = cubic_ferromagnet();
    let group = detect_vectors(&ferromagnet, &[[0.0, 0.0, 2.0]]);
    assert_identifies(&ferromagnet, &[[0.0, 0.0, 2.0]], "221.221.1.1.L");

    // The retained standard-cell APIs must agree with the default general-cell
    // entry point on a standard cell.
    assert_eq!(
        identify_collinear_standard_cell(&group)
            .expect("standard-cell matcher")
            .identifier(),
        "221.221.1.1.L"
    );
    assert_eq!(
        identify_collinear_standard_cell_with_tolerance(
            &group,
            cryspglib::spin_group::DEFAULT_COLLINEAR_IDENTIFICATION_TOLERANCE,
        )
        .expect("standard-cell matcher with tolerance")
        .identifier(),
        "221.221.1.1.L"
    );
    let pinned = collinear_spin_space_group_by_identifier("221.221.1.1.L").expect("pinned record");
    assert_eq!(
        identify_collinear_signature(pinned.operations)
            .expect("raw signature")
            .identifier(),
        "221.221.1.1.L"
    );
    assert_eq!(
        identify_collinear_signature_with_tolerance(pinned.operations, 1e-7)
            .expect("raw signature with tolerance")
            .identifier(),
        "221.221.1.1.L"
    );

    // The old standard-cell matcher keeps its explicitly restrictive
    // semantics: a shifted origin is still refused, while the new default
    // entry point resolves it.  This is the migration contract in one place.
    let shifted = in_new_description(
        &ferromagnet,
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [0.125, 0.25, 0.375],
    );
    let shifted_group = detect_vectors(&shifted, &[[0.0, 0.0, 2.0]]);
    assert!(matches!(
        identify_collinear_standard_cell(&shifted_group),
        Err(SpinSpaceGroupIdentificationError::NoExactMatch)
    ));
    assert_eq!(
        identify(&shifted, &shifted_group)
            .expect("general-cell entry point resolves the shifted origin")
            .identifier(),
        "221.221.1.1.L"
    );
}
