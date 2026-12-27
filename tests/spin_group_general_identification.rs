//! End-to-end tests for general-cell collinear spin-space-group identification.
//!
//! Identification uses the certified input cell, optionally cross-checked against
//! a supplied crystal. It handles non-standard cells, origin shifts, supercells
//! and the conventional versus primitive descriptions of centred lattices.
//! The standard-cell exact matcher is exercised only with `test-utils`.

use cryspglib::Crystal;
use cryspglib::cell::AperiodicAxis;
use cryspglib::spin_group::{
    CollinearMoments, SpinSpaceGroupIdentificationError, SpinTolerances,
    detect_collinear_spin_group, identify_collinear_spin_space_group,
    identify_collinear_spin_space_group_with_tolerance, validate_collinear_spin_group,
};

fn cubic_ferromagnet(lattice: [[f64; 3]; 3], position: [f64; 3]) -> Crystal {
    Crystal::new(lattice, vec![position], vec![26])
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 2.0]])
        .unwrap()
}

fn identify(crystal: &Crystal, moments: &[[f64; 3]]) -> String {
    let group = detect_collinear_spin_group(
        crystal,
        CollinearMoments::Vectors(moments),
        SpinTolerances::default(),
    )
    .expect("detect");
    identify_collinear_spin_space_group(crystal, &group)
        .expect("identify")
        .identifier()
}

#[test]
fn cubic_ferromagnet_in_standard_sheared_and_shifted_cells() {
    let moments = [[0.0, 0.0, 2.0]];
    for (name, lattice, position) in [
        (
            "standard",
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.0, 0.0, 0.0],
        ),
        (
            "shear",
            [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.0, 0.0, 0.0],
        ),
        (
            "shifted",
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.125, 0.25, 0.375],
        ),
    ] {
        let crystal = cubic_ferromagnet(lattice, position);
        assert_eq!(identify(&crystal, &moments), "221.221.1.1.L", "{name}");
    }
}

#[test]
fn orthorhombic_antiferromagnet_with_shifted_origin() {
    let crystal = Crystal::new(
        [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
        vec![[0.125, 0.25, 0.375], [0.625, 0.25, 0.375]],
        vec![26, 26],
    )
    .unwrap()
    .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]])
    .unwrap();
    let moments = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
    assert_eq!(identify(&crystal, &moments), "47.47.2.1.L");
}

#[test]
fn cubic_ferromagnet_in_a_two_by_two_by_two_supercell() {
    let mut positions = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                positions.push([0.5 * f64::from(i), 0.5 * f64::from(j), 0.5 * f64::from(k)]);
            }
        }
    }
    let moments = vec![[0.0, 0.0, 2.0]; positions.len()];
    let crystal = Crystal::new(
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
        positions.clone(),
        vec![26; positions.len()],
    )
    .unwrap()
    .with_magnetic(moments.clone())
    .unwrap();
    assert_eq!(identify(&crystal, &moments), "221.221.1.1.L");
}

#[test]
fn bcc_and_fcc_ferromagnets_in_conventional_and_primitive_cells() {
    let bcc = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
    )
    .unwrap()
    .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]])
    .unwrap();
    assert_eq!(
        identify(&bcc, &[[0.0, 0.0, 2.0], [0.0, 0.0, 2.0]]),
        "229.229.1.1.L"
    );

    let bcc_primitive = Crystal::new(
        [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
        vec![[0.0, 0.0, 0.0]],
        vec![26],
    )
    .unwrap()
    .with_magnetic(vec![[0.0, 0.0, 2.0]])
    .unwrap();
    assert_eq!(
        identify(&bcc_primitive, &[[0.0, 0.0, 2.0]]),
        "229.229.1.1.L"
    );

    let fcc = Crystal::new(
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
    let fcc_moments = vec![[0.0, 0.0, 2.0]; 4];
    assert_eq!(identify(&fcc, &fcc_moments), "225.225.1.1.L");
}

#[test]
fn bcc_antiferromagnet_distinguishes_the_type_ii_record() {
    let crystal = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
    )
    .unwrap()
    .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]])
    .unwrap();
    let moments = [[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
    assert_eq!(identify(&crystal, &moments), "229.221.2.1.L");
}

#[test]
fn collinear_identification_uses_only_the_certified_input_cell() {
    let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let cubic = cubic_ferromagnet(lattice, [0.0; 3]);
    let bcc = Crystal::new(lattice, vec![[0.0; 3], [0.5; 3]], vec![26; 2])
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 2.0]; 2])
        .unwrap();
    let tolerances = SpinTolerances::default();
    let moments = CollinearMoments::Signed(&[2.0]);
    let group = detect_collinear_spin_group(&cubic, moments, tolerances).unwrap();
    let validated =
        validate_collinear_spin_group(&cubic, moments, group.operations(), tolerances).unwrap();
    let bcc_moments = CollinearMoments::Signed(&[2.0; 2]);
    let bcc_group = detect_collinear_spin_group(&bcc, bcc_moments, tolerances).unwrap();
    assert_eq!(bcc_group.identify().unwrap().identifier(), "229.229.1.1.L");
    assert!(matches!(
        identify_collinear_spin_space_group(&bcc, &group),
        Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. })
    ));
    assert!(matches!(
        identify_collinear_spin_space_group(&cubic, &bcc_group),
        Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. })
    ));

    let reordered = Crystal::new(lattice, vec![[0.5; 3], [0.0; 3]], vec![26; 2]).unwrap();
    assert!(matches!(
        identify_collinear_spin_space_group(&reordered, &bcc_group),
        Err(SpinSpaceGroupIdentificationError::StandardizationFailed { .. })
    ));
    let same_cell = Crystal::new(lattice, vec![[0.0; 3]], vec![26]).unwrap();
    let different_cells = [
        bcc,
        cubic.clone().with_layer(AperiodicAxis::Z),
        cubic_ferromagnet(lattice, [1.0, 0.0, 0.0]),
        cubic_ferromagnet(lattice, [1e-9, 0.0, 0.0]),
        Crystal::new(lattice, vec![[0.0; 3]], vec![27]).unwrap(),
        cubic_ferromagnet([[2.0, 0.0, 0.0], lattice[1], lattice[2]], [0.0; 3]),
    ];
    for certified in [&group, &validated] {
        let found = certified.identify().unwrap();
        assert_eq!(found.identifier(), "221.221.1.1.L");
        let checked = identify_collinear_spin_space_group(&same_cell, certified).unwrap();
        assert_eq!(found.number, checked.number);
        assert_eq!(
            certified.identify_with_tolerance(1e-5).unwrap().number,
            found.number
        );
        assert!(matches!(
            certified.identify_with_tolerance(0.0),
            Err(SpinSpaceGroupIdentificationError::InvalidTolerance { .. })
        ));
        for other in &different_cells {
            assert!(matches!(
                identify_collinear_spin_space_group_with_tolerance(other, certified, 1e-2),
                Err(SpinSpaceGroupIdentificationError::StandardizationFailed { message })
                    if message.contains("different input cell")
            ));
        }
    }
}

#[test]
fn caller_tolerance_is_accepted_and_validated() {
    let crystal = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[5.0e-7, 0.0, 0.0]],
        vec![26],
    )
    .unwrap()
    .with_magnetic(vec![[0.0, 0.0, 2.0]])
    .unwrap();
    let moments = [[0.0, 0.0, 2.0]];
    let group = detect_collinear_spin_group(
        &crystal,
        CollinearMoments::Vectors(&moments),
        SpinTolerances::default(),
    )
    .expect("detect");
    let identification = identify_collinear_spin_space_group_with_tolerance(&crystal, &group, 1e-5)
        .expect("within tolerance");
    assert_eq!(identification.identifier(), "221.221.1.1.L");
    identify_collinear_spin_space_group_with_tolerance(&crystal, &group, 1e-3)
        .expect("explicit coarser tolerance");
    let error = identify_collinear_spin_space_group_with_tolerance(&crystal, &group, 0.0)
        .expect_err("zero tolerance is invalid");
    assert!(matches!(
        error,
        SpinSpaceGroupIdentificationError::InvalidTolerance { .. }
    ));
    let error = identify_collinear_spin_space_group_with_tolerance(
        &crystal,
        &group,
        cryspglib::spin_group::MAX_COLLINEAR_IDENTIFICATION_TOLERANCE * 2.0,
    )
    .expect_err("too-large tolerance is invalid");
    assert!(matches!(
        error,
        SpinSpaceGroupIdentificationError::InvalidTolerance { .. }
    ));
}
