//! Public regression tests for the coplanar finite spin group and its
//! spin-space group (spatial space group + finite spin point group) layer.

use cryspglib::Crystal;
use cryspglib::spin_group::{
    CoplanarAction, CoplanarSpinSpaceGroupError, SpinAction, SpinGroupError, SpinGroupKind,
    SpinTolerances, coplanar_spin_space_group, detect_coplanar_spin_group,
    detect_coplanar_spin_space_group, validate_coplanar_spin_group,
    validate_coplanar_spin_space_group,
};

fn fixture() -> (Crystal, Vec<[f64; 3]>) {
    let crystal = Crystal::new(
        [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]],
        vec![
            [0.0, 0.0, 0.0],
            [1.0 / 3.0, 0.0, 0.0],
            [2.0 / 3.0, 0.0, 0.0],
        ],
        vec![26, 26, 26],
    )
    .unwrap();
    let angles = [
        0.0,
        2.0 * std::f64::consts::PI / 3.0,
        4.0 * std::f64::consts::PI / 3.0,
    ];
    let moments = angles
        .into_iter()
        .map(|angle| [angle.cos(), angle.sin(), 0.0])
        .collect();
    (crystal, moments)
}

fn assert_space_group_structure(ssg: &cryspglib::spin_group::CoplanarSpinSpaceGroup) {
    let spatial = ssg.spatial_space_group();
    let spin = ssg.spin_point_group();
    assert!(!spatial.is_empty());
    assert!(!spin.is_empty());
    assert_eq!(ssg.spatial_projection().len(), ssg.len());
    assert_eq!(ssg.spin_projection().len(), ssg.len());
    assert_eq!(ssg.pairing().len(), spatial.len());
    assert_eq!(ssg.pairing().iter().map(Vec::len).sum::<usize>(), ssg.len());
    for (index, lifts) in ssg.pairing().iter().enumerate() {
        assert!(
            !lifts.is_empty(),
            "spatial operation {index} has no spin lift"
        );
        for &lift in lifts {
            assert_eq!(ssg.spatial_projection()[lift], index);
        }
    }
    let spatial_identity = spatial.identity_index();
    let spin_identity = spin.identity_index();
    for left in 0..spatial.len() {
        for right in 0..spatial.len() {
            let product = spatial.product(left, right).unwrap();
            assert_eq!(spatial.product(spatial_identity, left), Some(left));
            assert_eq!(spatial.product(left, spatial_identity), Some(left));
            assert!(product < spatial.len());
            let left_lift = ssg.pairing()[left][0];
            let right_lift = ssg.pairing()[right][0];
            let full_product = ssg.finite_group().product(left_lift, right_lift).unwrap();
            assert_eq!(
                ssg.spatial_projection()[full_product.operation_index],
                product
            );
        }
    }
    for left in 0..spin.len() {
        for right in 0..spin.len() {
            let product = spin.product(left, right).unwrap();
            assert_eq!(spin.product(spin_identity, left), Some(left));
            assert_eq!(spin.product(left, spin_identity), Some(left));
            assert!(product < spin.len());
        }
    }
    for left in 0..ssg.len() {
        for right in 0..ssg.len() {
            let full_product = ssg.finite_group().product(left, right).unwrap();
            assert_eq!(
                spatial.product(
                    ssg.spatial_projection()[left],
                    ssg.spatial_projection()[right]
                ),
                Some(ssg.spatial_projection()[full_product.operation_index])
            );
            assert_eq!(
                spin.product(ssg.spin_projection()[left], ssg.spin_projection()[right]),
                Some(ssg.spin_projection()[full_product.operation_index])
            );
        }
    }
    let translations: Vec<_> = spatial.translations().collect();
    assert!(
        translations
            .iter()
            .any(|(index, _)| *index == spatial_identity)
    );
    for &left in &translations {
        for &right in &translations {
            let product = spatial.product(left.0, right.0).unwrap();
            assert!(spatial.operations()[product].is_translation());
            assert_eq!(product, spatial.product(right.0, left.0).unwrap());
        }
    }
    for &kernel_index in ssg.spin_only_kernel() {
        assert!(
            ssg.pairing()[spatial_identity]
                .iter()
                .any(|&lift| ssg.spin_projection()[lift] == kernel_index)
        );
    }
}

#[test]
fn detects_and_decomposes_coplanar_d3h_spin_space_group() {
    let (crystal, moments) = fixture();
    let tolerances = SpinTolerances::default();
    let fake_group = detect_coplanar_spin_group(&crystal, &moments, tolerances).unwrap();
    let ssg = coplanar_spin_space_group(&crystal, &fake_group).unwrap();
    assert_eq!(ssg.len(), fake_group.len());
    assert_eq!(ssg.spatial_space_group().len(), fake_group.len() / 2);
    assert_space_group_structure(&ssg);
    let spatial = ssg.spatial_space_group();
    assert!(spatial.operations().iter().any(|operation| {
        operation.is_translation() && (operation.translation[0] - 1.0 / 3.0).abs() < 1e-9
    }));
    let spin = ssg.spin_point_group();
    assert_eq!(ssg.spin_only_kernel().len(), 2);
    assert!(ssg.spin_only_kernel().iter().any(|&index| {
        let operation = spin.operations()[index];
        operation.kind.is_unitary()
            && operation.action.residual(CoplanarAction::IDENTITY) <= tolerances.direction
    }));
    assert!(ssg.spin_only_kernel().iter().any(|&index| {
        let operation = spin.operations()[index];
        operation.kind.is_antiunitary()
            && operation.action.residual(CoplanarAction::IDENTITY) <= tolerances.direction
    }));

    let detected = detect_coplanar_spin_space_group(&crystal, &moments, tolerances).unwrap();
    assert_eq!(detected.len(), ssg.len());
    assert_eq!(detected.spatial_space_group().len(), spatial.len());
    assert_eq!(detected.spin_point_group().len(), spin.len());
    assert_space_group_structure(&detected);

    let validated =
        validate_coplanar_spin_space_group(&crystal, &moments, fake_group.operations(), tolerances)
            .unwrap();
    assert_eq!(validated.len(), ssg.len());
    assert_eq!(validated.spatial_space_group().len(), spatial.len());
    assert_space_group_structure(&validated);

    let finite_roundtrip =
        validate_coplanar_spin_group(&crystal, &moments, fake_group.operations(), tolerances)
            .unwrap();
    assert_eq!(finite_roundtrip.len(), fake_group.len());
    assert_eq!(finite_roundtrip.kind(), SpinGroupKind::Coplanar);

    let unitary_operations: Vec<_> = fake_group
        .operations()
        .iter()
        .filter(|operation| operation.kind.is_unitary())
        .copied()
        .collect();
    let unitary_ssg =
        validate_coplanar_spin_space_group(&crystal, &moments, &unitary_operations, tolerances)
            .unwrap();
    assert_eq!(unitary_ssg.len(), unitary_operations.len());
    assert_eq!(unitary_ssg.spatial_space_group().len(), spatial.len());
    assert_space_group_structure(&unitary_ssg);

    let point_operations: Vec<_> = fake_group
        .operations()
        .iter()
        .filter(|operation| operation.translation.iter().all(|v| v.abs() < 1e-12))
        .copied()
        .collect();
    let point_ssg =
        validate_coplanar_spin_space_group(&crystal, &moments, &point_operations, tolerances)
            .unwrap();
    assert_eq!(point_ssg.len(), point_operations.len());
    assert_eq!(point_ssg.spatial_space_group().translations().count(), 1);
    assert_space_group_structure(&point_ssg);
}

#[test]
fn rejects_degenerate_and_invalid_coplanar_operations() {
    let (crystal, moments) = fixture();
    let tolerance = SpinTolerances::default();
    assert!(matches!(
        detect_coplanar_spin_group(&crystal, &[[0.0; 3]; 3], tolerance),
        Err(SpinGroupError::AllZeroMoments)
    ));
    assert!(matches!(
        detect_coplanar_spin_group(
            &crystal,
            &[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
            tolerance,
        ),
        Err(SpinGroupError::AmbiguousClassification { .. })
    ));
    assert!(matches!(
        detect_coplanar_spin_group(
            &crystal,
            &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            tolerance,
        ),
        Err(SpinGroupError::NonCoplanar { atom_index: 2, .. })
    ));
    assert!(matches!(
        detect_coplanar_spin_space_group(
            &crystal,
            &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            tolerance,
        ),
        Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::NonCoplanar { atom_index: 2, .. }
        ))
    ));

    let group = detect_coplanar_spin_group(&crystal, &moments, tolerance).unwrap();
    let identity_index = group.identity_index();
    let mut without_identity = group.operations().to_vec();
    without_identity.remove(identity_index);
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &without_identity, tolerance),
        Err(SpinGroupError::MissingIdentity)
    ));
    let mut nonorthogonal = group.operations().to_vec();
    nonorthogonal[identity_index].action = CoplanarAction::from_matrix([[2.0, 0.0], [0.0, 1.0]]);
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &nonorthogonal, tolerance),
        Err(SpinGroupError::NonOrthogonalSpinAction { .. })
    ));
    let mut wrong_action = group.operations().to_vec();
    let wrong_index = wrong_action
        .iter()
        .position(|operation| {
            operation.kind.is_unitary() && operation.rotation != [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        })
        .unwrap();
    wrong_action[wrong_index].action = CoplanarAction::IDENTITY;
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &wrong_action, tolerance),
        Err(SpinGroupError::MomentMismatch { .. })
    ));
    let mut duplicate = group.operations().to_vec();
    let copy = duplicate[identity_index];
    duplicate.push(copy);
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &duplicate, tolerance),
        Err(SpinGroupError::Duplicate { .. })
    ));
}
