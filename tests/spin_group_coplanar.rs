//! Public regression tests for the coplanar finite spin group and its
//! spin-space group (spatial space group + finite spin point group) layer.

use cryspglib::cell::AperiodicAxis;
use cryspglib::exact::{ExactError, Phase, PiAngle, Surd};
use cryspglib::spin_group::{
    CoplanarAction, CoplanarSpinSpaceGroupError, ExactCoplanarAction, SpinAction, SpinGroupError,
    SpinGroupKind, SpinOperation, SpinTolerances, coplanar_spin_space_group,
    detect_coplanar_spin_group, detect_coplanar_spin_space_group, validate_coplanar_spin_group,
    validate_coplanar_spin_space_group,
};
use cryspglib::{Crystal, OperationKind};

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

fn periodic_chain_two_sites() -> Crystal {
    Crystal::new(
        [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap()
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
fn exact_rotations_and_mirrors_use_the_moment_angle_and_fixed_axis() -> Result<(), ExactError> {
    const SIXTY: ExactCoplanarAction =
        ExactCoplanarAction::rotation(PiAngle::ratio::<1, 3>().phase());
    let half = Surd::new([1, 0, 0, 0], 2)?;
    let sine = Surd::SQRT_3.checked_mul(half)?;
    assert!(!SIXTY.is_reflection());
    assert_eq!(
        SIXTY.exact_matrix(),
        Some([[half, sine.checked_neg()?], [sine, half]])
    );

    let axis = PiAngle::ratio::<1, 8>().phase();
    let normal = axis.checked_mul(Phase::I)?;
    let mirror = ExactCoplanarAction::reflection_about_axis(axis);
    assert!(mirror.is_reflection());
    assert_eq!(mirror.multiplier(), Phase::pi_fraction(1, 4)?);
    assert_eq!(mirror.checked_apply(axis)?, axis);
    assert_eq!(
        mirror.checked_apply(normal)?,
        normal.checked_mul(Phase::NEG_ONE)?
    );
    assert_eq!(
        mirror,
        ExactCoplanarAction::reflection_about_axis(axis.checked_mul(Phase::NEG_ONE)?)
    );
    let s = Surd::SQRT_2.checked_mul(half)?;
    assert_eq!(mirror.exact_matrix(), Some([[s, s], [s, s.checked_neg()?]]));
    assert_ne!(
        mirror.checked_compose(SIXTY)?,
        SIXTY.checked_compose(mirror)?
    );
    assert_eq!(
        mirror.checked_compose(SIXTY)?.checked_compose(mirror)?,
        SIXTY.inverse()
    );
    Ok(())
}

#[test]
fn exact_actions_support_order_seven_but_reject_overflow() -> Result<(), ExactError> {
    let seventh = Phase::from_turns(1, 7)?;
    let rotation = ExactCoplanarAction::rotation(seventh);
    let mirror = ExactCoplanarAction::reflection_about_axis(seventh);
    assert_eq!(rotation.exact_matrix(), None);
    assert_eq!(mirror.exact_matrix(), None);
    assert_eq!(mirror.inverse(), mirror);
    let identity = ExactCoplanarAction::IDENTITY;
    assert_eq!(mirror.checked_compose(mirror)?, identity);
    let mut power = identity;
    for _ in 0..7 {
        power = power.checked_compose(rotation)?;
    }
    assert_eq!(power, identity);
    assert_eq!(power.to_numeric(), CoplanarAction::IDENTITY);
    let (s, c) = (std::f64::consts::TAU / 7.0).sin_cos();
    let expected = CoplanarAction::from_matrix([[c, -s], [s, c]]);
    assert!(rotation.to_numeric().residual(expected) < 1e-15);

    let tiny = ExactCoplanarAction::rotation(Phase::pi_fraction(1, i128::MAX)?);
    assert_ne!(tiny, identity);
    assert_eq!(tiny.checked_compose(tiny.inverse())?, identity);
    assert_eq!(
        tiny.checked_compose(ExactCoplanarAction::rotation(Phase::I)),
        Err(ExactError::Overflow)
    );
    Ok(())
}

#[test]
fn exact_actions_match_the_graded_three_site_group() -> Result<(), Box<dyn std::error::Error>> {
    let (crystal, moments) = fixture();
    let mut exact = Vec::new();
    let mut operations = Vec::new();
    for kind in [OperationKind::Unitary, OperationKind::Antiunitary] {
        for n in 0..3 {
            let turn = ExactCoplanarAction::rotation(Phase::from_turns(n, 3)?);
            let mirror = ExactCoplanarAction::reflection_about_axis(Phase::pi_fraction(n, 3)?);
            for (sign, action) in [(1, turn), (-1, mirror)] {
                exact.push(action);
                operations.push(SpinOperation {
                    rotation: [[sign, 0, 0], [0, sign, 0], [0, 0, sign]],
                    translation: [n as f64 / 3.0, 0.0, 0.0],
                    action: action.to_numeric(),
                    kind,
                });
            }
        }
    }
    let tolerances = SpinTolerances::default();
    let group = validate_coplanar_spin_group(&crystal, &moments, &operations, tolerances)?;
    assert_eq!(group.operations(), operations);
    for (i, &left) in exact.iter().enumerate() {
        assert_eq!(exact[group.inverse_index(i).unwrap()], left.inverse());
        for (j, &right) in exact.iter().enumerate() {
            let k = group.product(i, j).unwrap().operation_index;
            assert_eq!(exact[k], left.checked_compose(right)?);
            assert_eq!(
                operations[k].kind,
                operations[i].kind.compose(operations[j].kind)
            );
        }
    }

    operations[1].action = ExactCoplanarAction::reflection_about_axis(Phase::I).to_numeric();
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &operations, tolerances),
        Err(SpinGroupError::MomentMismatch {
            operation_index: 1,
            ..
        })
    ));
    Ok(())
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

#[test]
fn coplanar_detection_uses_orthogonal_fit_and_preserves_moment_magnitudes() {
    let tolerances = SpinTolerances::default();
    let crystal = periodic_chain_two_sites();
    let exact_moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let exact_group = detect_coplanar_spin_group(&crystal, &exact_moments, tolerances).unwrap();
    assert_eq!(exact_group.len(), 8);

    // Within-tolerance magnitude noise must not hide a valid O(2) exchange.
    let noisy_moments = [[1.000008, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let detected = detect_coplanar_spin_group(&crystal, &noisy_moments, tolerances).unwrap();
    assert_eq!(detected.len(), 8);
    let validated = validate_coplanar_spin_group(
        &crystal,
        &noisy_moments,
        exact_group.operations(),
        tolerances,
    )
    .unwrap();
    assert_eq!(validated.len(), 8);

    // A magnitude gap above the moment tolerance cannot be absorbed by a
    // slightly non-orthogonal action matrix.
    let mismatched_moments = [[5.00002, 0.0, 0.0], [0.0, 5.0, 0.0]];
    let detected_mismatch =
        detect_coplanar_spin_group(&crystal, &mismatched_moments, tolerances).unwrap();
    assert_eq!(detected_mismatch.len(), 4);
    assert!(matches!(
        validate_coplanar_spin_group(
            &crystal,
            &mismatched_moments,
            exact_group.operations(),
            tolerances,
        ),
        Err(SpinGroupError::MomentMismatch { .. })
    ));

    let mut stretched = exact_group.operations().to_vec();
    let swap = stretched
        .iter_mut()
        .find(|operation| {
            operation.kind.is_unitary()
                && operation.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
                && (operation.translation[0] - 0.5).abs() < 1e-12
                && operation.translation[1].abs() < 1e-12
                && operation.translation[2].abs() < 1e-12
        })
        .unwrap();
    swap.action = CoplanarAction::from_matrix([[0.0, 1.000004], [0.999996000016, 0.0]]);
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &mismatched_moments, &stretched, tolerances),
        Err(SpinGroupError::MomentMismatch { .. })
    ));
}

#[test]
fn loose_moment_tolerances_cannot_certify_a_projection_as_the_identity() {
    let crystal = periodic_chain_two_sites();
    let moments = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
    let loose = SpinTolerances {
        direction: 0.6,
        moment: 1.5,
        ..SpinTolerances::default()
    };
    let identity = SpinOperation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        action: CoplanarAction::IDENTITY,
        kind: OperationKind::Unitary,
    };
    let (three_sites, _) = fixture();
    let tilted = [moments[0], moments[1], [0.0, 0.0, 0.5]];
    let valid = validate_coplanar_spin_group(&three_sites, &tilted, &[identity], loose).unwrap();
    assert_eq!(valid.order().out_of_plane_residuals()[2], 0.5);

    let projection = SpinOperation {
        action: CoplanarAction::from_matrix([[0.5; 2]; 2]),
        ..identity
    };
    assert_eq!(projection.action.determinant(), 0.0);
    assert_eq!(
        projection.action.compose(projection.action),
        projection.action
    );
    assert!(matches!(
        validate_coplanar_spin_space_group(&crystal, &moments, &[projection], loose),
        Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::NonOrthogonalSpinAction {
                operation_index: 0,
                residual
            }
        )) if residual == 0.5
    ));
    let stretched = SpinOperation {
        action: CoplanarAction::from_matrix([[1.05, 0.0], [0.0, 1.0]]),
        ..identity
    };
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &[stretched], loose),
        Err(SpinGroupError::NonOrthogonalSpinAction { .. })
    ));
    let noisy = SpinOperation {
        action: CoplanarAction::from_matrix([[1.000004, 0.0], [0.0, 1.0]]),
        ..identity
    };
    let ssg = validate_coplanar_spin_space_group(&crystal, &moments, &[noisy], loose).unwrap();
    assert_eq!(ssg.operations(), &[noisy]);
    assert!(ssg.finite_group().product(0, 0).unwrap().action_residual > 0.0);
    let strict = SpinTolerances {
        direction: 1e-6,
        ..loose
    };
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &[noisy], strict),
        Err(SpinGroupError::NonOrthogonalSpinAction { .. })
    ));

    let (s, c) = 0.2_f64.sin_cos();
    let rotated = SpinOperation {
        action: CoplanarAction::from_matrix([[c, -s], [s, c]]),
        ..identity
    };
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &[rotated], loose),
        Err(SpinGroupError::MissingIdentity)
    ));
    let inversion = SpinOperation {
        rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
        ..rotated
    };
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &[identity, inversion], loose),
        Err(SpinGroupError::NotClosed {
            left_index: 1,
            right_index: 1
        })
    ));
}

#[test]
fn nonfinite_action_entries_cannot_have_zero_residual() {
    let crystal = periodic_chain_two_sites();
    let moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let action = CoplanarAction::from_matrix([[1.0, bad], [0.0, 1.0]]);
        assert!(action.orthogonality_residual().is_infinite());
        assert!(action.residual(CoplanarAction::IDENTITY).is_infinite());
        let operation = SpinOperation {
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation: [0.0; 3],
            action,
            kind: OperationKind::Unitary,
        };
        let tolerances = SpinTolerances::default();
        assert!(matches!(
            validate_coplanar_spin_group(&crystal, &moments, &[operation], tolerances),
            Err(SpinGroupError::NumericalRange { .. })
        ));
    }
}

#[test]
fn loose_coplanarity_does_not_merge_distinct_spin_point_actions() {
    let crystal = periodic_chain_two_sites();
    let moments = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
    let tolerances = SpinTolerances {
        direction: 1.2,
        ..SpinTolerances::default()
    };
    let ssg = detect_coplanar_spin_space_group(&crystal, &moments, tolerances).unwrap();
    assert_eq!(ssg.tolerances(), tolerances);
    assert_eq!(ssg.spatial_space_group().len(), 4);
    assert_eq!(ssg.spin_point_group().len(), 4);
    assert_space_group_structure(&ssg);
}

#[test]
fn coplanar_ssg_rejects_a_certificate_for_a_different_crystal() {
    let tolerances = SpinTolerances::default();
    let crystal = periodic_chain_two_sites();
    let moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let group = detect_coplanar_spin_group(&crystal, &moments, tolerances).unwrap();
    assert_eq!(group.len(), 8);
    assert_eq!(
        coplanar_spin_space_group(&crystal, &group).unwrap().len(),
        8
    );

    let direct = group.spin_space_group().unwrap();
    assert_eq!(direct.lattice(), crystal.lattice());
    assert_eq!(direct.operations(), group.operations());
    for axis in [AperiodicAxis::X, AperiodicAxis::Y, AperiodicAxis::Z] {
        assert!(matches!(
            coplanar_spin_space_group(&crystal.clone().with_layer(axis), &group),
            Err(CoplanarSpinSpaceGroupError::SpinGroup(
                SpinGroupError::InvalidInput { .. }
            ))
        ));
    }

    let other_positions = Crystal::new(
        crystal.lattice(),
        vec![[0.0, 0.0, 0.0], [0.31, 0.22, 0.13]],
        vec![26, 27],
    )
    .unwrap();
    assert!(matches!(
        coplanar_spin_space_group(&other_positions, &group),
        Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::InvalidInput { .. }
        ))
    ));

    let other_lattice = Crystal::new(
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    assert!(matches!(
        coplanar_spin_space_group(&other_lattice, &group),
        Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::InvalidInput { .. }
        ))
    ));

    let shifted_representation = Crystal::new(
        crystal.lattice(),
        vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    assert!(matches!(
        coplanar_spin_space_group(&shifted_representation, &group),
        Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::InvalidInput { .. }
        ))
    ));

    let tiny_moved = Crystal::new(
        crystal.lattice(),
        vec![[8e-6, 0.0, 0.0], [0.5 - 8e-6, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    assert!(matches!(
        coplanar_spin_space_group(&tiny_moved, &group),
        Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::InvalidInput { .. }
        ))
    ));
}

#[test]
fn coplanar_angle_fallback_intersects_circular_feasible_arcs() {
    let tolerances = SpinTolerances::default();
    let lattice = [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]];
    let two_sites = Crystal::new(
        lattice,
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    let reference_moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let reference_group =
        detect_coplanar_spin_group(&two_sites, &reference_moments, tolerances).unwrap();

    let positions = vec![
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.125, 0.25, 0.0],
        [0.625, 0.25, 0.0],
        [0.0, 0.125, 0.25],
        [0.5, 0.125, 0.25],
    ];
    let crystal = Crystal::new(lattice, positions, vec![1, 1, 2, 2, 3, 3]).unwrap();
    for (delta, expected_operations) in [(0.0_f64, 4usize), (14e-6, 4), (18e-6, 4), (21e-6, 2)] {
        let angles = [0.0, 0.0, 0.0, 0.0, 1.0, delta - 1.0];
        let moments = angles
            .into_iter()
            .map(|angle| [angle.cos(), angle.sin(), 0.0])
            .collect::<Vec<_>>();
        let detected = detect_coplanar_spin_group(&crystal, &moments, tolerances);
        match detected {
            Ok(group) => assert_eq!(group.len(), expected_operations, "delta={delta}"),
            Err(error) => panic!("delta={delta}: unexpected detect error {error:?}"),
        }

        let mut operations = reference_group
            .operations()
            .iter()
            .copied()
            .filter(|operation| operation.rotation[0][0] == 1)
            .collect::<Vec<_>>();
        let (sine, cosine) = (delta / 2.0).sin_cos();
        for operation in &mut operations {
            if operation.translation[0] == 0.5 {
                operation.action = CoplanarAction::from_matrix([[cosine, sine], [sine, -cosine]]);
            }
        }
        let validated =
            validate_coplanar_spin_space_group(&crystal, &moments, &operations, tolerances);
        if expected_operations == 4 {
            match validated {
                Ok(group) => assert_eq!(group.len(), 4, "delta={delta}"),
                Err(error) => panic!("delta={delta}: unexpected validation error {error:?}"),
            }
        } else {
            assert!(validated.is_err(), "delta={delta}");
        }
    }
}

#[test]
fn coplanar_angle_fallback_handles_the_zero_tau_seam() {
    let tolerances = SpinTolerances::default();
    let lattice = [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]];
    let reference = Crystal::new(
        lattice,
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    let reference_moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let reference_group =
        detect_coplanar_spin_group(&reference, &reference_moments, tolerances).unwrap();

    let positions = vec![
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.125, 0.25, 0.0],
        [0.625, 0.25, 0.0],
        [0.0, 0.125, 0.25],
        [0.5, 0.125, 0.25],
        [0.125, 0.375, 0.25],
        [0.625, 0.375, 0.25],
    ];
    let crystal = Crystal::new(lattice, positions, vec![1, 1, 2, 2, 3, 3, 4, 4]).unwrap();
    let mut operations = reference_group
        .operations()
        .iter()
        .copied()
        .filter(|operation| operation.rotation[0][0] == 1)
        .collect::<Vec<_>>();
    for operation in &mut operations {
        if operation.translation[0] == 0.5 {
            operation.action = CoplanarAction::from_matrix([[1.0, 0.0], [0.0, -1.0]]);
        }
    }

    for (factor, expected_detect, expect_explicit_ok) in [
        (0.9_f64, 4usize, true),
        (0.99999, 4, true),
        (0.99999999999, 4, true),
        (1.0, 4, true),
        (1.00001, 2, false),
        (1.1, 2, false),
    ] {
        let h = tolerances.moment * 0.5 * factor;
        let moments = vec![
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [1.0, h, 0.0],
            [1.0, h, 0.0],
            [0.5, -h, 0.0],
            [0.5, -h, 0.0],
            [0.75, 0.5, 0.0],
            [0.75, -0.5, 0.0],
        ];
        match detect_coplanar_spin_group(&crystal, &moments, tolerances) {
            Ok(group) => assert_eq!(group.len(), expected_detect, "factor={factor}"),
            Err(error) => panic!("factor={factor}: unexpected detect error {error:?}"),
        }
        let validated =
            validate_coplanar_spin_space_group(&crystal, &moments, &operations, tolerances);
        if expect_explicit_ok {
            match validated {
                Ok(group) => assert_eq!(group.len(), 4, "factor={factor}"),
                Err(error) => panic!("factor={factor}: unexpected validation error {error:?}"),
            }
        } else {
            assert!(validated.is_err(), "factor={factor}");
        }
    }
}

#[test]
fn coplanar_principal_angles_use_exact_matrices_at_the_tolerance_boundary() {
    let tolerances = SpinTolerances::default();
    let lattice = [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]];
    let reference = Crystal::new(
        lattice,
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    let reference_moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let reference_group =
        detect_coplanar_spin_group(&reference, &reference_moments, tolerances).unwrap();
    let positions = vec![
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.125, 0.25, 0.0],
        [0.625, 0.25, 0.0],
        [0.0, 0.125, 0.25],
        [0.5, 0.125, 0.25],
        [0.125, 0.375, 0.25],
        [0.625, 0.375, 0.25],
    ];
    let crystal = Crystal::new(lattice, positions, vec![1, 1, 2, 2, 3, 3, 4, 4]).unwrap();

    let mut operations = reference_group
        .operations()
        .iter()
        .copied()
        .filter(|operation| operation.rotation[0][0] == 1)
        .collect::<Vec<_>>();
    for operation in &mut operations {
        if operation.translation[0] == 0.5 {
            operation.action = CoplanarAction::from_matrix([[-1.0, 0.0], [0.0, 1.0]]);
        }
    }

    let near = |x: f64, y: f64| [y, x, 0.0];
    for factor in [
        0.9_f64,
        0.99999,
        0.9999999999,
        0.99999999999,
        0.999999999999,
        1.0,
    ] {
        let h = tolerances.moment * 0.5 * factor;
        let left = near(1.0, h);
        let right = near(0.5, -h);
        let moments = vec![
            [2.0, 0.0, 0.0],
            [-2.0, 0.0, 0.0],
            left,
            left,
            right,
            right,
            [0.75, 0.5, 0.0],
            [-0.75, 0.5, 0.0],
        ];
        match detect_coplanar_spin_group(&crystal, &moments, tolerances) {
            Ok(group) => assert_eq!(group.len(), 4, "factor={factor}"),
            Err(error) => panic!("factor={factor}: unexpected detect error {error:?}"),
        }
        match validate_coplanar_spin_space_group(&crystal, &moments, &operations, tolerances) {
            Ok(group) => assert_eq!(group.len(), 4, "factor={factor}"),
            Err(error) => panic!("factor={factor}: unexpected validation error {error:?}"),
        }
    }
    for factor in [1.00001_f64, 1.1] {
        let h = tolerances.moment * 0.5 * factor;
        let left = near(1.0, h);
        let right = near(0.5, -h);
        let moments = vec![
            [2.0, 0.0, 0.0],
            [-2.0, 0.0, 0.0],
            left,
            left,
            right,
            right,
            [0.75, 0.5, 0.0],
            [-0.75, 0.5, 0.0],
        ];
        match detect_coplanar_spin_group(&crystal, &moments, tolerances) {
            Ok(group) => assert_eq!(group.len(), 2, "factor={factor}"),
            Err(error) => panic!("factor={factor}: unexpected detect error {error:?}"),
        }
        assert!(
            validate_coplanar_spin_space_group(&crystal, &moments, &operations, tolerances)
                .is_err(),
            "factor={factor}"
        );
    }

    // At the machine-precision boundary the conservative interval test
    // reports NumericalRange instead of silently dropping the reflection.
    let mut half_pi_operations = operations.clone();
    for operation in &mut half_pi_operations {
        if operation.translation[0] == 0.5 {
            operation.action = CoplanarAction::from_matrix([[0.0, 1.0], [1.0, 0.0]]);
        }
    }
    let near_half_pi = |x: f64, y: f64| [x + y, x - y, 0.0];
    let factor = 0.999999999999;
    let h = tolerances.moment * 0.5 * factor;
    let v = h / std::f64::consts::SQRT_2;
    let left = near_half_pi(1.0, v);
    let right = near_half_pi(0.5, -v);
    let moments = vec![
        [2.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        left,
        left,
        right,
        right,
        [0.75, 0.5, 0.0],
        [0.5, 0.75, 0.0],
    ];
    assert!(matches!(
        detect_coplanar_spin_group(&crystal, &moments, tolerances),
        Err(SpinGroupError::NumericalRange { .. })
    ));
    assert!(
        validate_coplanar_spin_space_group(&crystal, &moments, &half_pi_operations, tolerances)
            .is_err()
    );
}
