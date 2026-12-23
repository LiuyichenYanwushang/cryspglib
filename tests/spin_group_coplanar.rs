//! Public regression tests for the coplanar finite spin group and its
//! coplanar non-collinear spin-space point-group layer.

use cryspglib::Crystal;
use cryspglib::spin_group::{
    CoplanarSpinPointGroupIdentificationError, SpinAction, SpinGroupError, SpinGroupKind,
    SpinTolerances, coplanar_spin_point_group, coplanar_spin_point_group_by_sspg,
    coplanar_spin_point_group_by_symbols, coplanar_spin_point_group_count,
    coplanar_spin_point_group_manifest_sha256, coplanar_spin_point_group_release_id,
    coplanar_spin_point_group_release_name, coplanar_spin_point_group_source_sha256,
    coplanar_spin_point_groups, detect_coplanar_spin_group, identify_coplanar_spin_point_group,
    identify_coplanar_spin_point_group_with_tolerance, validate_coplanar_spin_group,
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

#[test]
fn detects_and_identifies_coplanar_d3h_group() {
    let (crystal, moments) = fixture();
    let tolerances = SpinTolerances::default();
    let group = detect_coplanar_spin_group(&crystal, &moments, tolerances).unwrap();
    assert_eq!(group.kind(), SpinGroupKind::Coplanar);
    let basis = group.order().plane_basis();
    assert!((basis[0][0] - 1.0).abs() < 1e-12);
    assert!((basis[1][1] - 1.0).abs() < 1e-12);
    let normal = group.order().plane_normal();
    assert!((normal[2] - 1.0).abs() < 1e-12);
    assert_eq!(group.order().in_plane_moments().len(), 3);
    assert!(
        group
            .order()
            .out_of_plane_residuals()
            .iter()
            .all(|residual| *residual < 1e-12)
    );
    let unitary = group
        .operations()
        .iter()
        .filter(|operation| operation.kind.is_unitary())
        .count();
    assert_eq!(unitary, group.len() / 2);

    let identified = identify_coplanar_spin_point_group(&group).unwrap();
    assert_eq!(identified.nsspg(), "32");
    assert_eq!(identified.sspg(), "-62m");
    assert_eq!(identified.record.rotation_order, 3);
    assert!(identified.record.dihedral);
    assert_eq!(identified.record.nsspg_order, 6);
    assert_eq!(identified.record.sspg_order, 12);
    assert_eq!(
        coplanar_spin_point_group(identified.number).map(|record| record.sspg),
        Some("-62m")
    );
    assert_eq!(
        coplanar_spin_point_group_by_symbols(identified.nsspg(), identified.sspg())
            .map(|record| record.number),
        Some(identified.number)
    );
    assert_eq!(
        coplanar_spin_point_group_by_sspg(identified.sspg()).map(|record| record.number),
        Some(identified.number)
    );

    let validated =
        validate_coplanar_spin_group(&crystal, &moments, group.operations(), tolerances).unwrap();
    assert_eq!(validated.len(), group.len());
    assert_eq!(validated.kind(), SpinGroupKind::Coplanar);
    for (left, right) in validated.operations().iter().zip(group.operations()) {
        assert_eq!(left.rotation, right.rotation);
        assert_eq!(left.translation, right.translation);
        assert_eq!(left.kind, right.kind);
        assert!(left.action.residual(right.action) < 1e-12);
    }

    // The unitary subgroup is a closed coplanar subgroup and keeps the same
    // point-group label because translations and spatial rotations are projected out.
    let unitary_operations: Vec<_> = group
        .operations()
        .iter()
        .filter(|operation| operation.kind.is_unitary())
        .copied()
        .collect();
    let unitary_group =
        validate_coplanar_spin_group(&crystal, &moments, &unitary_operations, tolerances).unwrap();
    assert_eq!(unitary_group.len(), unitary);
    let unitary_identification = identify_coplanar_spin_point_group(&unitary_group).unwrap();
    assert_eq!(unitary_identification.sspg(), "-62m");

    assert!(matches!(
        identify_coplanar_spin_point_group_with_tolerance(&group, 0.0),
        Err(CoplanarSpinPointGroupIdentificationError::InvalidTolerance { .. })
    ));
    assert!(matches!(
        identify_coplanar_spin_point_group_with_tolerance(&group, 2.0e-2),
        Err(CoplanarSpinPointGroupIdentificationError::InvalidTolerance { .. })
    ));
}

fn identify_fixture(crystal: &Crystal, moments: &[[f64; 3]]) -> (String, String) {
    let group = detect_coplanar_spin_group(crystal, moments, SpinTolerances::default()).unwrap();
    assert_eq!(group.kind(), SpinGroupKind::Coplanar);
    let identified = identify_coplanar_spin_point_group(&group).unwrap();
    (
        identified.nsspg().to_string(),
        identified.sspg().to_string(),
    )
}

#[test]
fn identifies_trivial_2m_and_mm2_coplanar_point_groups() {
    // C1: triclinic lattice with a generic two-species pair; only the identity
    // spatial symmetry survives, so SSPG = m and NSSPG = 1.
    let triclinic = Crystal::new(
        [[1.7, 0.13, 0.07], [0.11, 2.1, 0.19], [0.05, 0.23, 2.9]],
        vec![[0.0, 0.0, 0.0], [0.21, 0.37, 0.29]],
        vec![26, 29],
    )
    .unwrap();
    let moments_c1 = [[1.0, 0.2, 0.0], [-0.3, 1.1, 0.0]];
    assert_eq!(
        identify_fixture(&triclinic, &moments_c1),
        ("1".to_string(), "m".to_string())
    );

    // C2h: orthorhombic lattice, two moments related by C2z.  With z != 0 and
    // generic x/y offsets, inversion and the other orthorhombic rotations fail
    // the atom mapping; the unitary action group is cyclic C2.
    let orthorhombic = Crystal::new(
        [[1.7, 0.0, 0.0], [0.0, 2.3, 0.0], [0.0, 0.0, 3.1]],
        vec![
            [0.11, 0.23, 0.17],
            [0.89, 0.77, 0.17],
            [0.31, 0.07, 0.61],
            [0.69, 0.93, 0.61],
        ],
        vec![26, 26, 26, 26],
    )
    .unwrap();
    let moments_c2h = [
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
    ];
    assert_eq!(
        identify_fixture(&orthorhombic, &moments_c2h),
        ("2".to_string(), "2/m".to_string())
    );

    // C2v: inversion-paired atoms with a spin reflection.  The unitary action
    // group is D1 = {E, reflection}, which lifts to NSSPG = 2 and SSPG = mm2.
    let centrosymmetric = Crystal::new(
        [[1.7, 0.13, 0.07], [0.11, 2.1, 0.19], [0.05, 0.23, 2.9]],
        vec![[0.13, 0.27, 0.19], [0.87, 0.73, 0.81]],
        vec![26, 26],
    )
    .unwrap();
    let moments_c2v = [[1.0, 0.3, 0.0], [1.0, -0.3, 0.0]];
    assert_eq!(
        identify_fixture(&centrosymmetric, &moments_c2v),
        ("2".to_string(), "mm2".to_string())
    );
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

    let group = detect_coplanar_spin_group(&crystal, &moments, tolerance).unwrap();
    let identity_index = group.identity_index();
    let mut without_identity = group.operations().to_vec();
    without_identity.remove(identity_index);
    assert!(matches!(
        validate_coplanar_spin_group(&crystal, &moments, &without_identity, tolerance),
        Err(SpinGroupError::MissingIdentity)
    ));
    let mut nonorthogonal = group.operations().to_vec();
    nonorthogonal[identity_index].action =
        cryspglib::spin_group::CoplanarAction::from_matrix([[2.0, 0.0], [0.0, 1.0]]);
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
    wrong_action[wrong_index].action = cryspglib::spin_group::CoplanarAction::IDENTITY;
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
fn point_group_table_is_pinned_and_lookup_is_consistent() {
    assert_eq!(coplanar_spin_point_group_count(), 48);
    assert_eq!(coplanar_spin_point_group_release_id(), 2);
    assert_eq!(
        coplanar_spin_point_group_release_name(),
        "local-mysql8-output"
    );
    assert_eq!(
        coplanar_spin_point_group_source_sha256(),
        "fcb74e809a9153e73e245c8b7dd63016d32da8589ec8588fb3266bcf09824505"
    );
    assert_eq!(coplanar_spin_point_group_manifest_sha256().len(), 64);
    let mut orders = std::collections::BTreeSet::new();
    let mut numbers = Vec::new();
    for record in coplanar_spin_point_groups() {
        numbers.push(record.number.index());
        orders.insert(record.rotation_order);
        assert_eq!(
            coplanar_spin_point_group(record.number).map(|found| found.sspg),
            Some(record.sspg)
        );
        assert_eq!(
            coplanar_spin_point_group_by_symbols(record.nsspg, record.sspg)
                .map(|found| found.number),
            Some(record.number)
        );
        assert_eq!(
            record.canonical_actions().len(),
            record.nsspg_order as usize
        );
        assert_eq!(
            record.canonical_nsspg_matrices().len(),
            record.nsspg_order as usize
        );
        assert_eq!(
            record.canonical_sspg_matrices().len(),
            record.sspg_order as usize
        );
    }
    assert_eq!(numbers, (1..=48).collect::<Vec<_>>());
    assert_eq!(orders.len(), 24);
    assert!(coplanar_spin_point_group_by_symbols("2", "2/m").is_some());
    assert!(coplanar_spin_point_group_by_symbols("2", "mm2").is_some());
    assert!(coplanar_spin_point_group_by_sspg("missing").is_none());
}
