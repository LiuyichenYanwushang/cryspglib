use cryspglib::cell::{AperiodicAxis, Cell, TensorRank, trim_cell};
use cryspglib::coordinates::{
    InputCell, KPoint, Lattice, Point, StandardCell, Transform, Translation,
};
use cryspglib::exact::PiAngle;
use cryspglib::{
    AngleTolerance, CellChoice, Crystal, HallNumber, Idealization, MagneticType, SymError,
};

const CUBIC: [[f64; 3]; 3] = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

#[test]
fn one_detection_keeps_three_site_spaces_and_the_supplied_representatives() -> Result<(), SymError>
{
    let fcc = Crystal::new(
        CUBIC,
        vec![[0.; 3], [0., 0.5, 0.5], [0.5, 0., 0.5], [0.5, 0.5, 3.]],
        vec![13; 4],
    )?;
    let result = fcc.analyze().detected_dataset()?;
    assert_eq!(result.group().get(), 225);
    assert_eq!(result.hall().get(), 523);
    assert_eq!(result.operations().len(), 192);
    result.with_sites(|sites| {
        assert_eq!(sites.input().len(), 4);
        assert_eq!(sites.primitive().len(), 1);
        assert_eq!(sites.standard().len(), 4);
        let primitive = sites.primitive().next().unwrap();
        for site in sites.input() {
            assert_eq!(
                &site.position().components(),
                &fcc.positions()[site.index()]
            );
            assert_eq!(site.species(), 13);
            assert_eq!(sites.input_image(site), primitive);
            assert_eq!(sites.equivalent(site).index(), 0);
            assert_eq!(sites.crystallographic_orbit(site).index(), 0);
            let row = sites.wyckoff(site);
            assert_eq!(row.letter().as_char(), 'a');
            assert_eq!(row.multiplicity(), 4);
            assert_eq!(
                row.site_symmetry_symbol(),
                result.raw().site_symmetry_symbols[site.index()]
            );
        }
        assert!(
            sites
                .standard()
                .all(|p| sites.standard_image(p) == primitive)
        );
    });
    for mode in [Idealization::Refine, Idealization::Preserve] {
        assert_eq!(
            fcc.analyze()
                .standardize(CellChoice::Primitive, mode)?
                .natom(),
            1
        );
        assert_eq!(
            fcc.analyze()
                .standardize(CellChoice::Conventional, mode)?
                .natom(),
            4
        );
    }
    assert_eq!(
        fcc.analyze().detected_in(result.hall())?.hall(),
        result.hall()
    );
    assert!(
        fcc.analyze()
            .detected_in(HallNumber::new(2).unwrap())
            .is_err()
    );
    let mut raw = result.into_raw();
    raw.n_operations = usize::MAX;
    assert!(matches!(
        raw.symmetry_ops().collect(),
        Err(SymError::InvalidInput)
    ));
    raw.n_operations = raw.rotations.len();
    raw.translations.clear();
    assert!(matches!(
        raw.symmetry_ops().iter(),
        Err(SymError::InvalidInput)
    ));
    Ok(())
}

#[test]
fn primitive_input_and_standard_images_have_different_multiplicities() -> Result<(), SymError> {
    let nacl = Crystal::new(
        [[0., 0.5, 0.5], [0.5, 0., 0.5], [0.5, 0.5, 0.]],
        vec![[0.; 3], [0.5; 3]],
        vec![11, 17],
    )?;
    let ds = nacl.analyze().detected_dataset()?;
    assert_eq!(ds.group().get(), 225);
    ds.with_sites(|s| {
        assert_eq!(
            (s.input().len(), s.primitive().len(), s.standard().len()),
            (2, 2, 8)
        );
        for x in s.input() {
            assert_eq!(s.input_image(x).species(), x.species());
            assert_eq!(
                s.standard()
                    .filter(|&y| s.standard_image(y) == s.input_image(x))
                    .count(),
                4
            );
            assert_eq!(s.crystallographic_orbit(x), x);
        }
        for x in s.standard() {
            assert_eq!(s.standard_image(x).species(), x.species());
        }
    });
    Ok(())
}

#[test]
fn the_angular_unit_reaches_structural_and_magnetic_searches() -> Result<(), SymError> {
    let (s, c) = 89.9_f64.to_radians().sin_cos();
    let lattice = [[1., c, 0.], [0., s, 0.], [0., 0., 1.5]];
    let x = Crystal::new(lattice, vec![[0.; 3]], vec![26])?;
    let mag = x.clone().with_magnetic(vec![[0., 0., 1.]])?;
    assert_eq!(
        x.analyze().angle_tolerance(0.12).international()?.0.get(),
        65
    );
    assert_eq!(
        mag.analyze()
            .angle_tolerance(0.12)
            .magnetic_dataset()?
            .uni_number,
        583
    );
    for tolerance in [
        AngleTolerance::Degrees(0.25),
        AngleTolerance::Radians(std::f64::consts::PI / 720.),
        PiAngle::ratio::<1, 720>().into(),
    ] {
        let analysis = x.analyze().angle_tolerance(tolerance);
        assert_eq!(analysis.hall_number()?.get(), 400);
        assert_eq!(analysis.magnetic_dataset()?.hall_number, 400);
        let raw = mag
            .analyze()
            .angle_tolerance(tolerance)
            .magnetic_dataset()?;
        assert_eq!(
            (raw.spacegroup_number, raw.num_operations, raw.uni_number),
            (123, 16, 1005)
        );
        for choice in [CellChoice::Conventional, CellChoice::Primitive] {
            let preserved = analysis
                .standardize(choice, Idealization::Preserve)?
                .lattice();
            for (actual, original) in preserved
                .into_iter()
                .flatten()
                .zip(lattice.into_iter().flatten())
            {
                assert!((actual - original).abs() <= 4.0 * f64::EPSILON);
            }
            assert_eq!(
                analysis
                    .standardize(choice, Idealization::Refine)?
                    .lattice()[0][1],
                0.0
            );
        }
    }
    assert!(matches!(
        x.analyze().angle_tolerance(PiAngle::ZERO).dataset(),
        Err(SymError::InvalidInput)
    ));
    assert!(matches!(
        x.analyze().angle_tolerance(f64::NEG_INFINITY).dataset(),
        Err(SymError::InvalidInput)
    ));
    for invalid in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(matches!(
            x.analyze().symprec(invalid).dataset(),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            mag.analyze().moment_tolerance(invalid).magnetic_dataset(),
            Err(SymError::InvalidInput)
        ));
    }
    assert!(matches!(
        mag.with_layer(AperiodicAxis::Z)
            .analyze()
            .magnetic_dataset(),
        Err(SymError::InvalidInput)
    ));
    Ok(())
}

#[test]
fn magnetic_family_is_not_the_structural_group_or_a_missing_moment()
-> Result<(), Box<dyn std::error::Error>> {
    let x = Crystal::new(CUBIC, vec![[0.5; 3]], vec![26])?;
    let no_moments = x.analyze().detected_magnetic(1e-8)?;
    assert!(no_moments.magnetic().is_none());
    assert_eq!(no_moments.operations().len(), 48);
    let zero = x
        .clone()
        .with_magnetic(vec![[0.; 3]])?
        .analyze()
        .detected_magnetic(1e-8)?;
    assert_eq!(zero.operations().len(), 96);
    assert_eq!(
        zero.magnetic().unwrap().identification().magnetic_type,
        MagneticType::Grey
    );
    let mag = x.with_magnetic(vec![[0., 0., 1.]])?;
    let dataset = mag.analyze().detected_magnetic(1e-8)?;
    assert_eq!(dataset.structural_group().get(), 221);
    assert_eq!(dataset.structural_hall().get(), 517);
    let magnetic = dataset.magnetic().unwrap();
    assert_eq!(magnetic.uni().get(), 1005);
    assert_eq!(magnetic.family().get(), 123);
    assert_eq!(magnetic.family_hall().get(), 400);
    assert_eq!(magnetic.matched_hall().get(), 400);
    dataset.operations().with_scope(|g| {
        g.with_characters(|h| {
            assert_eq!(h.order(), 8);
            assert!(h.corepresentations().is_some());
            h.exact()?;
            Ok(())
        })
    })?;
    #[cfg(feature = "irrep")]
    dataset.operations().with_scope(|g| {
        let frame = magnetic.input_to_first().unwrap().unwrap();
        let aligned = g.bind_irreps(magnetic.uni(), &frame, 1e-8)?;
        assert!(aligned.points().any(|p| p.summary().label == "GM"));
        Ok::<_, cryspglib::irrep::magnetic_summary::AlignmentError>(())
    })?;
    let mut raw = mag.analyze().magnetic_dataset()?;
    assert_eq!(raw.symmetry_ops().iter()?.len(), 16);
    raw.time_reversals.pop();
    assert!(matches!(
        raw.symmetry_ops().collect(),
        Err(SymError::InvalidInput)
    ));
    Ok(())
}

#[test]
fn type_iv_family_includes_the_anti_translation() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{
        MagneticSpaceGroupType, SpaceGroupType, SymmetryOps, ValidatedMagneticOperationSet,
    };

    let ops = SymmetryOps::from_magnetic_database_with_hall(13, 3)?;
    let family = SymmetryOps::from_database(9)?;
    assert_eq!(ops.len(), 4);
    assert_eq!(ops.len(), family.len());
    for spatial in family.iter() {
        assert!(ops.iter().any(|op| {
            op.rotation == spatial.rotation && op.translation == spatial.translation
        }));
    }
    let id = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?
        .identify(&CUBIC, None, 1e-5)?;
    assert_eq!(id.magnetic_type, MagneticType::AntiTranslation);
    assert_eq!(id.uni_number, 13);
    assert_eq!(id.bns_number, "3.6");
    assert_eq!(id.og_number, "5.5.23");
    assert_eq!(MagneticSpaceGroupType::from_uni(id.uni_number)?.number, 3);
    assert_eq!(SpaceGroupType::from_hall(id.hall_number)?.number, 3);
    assert_eq!(SpaceGroupType::from_hall(id.family_hall_number)?.number, 5);
    assert_eq!(id.spacegroup_number, 5);
    Ok(())
}

#[test]
fn detected_c_centered_antiferromagnet_has_a_primitive_bns_group()
-> Result<(), Box<dyn std::error::Error>> {
    let up = [0., 1., 0.];
    let down = [0., -1., 0.];
    let crystal = Crystal::new(
        [[1., 0., 0.25], [0., 1.25, 0.], [0., 0., 1.6]],
        vec![[0.; 3], [0.5, 0.5, 0.], [0., 0.125, 0.5], [0.5, 0.625, 0.5]],
        vec![26, 26, 27, 27],
    )?
    .with_magnetic(vec![up, down, up, down])?;
    let detected = crystal.analyze().detected_magnetic(1e-8)?;
    let magnetic = detected.magnetic().unwrap();
    assert_eq!(magnetic.uni().get(), 13);
    assert_eq!(magnetic.family().get(), 5);
    assert_ne!(magnetic.family_hall(), magnetic.matched_hall());
    Ok(())
}

#[test]
fn magnetic_identification_rejects_malformed_columns_before_matching() {
    use cryspglib::magnetic_spacegroup::{
        identify_magnetic_space_group_type, identify_with_parent_hall,
    };
    use cryspglib::symmetry::MagneticSymmetry;

    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    for [rotations, translations, flags] in [
        [1, 0, 1],
        [1, 1, 0],
        [1, 2, 1],
        [1, 1, 2],
        [0, 1, 1],
        [0; 3],
    ] {
        let ops = MagneticSymmetry {
            rot: vec![identity; rotations],
            trans: vec![[0.; 3]; translations],
            timerev: vec![false; flags],
        };
        assert!(matches!(
            identify_with_parent_hall(&CUBIC, &ops, Some(1), 1e-5),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            identify_magnetic_space_group_type(&CUBIC, &ops, 1e-5),
            Err(SymError::InvalidInput)
        ));
    }
}

#[test]
fn reciprocal_pairing_and_affine_inverse_preserve_frame_and_winding()
-> Result<(), Box<dyn std::error::Error>> {
    let columns = [[2., 1., 0.], [0., 3., 1.], [0., 0., 4.]];
    let lattice = Lattice::<InputCell>::try_new(columns)?;
    let k = KPoint::try_new([0.5, 0.25, -1.])?;
    let t = Translation::try_new([3., -2., 5.])?;
    let kc = lattice.cartesian_k(k)?;
    let tc = lattice.to_cartesian().map_translation(t)?;
    let pairing: f64 = kc
        .components()
        .into_iter()
        .zip(tc.components())
        .map(|(x, y)| x * y)
        .sum();
    assert!((pairing + 4.0).abs() < 1e-14);
    let transform = Transform::<InputCell, StandardCell>::try_new(columns, [7., -4., 0.25])?;
    let x = Point::try_new([-0.5, 1.5, 3.0])?;
    let back = transform.inverse()?.map_point(transform.map_point(x)?)?;
    for (a, b) in back.components().into_iter().zip(x.components()) {
        assert!((a - b).abs() < 1e-14);
    }
    for scale in [1e-150, 1e150] {
        let lattice = Lattice::<InputCell>::try_new(CUBIC.map(|row| row.map(|v| v * scale)))?;
        assert!((lattice.reciprocal_columns()?[1][1] * scale - 1.).abs() < 1e-14);
    }
    Ok(())
}

#[test]
fn primitive_is_complete_or_absent_and_survives_large_cell_shifts() -> Result<(), SymError> {
    let mut cell = Cell::new(2, TensorRank::NoSpin);
    cell.set_cell(&CUBIC, &[[0.; 3], [3_000_000_000.5, 0.5, 0.5]], &[14, 14])?;
    assert_eq!(cell.position[1], [-0.5; 3]);
    let result = cryspglib::determination::determine_all(&cell, 0, 1e-5, -1.)?;
    assert_eq!(result.primitive().len(), 1);
    assert_eq!(result.primitive().input_to_primitive(), &[0, 0]);
    assert_eq!(
        result.refined().std_mapping_to_primitive.len(),
        result.refined().bravais.len()
    );
    assert!(trim_cell(&mut [], &CUBIC, &cell, 1e-5).is_none());
    for scale in [0., 2., -1.0 / 2147483648.] {
        let invalid = [[scale, 0., 0.], [0., 2., 0.], [0., 0., 2.]];
        assert!(trim_cell(&mut [0; 2], &invalid, &cell, 1e-5).is_none());
    }
    cell.position.clear();
    assert!(matches!(
        cryspglib::primitive::get_primitive(&cell, 1e-5, -1.),
        Err(SymError::InvalidInput)
    ));
    Ok(())
}
