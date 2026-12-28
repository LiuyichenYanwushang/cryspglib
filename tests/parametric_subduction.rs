use cryspglib::irrep::subduction::star::decompose::parametric::{
    classify_p1_volume_with_embedding, subduce_p1_volume_with_embedding,
};
use cryspglib::irrep::subduction::{
    ExactSeitz, Rat, SubductionComponent, SubgroupEmbedding, Vec3R,
};
use cryspglib::irrep::{LabelConvention, isotropy};
use num_complex::Complex64;

const LABELS: [&str; 8] = ["GM1", "Z1", "X1", "U1", "V1", "R1", "Y1", "T1"];
const HALF_COORDS: [[i128; 3]; 8] = [
    [0, 0, 0],
    [0, 0, 1],
    [1, 0, 0],
    [1, 0, 1],
    [1, 1, 0],
    [1, 1, 1],
    [0, 1, 0],
    [0, 1, 1],
];
fn k(x: [i128; 3], den: i128) -> Vec3R {
    Vec3R::new(x.map(|n| Rat::new(n, den).unwrap()))
}

#[test]
fn p1_volume_all_contexts_and_exact_boundary_identities() {
    let mut count = [0; 3];
    for (ordinal, label) in LABELS.into_iter().enumerate() {
        let record = isotropy::isotropy_subgroups(1, label, LabelConvention::Cdml).unwrap()[0];
        assert_eq!(record.ordinal, ordinal);
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
        let mut targets = [0; 8];
        for a in 0i128..4 {
            for b in 0i128..4 {
                for c in 0i128..4 {
                    let q = match ordinal {
                        0 => [a, b, c],
                        1 => [a, b, 2 * c],
                        2 => [2 * a, b, c],
                        3 => [a + c, b, c - a],
                        4 => [a + b, b - a, c],
                        5 => [b + c, a + c, a + b],
                        6 => [a, 2 * b, c],
                        7 => [a, b + c, c - b],
                        _ => unreachable!(),
                    };
                    let parent_collision = [a, b, c].iter().all(|n| n % 2 == 0);
                    let child_collision = q.iter().all(|n| n % 2 == 0);
                    let p = k([a, b, c], 4);
                    let point = classify_p1_volume_with_embedding(&record, &embedding, &p).unwrap();
                    assert_eq!(point.child_wave_vector, k(q, 4));
                    assert_eq!(
                        (point.parent_collision, point.child_collision),
                        (parent_collision, child_collision)
                    );
                    let report = subduce_p1_volume_with_embedding(&record, &embedding, p).unwrap();
                    assert_eq!(report.point(), point);
                    assert_eq!(*report.parent_wave_vectors(), [p, k([-a, -b, -c], 4)]);
                    if child_collision {
                        let i = HALF_COORDS
                            .iter()
                            .position(|x| *x == q.map(|u| u.rem_euclid(4) / 2))
                            .unwrap();
                        let [block] = report.blocks() else {
                            panic!("expected one block")
                        };
                        let [term] = block.targets() else {
                            panic!("expected one target")
                        };
                        assert_eq!(block.points()[0].arm_indices(), &[0, 1]);
                        assert_eq!(term.component, SubductionComponent::Ordinary);
                        assert_eq!(
                            (term.ml, term.irnumber, term.multiplicity, term.dimension),
                            (Some(LABELS[i]), Some(i as u32 + 1), 2, 1)
                        );
                        targets[i] += 1;
                        count[usize::from(!parent_collision)] += 1;
                    } else {
                        assert_eq!(report.blocks().len(), 2);
                        let mut seen = [false; 2];
                        for block in report.blocks() {
                            let [arm] = block.points()[0].arm_indices() else {
                                panic!("expected one parent arm")
                            };
                            assert!(!seen[*arm]);
                            seen[*arm] = true;
                            assert_eq!(*block.q(), k(if *arm == 0 { q } else { q.map(|x| -x) }, 4));
                            let [term] = block.targets() else {
                                panic!("expected one target")
                            };
                            assert!(matches!(
                                term.component,
                                SubductionComponent::Constructed { .. }
                            ));
                            assert_eq!(
                                (term.ml, term.irnumber, term.multiplicity, term.dimension),
                                (None, None, 1, 1)
                            );
                        }
                        assert_eq!(seen, [true, true]);
                        count[2] += 1;
                    }
                    // The total trace is invariant under swapping + and −. Check the
                    // actual target at each indexed arm on a mixed signed translation.
                    let op = ExactSeitz::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], k([-1, 2, -1], 1));
                    let turns = -q[0] + 2 * q[1] - q[2];
                    let phases = [
                        Complex64::new(1., 0.),
                        Complex64::i(),
                        Complex64::new(-1., 0.),
                        -Complex64::i(),
                    ];
                    for block in report.blocks() {
                        let arm = block.points()[0].arm_indices()[0];
                        let signed = if arm == 0 { turns } else { -turns };
                        assert!(
                            (block.target_character(0, &op).unwrap()
                                - phases[signed.rem_euclid(4) as usize])
                                .norm()
                                < 1e-12
                        );
                    }
                    let (source, rebuild) = report.reconstruction();
                    assert_eq!(report.verification_operations().len(), 27);
                    for ((op, got), calc) in report
                        .verification_operations()
                        .iter()
                        .zip(source)
                        .zip(rebuild)
                    {
                        let angle = [a, b, c]
                            .into_iter()
                            .zip(op.translation().as_array())
                            .map(|(n, t)| {
                                assert_eq!(t.denominator(), 1);
                                n * t.numerator()
                            })
                            .sum::<i128>();
                        let want = [2.0, 0.0, -2.0, 0.0][angle.rem_euclid(4) as usize];
                        assert!((*got - Complex64::new(want, 0.0)).norm() < 1e-12);
                        assert!((*calc - Complex64::new(want, 0.0)).norm() < 1e-12);
                    }
                }
            }
        }
        assert_eq!(targets, [if ordinal == 0 { 1 } else { 2 }; 8]);
    }
    assert_eq!(count, [64, 56, 392]);
}

#[test]
fn p1_volume_follows_checked_setting_and_rejects_stale_context() {
    let record = isotropy::isotropy_subgroups(1, "U1", LabelConvention::Cdml).unwrap()[0];
    let standard = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
    let setting = SubgroupEmbedding::probe_embedding(
        &record,
        [[0, 0, 1], [0, -1, 0], [1, 0, 0]],
        1,
        [1, 2, 3, 7],
    )
    .unwrap();
    let p = k([1, 0, 1], 4);
    for (embedding, label) in [(&standard, "X1"), (&setting, "Z1")] {
        let result = subduce_p1_volume_with_embedding(&record, embedding, p).unwrap();
        assert_eq!(result.blocks()[0].targets()[0].ml, Some(label));
    }
    let p = k([1, 0, 1], 4).checked_add(&k([1, 0, 0], 1 << 90)).unwrap();
    let result = subduce_p1_volume_with_embedding(&record, &standard, p).unwrap();
    assert!(!result.point().child_collision);
    assert_eq!(result.blocks().len(), 2);
    let wrong = isotropy::isotropy_subgroups(1, "X1", LabelConvention::Cdml).unwrap()[0];
    assert!(subduce_p1_volume_with_embedding(&wrong, &standard, p).is_err());
    let p2 = isotropy::isotropy_subgroups(3, "Z2", LabelConvention::Cdml).unwrap()[0];
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&p2).unwrap();
    assert!(classify_p1_volume_with_embedding(&p2, &embedding, &p).is_err());
    assert!(subduce_p1_volume_with_embedding(&p2, &embedding, p).is_err());
}

#[test]
fn native_affine_sources_restrict_in_all_low_group_contexts() {
    use cryspglib::irrep::query;
    use cryspglib::irrep::subduction::star::decompose::parametric::{
        parametric_source, subduce_parametric_with_embedding,
    };
    let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let mut contexts = [0; 4];
    let mut calls = 0;
    for (sg, pir, label, rank) in [
        (2, 26, "GP1", 3),
        (3, 51, "F1", 2),
        (3, 52, "G1", 2),
        (3, 53, "GP1GQ1", 3),
        (4, 74, "F1", 2),
        (4, 75, "G1G1", 2),
        (4, 76, "GP1GQ1", 3),
        (5, 91, "B1", 2),
        (5, 92, "GP1GQ1", 3),
    ] {
        let source = parametric_source(sg, pir).unwrap();
        assert_eq!(
            (
                source.parent_sg(),
                source.pir_irnumber(),
                source.label(),
                source.rank()
            ),
            (sg, pir, label, rank)
        );
        for owner in query::irreps_of(sg).iter().filter(|r| !r.spinor) {
            for record in isotropy::isotropy_subgroups(sg, owner.ml, LabelConvention::Cdml).unwrap()
            {
                if matches!(pir, 26 | 51 | 74 | 91) {
                    contexts[(sg - 2) as usize] += 1;
                }
                let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
                // Exact quarter strata, plus generic and negative/mixed parameters.
                for [a, b, c] in (0..4)
                    .flat_map(|a| {
                        (0..4).flat_map(move |b| (0..4).map(move |c| [2 * a, 2 * b, 2 * c]))
                    })
                    .chain([[1, 3, 5], [-2, 1, -5], [-2, 4, 1], [7, 2, -9]])
                {
                    let params = k([a, b, c], 8);
                    let b1 = match pir {
                        51 | 74 | 91 => 0,
                        52 | 75 => 4,
                        _ => b,
                    };
                    let mut arms = vec![[a, b1, c], [-a, -b1, -c]];
                    if matches!(pir, 53 | 76 | 92) {
                        arms.extend([[-a, b, -c], [a, -b, c]]);
                    }
                    let result =
                        subduce_parametric_with_embedding(&record, &embedding, source, params)
                            .unwrap_or_else(|err| {
                                panic!(
                                    "SG{sg} PIR{pir} ordinal {} {params:?}: {err:#?}",
                                    record.ordinal
                                )
                            });
                    assert_eq!(
                        result.parent_arms(),
                        arms.iter().map(|&v| k(v, 8)).collect::<Vec<_>>()
                    );
                    let width = if pir == 75 { 2 } else { 1 };
                    let mut seen = result
                        .blocks()
                        .iter()
                        .flat_map(|blk| blk.points())
                        .flat_map(|point| point.arm_indices().iter().copied())
                        .collect::<Vec<_>>();
                    seen.sort_unstable();
                    assert_eq!(seen, (0..arms.len()).collect::<Vec<_>>());
                    assert_eq!(
                        result
                            .blocks()
                            .iter()
                            .map(|b| b.block_dimension())
                            .sum::<u32>(),
                        arms.len() as u32 * width
                    );
                    let (trace, reconstruct) = result.reconstruction();
                    for ((operation, got), rebuilt) in result
                        .verification_operations()
                        .iter()
                        .zip(trace)
                        .zip(reconstruct)
                    {
                        // Native inversion/C2 permutes the signed slots. Only a pure
                        // translation has diagonal contributions, including at a collision.
                        let expected: f64 = if operation.rotation() == identity {
                            arms.iter()
                                .map(|v| {
                                    let num: i128 = v
                                        .iter()
                                        .zip(operation.translation().as_array())
                                        .map(|(n, t)| {
                                            assert_eq!(2 % t.denominator(), 0);
                                            n * t.numerator() * (2 / t.denominator())
                                        })
                                        .sum();
                                    (std::f64::consts::TAU * num.rem_euclid(16) as f64 / 16.0).cos()
                                })
                                .sum::<f64>()
                                * f64::from(width)
                        } else {
                            0.0
                        };
                        assert!((*got - Complex64::new(expected, 0.0)).norm() < 1e-12);
                        assert!((*rebuilt - Complex64::new(expected, 0.0)).norm() < 1e-12);
                    }
                    calls += 1;
                }
            }
        }
    }
    assert_eq!(contexts, [16, 16, 12, 14]);
    assert_eq!(calls, (64 + 3 * 12 + 2 * 14) * 68);
}

#[test]
fn typed_families_bind_native_slots_and_keep_signed_phase_terms()
-> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::subduction::star::decompose::parametric::{
        ParameterSlot::{Alpha, Gamma},
        ParametricSubductionError,
    };
    use cryspglib::irrep::{archive::PirNumber, isotropy::IsotropyDirection::Label};
    use cryspglib::{
        SpaceGroupNumber,
        exact::{ExactComplex, Phase, Surd},
    };
    let db = |sg| {
        SpaceGroupNumber::new(sg)
            .unwrap()
            .catalog(LabelConvention::Cdml)
    };
    let pir = PirNumber::new(51).unwrap();
    let plane = db(3).parametric::<2>(pir)?;
    assert_eq!(plane.slots(), [Alpha, Gamma]);
    assert_eq!(
        db(3)
            .parametric_sources()
            .iter()
            .map(|s| s.pir_number().get())
            .collect::<Vec<_>>(),
        [51, 52, 53]
    );
    assert!(matches!(
        db(4).parametric::<2>(pir),
        Err(ParametricSubductionError::UnknownSource { .. })
    ));
    assert!(matches!(
        db(3).parametric::<1>(pir),
        Err(ParametricSubductionError::ParameterCount {
            actual: 2,
            requested: 1,
            ..
        })
    ));
    let embedding = db(3).embedding("GM1", Label("P1"))?;
    let other = db(1).embedding("GM1", Label("P1"))?;
    assert!(other.subduce_parametric(plane, [Rat::ZERO; 2]).is_err());
    let translation = |v| ExactSeitz::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], v);
    let x = translation(Vec3R::from_ints([1, 0, 0]));
    let z = translation(Vec3R::from_ints([0, 0, 1]));
    let result = embedding.subduce_parametric(plane, [Rat::new(1, 8)?, Rat::new(1, 7)?])?;
    assert_eq!(
        *result.parameters().as_array(),
        [Rat::new(1, 8)?, Rat::ZERO, Rat::new(1, 7)?]
    );
    assert_eq!(
        result.parent_character(&x)?.exact_value()?,
        Some(ExactComplex::new(Surd::SQRT_2, Surd::ZERO))
    );
    let far = translation(Vec3R::new([
        Rat::from_integer(i128::MIN),
        Rat::ZERO,
        Rat::ZERO,
    ]));
    assert_eq!(
        result.parent_character(&far)?.exact_value()?,
        Some(ExactComplex::from_integer(2))
    );
    let seventh = result.parent_character(&z)?;
    assert_eq!(seventh.exact_value()?, None);
    let phase = Phase::from_turns(1, 7)?;
    assert_eq!(seventh.terms().len(), 2);
    for (i, t) in seventh.terms().iter().enumerate() {
        assert_eq!(
            (t.arm, t.coefficient, t.phase),
            (i, ExactComplex::ONE, [phase, phase.conjugate()][i])
        );
    }
    assert!(
        result
            .parent_character(&translation(k([1, 0, 0], 2)))
            .is_err()
    );
    let origin = embedding.subduce_parametric(plane, [Rat::ZERO; 2])?;
    assert_eq!(origin.parent_character(&x)?.terms().len(), 2);
    for (op, &value) in origin
        .verification_operations()
        .iter()
        .zip(origin.reconstruction().0)
    {
        assert_eq!(
            origin
                .parent_character(op)?
                .exact_value()?
                .unwrap()
                .to_complex(),
            value
        );
    }
    Ok(())
}

#[test]
fn centered_volume_retains_two_full_arms_of_named_target() {
    use cryspglib::irrep::subduction::star::decompose::parametric::{
        parametric_source, subduce_parametric_with_embedding,
    };
    let record = cryspglib::irrep::query::irreps_of(3)
        .iter()
        .filter(|r| !r.spinor)
        .flat_map(|r| isotropy::isotropy_subgroups(3, r.ml, LabelConvention::Cdml).unwrap())
        .find(|r| r.ordinal == 30)
        .unwrap();
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
    for (z, label, id) in [(0, "V1", 89), (2, "L1", 90)] {
        let result = subduce_parametric_with_embedding(
            &record,
            &embedding,
            parametric_source(3, 53).unwrap(),
            k([1, 1, z], 4),
        )
        .unwrap();
        let [block] = result.blocks() else {
            panic!("expected one star")
        };
        let [term] = block.targets() else {
            panic!("expected one target")
        };
        assert_eq!((block.star_size(), block.block_dimension()), (2, 4));
        let mut arms = block
            .points()
            .iter()
            .map(|p| p.arm_indices())
            .collect::<Vec<_>>();
        arms.sort_unstable();
        assert_eq!(arms, vec![&[0, 1], &[2, 3]]);
        assert_eq!(
            (term.ml, term.irnumber, term.dimension, term.multiplicity),
            (Some(label), Some(id), 1, 2)
        );
    }
}

fn context(sg: u8, ordinal: usize) -> cryspglib::irrep::isotropy::IsotropySubgroup {
    use cryspglib::irrep::query;
    query::irreps_of(sg)
        .iter()
        .filter(|r| !r.spinor)
        .flat_map(|r| isotropy::isotropy_subgroups(sg, r.ml, LabelConvention::Cdml).unwrap())
        .find(|r| r.ordinal == ordinal)
        .unwrap()
}

#[test]
fn sg217_keeps_native_source_across_cubic_specializations() {
    use cryspglib::irrep::subduction::star::decompose::parametric::{
        parametric_source, subduce_parametric_with_embedding,
    };
    assert!(parametric_source(1, 9).is_none());
    assert!(parametric_source(220, 9672).is_none());
    let source = parametric_source(217, 9672).unwrap();
    assert_eq!((source.label(), source.rank()), ("LD1LE1", 1));
    let record = context(217, 12125);
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
    assert_eq!(embedding.subgroup_sg(), 220);
    let at = |n, d| {
        let report =
            subduce_parametric_with_embedding(&record, &embedding, source, k([n, 0, 0], d))
                .unwrap();
        assert!(std::ptr::eq(report.source(), source));
        assert_eq!(report.parent_arms().len(), 8);
        let (direct, reconstructed) = report.reconstruction();
        assert_eq!(direct.len(), reconstructed.len());
        assert!(
            direct
                .iter()
                .zip(reconstructed)
                .all(|(x, y)| (x - y).norm() < 1e-7)
        );
        report
    };
    // The order-six stabilizer at 4/3 is S3, with two distinct folded stars.
    let generic = at(4, 3);
    assert_eq!(generic.blocks().len(), 2);
    for block in generic.blocks() {
        assert_eq!(block.star_size(), 4);
        let [t] = block.targets() else {
            panic!("expected one constructed term")
        };
        assert!(matches!(
            t.component,
            SubductionComponent::Constructed { .. }
        ));
        assert_eq!((t.irnumber, t.dimension, t.multiplicity), (None, 1, 1));
    }
    // Compare in public order. At 0 and 1 the folded arms coincide, but the
    // named child representations differ because the translation phase changes.
    for (n, expected) in [(0, [10657, 10660]), (1, [10658, 10661])] {
        let special = at(n, 1);
        let [block] = special.blocks() else {
            panic!("expected one folded star")
        };
        assert_eq!(block.star_size(), 1);
        let terms = block
            .targets()
            .iter()
            .map(|t| (t.irnumber.unwrap(), t.dimension, t.multiplicity))
            .collect::<Vec<_>>();
        assert_eq!(terms, [(expected[0], 1, 2), (expected[1], 3, 2)]);
    }
}

#[test]
fn screw_and_centered_specializations_preserve_exact_target_structure() {
    use cryspglib::irrep::subduction::star::decompose::parametric::{
        parametric_source, subduce_parametric_with_embedding,
    };
    let record = context(4, 40);
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
    let result = subduce_parametric_with_embedding(
        &record,
        &embedding,
        parametric_source(4, 75).unwrap(),
        k([0, 1, 0], 3),
    )
    .unwrap();
    let [block] = result.blocks() else {
        panic!("expected one screw-invariant momentum");
    };
    assert_eq!((block.star_size(), block.block_dimension()), (1, 4));
    assert_eq!(block.points()[0].arm_indices(), &[0, 1]);
    assert_eq!(
        block
            .targets()
            .iter()
            .map(|t| (t.irnumber, t.row_ml, t.multiplicity))
            .collect::<Vec<_>>(),
        [(Some(70), Some("Z1Z2"), 2), (Some(71), Some("Z1Z2"), 2)]
    );
    let screw = ExactSeitz::new([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], k([0, 1, 0], 2));
    let values = [
        block.target_character(0, &screw).unwrap(),
        block.target_character(1, &screw).unwrap(),
    ];
    assert!(
        values
            .iter()
            .all(|z| z.re.abs() < 1e-12 && (z.im.abs() - 1.0).abs() < 1e-12)
    );
    assert!((values[0] + values[1]).norm() < 1e-12);

    let record = context(5, 58);
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
    let result = subduce_parametric_with_embedding(
        &record,
        &embedding,
        parametric_source(5, 92).unwrap(),
        k([1, 1, 0], 4),
    )
    .unwrap();
    assert_eq!(result.blocks().len(), 3);
    for block in result.blocks() {
        let [point] = block.points() else {
            panic!("P1 orbits are singletons");
        };
        let [term] = block.targets() else {
            panic!("one P1 character per momentum");
        };
        match point.arm_indices() {
            [0, 1] => assert_eq!(
                (term.ml, term.irnumber, term.multiplicity),
                (Some("Y1"), Some(7), 2)
            ),
            [2] | [3] => assert_eq!((term.ml, term.irnumber, term.multiplicity), (None, None, 1)),
            i => panic!("unexpected collision {i:?}"),
        }
    }
}
