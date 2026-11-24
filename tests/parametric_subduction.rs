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
