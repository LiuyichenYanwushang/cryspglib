use super::*;

// Independent archive identities: first PIR and CIR in each four-character
// family, in LD/Q/G/H order. The two numbering schemes are never equated.
const FAMILIES: [(&str, &str, i128, i128); 4] = [
    ("LD", "LE", 0, 0),
    ("Q", "QA", 1, 1),
    ("G", "GA", 1, 0),
    ("H", "HA", 0, 1),
];
const FIRST_IDS: [[(u32, u32); 4]; 3] = [
    [(711, 761), (755, 805), (761, 811), (765, 815)],
    [(786, 836), (821, 880), (826, 886), (830, 890)],
    [(851, 911), (884, 955), (889, 961), (893, 965)],
];

fn native(sg: u8, x: i128, y: i128, character: u32, b: Rat, op: &ExactSeitz) -> C {
    let t = op.translation();
    assert_eq!((t.get(0).denominator(), t.get(1).denominator()), (1, 1));
    let rx = op.rotation()[0][0];
    let ry = op.rotation()[1][1];
    assert!(matches!(rx, 1 | -1) && matches!(ry, 1 | -1));
    assert_eq!(op.rotation(), [[rx, 0, 0], [0, ry, 0], [0, 0, 1]]);
    let half = match sg {
        25 => false,
        26 => ry == -1,
        27 => rx != ry,
        _ => unreachable!(),
    };
    let z2 = t.get(2).checked_mul(r(2, 1)).unwrap();
    assert_eq!(z2.denominator(), 1);
    assert_eq!(z2.numerator().rem_euclid(2), i128::from(half));
    let bits = match character {
        0 => 0,
        1 => 3,
        2 => 2,
        3 => 1,
        _ => unreachable!(),
    };
    let negative = (rx < 0 && bits & 1 != 0) ^ (ry < 0 && bits & 2 != 0);
    let odd = (x * t.get(0).numerator() + y * t.get(1).numerator()).rem_euclid(2) != 0;
    let theta = std::f64::consts::TAU * b.checked_mul(t.get(2)).unwrap().principal_angle().to_f64();
    let phase = C::new(theta.cos(), theta.sin());
    if negative ^ odd { -phase } else { phase }
}

#[test]
fn certified_gamma_pairs_reconstruct_in_every_fixed_orthorhombic_context() {
    // The fixture is generated from raw fixed-k CIR rows and an independent
    // exact forward embedding, not from the production target solver.
    let mut endpoints = std::collections::BTreeMap::new();
    for line in include_str!("../physical_orthorhombic_line_boundaries.tsv")
        .lines()
        .skip(1)
    {
        let columns: [&str; 13] = line.split('\t').collect::<Vec<_>>().try_into().unwrap();
        let (n, d) = columns[4].split_once('/').unwrap_or((columns[4], "1"));
        let b = r(n.parse().unwrap(), d.parse().unwrap());
        let key = (
            columns[0].parse::<u32>().unwrap(),
            columns[2].parse::<usize>().unwrap(),
            b.numerator(),
            b.denominator(),
        );
        assert!(endpoints.insert(key, columns).is_none());
    }
    assert_eq!(endpoints.len(), 5_760);
    let mut calls = 0;
    let mut matrices = 0;
    for (sg, ids) in (25..=27).zip(FIRST_IDS) {
        let contexts = fixed_contexts_for(sg);
        assert_eq!(contexts.len(), if sg == 25 { 32 } else { 24 });
        // The fixed record specifies the geometry, not a filter on the line offset.
        for ((name, partner, x, y), (pir, cir)) in FAMILIES.into_iter().zip(ids) {
            for character in 0..4 {
                let n = character + 1;
                let seed = format!("{name}{n}");
                let label = format!("{seed}{partner}{n}");
                let s = physical_line_source(sg, &label).unwrap();
                assert_eq!(
                    (s.parent_sg(), s.label(), s.seed_label()),
                    (sg, label.as_str(), seed.as_str())
                );
                assert_eq!(
                    (s.pir_irnumber(), s.seed_irnumber()),
                    (pir + character, cir + character)
                );
                assert_eq!(
                    (s.offset(), s.direction()),
                    (
                        Vec3R::new([r(x, 2), r(y, 2), Rat::ZERO]),
                        Vec3R::from_ints([0, 0, 1])
                    )
                );
                assert_eq!(s.seed_table().is_some(), x == 0 && y == 0);
                assert!(physical_line_source(sg, &seed).is_none());
                let period = if sg == 25 { 1 } else { 2 };
                assert_eq!(s.parent_character_period(), r(period, 1));
                for record in &contexts {
                    let e = SubgroupEmbedding::from_isotropy_subgroup(record).unwrap();
                    let p = partition_physical_line_with_embedding(record, &e, s).unwrap();
                    assert_eq!(p.parent_collision_step(), r(1, 2));
                    // Independent congruences, evaluated directly rather than using
                    // the production parameter-step solver or its boundary samples.
                    let z_basis = e.subgroup_lattice().rows().rows().map(|row| row[2]);
                    let kind = |b: Rat| {
                        let twice = b.checked_add(b).unwrap();
                        let integral = |t: Rat| twice.checked_mul(t).unwrap().denominator() == 1;
                        if z_basis.iter().any(|&t| !integral(t)) {
                            PhysicalLineKind::DistinctMomenta
                        } else if e
                            .representatives()
                            .iter()
                            .any(|o| !integral(o.translation().get(2)))
                        {
                            PhysicalLineKind::DistinctCharactersAtOneMomentum
                        } else {
                            PhysicalLineKind::RepeatedCharacter
                        }
                    };
                    use PhysicalLineKind::{DistinctMomenta, RepeatedCharacter};
                    let step = [r(1, 4), r(1, 2)]
                        .into_iter()
                        .find(|&b| kind(b) != DistinctMomenta)
                        .unwrap();
                    let char_step = [r(1, 4), r(1, 2), Rat::ONE]
                        .into_iter()
                        .find(|&b| kind(b) == RepeatedCharacter)
                        .unwrap();
                    assert_eq!(p.momentum_collision_step(), step);
                    assert_eq!(p.character_equivalence_step(), char_step);
                    let turns = r(period, 1).checked_div(step).unwrap();
                    assert_eq!(turns.denominator(), 1);
                    assert_eq!(p.boundaries().len(), turns.numerator() as usize);
                    for (i, point) in p.boundaries().iter().enumerate() {
                        let b = step.checked_mul(r(i as i128, 1)).unwrap();
                        assert_eq!(point.parameter, b);
                        assert_eq!(point.kind, kind(b));
                        assert_eq!(
                            point.parent_conjugate_stars_coincide,
                            matches!(b.denominator(), 1 | 2)
                        );
                    }
                    for large in [r(i128::MIN, 1), r(i128::MAX, 1)] {
                        assert_eq!(p.kind_at(&large), RepeatedCharacter);
                    }
                    for edge in [r(-1, i128::MAX), r(i128::MAX - 1, i128::MAX)] {
                        assert_eq!(p.kind_at(&edge), DistinctMomenta);
                    }
                    let mut verify = |b: Rat| {
                        assert_eq!(
                            p.kind_at(&b),
                            kind(b),
                            "SG{sg} {label} ordinal={} b={b:?}",
                            record.ordinal
                        );
                        assert_eq!(
                            p.kind_at(&b.checked_sub(r(period * 7, 1)).unwrap()),
                            kind(b)
                        );
                        let report = subduce_physical_line_with_embedding(record, &e, s, b)
                            .unwrap_or_else(|err| {
                                panic!("SG{sg} {label} ordinal={} b={b:?}: {err:?}", record.ordinal)
                            });
                        assert_eq!(report.covered_dimension(), 2);
                        assert_eq!(
                            report.source().components(),
                            [
                                SubductionComponent::RealificationSeed {
                                    irnumber: cir + character
                                },
                                SubductionComponent::RealificationConjugate {
                                    irnumber: cir + character
                                },
                            ]
                        );
                        let k = Vec3R::new([r(x, 2), r(y, 2), b]);
                        assert_eq!(report.wave_vectors(), &[k, k.checked_neg().unwrap()]);
                        assert_eq!(
                            report.conjugate_stars_coincide(),
                            matches!(b.denominator(), 1 | 2)
                        );
                        let multiplicities: Vec<_> = report
                            .blocks()
                            .iter()
                            .flat_map(|block| {
                                block.targets().iter().map(|target| target.multiplicity)
                            })
                            .collect();
                        match kind(b) {
                            PhysicalLineKind::DistinctMomenta => {
                                assert_eq!(
                                    (report.blocks().len(), multiplicities.as_slice()),
                                    (2, &[1, 1][..])
                                );
                                assert!(
                                    report
                                        .blocks()
                                        .iter()
                                        .flat_map(|b| b.targets())
                                        .all(|t| t.ml.is_none() && t.irnumber.is_none())
                                );
                            }
                            PhysicalLineKind::DistinctCharactersAtOneMomentum => assert_eq!(
                                (report.blocks().len(), multiplicities.as_slice()),
                                (1, &[1, 1][..])
                            ),
                            PhysicalLineKind::RepeatedCharacter => assert_eq!(
                                (report.blocks().len(), multiplicities.as_slice()),
                                (1, &[2][..])
                            ),
                        }
                        let (matrices, ordered_slots) = verify_native_matrix(&report, |b, op| {
                            native(sg, x, y, character, b, op)
                        });
                        let key = (
                            pir + character,
                            record.ordinal,
                            b.numerator(),
                            b.denominator(),
                        );
                        let endpoint = endpoints.remove(&key);
                        assert_eq!(endpoint.is_some(), kind(b) != DistinctMomenta, "{key:?}");
                        if let Some(columns) = endpoint {
                            assert_eq!(columns[1], label);
                            assert_eq!(columns[3].parse::<u8>().unwrap(), e.subgroup_sg());
                            // Slots were identified by full complex eigenlines,
                            // not by target sort order or total (real) trace.
                            for ((block, target), i) in ordered_slots.into_iter().zip([5, 9]) {
                                let got = &report.blocks()[block].targets()[target];
                                let cir = columns[i + 1].parse().unwrap();
                                let component = if columns[i + 2].is_empty() {
                                    SubductionComponent::Ordinary
                                } else {
                                    SubductionComponent::Constituent {
                                        index: columns[i + 2].parse().unwrap(),
                                        irnumber: cir,
                                    }
                                };
                                assert_eq!(
                                    (got.ml, got.irnumber, got.row_ml, got.component),
                                    (Some(columns[i]), Some(cir), Some(columns[i + 3]), component),
                                    "{key:?} slot={i}"
                                );
                            }
                        }
                        matrices
                    };
                    for point in p.boundaries() {
                        assert_ne!(kind(point.parameter), PhysicalLineKind::DistinctMomenta);
                        matrices += verify(point.parameter);
                        calls += 1;
                    }
                    for (left, right) in p.intervals() {
                        assert_eq!(right.checked_sub(left).unwrap(), step);
                        for n in [1, 2, 3] {
                            let inside = left
                                .checked_add(step.checked_mul(r(n, 4)).unwrap())
                                .unwrap();
                            assert_eq!(kind(inside), PhysicalLineKind::DistinctMomenta);
                            matrices += verify(inside);
                            calls += 1;
                        }
                    }
                    for b in [r(-13, 12), r(period, 1)] {
                        matrices += verify(b);
                        calls += 1;
                    }
                }
            }
        }
    }
    assert!(
        endpoints.is_empty(),
        "fixture row without a corresponding exact point cell"
    );
    assert_eq!((calls, matrices), (20_480, 662_400));
    eprintln!("SG25–27: {calls} pointwise subductions, {matrices} complete native matrices");
}

#[test]
fn unit_shift_permutes_nonsymmorphic_labels_not_momenta() {
    for (sg, peer) in [(25, [1, 2, 3, 4]), (26, [3, 4, 1, 2]), (27, [2, 1, 4, 3])] {
        let record = fixed_contexts_for(sg)
            .into_iter()
            .find(|r| r.record.sg == usize::from(sg))
            .unwrap();
        let e = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
        for (name, partner, _, _) in FAMILIES {
            for (i, j) in (1..=4).zip(peer) {
                let source =
                    |n| physical_line_source(sg, &format!("{name}{n}{partner}{n}")).unwrap();
                let run =
                    |n, b| subduce_physical_line_with_embedding(&record, &e, source(n), b).unwrap();
                let base = run(i, r(1, 7));
                let shifted = run(i, r(8, 7));
                let transported = run(j, r(1, 7));
                let (a, b, c) = (
                    base.reconstruction().0,
                    shifted.reconstruction().0,
                    transported.reconstruction().0,
                );
                for (&v, &w) in b.iter().zip(c) {
                    near(v, w);
                }
                assert_eq!(a.iter().zip(b).all(|(v, w)| (v - w).norm() < 1e-9), i == j);
                assert_eq!(
                    shifted.conjugate_stars_coincide(),
                    base.conjugate_stars_coincide()
                );
            }
        }
    }
}
