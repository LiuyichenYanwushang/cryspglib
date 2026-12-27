use cryspglib::characters::{CharacterError, WignerType};
use cryspglib::exact::{ExactComplex, Phase};
use cryspglib::spin_group::{
    CollinearMoments, SpinTolerances, detect_collinear_spin_group, detect_coplanar_spin_space_group,
};
use cryspglib::{
    Crystal, HallNumber, OperationKind, SymmetryOp, SymmetryOps, UniNumber,
    ValidatedMagneticOperationSet,
};
use num_complex::Complex64;

const ID: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const C3: [[i32; 3]; 3] = [[0, -1, 0], [1, -1, 0], [0, 0, 1]];
const C3_INV: [[i32; 3]; 3] = [[-1, 1, 0], [-1, 0, 0], [0, 0, 1]];

fn group(mut operations: Vec<SymmetryOp>) -> ValidatedMagneticOperationSet {
    operations.reverse();
    ValidatedMagneticOperationSet::try_from_symmetry_ops(&SymmetryOps { operations }, 1e-8).unwrap()
}

fn triangle(prime_mirrors: bool) -> ValidatedMagneticOperationSet {
    group(
        [ID, C3, C3_INV]
            .into_iter()
            .flat_map(|rotation| {
                let mut mirror = rotation;
                mirror.swap(0, 1);
                [
                    SymmetryOp::new(rotation, [0.; 3], OperationKind::Unitary),
                    SymmetryOp::new(
                        mirror,
                        [0.; 3],
                        OperationKind::from_time_reversal(prime_mirrors),
                    ),
                ]
            })
            .collect(),
    )
}

#[test]
fn nonnormal_subgroup_cosets_and_frobenius_reciprocity() -> Result<(), CharacterError> {
    triangle(false).with_scope(|source| {
        source.with_characters(|g| {
            assert_eq!(g.order(), 6);
            assert_ne!(g.identity().index(), 0);
            assert!(g.corepresentations().is_none());
            assert_eq!(
                g.rows().map(|r| r.dimension()).collect::<Vec<_>>(),
                [1, 1, 2]
            );
            let standard = g.rows().find(|r| r.dimension() == 2).unwrap();
            let exact = g.exact()?;
            let reflection = g
                .elements()
                .find(|&x| x != g.identity() && g.product(x, x) == g.identity())
                .unwrap();
            assert_eq!(g.class(reflection).elements().len(), 3);
            assert_eq!(exact.character(standard, reflection), ExactComplex::ZERO);
            let s = g
                .elements()
                .find(|&x| source.operation(g.source(x)).rotation == C3)
                .unwrap();
            assert_eq!(
                exact.on_class(standard, g.class(s)),
                ExactComplex::from_integer(-1)
            );
            let tensor = exact.tensor(standard, standard)?;
            assert_eq!(tensor, standard.tensor(standard)?);
            assert!(g.rows().all(|r| tensor.multiplicity(r) == 1));
            let induced = g.with_subgroup([reflection, g.identity()], |h, i| {
                assert!(!i.is_normal());
                assert_eq!(i.index(), 3);
                assert_eq!(h.order(), 2);
                assert_eq!(h.identity().index(), 1);
                for x in g.elements() {
                    let (r, y) = i.factor(x);
                    assert!(i.representatives().contains(&r));
                    assert_eq!(g.product(r, i.embed(y)), x);
                    assert_eq!(h.element(i.embed(y)), Some(y));
                }
                let child = h.exact()?;
                let inc = i.exact(&exact, &child);
                for rho in g.rows() {
                    let restricted = inc.restrict(rho)?;
                    assert_eq!(restricted, i.restrict(rho)?);
                    for y in h.elements() {
                        assert_eq!(
                            child.content_character(&restricted, y)?,
                            exact.character(rho, i.embed(y))
                        );
                    }
                    for sigma in h.rows() {
                        assert_eq!(
                            restricted.multiplicity(sigma),
                            inc.induce(sigma)?.multiplicity(rho)
                        );
                    }
                }
                for sigma in h.rows() {
                    let induced = inc.induce(sigma)?;
                    assert_eq!(induced, i.induce(sigma)?);
                    for x in g.elements() {
                        let mut sum = ExactComplex::ZERO;
                        for y in g.elements() {
                            let z = g.product(g.inverse(y), g.product(x, y));
                            if let Some(u) = h.element(z) {
                                sum = sum.checked_add(child.character(sigma, u))?;
                            }
                        }
                        let value = exact.content_character(&induced, x)?;
                        assert_eq!(value.checked_scale(h.order() as i64)?, sum);
                    }
                }
                inc.induce(h.trivial())
            })?;
            assert_eq!(induced.multiplicity(g.trivial()), 1);
            assert_eq!(induced.multiplicity(standard), 1);
            assert_eq!(induced.dimension(), 3);
            g.with_generated_subgroup([s, s], |h, i| {
                assert_eq!(h.order(), 3);
                assert!(i.is_normal());
                let x = h.element(s).unwrap();
                let folded = h.exact()?;
                let inc = i.exact(&exact, &folded);
                let pair = inc.restrict(standard)?;
                assert_eq!(pair, i.restrict(standard)?);
                assert_eq!(pair.terms().len(), 2);
                for &(row, count) in pair.terms() {
                    assert_eq!(count, 1);
                    let dual = folded.dual(row)?;
                    assert_eq!(dual, row.dual()?);
                    assert_ne!(dual, row);
                    assert_eq!(folded.dual(dual)?, row);
                    assert_eq!(
                        folded.character(row, x).checked_conj()?,
                        folded.character(dual, x)
                    );
                    assert_eq!(inc.induce(row)?.terms(), &[(standard, 1)]);
                    assert_eq!(i.induce(row)?.terms(), &[(standard, 1)]);
                }
                Ok(())
            })?;
            assert_eq!(
                g.with_subgroup([], |_, _| Ok(())),
                Err(CharacterError::MissingIdentity)
            );
            assert!(matches!(
                g.with_subgroup([g.identity(), s], |_, _| Ok(())),
                Err(CharacterError::NotClosed { .. })
            ));
            assert!(matches!(
                g.with_subgroup([s, s], |_, _| Ok(())),
                Err(CharacterError::Duplicate { .. })
            ));
            g.with_generated_subgroup([], |h, i| {
                assert!(i.is_normal());
                let regular = i.exact(&exact, &h.exact()?).induce(h.trivial())?;
                assert_eq!(regular, i.induce(h.trivial())?);
                for row in g.rows() {
                    assert_eq!(regular.multiplicity(row), row.dimension());
                }
                for x in g.elements() {
                    let expected = if x == g.identity() { 6 } else { 0 };
                    assert_eq!(
                        exact.content_character(&regular, x)?,
                        ExactComplex::from_integer(expected)
                    );
                }
                Ok(())
            })
        })
    })
}

#[test]
fn cyclic_restriction_and_induction_reconstruct_radical_phases() -> Result<(), CharacterError> {
    let translations = group(
        (0..24)
            .map(|i| SymmetryOp::new(ID, [i as f64 / 24., 0., 0.], OperationKind::Unitary))
            .collect(),
    );
    let phase = |k| Phase::from_turns(k, 24).unwrap().exact_value().unwrap();
    translations.with_scope(|source| {
        source.with_characters(|g| {
            let parent = g.exact()?;
            let generator = g.elements().next().unwrap();
            let rho = g
                .rows()
                .find(|&r| parent.character(r, generator) == phase(1))
                .unwrap();
            let dual = parent.dual(rho)?;
            let square = parent.tensor(rho, rho)?;
            g.with_generated_subgroup([g.product(generator, generator)], |h, i| {
                assert_eq!(h.order(), 12);
                let child = h.exact()?;
                let inc = i.exact(&parent, &child);
                let down = inc.restrict(rho)?;
                assert_eq!(down.dimension(), 1);
                let sigma = down.terms()[0].0;
                let up = inc.induce(sigma)?;
                assert_eq!(up.terms().len(), 2);
                for r in g.rows() {
                    assert_eq!(inc.restrict(r)?.multiplicity(sigma), up.multiplicity(r));
                }
                let mut x = g.identity();
                for k in 0..24 {
                    assert_eq!(parent.character(dual, x), phase(-k));
                    assert_eq!(parent.content_character(&square, x)?, phase(2 * k));
                    let expected = if k % 2 == 0 {
                        assert_eq!(
                            child.content_character(&down, h.element(x).unwrap())?,
                            phase(k)
                        );
                        phase(k).checked_scale(2)?
                    } else {
                        ExactComplex::ZERO
                    };
                    assert_eq!(parent.content_character(&up, x)?, expected);
                    x = g.product(x, generator);
                }
                Ok(())
            })
        })
    })
}

#[test]
fn conjugate_linear_cosets_distinguish_all_three_wigner_types() -> Result<(), CharacterError> {
    let grey = group(
        [ID, C3, C3_INV]
            .into_iter()
            .flat_map(|r| {
                [OperationKind::Unitary, OperationKind::Antiunitary]
                    .map(|k| SymmetryOp::new(r, [0.; 3], k))
            })
            .collect(),
    );
    for (set, kinds) in [
        (grey, vec![WignerType::A, WignerType::C]),
        (triangle(true), vec![WignerType::A; 3]),
    ] {
        set.with_scope(|s| {
            s.with_characters(|h| {
                assert_eq!(h.order(), 3);
                for a in s.antiunitary_coset() {
                    assert!(h.element(a).is_none());
                }
                let table = h.exact()?;
                let mut seen = vec![0; h.rows().len()];
                assert_eq!(
                    h.corepresentations()
                        .unwrap()
                        .map(|c| c.kind())
                        .collect::<Vec<_>>(),
                    kinds
                );
                for c in h.corepresentations().unwrap() {
                    let down = c.restriction();
                    assert_eq!(down.dimension(), c.dimension());
                    for &(row, n) in down.terms() {
                        assert_eq!(n, 1);
                        seen[row.index()] += 1;
                        let mut sum = ExactComplex::ZERO;
                        for a in s.antiunitary_coset() {
                            let x = h.element(s.product(a, a)).unwrap();
                            sum = sum.checked_add(table.character(row, x))?;
                        }
                        assert_eq!(
                            sum,
                            ExactComplex::from_integer(if c.kind() == WignerType::A {
                                3
                            } else {
                                0
                            })
                        );
                    }
                    for x in h.elements() {
                        assert_eq!(c.character(x), down.character(x));
                        if c.kind() == WignerType::C {
                            let value = if x == h.identity() { 2 } else { -1 };
                            assert_eq!(
                                table.content_character(&down, x)?,
                                ExactComplex::from_integer(value)
                            );
                        }
                    }
                }
                assert_eq!(seen, [1, 1, 1]);
                Ok(())
            })
        })?;
    }
    let anti_four = group(
        (0..4)
            .map(|i| {
                SymmetryOp::new(
                    ID,
                    [0., 0., i as f64 / 4.],
                    OperationKind::from_time_reversal(i % 2 == 1),
                )
            })
            .collect(),
    );
    anti_four.with_scope(|g| {
        g.with_characters(|t| {
            let exact = t.exact()?;
            let b = t
                .corepresentations()
                .unwrap()
                .find(|c| c.kind() == WignerType::B)
                .unwrap();
            let a = g.antiunitary_coset().next().unwrap();
            let square = t.element(g.product(a, a)).unwrap();
            let down = b.restriction();
            assert_eq!(down.terms().len(), 1);
            assert_eq!(down.terms()[0].1, 2);
            assert_eq!(
                exact.character(down.terms()[0].0, square),
                ExactComplex::from_integer(-1)
            );
            assert_eq!(
                exact.content_character(&down, square)?,
                ExactComplex::from_integer(-2)
            );
            assert_eq!(b.dimension(), 2);
            assert!((b.indicator() + 1.).norm() < 1e-12);
            Ok(())
        })
    })
}

#[test]
fn rational_phases_outside_the_24th_roots_do_not_get_fitted() -> Result<(), CharacterError> {
    let five = group(
        (0..5)
            .map(|i| SymmetryOp::new(ID, [i as f64 / 5., 0., 0.], OperationKind::Unitary))
            .collect(),
    );
    five.with_scope(|g| {
        g.with_characters(|h| {
            assert_eq!(h.rows().len(), 5);
            assert!(matches!(
                h.exact(),
                Err(CharacterError::UnsupportedOrder { order: 5, .. })
            ));
            assert!(matches!(
                h.with_generated_subgroup([], |k, i| {
                    let child = k.exact()?;
                    i.exact(&h.exact()?, &child).induce(k.trivial())
                }),
                Err(CharacterError::UnsupportedOrder { order: 5, .. })
            ));
            let point = h.elements().find(|&x| x != h.identity()).unwrap();
            for n in 0..5 {
                let z = Phase::from_turns(n, 5)?.to_complex();
                assert!(h.rows().any(|r| (r.character(point) - z).norm() < 1e-12));
            }
            Ok(())
        })
    })
}

#[test]
fn real_collinear_and_coplanar_groups_bind_distinct_projection_images()
-> Result<(), Box<dyn std::error::Error>> {
    let cubic = Crystal::new(ID.map(|r| r.map(f64::from)), vec![[0.; 3]], vec![26])?;
    let group = detect_collinear_spin_group(
        &cubic,
        CollinearMoments::Signed(&[2.]),
        SpinTolerances::default(),
    )?;
    group.with_scope(|g| {
        g.with_characters(|t| {
            assert_eq!(t.order(), 48);
            assert_eq!(t.rows().len(), 10);
            let exact = t.exact()?;
            for x in t.elements() {
                assert!(g.operation(t.source(x)).kind.is_unitary());
                assert_eq!(exact.character(t.trivial(), x), ExactComplex::ONE);
            }
            assert!(
                t.corepresentations()
                    .unwrap()
                    .all(|c| c.kind() == WignerType::A)
            );
            t.with_subgroup(t.elements().rev(), |h, i| {
                let child = h.exact()?;
                let inc = i.exact(&exact, &child);
                assert_eq!(i.index(), 1);
                for row in t.rows() {
                    let down = inc.restrict(row)?;
                    assert_eq!(down.terms().len(), 1);
                    assert_eq!(inc.induce(down.terms()[0].0)?.terms(), &[(row, 1)]);
                }
                Ok(())
            })
        })
    })?;
    let chain = Crystal::new(
        [[1., 0., 0.], [0.17, 1.37, 0.], [0.23, 0.31, 1.91]],
        vec![[0.; 3], [1. / 3., 0., 0.], [2. / 3., 0., 0.]],
        vec![26; 3],
    )?;
    let moments = [0, 1, 2].map(|i| {
        let z = Phase::from_turns(i, 3).unwrap().to_complex();
        [z.re, z.im, 0.]
    });
    let ssg = detect_coplanar_spin_space_group(&chain, &moments, SpinTolerances::default())?;
    ssg.with_scope(|g| {
        g.with_characters(|full| {
            assert_eq!(full.order(), 6);
            assert_eq!(full.rows().len(), 3);
            full.exact()?;
            g.with_spatial_characters(|space| {
                assert_eq!(space.order(), ssg.spatial_space_group().len());
                assert!(space.corepresentations().is_none());
                space.exact()?;
                for x in g.elements() {
                    assert!(space.element(g.spatial(x)).is_some());
                }
                Ok(())
            })?;
            g.with_spin_characters(|spin| {
                assert_eq!(2 * spin.order(), ssg.spin_point_group().len());
                assert!(spin.corepresentations().is_some());
                spin.exact()?;
                for x in g.elements() {
                    assert_eq!(spin.element(g.spin(x)).is_some(), full.element(x).is_some());
                }
                Ok(())
            })
        })
    })?;
    Ok(())
}

#[cfg(feature = "irrep")]
#[test]
fn primitive_character_tables_recover_every_gamma_constituent()
-> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
    let mut total = 0;
    let mut tensors = 0;
    for n in 1..=230 {
        SpaceGroupNumber::new(n)
            .unwrap()
            .catalog(Cdml)
            .with_gamma(|g| {
                g.with_characters(|t| {
                    assert_eq!(g.irreps().len(), t.rows().len());
                    let ids = t
                        .rows()
                        .map(|r| g.identify(t, r))
                        .collect::<Result<Vec<_>, _>>()?;
                    let exact = t.exact()?;
                    for (id, v) in g.irreps() {
                        let row = t.rows().find(|r| ids[r.index()] == id).unwrap();
                        for x in t.elements() {
                            assert!(
                                (exact.character(row, x).to_complex() - v.character(t.source(x)))
                                    .norm()
                                    < 1e-11
                            );
                        }
                        total += 1;
                        for other in t.rows() {
                            let exact_product = exact.tensor(row, other)?;
                            assert_eq!(exact_product, row.tensor(other)?);
                            let w = g.realize(ids[other.index()]).unwrap();
                            let content = v.tensor(&w).unwrap().content().unwrap();
                            assert_eq!(content.terms().len(), exact_product.terms().len());
                            for &(r, m) in exact_product.terms() {
                                assert!(content.terms().contains(&(ids[r.index()], m)));
                            }
                            tensors += 1;
                        }
                    }
                    Ok(())
                })?;
                Ok(())
            })?;
    }
    assert_eq!((total, tensors), (1382, 9718));
    Ok(())
}

#[test]
#[ignore = "certify all conventional Hall and magnetic UNI finite quotients"]
fn audit_all_finite_tables() {
    use rayon::prelude::*;
    let totals: Vec<_> = (0..530 + 1651)
        .into_par_iter()
        .map(|i: usize| {
            let ops = if i < 530 {
                SymmetryOps::from_hall_number(HallNumber::try_from(i + 1).unwrap())
            } else {
                SymmetryOps::from_uni_number(UniNumber::try_from(i + 1 - 530).unwrap())
            }
            .unwrap();
            let set = group(ops.operations);
            set.with_scope(|s| {
                s.with_characters(|h| {
                    let table = h.exact()?;
                    assert_eq!(h.order(), s.unitary_kernel().count());
                    assert_eq!(h.rows().len(), h.classes().len());
                    assert_eq!(
                        h.corepresentations().is_some(),
                        s.antiunitary_coset().next().is_some()
                    );
                    for x in h.elements() {
                        assert_eq!(s.inverse(h.source(x)), h.source(h.inverse(x)));
                        assert_eq!(h.product(x, h.inverse(x)), h.identity());
                        assert_eq!(table.character(h.trivial(), x).to_complex(), Complex64::ONE);
                    }
                    let mut kinds = [0usize; 3];
                    if let Some(coreps) = h.corepresentations() {
                        for c in coreps {
                            kinds[match c.kind() {
                                WignerType::A => 0,
                                WignerType::B => 1,
                                WignerType::C => 2,
                            }] += 1;
                        }
                        assert_eq!(kinds[0] + kinds[1] + 2 * kinds[2], h.rows().len());
                    }
                    Ok((h.rows().len(), kinds))
                })
            })
            .unwrap_or_else(|e| panic!("table {i}: {e}"))
        })
        .collect();
    let rows = totals.iter().map(|t| t.0).sum::<usize>();
    let kinds: [usize; 3] = std::array::from_fn(|i| totals.iter().map(|t| t.1[i]).sum());
    eprintln!(
        "Finite tables: groups={} rows={rows} Wigner={kinds:?}",
        totals.len()
    );
    assert_eq!((totals.len(), rows, kinds), (2181, 15321, [8300, 39, 505]));
}
