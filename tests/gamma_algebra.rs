use cryspglib::SpaceGroupNumber;
use cryspglib::exact::{ExactComplex, Phase, Surd};
use cryspglib::irrep::{
    Catalog,
    LabelConvention::{Bc, Cdml},
    gamma::{Gamma, GammaError, Rep},
    isotropy::IsotropyDirection::{Index, Label},
    query::irreps_of,
    types::{IrrepId, KVector},
};
use num_complex::Complex64;
use std::collections::BTreeSet;

fn catalog(sg: u8) -> Catalog {
    SpaceGroupNumber::new(sg).unwrap().catalog(Cdml)
}

fn close(x: Complex64, y: Complex64) {
    assert!((x - y).norm() < 1e-8, "{x} != {y}");
}

fn check_law<'g>(g: Gamma<'g>, rep: &Rep<'g>) {
    let d = rep.dimension();
    for x in g.elements() {
        for y in g.elements() {
            let a = rep.matrix(x);
            let b = rep.matrix(y);
            let c = rep.matrix(g.product(x, y));
            for i in 0..d {
                for j in 0..d {
                    close(
                        (0..d).map(|k| a[i * d + k] * b[k * d + j]).sum(),
                        c[i * d + j],
                    );
                }
            }
        }
    }
}

#[test]
fn complex_basis_resolves_every_ordinary_gamma_record() {
    let mut ids = BTreeSet::new();
    let mut owners = 0;
    let mut dims = [0; 3];
    for sg in 1..=230 {
        catalog(sg)
            .with_gamma(|g| {
                for x in g.elements() {
                    assert_eq!(g.product(x, g.inverse(x)), g.identity());
                    assert_eq!(g.product(g.inverse(x), x), g.identity());
                }
                let exact = g.exact()?;
                g.with_characters(|t| {
                    let proof = t.exact()?;
                    for row in t.rows() {
                        assert_eq!(exact.identify_exact(t, &proof, row)?, g.identify(t, row)?);
                    }
                    Ok(())
                })?;
                let mut squares = 0;
                for (ir, action) in g.irreps() {
                    let algebraic = exact.realize(ir)?;
                    assert_eq!(algebraic.content()?.terms(), &[(ir, 1)]);
                    for x in g.elements() {
                        assert!(
                            algebraic
                                .matrix(x)
                                .iter()
                                .map(|z| z.to_complex())
                                .eq(action.matrix(x).iter().copied())
                        );
                    }
                    assert!(ids.insert(ir.irnumber()));
                    dims[ir.dimension() - 1] += 1;
                    assert_eq!(action.dimension(), ir.dimension());
                    assert_eq!(action.content()?.terms(), &[(ir, 1)]);
                    assert_eq!(g.hom_dim(&action, &action)?, 1);
                    squares += ir.dimension().pow(2);
                }
                assert_eq!(squares, g.elements().len());
                for record in irreps_of(sg)
                    .iter()
                    .filter(|r| r.k_vector() == KVector::new([0; 3], 1))
                {
                    if record.spinor {
                        let id = record.id();
                        assert!(matches!(g.rep_by_id(id), Err(GammaError::Spinor(x)) if x == id));
                        continue;
                    }
                    owners += 1;
                    let numerical = g.rep(record.ml)?;
                    let algebraic = exact.rep(record.ml)?;
                    let actual = numerical.content()?;
                    assert_eq!(algebraic.content()?, actual);
                    for x in g.elements() {
                        assert!(
                            algebraic
                                .matrix(x)
                                .iter()
                                .map(|z| z.to_complex())
                                .eq(numerical.matrix(x).iter().copied())
                        );
                    }
                    assert_eq!(actual.dimension(), usize::from(record.dim));
                    let expected = if record.compound_metadata().is_some() {
                        2
                    } else {
                        1
                    };
                    assert_eq!(actual.terms().len(), expected);
                    for (ir, count) in actual.terms() {
                        assert_eq!((ir.owner(), *count), (record.id(), 1));
                    }
                }
                Ok(())
            })
            .unwrap_or_else(|e| panic!("SG {sg}: {e:?}"));
    }
    assert_eq!((owners, ids.len(), dims), (1313, 1382, [1118, 177, 87]));
}

fn reconstruct<'g>(g: Gamma<'g>, v: &Rep<'g>) -> Result<(), GammaError> {
    let dec = v.decompose()?;
    assert_eq!(dec.content(), &v.content()?);
    assert!(dec.residual() < 1e-10);
    let n = v.dimension();
    let u = dec.basis();
    assert_eq!(u.len(), n * n);
    let mut seen = Vec::new();
    let mut reconstructed = vec![Complex64::ZERO; n * n * g.elements().len()];
    for (ir, columns) in dec.blocks() {
        let block = g.realize(ir)?;
        assert_eq!(columns.len(), block.dimension());
        seen.extend(columns.clone());
        for (k, x) in g.elements().enumerate() {
            for i in 0..n {
                for j in 0..n {
                    for (a, ca) in columns.clone().enumerate() {
                        for (b, cb) in columns.clone().enumerate() {
                            reconstructed[k * n * n + i * n + j] += u[i * n + ca]
                                * block.matrix(x)[a * ir.dimension() + b]
                                * u[j * n + cb].conj();
                        }
                    }
                }
            }
        }
    }
    assert!(seen.into_iter().eq(0..n));
    for (k, x) in g.elements().enumerate() {
        for (i, &entry) in v.matrix(x).iter().enumerate() {
            close(reconstructed[k * n * n + i], entry);
        }
    }
    Ok(())
}

#[test]
fn cubic_vector_square_resolves_strain_and_axial_signs() -> Result<(), GammaError> {
    catalog(221).with_gamma(|g| {
        let v = g.rep("GM4-")?;
        let rank2 = v.tensor(&v)?;
        let strain = v.symmetric_square()?;
        let axial = v.exterior_square()?;
        assert_eq!(rank2.content()?.to_string(), "GM1+ ⊕ GM3+ ⊕ GM4+ ⊕ GM5+");
        assert_eq!(strain.content()?.to_string(), "GM1+ ⊕ GM3+ ⊕ GM5+");
        assert_eq!(axial.content()?.to_string(), "GM4+");
        assert_eq!(strain.direct_sum(&axial)?.content()?, rank2.content()?);
        assert_eq!(g.hom_dim(&g.trivial(), &strain)?, 1);
        for x in g.elements() {
            let r = g.operation(x).rotation();
            for (i, m) in v.matrix(x).iter().enumerate() {
                close(*m, Complex64::from(r[i / 3][i % 3] as f64));
            }
            let squared = v.character(g.product(x, x));
            close(strain.character(x), (rank2.character(x) + squared) * 0.5);
            close(axial.character(x), (rank2.character(x) - squared) * 0.5);
        }
        reconstruct(g, &rank2)?;
        let dec = rank2.decompose()?;
        let isotropic = dec
            .blocks()
            .find(|(ir, _)| ir.cdml() == "GM1+")
            .unwrap()
            .1
            .start;
        for i in 0..9 {
            let expected = if i % 4 == 0 {
                1.0 / 3.0_f64.sqrt()
            } else {
                0.0
            };
            close(dec.basis()[i * 9 + isotropic], Complex64::from(expected));
        }
        check_law(g, &rank2);
        check_law(g, &strain);
        check_law(g, &axial);
        Ok(())
    })
}

#[test]
fn complex_pair_uses_two_actual_cir_rows() -> Result<(), GammaError> {
    catalog(75).with_gamma(|g| {
        let pair = g.rep("GM3GM4")?;
        let (_, a) = g.irreps().find(|(ir, _)| ir.irnumber() == 3790).unwrap();
        let (_, b) = g.irreps().find(|(ir, _)| ir.irnumber() == 3791).unwrap();
        let c4 = g
            .elements()
            .find(|&x| g.operation(x).rotation() == [[0, -1, 0], [1, 0, 0], [0, 0, 1]])
            .unwrap();
        close(a.character(c4), Complex64::I);
        close(b.character(c4), -Complex64::I);
        assert_eq!(g.hom_dim(&pair, &pair)?, 2);
        assert_eq!(g.hom_dim(&a, &b)?, 0);
        assert_eq!(a.dual().content()?, b.content()?);
        assert_eq!(a.tensor(&a)?.content()?.to_string(), "GM2");
        assert_eq!(a.tensor(&b)?.content()?, g.trivial().content()?);
        assert_eq!(a.direct_sum(&b)?.content()?, pair.content()?);
        let zero = a.exterior_square()?;
        assert_eq!(zero.dimension(), 0);
        assert!(zero.content()?.terms().is_empty());
        assert_eq!(zero.tensor(&pair)?.dimension(), 0);
        assert_eq!(zero.direct_sum(&a)?.content()?, a.content()?);
        reconstruct(g, &zero)?;
        reconstruct(g, &pair)?;
        reconstruct(g, &pair.direct_sum(&pair)?.tensor(&a)?)?;
        Ok(())
    })
}

#[test]
fn exact_actions_keep_conjugates_normalized_pairs_and_zero_spaces() -> Result<(), GammaError> {
    catalog(143).with_gamma(|g| {
        let exact = g.exact()?;
        let pair = exact.rep("GM2GM3")?;
        let (ir, a) = exact
            .irreps()
            .find(|(ir, _)| ir.irnumber() == 7499)
            .unwrap();
        let b = a.dual()?;
        let z = Phase::from_turns(1, 3)?.exact_value().unwrap();
        let mut repeated = a.direct_sum(&a)?.direct_sum(&a)?;
        for _ in 0..64 {
            repeated = repeated.exterior_square()?;
        }
        for x in g.elements() {
            let v = a.character(x)?;
            if x != g.identity() {
                assert!(v == z || v == z.checked_conj()?);
            }
            assert_eq!(b.character(x)?, v.checked_conj()?);
            assert_eq!(pair.character(x)?, v.checked_add(b.character(x)?)?);
            assert_eq!(repeated.character(x)?, v.checked_scale(3)?);
        }
        assert_eq!(repeated.content()?.terms(), &[(ir, 3)]);
        assert_eq!(exact.hom_dim(&a, &b)?, 0);
        assert_eq!(a.tensor(&b)?.content()?, exact.trivial().content()?);
        let zero = a.exterior_square()?;
        assert!(zero.matrix(g.identity()).is_empty());
        assert_eq!(zero.character(g.identity())?, ExactComplex::ZERO);
        assert!(zero.tensor(&pair)?.content()?.terms().is_empty());
        Ok(())
    })?;
    catalog(156).with_gamma(|g| {
        let exact = g.exact()?;
        let v = exact.rep("GM3")?;
        let sym = v.symmetric_square()?;
        let alt = v.exterior_square()?;
        let mixed = Surd::new([0, 0, 0, 1], 4)?;
        assert!(
            g.elements()
                .any(|x| sym.matrix(x).iter().any(|z| z.re == mixed))
        );
        for x in g.elements() {
            let trace = v.character(x)?;
            let a = sym.character(x)?;
            let b = alt.character(x)?;
            assert_eq!(a.checked_add(b)?, trace.checked_mul(trace)?);
            assert_eq!(a.checked_sub(b)?, v.character(g.product(x, x))?);
            assert_eq!(v.dual()?.dual()?.matrix(x), v.matrix(x));
        }
        assert_eq!(*sym.to_numeric().decompose()?.content(), sym.content()?);
        let mut many = v;
        for _ in 0..4 {
            many = many.direct_sum(&many)?;
        }
        assert!(matches!(
            many.symmetric_square(),
            Err(GammaError::TooLarge { dimension: 528 })
        ));
        Ok(())
    })
}

#[test]
fn square_bases_intertwine_the_full_tensor_action_in_trigonal_axes() -> Result<(), GammaError> {
    catalog(156).with_gamma(|g| {
        let planar = g.rep("GM3")?;
        let v = planar.direct_sum(&g.trivial())?;
        let full = v.tensor(&v)?;
        let mut mixed = false;
        for (sign, square) in [(1.0, v.symmetric_square()?), (-1.0, v.exterior_square()?)] {
            let mut vectors = Vec::new();
            for i in 0..3 {
                for j in i..3 {
                    if i == j && sign < 0.0 {
                        continue;
                    }
                    let mut vec = [0.; 9];
                    if i == j {
                        vec[3 * i + j] = 1.0;
                    } else {
                        vec[3 * i + j] = std::f64::consts::FRAC_1_SQRT_2;
                        vec[3 * j + i] = sign * std::f64::consts::FRAC_1_SQRT_2;
                    }
                    vectors.push(vec);
                }
            }
            let n = vectors.len();
            assert_eq!(n, square.dimension());
            for x in g.elements() {
                mixed |= square
                    .matrix(x)
                    .iter()
                    .any(|a| (0.1..0.9).contains(&a.norm()));
                for (j, vector) in vectors.iter().enumerate() {
                    for (r, row) in full.matrix(x).as_chunks::<9>().0.iter().enumerate() {
                        let left = row.iter().zip(vector).map(|(a, b)| a * b).sum();
                        let right = (0..n)
                            .map(|k| vectors[k][r] * square.matrix(x)[k * n + j])
                            .sum();
                        close(left, right);
                    }
                }
            }
            reconstruct(g, &square)?;
        }
        assert!(mixed);
        reconstruct(g, &full)?;
        Ok(())
    })
}

#[test]
fn cir_replay_uses_full_identity_not_display_name_or_consecutive_numbers() -> Result<(), GammaError>
{
    let pair = catalog(75).group().catalog(Bc).with_gamma(|g| {
        let pair = g.rep("Γ2Γ4")?.content()?;
        assert_eq!(pair.to_string(), "GM3 ⊕ GM4");
        assert_eq!(g.rep("Γ3")?.content()?.to_string(), "GM2");
        assert!(g.rep("Γ3Γ4").is_err());
        Ok(pair)
    })?;
    catalog(75).with_gamma(|g| {
        let ir = pair.terms()[0].0;
        assert_eq!(g.realize(ir)?.content()?.terms(), &[(ir, 1)]);
        assert_eq!(g.rep_by_id(ir.owner())?.content()?, pair);
        Ok(())
    })?;
    catalog(168).with_gamma(|g| {
        assert!(matches!(
            g.realize(pair.terms()[0].0),
            Err(GammaError::ForeignRecord { .. })
        ));
        for (name, numbers) in [("GM3GM5", [8303, 8305]), ("GM4GM6", [8304, 8306])] {
            let rep = g.rep(name)?;
            let content = rep.content()?;
            assert!(
                content
                    .terms()
                    .iter()
                    .map(|(ir, _)| ir.irnumber())
                    .eq(numbers)
            );
            reconstruct(g, &rep)?;
        }
        Ok(())
    })
}

#[test]
fn repeated_squares_do_not_turn_a_cubic_root_into_the_regular_character() -> Result<(), GammaError>
{
    catalog(143).with_gamma(|g| {
        let pair = g.rep("GM2GM3")?;
        let cube = pair.tensor(&pair)?.tensor(&pair)?;
        assert_eq!(cube.content()?.to_string(), "2 GM1 ⊕ 3 GM2 ⊕ 3 GM3");
        reconstruct(g, &cube)?;
        let (gm2, mut a) = g.irreps().find(|(ir, _)| ir.irnumber() == 7499).unwrap();
        let mut b = a.direct_sum(&a)?.direct_sum(&a)?;
        for _ in 0..64 {
            a = a.tensor(&a)?;
            b = b.exterior_square()?;
        }
        assert_eq!(a.content()?.terms(), &[(gm2, 1)]);
        assert_eq!(b.content()?.terms(), &[(gm2, 3)]);
        assert_eq!(g.hom_dim(&g.trivial(), &b)?, 0);
        check_law(g, &b);
        Ok(())
    })
}

#[test]
fn large_complex_multiplicities_remain_integral_and_dense_allocations_are_bounded()
-> Result<(), GammaError> {
    catalog(143).with_gamma(|g| {
        let (ir, scalar) = g.irreps().find(|(ir, _)| ir.irnumber() == 7499).unwrap();
        let mut many = scalar.direct_sum(&scalar)?;
        for _ in 0..60 {
            many = many.tensor(&scalar)?;
        }
        for _ in 0..3 {
            many = many.tensor(&many)?;
        }
        for _ in 0..2 {
            many = many.direct_sum(&many)?;
        }
        let (dual, _) = g.irreps().find(|(ir, _)| ir.irnumber() == 7500).unwrap();
        assert_ne!(dual, ir);
        assert_eq!(many.content()?.terms(), &[(dual, 1024)]);
        assert_eq!(g.hom_dim(&many, &many)?, 1024 * 1024);
        assert!(matches!(
            many.direct_sum(&many),
            Err(GammaError::TooLarge { dimension: 2048 })
        ));
        assert!(matches!(
            many.tensor(&many),
            Err(GammaError::TooLarge {
                dimension: 1_048_576
            })
        ));
        assert!(matches!(
            many.symmetric_square(),
            Err(GammaError::TooLarge { .. })
        ));
        Ok(())
    })
}

#[test]
fn inversion_induction_is_equivalent_but_not_identical_to_the_parity_basis()
-> Result<(), Box<dyn std::error::Error>> {
    let path = catalog(2).embedding("GM1-", Label("P1"))?;
    path.with_gamma(|g, h, i| {
        let odd = g.rep("GM1-")?;
        let one = h.trivial();
        let down = i.restrict(&odd)?;
        let up = i.same_lattice()?.induce(&one)?;
        let parity = g.rep("GM1+")?.direct_sum(&odd)?;
        assert_eq!(g.hom_dim(&up, &odd)?, h.hom_dim(&one, &down)?);
        assert_eq!(up.content()?, parity.content()?);
        let inversion = g.elements().find(|&x| x != g.identity()).unwrap();
        assert_eq!(up.matrix(inversion), [0., 1., 1., 0.].map(Complex64::from));
        assert_eq!(
            parity.matrix(inversion),
            [1., 0., 0., -1.].map(Complex64::from)
        );
        Ok(())
    })?;
    Ok(())
}

#[test]
fn translation_index_is_not_a_conventional_cell_determinant()
-> Result<(), Box<dyn std::error::Error>> {
    for (sg, condensing, ordinal) in [(2, "Z1+", 10), (139, "M1-", 6213)] {
        let path = catalog(sg).embedding(condensing, Label("P1"))?;
        path.with_gamma(|g, h, i| {
            assert_eq!(g.elements().len(), h.elements().len());
            assert_eq!(i.restrict(&g.rep("GM1-")?)?.content()?.to_string(), "GM1-");
            assert!(
                matches!(i.same_lattice(), Err(GammaError::LatticeChanged{ordinal:o}) if o==ordinal)
            );
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn a_common_parent_reuses_derived_actions_across_sibling_embeddings()
-> Result<(), Box<dyn std::error::Error>> {
    let parent = catalog(221);
    let axial = parent.embedding("GM4+", Label("P1"))?;
    let diagonal = parent.embedding("GM4+", Label("P2"))?;
    let foreign = catalog(2).embedding("GM1-", Label("P1"))?;
    parent.with_gamma(|g| {
        let strain = g.rep("GM4-")?.symmetric_square()?;
        let first = g.with_subgroup(&axial, |_, inclusion| {
            let down = inclusion.restrict(&strain)?;
            inclusion.same_lattice()?.induce(&down)
        })?;
        let second = g.with_subgroup(&diagonal, |_, inclusion| {
            let down = inclusion.restrict(&strain)?;
            inclusion.same_lattice()?.induce(&down)
        })?;
        assert_eq!(
            first.direct_sum(&second)?.content()?.dimension(),
            (6 + 12) * 6
        );
        assert!(matches!(
            g.with_subgroup(&foreign, |_, _| Ok(())),
            Err(GammaError::InvalidInclusion { ordinal: 9 })
        ));
        Ok(())
    })?;
    Ok(())
}

#[test]
fn centred_non_normal_subgroups_obey_frobenius_reciprocity()
-> Result<(), Box<dyn std::error::Error>> {
    for (sg, condensing, direction, child, label, index, expected) in [
        (
            221,
            "GM4+",
            "P2",
            12,
            "GM2+",
            12,
            "GM2+ ⊕ GM3+ ⊕ 2 GM4+ ⊕ GM5+",
        ),
        (225, "GM4-", "P1", 107, "GM2", 6, "GM5+ ⊕ GM2- ⊕ GM3-"),
    ] {
        let path = catalog(sg).embedding(condensing, Label(direction))?;
        path.with_gamma(|g, h, i| {
            let cosets = i.same_lattice()?;
            assert_eq!(h.group().get(), child);
            assert_eq!(cosets.representatives().len(), index);
            assert_eq!(h.elements().len() * index, 48);
            let scalar = h.rep(label)?;
            let up = cosets.induce(&scalar)?;
            assert_eq!(up.content()?.to_string(), expected);
            assert_eq!(up.dimension(), index);
            reconstruct(g, &up)?;
            // Independent signed permutation model: axial face diagonals or polar axes.
            let action = |x, [u, v, w]: [i32; 3]| {
                let rotation = g.operation(x).rotation();
                let signs: i32 = rotation.iter().flatten().filter(|&&v| v != 0).product();
                let [a, b, c] = rotation;
                let det = a[0] * (b[1] * c[2] - b[2] * c[1])
                    + a[1] * (b[2] * c[0] - b[0] * c[2])
                    + a[2] * (b[0] * c[1] - b[1] * c[0]);
                let parity = if sg == 221 { det } else { 1 };
                (
                    rotation.map(|r| parity * (r[0] * u + r[1] * v + r[2] * w)),
                    parity * signs,
                )
            };
            let seed = if sg == 221 { [1, 1, 0] } else { [1, 0, 0] };
            let vertices: Vec<_> = cosets
                .representatives()
                .iter()
                .map(|&r| action(r, seed))
                .collect();
            assert_eq!(
                vertices.iter().map(|p| p.0).collect::<BTreeSet<_>>().len(),
                index
            );
            for x in g.elements() {
                let (r, k) = cosets.factor(x);
                assert_eq!(g.product(r, i.embed(k)), x);
                for (j, &(v, sj)) in vertices.iter().enumerate() {
                    let (image, sx) = action(x, v);
                    for (k, &(w, sk)) in vertices.iter().enumerate() {
                        let value = if w == image { sk * sx * sj } else { 0 };
                        close(up.matrix(x)[k * index + j], Complex64::from(value as f64));
                    }
                }
            }
            for (_, v) in g.irreps() {
                let down = i.restrict(&v)?;
                for x in h.elements() {
                    assert_eq!(down.matrix(x), v.matrix(i.embed(x)));
                }
                assert_eq!(g.hom_dim(&up, &v)?, h.hom_dim(&scalar, &down)?);
            }
            for (_, w) in h.irreps() {
                let induced = cosets.induce(&w)?;
                assert_eq!(induced.dimension(), index * w.dimension());
                if w.dimension() > 1 {
                    check_law(g, &induced);
                    reconstruct(g, &induced)?;
                }
                for (_, v) in g.irreps() {
                    assert_eq!(g.hom_dim(&induced, &v)?, h.hom_dim(&w, &i.restrict(&v)?)?);
                }
            }
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn every_complex_irrep_pair_has_a_unitary_coupling_basis() -> Result<(), GammaError> {
    let mut products = 0;
    let mut worst: f64 = 0.;
    for sg in 1..=230 {
        catalog(sg).with_gamma(|g| {
            let exact = g.exact()?;
            for (left, a) in g.irreps() {
                let ex_a = exact.realize(left)?;
                for (right, b) in g.irreps() {
                    let ex_b = exact.realize(right)?;
                    let ex_ab = ex_a.tensor(&ex_b)?;
                    let ab = a.tensor(&b)?;
                    let dec = ab.decompose()?;
                    assert_eq!(dec.content().dimension(), a.dimension() * b.dimension());
                    assert_eq!(ex_ab.content()?, *dec.content());
                    for x in g.elements() {
                        assert_eq!(
                            ex_ab.character(x)?,
                            ex_a.character(x)?.checked_mul(ex_b.character(x)?)?
                        );
                        close(ab.character(x), a.character(x) * b.character(x));
                    }
                    worst = worst.max(dec.residual());
                    products += 1;
                }
            }
            Ok(())
        })?;
    }
    eprintln!("Gamma tensor pairs={products} max_basis_residual={worst:e}");
    assert_eq!(products, 9718);
    assert!(worst < 1e-10);
    Ok(())
}

#[test]
#[ignore = "all 15239 embeddings against the independent full-star decomposition"]
fn audit_gamma_embeddings() {
    use rayon::prelude::*;
    let records: Vec<_> = (1..=230u8)
        .flat_map(irreps_of)
        .filter_map(|row| {
            row.as_single_valued()
                .map(|single| (row, single.subgroups().len()))
        })
        .flat_map(|(row, count)| (0..count).map(move |local| (row, local)))
        .collect();
    assert_eq!(records.len(), 15239);
    let counts: Vec<_> = records
        .par_iter()
        .map(|&(row, local)| {
            let path = catalog(row.sg)
                .embedding(row.ml, Index(local))
                .unwrap_or_else(|e| panic!("SG{} {} #{local}: {e}", row.sg, row.ml));
            let ordinal = path.embedding().ordinal();
            audit_path(&path).unwrap_or_else(|e| panic!("#{ordinal}: {e:?}"))
        })
        .collect();
    let ordinals: BTreeSet<_> = counts.iter().map(|c| c.ordinal).collect();
    assert!(ordinals.into_iter().eq(0..15239));
    let equal = counts.iter().filter(|c| c.induced != 0).count();
    let restricted: usize = counts.iter().map(|c| c.restricted).sum();
    let induced: usize = counts.iter().map(|c| c.induced).sum();
    let pairs: usize = counts.iter().map(|c| c.pairs).sum();
    assert_eq!(
        (equal, restricted, induced, pairs),
        (1895, 109904, 7404, 58808)
    );
    eprintln!(
        "Gamma audit: embeddings={} same_lattice={equal} restricted={restricted} induced={induced} reciprocity={pairs}",
        counts.len()
    );
}

struct Audit {
    ordinal: usize,
    restricted: usize,
    induced: usize,
    pairs: usize,
}

fn audit_path(path: &cryspglib::irrep::BoundEmbedding) -> Result<Audit, GammaError> {
    let e = path.embedding();
    let ordinal = e.ordinal();
    let volume = e
        .subgroup_lattice()
        .determinant()?
        .checked_div(e.parent_lattice().determinant()?)?
        .to_integer()?
        .abs();
    assert!(volume >= 1);
    let gamma = path.catalog().at(KVector::new([0; 3], 1))?;
    path.with_gamma(|g, h, i| {
        let mut audit = Audit {
            ordinal,
            restricted: 0,
            induced: 0,
            pairs: 0,
        };
        let (parent, child) = (g.exact()?, h.exact()?);
        for probe in gamma.records().filter(|r| !r.spinor) {
            let down = i.restrict(&g.rep_by_id(probe.id())?)?;
            let dec = down.decompose()?;
            let restricted = i.restrict(&parent.rep_by_id(probe.id())?)?;
            assert_eq!(restricted.content()?, *dec.content());
            let report = path.subduce_full_star(probe.ml)?;
            let [block] = report.blocks() else {
                panic!("#{ordinal}: Γ must remain one child star")
            };
            assert!(block.q().is_zero());
            assert_eq!(report.parent_source_identity(), probe.source_identity());
            assert_eq!(block.block_dimension() as usize, down.dimension());
            assert_eq!(block.targets().len(), dec.content().terms().len());
            for (target, &(ir, count)) in block.targets().iter().zip(dec.content().terms()) {
                assert_eq!(
                    target.irnumber,
                    Some(ir.irnumber()),
                    "#{ordinal} {}",
                    probe.ml
                );
                assert_eq!(target.row_ml, ir.owner().lookup().map(|r| r.ml));
                assert_eq!(target.ml, Some(ir.cdml()));
                assert_eq!(usize::from(target.dimension), ir.dimension());
                assert_eq!(target.multiplicity as usize, count);
            }
            let (chars, _) = report.reconstruction();
            assert_eq!(chars.len(), h.elements().len());
            assert_eq!(chars.len(), report.representatives().len());
            for (op, &chi) in report.representatives().iter().zip(chars) {
                let reduced = op.reduce(e.parent_lattice())?;
                let y = h
                    .elements()
                    .find(|&y| *g.operation(i.embed(y)) == reduced)
                    .unwrap();
                close(down.character(y), chi);
            }
            audit.restricted += 1;
        }
        if volume != 1 {
            let result = i.same_lattice();
            assert!(
                matches!(result, Err(GammaError::LatticeChanged { ordinal: o }) if o == ordinal)
            );
            return Ok(audit);
        }
        let cosets = i.same_lattice()?;
        let index = cosets.representatives().len();
        assert_eq!(index * h.elements().len(), g.elements().len());
        for x in g.elements() {
            let (r, k) = cosets.factor(x);
            assert_eq!(g.product(r, i.embed(k)), x);
        }
        for (ir, w) in h.irreps() {
            let up = cosets.induce(&w)?;
            assert_eq!(up.dimension(), w.dimension() * index);
            let exact_w = child.realize(ir)?;
            let induced = cosets.induce(&exact_w)?;
            assert_eq!(induced.content()?, *up.decompose()?.content());
            audit.induced += 1;
            for (id, v) in g.irreps() {
                let n = g.hom_dim(&up, &v)?;
                assert_eq!(n, h.hom_dim(&w, &i.restrict(&v)?)?);
                let exact_v = parent.realize(id)?;
                assert_eq!(n, parent.hom_dim(&induced, &exact_v)?);
                assert_eq!(n, child.hom_dim(&exact_w, &i.restrict(&exact_v)?)?);
                audit.pairs += 1;
            }
        }
        Ok(audit)
    })
}

#[test]
fn gamma_resolves_names_locally_and_does_not_launder_global_ids() -> Result<(), GammaError> {
    SpaceGroupNumber::new(2)
        .unwrap()
        .catalog(Bc)
        .with_gamma(|g| {
            assert_eq!(g.rep("Γ1+")?.content()?, g.trivial().content()?);
            assert!(matches!(
                g.rep_by_id(IrrepId::new(0)),
                Err(GammaError::ForeignRecord { .. })
            ));
            assert!(matches!(
                g.rep_by_id(IrrepId::new(18)),
                Err(GammaError::NotGamma(_))
            ));
            Ok(())
        })
}
