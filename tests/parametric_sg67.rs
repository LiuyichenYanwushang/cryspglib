use cryspglib::irrep::isotropy::IsotropySubgroup;
use cryspglib::irrep::subduction::star::decompose::{
    FullStarTarget,
    parametric::{parametric_source, subduce_parametric_with_embedding},
};
use cryspglib::irrep::subduction::{
    ExactSeitz, Mat3R, Rat, SubductionComponent, SubgroupEmbedding, Vec3R,
};
use cryspglib::irrep::types::IrrepSourceIdentity;
use cryspglib::irrep::{LabelConvention, isotropy, query};
use num_complex::Complex64;
use std::collections::{BTreeMap, BTreeSet};

const E: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const M: [[i32; 3]; 3] = [[1, 0, 0], [0, -1, 0], [0, 0, 1]];

fn rat(s: &str) -> Rat {
    let (n, d) = s.split_once('/').unwrap_or((s, "1"));
    Rat::new(n.parse().unwrap(), d.parse().unwrap()).unwrap()
}

fn phase(k: &Vec3R, t: &Vec3R) -> Complex64 {
    let turn = (0..3).fold(Rat::ZERO, |v, i| {
        v.checked_add(k.get(i).checked_mul(t.get(i)).unwrap())
            .unwrap()
    });
    Complex64::from_polar(1.0, std::f64::consts::TAU * turn.principal_angle().to_f64())
}

fn close(a: Complex64, b: Complex64) {
    assert!((a - b).norm() < 1e-10, "{a} != {b}");
}

fn record(sg: u8, ordinal: usize) -> IsotropySubgroup {
    query::irreps_of(sg)
        .iter()
        .filter(|r| !r.spinor)
        .flat_map(|r| isotropy::isotropy_subgroups(sg, r.ml, LabelConvention::Cdml).unwrap())
        .find(|r| r.ordinal == ordinal)
        .unwrap()
}

fn native(sg: u8, pir: u32, p: [Rat; 3]) -> (Vec3R, u32, i32) {
    let [a, b, c] = p;
    let half = rat("1/2");
    let z = Rat::ZERO;
    let (v, width, mirror) = match (sg, pir) {
        (6, 95) | (7, 120) => ([z, b, z], 1, 0),
        (6, 110) => ([half, b, half], 1, 0),
        (7, 131) => ([half, b, half], 2, 0),
        (6, 111) => ([z, b, half], 1, 0),
        (7, 132) => ([z, b, half], 2, 0),
        (6, 112) | (7, 133) => ([half, b, z], 1, 0),
        (6, 113) | (7, 134) => ([a, z, c], 1, 1),
        (6, 114) | (7, 135) => ([a, z, c], 1, -1),
        (6, 115) | (7, 136) => ([a, half, c], 1, 1),
        (6, 116) | (7, 137) => ([a, half, c], 1, -1),
        _ => panic!("outside certified sources"),
    };
    (Vec3R::new(v), width, mirror)
}

fn check_identity(t: &FullStarTarget) {
    let Some(id) = t.irnumber else {
        assert!(matches!(
            t.component,
            SubductionComponent::Constructed { .. }
        ));
        assert_eq!((t.ml, t.bc, t.row_ml), (None, None, None));
        return;
    };
    let owner = query::irreps_of(t.sg)
        .iter()
        .find(|r| !r.spinor && Some(r.ml) == t.row_ml)
        .unwrap();
    assert_eq!(t.bc, Some(owner.bc));
    match t.component {
        SubductionComponent::Ordinary => {
            assert_eq!(
                owner.source_identity(),
                IrrepSourceIdentity::OrdinaryScalar { cir_irnumber: id }
            );
            assert_eq!(t.ml, Some(owner.ml));
        }
        SubductionComponent::Constituent { index, irnumber } => {
            let meta = owner.compound_metadata().unwrap();
            let i = usize::from(index);
            assert_eq!(irnumber, id);
            assert_eq!(meta.cir_irnumbers[i], id);
            assert_eq!(t.ml, Some(meta.cir_labels[i]));
            assert_eq!(t.dimension, meta.cir_dimensions[i]);
        }
        SubductionComponent::RealificationSeed { irnumber }
        | SubductionComponent::RealificationConjugate { irnumber } => {
            let meta = owner.compound_metadata().unwrap();
            assert_eq!(irnumber, id);
            assert_eq!(meta.cir_irnumbers[0], id);
            assert_eq!(t.ml, Some(meta.cir_labels[0]));
        }
        SubductionComponent::Constructed { .. } => panic!("named constructed target"),
    }
}

fn child_hall_operation(h: &SubgroupEmbedding, parent: &ExactSeitz) -> ExactSeitz {
    let raw = h.transform().unmap_operation(parent).unwrap();
    let shift = h.child_shift();
    let rotated = Mat3R::from_ints(raw.rotation())
        .checked_mul_vector(shift)
        .unwrap();
    let t = raw
        .translation()
        .checked_add(&rotated)
        .unwrap()
        .checked_sub(shift)
        .unwrap();
    ExactSeitz::new(raw.rotation(), t)
}

#[test]
fn sg67_exact_boundaries_and_native_characters() {
    let mut contexts = BTreeMap::new();
    let mut pairs = BTreeSet::new();
    let (mut knots, mut open, mut terms, mut operations) = (0, 0, 0, 0);
    for row in include_str!("parametric_sg67_witnesses.tsv")
        .lines()
        .skip(1)
    {
        let cols = row.split('\t').collect::<Vec<_>>();
        let &[sg, pir, ord, child, a, b, c, codim, parent, stars, cir] = cols.as_slice() else {
            panic!("{row}");
        };
        let (sg, pir, ord, child) = (
            sg.parse::<u8>().unwrap(),
            pir.parse::<u32>().unwrap(),
            ord.parse::<usize>().unwrap(),
            child.parse::<u8>().unwrap(),
        );
        pairs.insert((sg, pir, ord));
        let (r, h) = contexts.entry((sg, ord)).or_insert_with(|| {
            let r = record(sg, ord);
            let h = SubgroupEmbedding::from_isotropy_subgroup(&r).unwrap();
            (r, h)
        });
        assert_eq!(child, h.subgroup_sg());
        let p = [rat(a), rat(b), rat(c)];
        let (k, width, mirror) = native(sg, pir, p);
        let arms = [k, k.checked_neg().unwrap()];
        let source = parametric_source(sg, pir).unwrap();
        assert_eq!(
            (source.parent_sg(), source.pir_irnumber(), source.rank()),
            (sg, pir, if mirror == 0 { 1 } else { 2 })
        );
        let r = subduce_parametric_with_embedding(r, h, source, Vec3R::new(p))
            .unwrap_or_else(|e| panic!("{row}: {e:?}"));
        assert_eq!(r.parent_arms(), arms);
        let parent_reciprocal = h.parent_lattice().reciprocal().unwrap();
        assert_eq!(
            parent_reciprocal.same_mod(&arms[0], &arms[1]).unwrap(),
            parent == "0,1"
        );
        let mut shape = Vec::new();
        let mut named = Vec::new();
        for block in r.blocks() {
            let mut fibers = block
                .points()
                .iter()
                .map(|p| p.arm_indices())
                .collect::<Vec<_>>();
            fibers.sort_unstable();
            let indices = fibers
                .iter()
                .map(|g| {
                    g.iter()
                        .map(|i| i.to_string())
                        .collect::<Vec<_>>()
                        .join(",")
                })
                .collect::<Vec<_>>()
                .join("+");
            let name = block.targets().first().unwrap().irnumber.is_some();
            let order = if child == 1 || block.star_size() == 2 {
                1
            } else {
                2
            };
            shape.push((
                fibers[0][0],
                format!("{}{order}:{indices}", if name { 'N' } else { 'U' }),
            ));
            assert_eq!(
                block.block_dimension(),
                width * block.arm_indices().len() as u32
            );
            for t in block.targets() {
                assert_eq!(t.sg, child);
                assert_eq!(t.dimension, 1);
                check_identity(t);
                assert_eq!(t.irnumber.is_some(), name);
                if let Some(id) = t.irnumber {
                    named.push((id, t.multiplicity));
                } else {
                    assert_eq!(t.multiplicity, width);
                }
            }
        }
        shape.sort_unstable();
        assert_eq!(
            shape
                .into_iter()
                .map(|(_, s)| s)
                .collect::<Vec<_>>()
                .join(";"),
            stars,
            "{row}"
        );
        if cir == "-" {
            assert_eq!(codim, "0");
            assert!(named.is_empty());
            open += 1;
        } else {
            assert_eq!(codim, if mirror == 0 { "1" } else { "2" });
            let mut expected = cir
                .split(',')
                .map(|s| {
                    let (id, m) = s.split_once(':').unwrap();
                    (id.parse::<u32>().unwrap(), m.parse::<u32>().unwrap())
                })
                .collect::<Vec<_>>();
            expected.sort_unstable();
            named.sort_unstable();
            assert_eq!(named, expected, "{row}");
            knots += 1;
            terms += named.len();
        }
        let (direct, rebuilt) = r.reconstruction();
        let count = if child == 1 { 27 } else { 54 };
        assert_eq!(
            (
                r.verification_operations().len(),
                direct.len(),
                rebuilt.len()
            ),
            (count, count, count),
            "{row}"
        );
        for ((g, &actual), &out) in r.verification_operations().iter().zip(direct).zip(rebuilt) {
            let coefficient = match g.rotation() {
                E => f64::from(width),
                M => f64::from(mirror),
                _ => panic!("not a subgroup rotation"),
            };
            let expected = |slots: &[usize]| -> Complex64 {
                slots
                    .iter()
                    .map(|&i| coefficient * phase(&arms[i], g.translation()))
                    .sum()
            };
            close(actual, expected(&[0, 1]));
            close(out, expected(&[0, 1]));
            let g_child = child_hall_operation(h, g);
            for block in r.blocks() {
                for point in block.points() {
                    let character = block
                        .targets()
                        .iter()
                        .enumerate()
                        .map(|(i, t)| {
                            f64::from(t.multiplicity)
                                * block
                                    .target_little_character(i, point.q(), &g_child)
                                    .unwrap()
                        })
                        .sum();
                    close(character, expected(point.arm_indices()));
                    if mirror == 0 && g_child.rotation() != E && point.arm_indices() == [0, 1] {
                        // At a folded transverse line the two mirror/glide
                        // roots must each occur with the native slot width.
                        let square = g_child.compose(&g_child).unwrap();
                        let mut roots = Vec::new();
                        for (i, t) in block.targets().iter().enumerate() {
                            let x = block
                                .target_little_character(i, point.q(), &g_child)
                                .unwrap();
                            close(x * x, phase(point.q(), square.translation()));
                            assert_eq!(t.multiplicity, width);
                            roots.push(x);
                        }
                        assert_eq!(roots.len(), 2);
                        close(roots[0], -roots[1]);
                    }
                }
            }
            operations += 1;
        }
    }
    assert_eq!(
        (pairs.len(), contexts.len(), knots, open, terms),
        (224, 28, 1120, 224, 1520)
    );
    assert_eq!(operations, 63_504);
    println!("224 pairs, {knots} knots, {open} open, {terms} named terms, {operations} operations");
}

#[test]
fn sg7_glide_phase_period_and_reduced_lift() {
    let r = record(7, 82);
    let h = SubgroupEmbedding::from_isotropy_subgroup(&r).unwrap();
    let source = parametric_source(7, 134).unwrap();
    let glide = ExactSeitz::new(M, Vec3R::new([Rat::ZERO, Rat::ZERO, rat("1/2")]));
    let delta = Rat::new(1, 1 << 80).unwrap();
    let translated = ExactSeitz::new(
        M,
        glide
            .translation()
            .checked_add(&Vec3R::from_ints([2, -3, -1]))
            .unwrap(),
    );
    for (gamma, signs) in [
        (rat("1/11"), [1., -1.]),
        (rat("12/11"), [-1., 1.]),
        (rat("23/11"), [1., -1.]),
        (rat("-1/11"), [-1., 1.]),
        (Rat::ZERO, [1., 1.]),
        (Rat::ONE.checked_sub(delta).unwrap(), [1., -1.]),
        (Rat::ONE, [-1., -1.]),
        (Rat::ONE.checked_add(delta).unwrap(), [-1., 1.]),
    ] {
        let p = Vec3R::new([rat("1/7"), Rat::ZERO, gamma]);
        let out = subduce_parametric_with_embedding(&r, &h, source, p).unwrap();
        assert_eq!(out.blocks().len(), 2);
        for b in out.blocks() {
            let [slot] = b.points()[0].arm_indices() else {
                panic!("expected singleton");
            };
            assert_eq!(b.targets().len(), 1);
            let arm = out.parent_arms()[*slot];
            let reduced = Vec3R::new(arm.as_array().map(|x| {
                Rat::new(x.numerator().rem_euclid(x.denominator()), x.denominator()).unwrap()
            }));
            assert_eq!(*b.stored_k(), reduced);
            let chi = b.target_little_character(0, b.q(), &glide).unwrap();
            close(chi, phase(&arm, glide.translation()));
            close(
                b.target_little_character(0, b.q(), &translated).unwrap(),
                phase(&arm, translated.translation()),
            );
            close(
                chi / phase(b.stored_k(), glide.translation()),
                Complex64::new(signs[*slot], 0.),
            );
        }
    }
    for (sg, pir, ordinal, p, expected) in [
        (7, 134, 82, ["0", "0", "1"], 123),
        (7, 136, 86, ["0", "0", "0"], 165),
        (7, 136, 87, ["0", "0", "0"], 166),
    ] {
        let record = record(sg, ordinal);
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
        let out = subduce_parametric_with_embedding(
            &record,
            &embedding,
            parametric_source(sg, pir).unwrap(),
            Vec3R::new(p.map(rat)),
        )
        .unwrap();
        let t = &out.blocks()[0].targets()[0];
        assert_eq!(
            (
                out.blocks().len(),
                out.blocks()[0].targets().len(),
                t.irnumber,
                t.multiplicity
            ),
            (1, 1, Some(expected), 2)
        );
    }
}

fn fiber_string(mut fibers: Vec<Vec<usize>>) -> String {
    fibers.sort_unstable();
    fibers
        .iter()
        .map(|g| {
            g.iter()
                .map(|i| i.to_string())
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect::<Vec<_>>()
        .join("+")
}

#[test]
fn sg67_gp_volumes_replay_exact_strata_and_characters() {
    let mut contexts = BTreeMap::new();
    let mut ranks = [[0; 4]; 2];
    let (mut named_parameters, mut terms, mut operations, mut centered) = (0, 0, 0, 0);
    for row in include_str!("parametric_sg67_volume_witnesses.tsv")
        .lines()
        .skip(1)
    {
        let cols = row.split('\t').collect::<Vec<_>>();
        let &[sg, pir, ord, child, a, b, c, codim, parent, stars, expected] = cols.as_slice()
        else {
            panic!("{row}");
        };
        let (sg, pir, ord, child, rank) = (
            sg.parse::<u8>().unwrap(),
            pir.parse::<u32>().unwrap(),
            ord.parse::<usize>().unwrap(),
            child.parse::<u8>().unwrap(),
            codim.parse::<usize>().unwrap(),
        );
        assert!(matches!((sg, pir), (6, 117) | (7, 138)));
        ranks[usize::from(sg - 6)][rank] += 1;
        let (record, h) = contexts.entry((sg, ord)).or_insert_with(|| {
            let r = record(sg, ord);
            let h = SubgroupEmbedding::from_isotropy_subgroup(&r).unwrap();
            (r, h)
        });
        assert_eq!(h.subgroup_sg(), child);
        let k = Vec3R::new([rat(a), rat(b), rat(c)]);
        let mk = Vec3R::new([k.get(0), k.get(1).checked_neg().unwrap(), k.get(2)]);
        let arms = [k, k.checked_neg().unwrap(), mk, mk.checked_neg().unwrap()];
        let source = parametric_source(sg, pir).unwrap();
        assert_eq!(
            (
                source.parent_sg(),
                source.pir_irnumber(),
                source.rank(),
                source.label()
            ),
            (sg, pir, 3, "GP1GQ1")
        );
        let report = subduce_parametric_with_embedding(record, h, source, k)
            .unwrap_or_else(|e| panic!("{row}: {e:?}"));
        assert_eq!(report.parent_arms(), arms);
        let rp = h.parent_lattice().reciprocal().unwrap();
        let mut pf: Vec<(Vec3R, Vec<usize>)> = Vec::new();
        for (i, k) in arms.iter().enumerate() {
            let reduced = rp.reduce(k).unwrap().representative;
            if let Some((_, group)) = pf.iter_mut().find(|(p, _)| *p == reduced) {
                group.push(i);
            } else {
                pf.push((reduced, vec![i]));
            }
        }
        assert_eq!(
            fiber_string(pf.into_iter().map(|(_, g)| g).collect()),
            parent,
            "{row}"
        );
        let mut shape = Vec::new();
        let mut hit = false;
        for block in report.blocks() {
            let fibers = block
                .points()
                .iter()
                .map(|p| p.arm_indices().to_vec())
                .collect::<Vec<_>>();
            let start = *fibers.iter().flatten().min().unwrap();
            let order = if child == 1 || fibers.len() == 2 {
                1
            } else {
                2
            };
            let width = fibers[0].len();
            assert_eq!(
                block.block_dimension(),
                fibers.iter().map(Vec::len).sum::<usize>() as u32
            );
            assert_eq!(block.targets().len(), order);
            let named = block.targets()[0].irnumber.is_some();
            hit |= named;
            let mut identities = Vec::new();
            for t in block.targets() {
                assert_eq!(t.sg, child);
                assert_eq!(t.dimension, 1);
                assert_eq!(t.multiplicity as usize * order, width);
                assert_eq!(t.irnumber.is_some(), named);
                check_identity(t);
                if named && fibers.len() == 2 {
                    assert!(matches!(child, 8 | 9));
                    assert_eq!(t.component, SubductionComponent::Ordinary);
                    assert!(matches!(t.ml, Some("V1" | "L1")));
                    let owner = query::irreps_of(child)
                        .iter()
                        .find(|r| !r.spinor && Some(r.ml) == t.row_ml)
                        .unwrap();
                    assert_eq!(owner.dim, 2);
                    assert_eq!((t.multiplicity, block.block_dimension()), (2, 4));
                    centered += 1;
                }
                identities.push((t.irnumber.unwrap_or(0), t.multiplicity));
            }
            terms += if named { identities.len() } else { 0 };
            identities.sort_unstable();
            shape.push((
                start,
                format!(
                    "{}{order}:{}",
                    if named { 'N' } else { 'U' },
                    fiber_string(fibers)
                ),
                identities
                    .into_iter()
                    .map(|(i, m)| format!("{i}:{m}"))
                    .collect::<Vec<_>>()
                    .join(","),
            ));
        }
        shape.sort_unstable();
        assert_eq!(
            shape
                .iter()
                .map(|(_, s, _)| s.as_str())
                .collect::<Vec<_>>()
                .join(";"),
            stars,
            "{row}"
        );
        assert_eq!(
            shape
                .iter()
                .map(|(_, _, t)| t.as_str())
                .collect::<Vec<_>>()
                .join(";"),
            expected,
            "{row}"
        );
        named_parameters += usize::from(hit);
        let (direct, rebuilt) = report.reconstruction();
        let count = if child == 1 { 27 } else { 54 };
        assert_eq!(
            (
                report.verification_operations().len(),
                direct.len(),
                rebuilt.len()
            ),
            (count, count, count)
        );
        let check_row = |g: &ExactSeitz, g_child: &ExactSeitz, slots: &[usize]| -> Complex64 {
            assert!(matches!(g.rotation(), E | M));
            if g_child.rotation() == E {
                slots
                    .iter()
                    .map(|&i| phase(&arms[i], g.translation()))
                    .sum()
            } else {
                Complex64::ZERO
            }
        };
        let mut translated = [false; 2];
        for ((g, &actual), &out) in report
            .verification_operations()
            .iter()
            .zip(direct)
            .zip(rebuilt)
        {
            let child_op = child_hall_operation(h, g);
            let expected = check_row(g, &child_op, &[0, 1, 2, 3]);
            close(actual, expected);
            close(out, expected);
            let check_fibers = |parent: &ExactSeitz, child_op: &ExactSeitz| {
                for block in report.blocks() {
                    for point in block.points() {
                        let values = block
                            .targets()
                            .iter()
                            .enumerate()
                            .map(|(i, t)| {
                                (
                                    block
                                        .target_little_character(i, point.q(), child_op)
                                        .unwrap(),
                                    t.multiplicity,
                                )
                            })
                            .collect::<Vec<_>>();
                        close(
                            values.iter().map(|(v, m)| *v * f64::from(*m)).sum(),
                            check_row(parent, child_op, point.arm_indices()),
                        );
                        if child_op.rotation() != E && values.len() == 2 {
                            let sq = child_op.compose(child_op).unwrap();
                            close(
                                values[0].0 * values[0].0,
                                phase(point.q(), sq.translation()),
                            );
                            close(values[0].0, -values[1].0);
                        }
                    }
                }
            };
            check_fibers(g, &child_op);
            let kind = usize::from(child_op.rotation() != E);
            if !std::mem::replace(&mut translated[kind], true) {
                // Use a mixed signed translation outside the library's 0/1/2 cube.
                let delta = Vec3R::from_ints([-3, 2, -4]);
                let parent_delta = h.transform().matrix().checked_mul_vector(&delta).unwrap();
                let lift = ExactSeitz::new(
                    g.rotation(),
                    g.translation().checked_add(&parent_delta).unwrap(),
                );
                let child_lift = ExactSeitz::new(
                    child_op.rotation(),
                    child_op.translation().checked_add(&delta).unwrap(),
                );
                check_fibers(&lift, &child_lift);
            }
            operations += 1;
        }
    }
    assert_eq!(contexts.len(), 28);
    assert_eq!(ranks, [[16, 36, 88, 240], [12, 28, 64, 176]]);
    assert_eq!(
        (named_parameters, terms, operations, centered),
        (416, 704, 32_130, 64)
    );
    println!(
        "660 rank-three witnesses in 28 embeddings, {named_parameters} named parameters, {terms} named terms, {operations} verification operations"
    );
}
