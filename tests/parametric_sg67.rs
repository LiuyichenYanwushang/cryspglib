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

fn mirror_source(sg: u8, pir: u32, p: [Rat; 3]) -> (Vec<Vec3R>, u32, i32, u8, &'static str) {
    let [a, b, c] = p;
    let z = Rat::ZERO;
    let (coordinates, m, eta, rank, label) = match (sg, pir) {
        (6, 117) | (7, 138) | (8, 153) | (9, 166) => (p, 1, 0, 3, "GP1GQ1"),
        (8, 141) | (9, 156) => ([z, b, z], 1, 0, 1, "LD1"),
        (8, 150) => ([z, b, rat("1/2")], 1, 0, 1, "U1"),
        (9, 163) => ([z, b, rat("1/2")], 2, 0, 1, "U1U1"),
        (8, 151) | (9, 164) => ([a, z, c], 1, 1, 2, "B1BA1"),
        (8, 152) | (9, 165) => ([a, z, c], 1, -1, 2, "B2BA2"),
        _ => panic!("outside mirror cohort"),
    };
    let k = Vec3R::new(coordinates);
    let mut arms = vec![k, k.checked_neg().unwrap()];
    if rank == 3 {
        let mk = Vec3R::new([a, b.checked_neg().unwrap(), c]);
        arms.extend([mk, mk.checked_neg().unwrap()]);
    }
    (arms, m, eta, rank, label)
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
    replay_mirror_cohort(
        include_str!("parametric_sg67_volume_witnesses.tsv"),
        6,
        [[16, 36, 88, 240], [12, 28, 64, 176]],
        [28, 28, 416, 704, 32_130, 64, 0],
    );
}

#[test]
fn sg89_centered_sources_replay_exact_strata_and_characters() {
    replay_mirror_cohort(
        include_str!("parametric_sg89_witnesses.tsv"),
        8,
        [[70, 120, 288, 576], [60, 108, 400, 512]],
        [26, 130, 1752, 2480, 88_128, 208, 128],
    );
}

#[test]
fn sg9_glide_on_centered_reciprocal_and_phase_walls() {
    let r = record(9, 108);
    let h = SubgroupEmbedding::from_isotropy_subgroup(&r).unwrap();
    let source = parametric_source(9, 164).unwrap();
    for (p, id) in [
        (["0", "0", "0"], 162),
        (["1", "0", "0"], 165),
        (["0", "0", "1"], 163),
        (["2", "0", "2"], 162),
    ] {
        let report =
            subduce_parametric_with_embedding(&r, &h, source, Vec3R::new(p.map(rat))).unwrap();
        let [b] = report.blocks() else {
            panic!("expected named fold");
        };
        let [t] = b.targets() else {
            panic!("expected one term");
        };
        assert_eq!((t.irnumber, t.multiplicity), (Some(id), 2));
    }
    let tau = Vec3R::new([Rat::ZERO, Rat::ZERO, rat("1/2")]);
    let glide = ExactSeitz::new(M, tau);
    let seam = Rat::new(1, 1 << 80).unwrap();
    for (c, signs) in [
        (Rat::ONE.checked_sub(seam).unwrap(), [1., -1.]),
        (Rat::ONE, [-1., -1.]),
        (Rat::ONE.checked_add(seam).unwrap(), [-1., 1.]),
    ] {
        let report = subduce_parametric_with_embedding(
            &r,
            &h,
            source,
            Vec3R::new([rat("1/7"), Rat::ZERO, c]),
        )
        .unwrap();
        assert_eq!(report.blocks().len(), 2);
        for b in report.blocks() {
            let [i] = b.points()[0].arm_indices() else {
                panic!("unexpected collision");
            };
            assert_eq!(b.targets().len(), 1);
            assert_eq!(b.targets()[0].irnumber, None);
            let arm = report.parent_arms()[*i];
            let frac = |x: Rat| {
                Rat::new(x.numerator().rem_euclid(x.denominator()), x.denominator()).unwrap()
            };
            let half = rat("1/2");
            let x = frac(arm.get(0).checked_mul(half).unwrap());
            let y = frac(arm.get(0).checked_mul(half).unwrap().checked_neg().unwrap());
            let q = Vec3R::new([
                x.checked_sub(y).unwrap(),
                x.checked_add(y).unwrap(),
                frac(arm.get(2)),
            ]);
            assert_eq!(*b.stored_k(), q);
            let value = b.target_little_character(0, b.q(), &glide).unwrap();
            close(value, phase(&arm, &tau));
            close(value / phase(&q, &tau), Complex64::new(signs[*i], 0.));
        }
    }
}

fn replay_mirror_cohort(
    fixture: &str,
    first: u8,
    rank_counts: [[usize; 4]; 2],
    counts: [usize; 7],
) {
    let mut contexts = BTreeMap::new();
    let mut pairs = BTreeSet::new();
    let mut ranks = [[0; 4]; 2];
    let (mut named_parameters, mut terms, mut operations, mut centered, mut mixed) =
        (0, 0, 0, 0, 0);
    for row in fixture.lines().skip(1) {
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
        ranks[usize::from(sg - first)][rank] += 1;
        pairs.insert((sg, pir, ord));
        let (record, h) = contexts.entry((sg, ord)).or_insert_with(|| {
            let r = record(sg, ord);
            let h = SubgroupEmbedding::from_isotropy_subgroup(&r).unwrap();
            (r, h)
        });
        assert_eq!(h.subgroup_sg(), child);
        let p = [rat(a), rat(b), rat(c)];
        let (arms, slot_width, mirror, source_rank, label) = mirror_source(sg, pir, p);
        let source = parametric_source(sg, pir).unwrap();
        assert_eq!(
            (
                source.parent_sg(),
                source.pir_irnumber(),
                source.rank(),
                source.label()
            ),
            (sg, pir, source_rank, label)
        );
        let report = subduce_parametric_with_embedding(record, h, source, Vec3R::new(p))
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
        let mut unnamed = false;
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
            let width = slot_width * fibers[0].len() as u32;
            assert_eq!(block.block_dimension(), width * fibers.len() as u32);
            assert_eq!(
                block.targets().iter().map(|t| t.multiplicity).sum::<u32>(),
                width
            );
            if mirror == 0 {
                assert_eq!(block.targets().len(), order);
            }
            let named = block.targets()[0].irnumber.is_some();
            hit |= named;
            unnamed |= !named;
            let mut identities = Vec::new();
            for (i, t) in block.targets().iter().enumerate() {
                assert_eq!(t.sg, child);
                assert_eq!(t.dimension, 1);
                if mirror == 0 {
                    assert_eq!(t.multiplicity * order as u32, width);
                }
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
                let id = if first == 8 && !named && order == 2 {
                    let glide = ExactSeitz::new(
                        M,
                        Vec3R::new([
                            Rat::ZERO,
                            Rat::ZERO,
                            if child == 7 || child == 9 {
                                rat("1/2")
                            } else {
                                Rat::ZERO
                            },
                        ]),
                    );
                    let value = block.target_little_character(i, block.q(), &glide).unwrap()
                        / phase(block.stored_k(), glide.translation());
                    let sign = if value.re > 0. { 1. } else { -1. };
                    close(value, Complex64::new(sign, 0.));
                    if sign > 0. { -1 } else { -2 }
                } else {
                    i32::try_from(t.irnumber.unwrap_or(0)).unwrap()
                };
                identities.push((id, t.multiplicity));
            }
            terms += if named { identities.len() } else { 0 };
            // The oracle lists normalized + then −, otherwise ascending CIR.
            identities.sort_unstable_by_key(|&(id, m)| (id.abs(), m));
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
        mixed += usize::from(hit && unnamed);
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
            let coeff = match g.rotation() {
                E => f64::from(slot_width),
                M => f64::from(mirror),
                _ => panic!("{row}"),
            };
            assert_eq!(g_child.rotation() == E, g.rotation() == E);
            slots
                .iter()
                .map(|&i| coeff * phase(&arms[i], g.translation()))
                .sum()
        };
        let mut translated = [false; 2];
        for ((g, &actual), &out) in report
            .verification_operations()
            .iter()
            .zip(direct)
            .zip(rebuilt)
        {
            let child_op = child_hall_operation(h, g);
            let slots = [0, 1, 2, 3];
            let expected = check_row(g, &child_op, &slots[..arms.len()]);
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
                let delta = if matches!(child, 8 | 9) {
                    Vec3R::new([rat("-5/2"), rat("5/2"), rat("-4")])
                } else {
                    Vec3R::from_ints([-3, 2, -4])
                };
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
    assert_eq!(ranks, rank_counts);
    assert_eq!(
        [
            contexts.len(),
            pairs.len(),
            named_parameters,
            terms,
            operations,
            centered,
            mixed
        ],
        counts
    );
    println!(
        "SG{first}/{}: {} witnesses in {} pairs, {named_parameters} named parameters, {terms} named terms, {operations} operations, {centered} centered two-arm stars, {mixed} mixed named/unnamed restrictions",
        first + 1,
        ranks.iter().flatten().sum::<usize>(),
        pairs.len()
    );
}
