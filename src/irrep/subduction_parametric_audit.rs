//! Bounded packed-source census. Sampling is not proof of domain closure.

use super::*;
use crate::irrep::{LabelConvention, isotropy, query};
use std::collections::BTreeMap;

fn coeff([a, b, c, d]: [i16; 4]) -> f64 {
    (f64::from(a)
        + f64::from(b) * std::f64::consts::SQRT_2
        + f64::from(c) * 3.0_f64.sqrt()
        + f64::from(d) * 6.0_f64.sqrt())
        / 8.0
}

fn operations<'a>(source: &'a packed::PackedSource<'_>) -> Vec<ArchiveOperation<'a>> {
    source
        .operations
        .iter()
        .map(|op| ArchiveOperation {
            rotation: op.rotation,
            tau: op.tau,
            irtranslation: op.irtranslation,
            traces: &op.traces,
        })
        .collect()
}

fn input<'a>(
    source: &'a packed::PackedSource<'_>,
    ops: &'a [ArchiveOperation<'a>],
) -> ArchiveInput<'a> {
    ArchiveInput {
        sg: source.sg,
        pir: source.pir,
        sign_width: source.sign_width,
        affine: &source.affine,
        operations: ops,
    }
}

// Prefer the first same-SG frozen embedding. Record the actual ordinal and
// child SG in the receipt; never invent a context or suppress one that fails.
fn context(sg: u8) -> (IsotropySubgroup, SubgroupEmbedding) {
    let record = query::irreps_of(sg)
        .iter()
        .filter(|r| !r.spinor)
        .flat_map(|r| isotropy::isotropy_subgroups(sg, r.ml, LabelConvention::Cdml).unwrap())
        .min_by_key(|r| (r.record.sg != usize::from(sg), r.ordinal))
        .unwrap();
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
    (record, embedding)
}

fn generic_point() -> Vec3R {
    Vec3R::new([
        Rat::new(1, 7).unwrap(),
        Rat::new(2, 11).unwrap(),
        Rat::new(-3, 13).unwrap(),
    ])
}

#[test]
fn packed_and_static_archive_inputs_agree() {
    use rayon::prelude::*;

    let catalogue = packed::Catalogue::embedded().unwrap();
    // Only P1 uses the dedicated volume API. Every other packed identity must
    // be reachable through the public binary search, in native archive order.
    assert_eq!(catalogue.index_of(1, 9), Some(0));
    assert_eq!(archive_data::SOURCES.len() + 1, catalogue.len());

    // The context depends only on the parent SG. Prepare it once, then keep
    // the archive index (not worker completion order) as the source identity.
    let mut contexts = BTreeMap::new();
    for source in archive_data::SOURCES {
        contexts
            .entry(source.sg)
            .or_insert_with(|| context(source.sg));
    }
    archive_data::SOURCES
        .par_iter()
        .enumerate()
        .for_each(|(i, source)| {
            let (record, embedding) = &contexts[&source.sg];
            let row = i + 1;
            let id = (row, source.sg, source.pir, record.ordinal);
            let decoded = catalogue
                .get(row)
                .unwrap_or_else(|| panic!("bad packed row {id:?}"));
            assert_eq!((source.sg, source.pir), (decoded.sg, decoded.pir));
            assert!(std::ptr::eq(
                parametric_source(source.sg, source.pir).unwrap(),
                source
            ));
            assert_eq!(source.sign_width, decoded.sign_width);
            assert_eq!(source.affine, decoded.affine);
            assert_eq!(source.operations.len(), decoded.operations.len());
            for (op, packed) in source.operations.iter().zip(&decoded.operations) {
                assert_eq!(op.rotation, packed.rotation);
                assert_eq!(op.tau, packed.tau);
                assert_eq!(op.irtranslation, packed.irtranslation);
                assert_eq!(op.traces, packed.traces);
            }
            let ops = operations(&decoded);
            assert_eq!((decoded.label, decoded.rank), (source.label, source.rank));
            let db = SpaceGroupNumber::new(source.sg)
                .unwrap()
                .catalog(LabelConvention::Cdml);
            let check_slots = |slots: &[ParameterSlot]| {
                for arm in &decoded.affine {
                    for (j, slope) in arm[1..].iter().enumerate() {
                        assert_eq!(
                            slots.iter().any(|&s| s as usize == j),
                            slope.iter().any(|[n, _]| *n != 0),
                            "{id:?}"
                        );
                    }
                }
            };
            let pir = source.pir_number();
            match decoded.rank {
                1 => check_slots(&db.parametric::<1>(pir).unwrap().slots()),
                2 => check_slots(&db.parametric::<2>(pir).unwrap().slots()),
                3 => check_slots(&db.parametric::<3>(pir).unwrap().slots()),
                _ => panic!("unexpected affine rank: {id:?}"),
            }
            for p in [Vec3R::zero(), generic_point()] {
                let direct = subduce_parametric_with_embedding(record, embedding, source, p)
                    .unwrap_or_else(|e| panic!("static {id:?} at {p:?}: {e:?}"));
                let decoded = restrict_archive(record, embedding, input(&decoded, &ops), p)
                    .unwrap_or_else(|e| panic!("packed {id:?} at {p:?}: {e:?}"));
                assert_eq!(
                    format!("{:?}", direct.restriction),
                    format!("{decoded:?}"),
                    "(row, sg, pir, ordinal) = {id:?} at {p:?}",
                );
            }
        });
}

#[test]
#[ignore = "opt-in corpus census; unresolved sampled restrictions are recorded, not accepted"]
fn packed_source_sample_census() {
    let catalogue = packed::Catalogue::embedded().unwrap();
    let mut visited = [0; 3];
    let mut outcomes = [0; 2];
    let mut contexts = BTreeMap::new();
    println!("sample\tparent_sg\tpir\tordinal\tchild_sg\tstatus\tblocks_or_error\ttargets");
    for i in 0..catalogue.len() {
        let source = catalogue.get(i).unwrap();
        assert!(matches!(
            source.centering,
            'P' | 'A' | 'B' | 'C' | 'I' | 'F' | 'R'
        ));
        assert!(matches!(source.irtype, 1..=3) && source.kcount > 0 && !source.symbol.is_empty());
        visited[usize::from(source.rank) - 1] += 1;
        let (record, embedding) = contexts
            .entry(source.sg)
            .or_insert_with(|| context(source.sg));
        let ops = operations(&source);
        let view = input(&source, &ops);
        let (sg, pir, ord, child) = (
            source.sg,
            source.pir,
            record.ordinal,
            embedding.subgroup_sg(),
        );
        for (tag, p) in [("generic", generic_point()), ("zero", Vec3R::zero())] {
            match restrict_archive(record, embedding, view, p) {
                Ok(r) => {
                    let dim: u32 = r.blocks.iter().map(FullStarBlock::block_dimension).sum();
                    assert_eq!(dim, u32::from(source.dimension));
                    let target_count: usize = r.blocks.iter().map(|b| b.targets().len()).sum();
                    let arm_indices = r
                        .blocks
                        .iter()
                        .flat_map(|b| b.points())
                        .flat_map(|point| point.arm_indices())
                        .copied();
                    let mut seen = vec![false; r.arms.len()];
                    for index in arm_indices {
                        assert!(!std::mem::replace(&mut seen[index], true));
                    }
                    assert!(seen.iter().all(|b| *b));
                    println!(
                        "{tag}\t{sg}\t{pir}\t{ord}\t{child}\tok\t{}\t{target_count}",
                        r.blocks.len()
                    );
                    outcomes[0] += 1;
                }
                Err(e) => {
                    println!("{tag}\t{sg}\t{pir}\t{ord}\t{child}\terror\t{e:?}\t");
                    outcomes[1] += 1;
                }
            }
        }
    }
    assert_eq!(visited, [3839, 1307, 230]);
    assert_eq!(contexts.len(), 230);
    assert_eq!(outcomes.iter().sum::<usize>(), 2 * catalogue.len());
    println!(
        "sample census: {} contexts, {} solved, {} errors",
        contexts.len(),
        outcomes[0],
        outcomes[1]
    );
}

fn fiber_list(mut groups: Vec<Vec<usize>>) -> String {
    for group in &mut groups {
        group.sort_unstable();
    }
    groups.sort_unstable();
    groups
        .into_iter()
        .map(|group| {
            group
                .into_iter()
                .map(|i| i.to_string())
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect::<Vec<_>>()
        .join("+")
}

// Evaluate the packed reference section on each child fiber rather than
// inferring its character from the (possibly cancelling) full-star trace.
fn check_fiber_characters(
    source: &packed::PackedSource<'_>,
    embedding: &SubgroupEmbedding,
    report: &ArchiveRestriction,
    line: &str,
) -> usize {
    use crate::irrep::subduction::{Mat3R, SUBDUCTION_TOLERANCE};
    let mut seen = std::collections::HashSet::new();
    let shifted = Vec3R::from_ints([-3, 2, -4]);
    let parent_shifted = embedding
        .transform()
        .matrix()
        .checked_mul_vector(&shifted)
        .unwrap();
    let mut comparisons = 0;
    assert_eq!(report.direct.len(), report.operations.len());
    assert_eq!(report.reconstructed.len(), report.operations.len());
    for parent in &report.operations {
        if !seen.insert(parent.rotation()) {
            continue;
        }
        let raw = embedding.transform().unmap_operation(parent).unwrap();
        let align = embedding.child_shift();
        let child_t = raw
            .translation()
            .checked_add(
                &Mat3R::from_ints(raw.rotation())
                    .checked_mul_vector(align)
                    .unwrap(),
            )
            .unwrap()
            .checked_sub(align)
            .unwrap();
        let op = source
            .operations
            .iter()
            .find(|op| op.rotation == parent.rotation())
            .unwrap();
        let tau = vector(&op.tau).unwrap();
        let rho = vector(&op.irtranslation).unwrap();
        for (parent_delta, child_delta) in
            [(Vec3R::zero(), Vec3R::zero()), (parent_shifted, shifted)]
        {
            let translation = parent
                .translation()
                .checked_add(&parent_delta)
                .unwrap()
                .checked_sub(&tau)
                .unwrap();
            assert!(
                embedding.parent_lattice().contains(&translation).unwrap(),
                "{line}"
            );
            let exponent = translation.checked_add(&rho).unwrap();
            let g = ExactSeitz::new(raw.rotation(), child_t.checked_add(&child_delta).unwrap());
            for block in &report.blocks {
                for point in block.points() {
                    let expected: Complex64 = point
                        .arm_indices()
                        .iter()
                        .map(|&slot| {
                            let [re, im] = op.traces[slot / 2];
                            let value = Complex64::new(
                                coeff(re),
                                if slot % 2 == 0 { coeff(im) } else { -coeff(im) },
                            );
                            value * bloch_phase(&report.arms[slot], &exponent).unwrap()
                        })
                        .sum();
                    let actual: Complex64 = block
                        .targets()
                        .iter()
                        .enumerate()
                        .map(|(i, t)| {
                            f64::from(t.multiplicity)
                                * block.target_little_character(i, point.q(), &g).unwrap()
                        })
                        .sum();
                    assert!(
                        (actual - expected).norm() <= SUBDUCTION_TOLERANCE,
                        "{line}: q={:?} {g:?}: {actual} != {expected}",
                        point.q()
                    );
                    comparisons += 1;
                }
            }
        }
    }
    assert_eq!(seen.len() * 27, report.operations.len(), "{line}");
    comparisons
}

fn check_public_replay_identity(
    target: &crate::irrep::subduction::star::decompose::FullStarTarget,
    block: &FullStarBlock,
    child_reciprocal: &Lattice,
) -> bool {
    use crate::irrep::{
        subduction::SubductionComponent,
        types::{CompoundCharacterSemantics, IrrepSourceIdentity},
    };
    assert!(target.dimension > 0 && target.multiplicity > 0);
    let Some(id) = target.irnumber else {
        assert_eq!((target.ml, target.bc, target.row_ml), (None, None, None));
        let SubductionComponent::Constructed { q, .. } = target.component else {
            panic!("anonymous target without constructed identity");
        };
        let canonical = child_reciprocal.reduce(block.q()).unwrap().representative;
        assert_eq!(q, *canonical.as_array());
        return false;
    };
    let owner = query::irreps_of(target.sg)
        .iter()
        .find(|r| !r.spinor && Some(r.ml) == target.row_ml)
        .unwrap();
    assert_eq!(target.bc, Some(owner.bc));
    match target.component {
        SubductionComponent::Ordinary => {
            assert_eq!(
                owner.source_identity(),
                IrrepSourceIdentity::OrdinaryScalar { cir_irnumber: id }
            );
            assert_eq!(target.ml, Some(owner.ml));
            assert_eq!(
                usize::from(target.dimension),
                owner
                    .ordinary_scalar_selected_arm_block_trace()
                    .unwrap()
                    .dimension()
            );
        }
        SubductionComponent::Constituent { index, irnumber } => {
            let meta = owner.compound_metadata().unwrap();
            assert_eq!(
                meta.semantics,
                CompoundCharacterSemantics::DistinctComponentSum
            );
            let index = usize::from(index);
            assert_eq!(irnumber, id);
            assert_eq!(meta.cir_irnumbers[index], id);
            assert_eq!(target.ml, Some(meta.cir_labels[index]));
            assert_eq!(target.dimension, meta.cir_dimensions[index]);
        }
        SubductionComponent::RealificationSeed { irnumber }
        | SubductionComponent::RealificationConjugate { irnumber } => {
            let meta = owner.compound_metadata().unwrap();
            assert_eq!(
                meta.semantics,
                CompoundCharacterSemantics::ConjugateRealification
            );
            assert_eq!(irnumber, id);
            assert_eq!(meta.cir_irnumbers[0], id);
            assert_eq!(target.ml, Some(meta.cir_labels[0]));
            assert_eq!(target.dimension, meta.cir_dimensions[0]);
        }
        SubductionComponent::Constructed { .. } => panic!("named constructed target"),
    }
    true
}

fn check_public_replay_metadata(
    report: &ArchiveRestriction,
    child: u8,
    child_reciprocal: &Lattice,
) -> (usize, usize) {
    let (mut named, mut constructed) = (0, 0);
    for block in &report.blocks {
        let mut identities = Vec::new();
        for target in block.targets() {
            assert_eq!(target.sg, child);
            let identity = (target.irnumber, target.row_ml, target.ml, target.component);
            assert!(!identities.contains(&identity), "duplicate target identity");
            identities.push(identity);
            if check_public_replay_identity(target, block, child_reciprocal) {
                named += 1;
            } else {
                constructed += 1;
            }
        }
    }
    (named, constructed)
}

#[test]
fn public_replay_metadata_payloads_cover_existing_sources() {
    use crate::irrep::subduction::SubductionComponent;
    let mut kinds = [false; 5];
    let mut dimensions = std::collections::BTreeSet::new();
    let (mut rows, mut rejected) = (0, 0);
    let (mut named_negative, mut anonymous_negative) = (false, false);
    let mut semantic_negatives = [false; 2];
    for source in archive_data::SOURCES
        .iter()
        .filter(|s| matches!(s.sg, 7 | 23 | 191 | 195..=199))
    {
        let (record, embedding) = context(source.sg);
        let child = embedding.subgroup_sg();
        let reciprocal = Lattice::new(exact_primitive_basis(child).unwrap())
            .unwrap()
            .reciprocal()
            .unwrap();
        for point in [
            Vec3R::zero(),
            generic_point(),
            Vec3R::new([Rat::new(1, 2).unwrap(); 3]),
        ] {
            let report = subduce_parametric_with_embedding(&record, &embedding, source, point)
                .unwrap()
                .restriction;
            let (named, anonymous) = check_public_replay_metadata(&report, child, &reciprocal);
            assert!(named + anonymous > 0);
            rows += 1;
            for block in &report.blocks {
                for target in block.targets() {
                    dimensions.insert(target.dimension);
                    kinds[match target.component {
                        SubductionComponent::Ordinary => 0,
                        SubductionComponent::Constituent { .. } => 1,
                        SubductionComponent::RealificationSeed { .. } => 2,
                        SubductionComponent::RealificationConjugate { .. } => 3,
                        SubductionComponent::Constructed { .. } => 4,
                    }] = true;
                    let semantic_mutation = match target.component {
                        SubductionComponent::Constituent { index: 0, irnumber }
                            if !semantic_negatives[0] =>
                        {
                            Some((0, SubductionComponent::RealificationSeed { irnumber }))
                        }
                        SubductionComponent::RealificationSeed { irnumber }
                            if !semantic_negatives[1] =>
                        {
                            Some((1, SubductionComponent::Constituent { index: 0, irnumber }))
                        }
                        _ => None,
                    };
                    if let Some((index, component)) = semantic_mutation {
                        let mut wrong = *target;
                        wrong.component = component;
                        assert!(
                            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                check_public_replay_identity(&wrong, block, &reciprocal)
                            }))
                            .is_err()
                        );
                        semantic_negatives[index] = true;
                        rejected += 1;
                    }
                    if target.irnumber.is_some() && !named_negative {
                        let mut wrong = [*target, *target, *target, *target];
                        wrong[0].bc = Some("not a BC label");
                        wrong[1].row_ml = Some("not an owner");
                        wrong[2].irnumber = Some(u32::MAX);
                        wrong[3].dimension += 1;
                        for item in wrong {
                            assert!(
                                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                    check_public_replay_identity(&item, block, &reciprocal)
                                }))
                                .is_err()
                            );
                            rejected += 1;
                        }
                        named_negative = true;
                    }
                    if target.irnumber.is_none() && !anonymous_negative {
                        let mut wrong = [*target, *target, *target];
                        wrong[0].ml = Some("invented named identity");
                        wrong[1].component = SubductionComponent::Ordinary;
                        if let SubductionComponent::Constructed { q, .. } = &mut wrong[2].component
                        {
                            q[0] = q[0].checked_add(Rat::ONE).unwrap();
                        }
                        for item in wrong {
                            assert!(
                                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                    check_public_replay_identity(&item, block, &reciprocal)
                                }))
                                .is_err()
                            );
                            rejected += 1;
                        }
                        anonymous_negative = true;
                    }
                }
            }
        }
    }
    assert!(
        rows > 0 && kinds.into_iter().all(|k| k),
        "metadata kinds {kinds:?}"
    );
    assert!(
        dimensions.contains(&2) && dimensions.contains(&3),
        "dimensions {dimensions:?}"
    );
    assert!(named_negative && anonymous_negative);
    assert!(semantic_negatives.into_iter().all(|rejected| rejected));
    assert_eq!(rejected, 9);
    println!(
        "public replay metadata unit: {rows} existing-source rows, {rejected} payload mutations rejected, kinds {kinds:?}, dimensions {dimensions:?}"
    );
}

#[test]
#[ignore = "boundary witness replay; provide R64_PARAMETRIC_WITNESSES TSV"]
fn replay_packed_boundary_witnesses() {
    use std::io::{BufRead, BufReader, Write};

    let (mut metadata_rows, mut named_payloads, mut constructed_identities) = (0, 0, 0);
    let sequence_keys = std::env::var("R64_PARAMETRIC_SEQUENCE_KEYS")
        .ok()
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.split(',')
                .map(|item| {
                    let fields = item.split(':').collect::<Vec<_>>();
                    assert_eq!(fields.len(), 3);
                    (
                        fields[0].parse::<u8>().unwrap(),
                        fields[1].parse::<u32>().unwrap(),
                        fields[2].parse::<usize>().unwrap(),
                    )
                })
                .collect::<std::collections::BTreeSet<_>>()
        })
        .unwrap_or_default();
    let snapshot_path = std::env::var_os("R64_PARAMETRIC_SEQUENCE_SNAPSHOT");
    assert_eq!(snapshot_path.is_none(), sequence_keys.is_empty());
    let mut sequence_snapshot = snapshot_path.map(|path| {
        std::fs::OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(path)
            .unwrap()
    });
    let path = std::env::var_os("R64_PARAMETRIC_WITNESSES").expect("witness TSV path");
    let mut lines = BufReader::new(std::fs::File::open(path).unwrap()).lines();
    const HEADER: &str =
        "parent_sg\tpir\tordinal\tchild_sg\talpha\tbeta\tgamma\tcodim\tparent_fibers\tchild_stars";
    let header = lines.next().unwrap().unwrap();
    let extra = match header.strip_prefix(HEADER) {
        Some("") => 0,
        Some("\tCIR:multiplicity") => 1,
        Some("\tCIR:multiplicity\tterm_dimensions") => 2,
        _ => panic!("invalid witness header"),
    };
    let catalogue = packed::Catalogue::embedded().unwrap();
    let mut contexts = BTreeMap::new();
    let mut counts = BTreeMap::<u8, ([usize; 4], std::collections::BTreeSet<(u32, usize)>)>::new();
    let mut loaded = None;
    let (mut comparisons, mut operation_rows, mut named_terms, mut public) = (0, 0, 0, 0);
    for line in lines {
        let line = line.unwrap();
        let row = line.split('\t').collect::<Vec<_>>();
        assert_eq!(row.len(), 10 + extra);
        let &[sg, pir, ordinal, child, a, b, c, rank, parent, expected, ..] = row.as_slice() else {
            panic!("bad witness: {line}");
        };
        let (sg, pir, ordinal, child, rank) = (
            sg.parse::<u8>().unwrap(),
            pir.parse::<u32>().unwrap(),
            ordinal.parse::<usize>().unwrap(),
            child.parse::<u8>().unwrap(),
            rank.parse::<usize>().unwrap(),
        );
        let (record, embedding, child_rec) = contexts.entry((sg, ordinal)).or_insert_with(|| {
            let record = query::irreps_of(sg)
                .iter()
                .filter(|r| !r.spinor)
                .flat_map(|r| {
                    isotropy::isotropy_subgroups(sg, r.ml, LabelConvention::Cdml).unwrap()
                })
                .find(|r| r.ordinal == ordinal)
                .expect("no frozen record");
            let embedding = SubgroupEmbedding::from_isotropy_subgroup(&record).unwrap();
            let child_rec = Lattice::new(exact_primitive_basis(embedding.subgroup_sg()).unwrap())
                .unwrap()
                .reciprocal()
                .unwrap();
            (record, embedding, child_rec)
        });
        assert_eq!(child, embedding.subgroup_sg(), "{line}");
        if loaded
            .as_ref()
            .is_none_or(|(identity, _)| *identity != (sg, pir))
        {
            loaded = Some((
                (sg, pir),
                catalogue.get(catalogue.index_of(sg, pir).unwrap()).unwrap(),
            ));
        }
        let source = &loaded.as_ref().unwrap().1;
        let point = Vec3R::new([a, b, c].map(|s| {
            let (n, d) = s.split_once('/').unwrap_or((s, "1"));
            Rat::new(n.parse().unwrap(), d.parse().unwrap()).unwrap()
        }));
        let report = if (sg, pir) == (1, 9) {
            let ops = operations(source);
            restrict_archive(record, embedding, input(source, &ops), point)
        } else {
            let registered =
                parametric_source(sg, pir).unwrap_or_else(|| panic!("missing public PIR: {line}"));
            public += 1;
            subduce_parametric_with_embedding(record, embedding, registered, point)
                .map(|r| r.restriction)
        }
        .unwrap_or_else(|e| panic!("{line}: {e:?}"));
        assert_eq!(
            report
                .blocks
                .iter()
                .map(FullStarBlock::block_dimension)
                .sum::<u32>(),
            u32::from(source.dimension),
            "{line}"
        );
        comparisons += check_fiber_characters(source, embedding, &report, &line);
        let (named, constructed) = check_public_replay_metadata(&report, child, child_rec);
        named_payloads += named;
        constructed_identities += constructed;
        metadata_rows += 1;
        if sequence_keys.contains(&(sg, pir, ordinal)) {
            let ordered = report
                .blocks
                .iter()
                .map(|block| (block.q(), block.star_size(), block.targets()))
                .collect::<Vec<_>>();
            writeln!(sequence_snapshot.as_mut().unwrap(), "{line}\t{ordered:?}").unwrap();
        }
        operation_rows += report.operations.len();
        let parent_rec = embedding.parent_lattice().reciprocal().unwrap();
        let mut fibers: Vec<(Vec3R, Vec<usize>)> = Vec::new();
        for (i, k) in report.arms.iter().enumerate() {
            let r = parent_rec.reduce(k).unwrap().representative;
            if let Some((_, g)) = fibers.iter_mut().find(|(q, _)| *q == r) {
                g.push(i);
            } else {
                fibers.push((r, vec![i]));
            }
        }
        assert_eq!(
            fiber_list(fibers.into_iter().map(|(_, g)| g).collect()),
            parent,
            "{line}"
        );
        let mut found = report
            .blocks
            .iter()
            .map(|block| {
                let named = block.targets().iter().all(|t| t.ml.is_some());
                assert!(named || block.targets().iter().all(|t| t.ml.is_none()));
                let order = super::super::catalogue::little_co_group(child, block.q(), child_rec)
                    .unwrap()
                    .order();
                let start = block.arm_indices().into_iter().min().unwrap();
                let fibers = fiber_list(
                    block
                        .points()
                        .iter()
                        .map(|p| p.arm_indices().to_vec())
                        .collect(),
                );
                let mut terms = block
                    .targets()
                    .iter()
                    .map(|t| {
                        (
                            t.irnumber.unwrap_or(0),
                            t.multiplicity,
                            if extra == 2 {
                                usize::from(t.dimension) * block.star_size()
                            } else {
                                0
                            },
                        )
                    })
                    .collect::<Vec<_>>();
                terms.sort_unstable();
                (
                    start,
                    format!("{}{order}:{fibers}", if named { 'N' } else { 'U' }),
                    terms,
                )
            })
            .collect::<Vec<_>>();
        found.sort_unstable();
        assert_eq!(
            found
                .iter()
                .map(|(_, s, _)| s.as_str())
                .collect::<Vec<_>>()
                .join(";"),
            expected,
            "{line}"
        );
        if extra != 0 {
            let expected: Vec<_> = row[10].split(';').collect();
            assert_eq!(found.len(), expected.len(), "{line}");
            let dimensions: Vec<_> = if extra == 2 {
                row[11].split(';').collect()
            } else {
                vec![""; found.len()]
            };
            assert_eq!(found.len(), dimensions.len(), "{line}");
            for ((_, _, actual), (terms, dims)) in
                found.iter().zip(expected.into_iter().zip(dimensions))
            {
                let dims = if extra == 2 {
                    dims.split(',')
                        .map(|s| s.parse::<usize>().unwrap())
                        .collect::<Vec<_>>()
                } else {
                    vec![0; actual.len()]
                };
                assert_eq!(dims.len(), terms.split(',').count(), "{line}");
                let mut expected = terms
                    .split(',')
                    .zip(dims)
                    .map(|(s, d)| {
                        let (id, m) = s.split_once(':').unwrap();
                        (id.parse::<u32>().unwrap(), m.parse::<u32>().unwrap(), d)
                    })
                    .collect::<Vec<_>>();
                expected.sort_unstable();
                assert_eq!(*actual, expected, "{line}");
                named_terms += actual.iter().filter(|(id, _, _)| *id != 0).count();
            }
        }
        let (by_rank, pairs) = counts.entry(sg).or_default();
        by_rank[rank] += 1;
        pairs.insert((pir, ordinal));
    }
    assert!(!counts.is_empty());
    if let Some(snapshot) = sequence_snapshot.as_mut() {
        snapshot.flush().unwrap();
    }
    println!(
        "\npublic replay metadata gate v1: {metadata_rows} rows, {named_payloads} named payloads, {constructed_identities} constructed identities"
    );
    println!(
        "boundary replay: {operation_rows} reconstructed operation rows, {comparisons} mixed/section fiber checks, {named_terms} named terms checked, {public} public restrictions"
    );
    for (sg, (by_rank, pairs)) in counts {
        println!(
            "boundary replay SG{sg}: {} pairs, by codimension {by_rank:?}",
            pairs.len()
        );
    }
}
