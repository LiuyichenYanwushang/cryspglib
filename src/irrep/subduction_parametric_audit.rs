//! Bounded packed-source census. Sampling is not proof of domain closure.

use super::*;
use crate::irrep::{LabelConvention, isotropy, query};
use std::collections::BTreeMap;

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
    let catalogue = packed::Catalogue::embedded().unwrap();
    for source in archive_data::SOURCES {
        let decoded = catalogue
            .get(catalogue.index_of(source.sg, source.pir).unwrap())
            .unwrap();
        let ops = operations(&decoded);
        let (record, embedding) = context(source.sg);
        assert_eq!((decoded.label, decoded.rank), (source.label, source.rank));
        for p in [Vec3R::zero(), generic_point()] {
            let direct = subduce_parametric_with_embedding(&record, &embedding, source, p).unwrap();
            let decoded = restrict_archive(&record, &embedding, input(&decoded, &ops), p).unwrap();
            assert_eq!(format!("{:?}", direct.restriction), format!("{decoded:?}"));
        }
    }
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

#[test]
#[ignore = "geometry witness replay; provide R64_PARAMETRIC_WITNESSES TSV"]
fn replay_packed_boundary_witnesses() {
    use std::io::{BufRead, BufReader};

    let path = std::env::var_os("R64_PARAMETRIC_WITNESSES").expect("witness TSV path");
    let mut lines = BufReader::new(std::fs::File::open(path).unwrap()).lines();
    assert_eq!(
        lines.next().unwrap().unwrap(),
        "parent_sg\tpir\tordinal\tchild_sg\talpha\tbeta\tgamma\tcodim\tparent_fibers\tchild_stars"
    );
    let catalogue = packed::Catalogue::embedded().unwrap();
    let mut contexts = BTreeMap::new();
    let mut counts = BTreeMap::<u8, ([usize; 4], std::collections::BTreeSet<(u32, usize)>)>::new();
    let mut loaded = None;
    for line in lines {
        let line = line.unwrap();
        let row = line.split('\t').collect::<Vec<_>>();
        let &[sg, pir, ordinal, child, a, b, c, rank, parent, expected] = row.as_slice() else {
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
        let ops = operations(source);
        let point = Vec3R::new([a, b, c].map(|s| {
            let (n, d) = s.split_once('/').unwrap_or((s, "1"));
            Rat::new(n.parse().unwrap(), d.parse().unwrap()).unwrap()
        }));
        let report = restrict_archive(record, embedding, input(source, &ops), point)
            .unwrap_or_else(|e| panic!("{line}: {e:?}"));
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
                (
                    start,
                    format!("{}{order}:{fibers}", if named { 'N' } else { 'U' }),
                )
            })
            .collect::<Vec<_>>();
        found.sort_unstable();
        assert_eq!(
            found
                .into_iter()
                .map(|(_, s)| s)
                .collect::<Vec<_>>()
                .join(";"),
            expected,
            "{line}"
        );
        let (by_rank, pairs) = counts.entry(sg).or_default();
        by_rank[rank] += 1;
        pairs.insert((pir, ordinal));
    }
    assert!(!counts.is_empty());
    for (sg, (by_rank, pairs)) in counts {
        println!(
            "boundary replay SG{sg}: {} pairs, by codimension {by_rank:?}",
            pairs.len()
        );
    }
}
