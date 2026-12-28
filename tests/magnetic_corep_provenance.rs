use cryspglib::irrep::{
    LabelConvention::Cdml,
    corep::{
        CorepComputationError, CorepType, compute_compound_corepresentations_complex,
        compute_corepresentation_complex,
    },
    magnetic_summary::{MagneticIrrepError, magnetic_irrep_summary_from_ops},
    query::irreps_of,
};
use cryspglib::{SymmetryOps, UniNumber};

#[test]
fn magnetic_characters_refuse_foreign_h_and_incomplete_or_duplicate_cosets() {
    let a3 = irreps_of(3)
        .iter()
        .find(|row| row.spinor && row.ml == "A3")
        .unwrap();
    let ops = SymmetryOps::from_magnetic_database(9).unwrap();
    let c = compute_corepresentation_complex(a3, 9, &ops).unwrap();
    assert_eq!(c.corep_type, CorepType::C);
    assert_eq!((c.unitary_order, c.antiunitary_order), (2, 2));
    assert!(matches!(
        a3.complex_corepresentation(2),
        Err(CorepComputationError::ForeignIrrep {
            uni: 2,
            expected: 1,
            found: 3
        })
    ));
    for ids in [&[0, 1, 2][..], &[0, 1, 2, 2], &[2], &[0, 1]] {
        let tampered = SymmetryOps {
            operations: ids.iter().map(|&i: &usize| ops[i]).collect(),
        };
        assert!(matches!(
            compute_corepresentation_complex(a3, 9, &tampered),
            Err(CorepComputationError::InvalidOperations(
                MagneticIrrepError::OperationsInconsistentWithUni { uni: 9, .. }
            ))
        ));
    }
    let pair = irreps_of(9).iter().find(|r| r.ml == "M1M2").unwrap();
    assert!(matches!(
        compute_compound_corepresentations_complex(pair, 9, &ops),
        Err(CorepComputationError::ForeignIrrep { .. })
    ));
    let wrong = SymmetryOps::from_magnetic_database(44).unwrap();
    assert!(compute_compound_corepresentations_complex(pair, 44, &wrong).is_ok());
    let mut missing = wrong;
    missing.operations.pop();
    assert!(matches!(
        compute_compound_corepresentations_complex(pair, 44, &missing),
        Err(CorepComputationError::InvalidOperations(_))
    ));
}

#[test]
fn shifts_are_discarded_before_the_nonintegral_change_of_cell()
-> Result<(), Box<dyn std::error::Error>> {
    for uni in [22, 41, 751, 902, 1231] {
        let mut ops = SymmetryOps::from_magnetic_database(uni)?;
        ops.operations.reverse();
        let reference = magnetic_irrep_summary_from_ops(uni, &ops)?;
        for (i, op) in ops.operations.iter_mut().enumerate() {
            op.translation[0] += i as f64 + 1.;
            op.translation[1] -= 2.;
            op.translation[2] += 1e-8;
        }
        let shifted = magnetic_irrep_summary_from_ops(uni, &ops)?;
        assert_eq!(reference.kpoints.len(), shifted.kpoints.len());
        for (a, b) in reference.kpoints.iter().zip(shifted.kpoints.iter()) {
            assert_eq!(a.operations, b.operations);
            assert_eq!(a.coreps.len(), b.coreps.len());
            for (x, y) in a.coreps.iter().zip(&b.coreps) {
                assert_eq!(x.label, y.label);
                assert_eq!(x.corep_type, y.corep_type);
                assert_eq!(x.characters, y.characters);
            }
        }
    }
    Ok(())
}

#[test]
fn fourfold_screws_pair_distinct_spinors_in_the_centered_h_frame()
-> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::SpaceGroupNumber;
    let db = SpaceGroupNumber::new(20).unwrap().catalog(Cdml);
    for (uni, pair, fixed_t) in [
        (767, [2, 4], CorepType::A),
        (775, [2, 4], CorepType::B),
        (799, [3, 5], CorepType::A),
        (807, [3, 5], CorepType::B),
    ] {
        let id = UniNumber::new(uni).unwrap();
        let tables = id.corep_tables()?;
        assert_eq!(tables.summary().unitary_sg, 20);
        let ops = SymmetryOps::from_uni_number(id)?;
        for label in ["Z", "T"] {
            let p = db.point(label)?;
            let sources = pair.map(|i| p.irrep(&format!("{label}{i}")).unwrap());
            let expected = sources.map(|s| s.ml);
            let point = tables.at(p.k_vector()).unwrap();
            for i in (0..ops.len()).filter(|&i| ops[i].time_reversal) {
                let mut permuted = ops.clone();
                permuted.operations.swap(i, 0);
                let a = compute_corepresentation_complex(sources[0], id.get(), &permuted)?;
                let b = compute_corepresentation_complex(sources[1], id.get(), &permuted)?;
                assert_eq!(a.wigner_type(), Some(CorepType::C));
                assert_eq!(a.characters, b.characters);
                let norm = a
                    .characters
                    .iter()
                    .zip(&a.timerev)
                    .filter(|(_, anti)| !**anti)
                    .map(|(c, _)| c.norm_sqr())
                    .sum::<f64>();
                assert_eq!(norm, 2. * a.unitary_order as f64);
            }
            point.with_scope(|t| {
                let rows = t.spinor_rows().collect::<Vec<_>>();
                assert_eq!(rows.len(), 3, "UNI {uni} {label}");
                let fixed = if label == "Z" { CorepType::A } else { fixed_t };
                assert_eq!(
                    rows.iter()
                        .filter(|r| r.wigner_type() == Some(fixed))
                        .count(),
                    2
                );
                let c = rows
                    .iter()
                    .find(|r| r.wigner_type() == Some(CorepType::C))
                    .unwrap();
                assert_eq!(
                    c.corep()
                        .source_irreps
                        .iter()
                        .map(|s| s.ml)
                        .collect::<Vec<_>>(),
                    expected
                );
                // The two one-dimensional characters cancel on C₂x and C₂y, not on the screw square.
                for col in t.unitary_columns() {
                    let op = col.operation();
                    let value = if op.rotation[2][2] < 0 {
                        0.
                    } else if op.rotation[0][0] > 0 || pair == [2, 4] {
                        2.
                    } else {
                        -2.
                    };
                    assert_eq!(c.character(col), num_complex::Complex64::from(value));
                }
            });
        }
    }
    Ok(())
}

#[test]
fn wigner_classification_is_local_to_a_primed_coset_not_a_default_a()
-> Result<(), Box<dyn std::error::Error>> {
    let sg = cryspglib::SpaceGroupNumber::try_from(197)?.catalog(Cdml);
    let p = sg.point("P")?.k_vector();
    let tables = UniNumber::try_from(1510)?.corep_tables()?;
    tables.at(p).unwrap().with_scope(|t| {
        let row = t.spinor_rows().find(|r| r.corep().label == "P5").unwrap();
        assert_eq!(row.wigner_type(), None);
        assert!(t.antiunitary_columns().next().is_none());
    });
    use cryspglib::irrep::magnetic_summary::{
        IsotropyCandidateRelation, format_magnetic_character_table,
    };
    let point = tables.at(p).unwrap().summary();
    let table = format_magnetic_character_table(point);
    let row = table
        .lines()
        .find(|line| line.starts_with("| P5 |"))
        .unwrap();
    assert_eq!(row.split('|').nth(4).unwrap().trim(), "N/A");
    let compound = UniNumber::try_from(44)?.corep_tables()?;
    let row = compound
        .points()
        .flat_map(|point| point.summary().rows())
        .find(|row| row.corep().source_irreps.iter().any(|s| s.ml == "M1"))
        .unwrap();
    assert_eq!(row.wigner_type(), None);
    assert!(!row.corep().isotropy_candidates.is_empty());
    assert!(
        row.corep()
            .isotropy_candidates
            .iter()
            .all(|s| s.relation == IsotropyCandidateRelation::CompoundSource)
    );
    let record = irreps_of(9).iter().find(|r| r.ml == "M1M2").unwrap();
    assert_eq!(record.complex_corepresentation(44)?.wigner_type(), None);
    let grey = UniNumber::try_from(2)?.corep_tables()?;
    for p in grey.points() {
        p.with_scope(|t| {
            assert!(t.antiunitary_columns().next().is_some());
            assert!(
                t.rows()
                    .all(|r| r.wigner_type() == Some(r.corep().corep_type))
            );
        });
    }
    Ok(())
}
