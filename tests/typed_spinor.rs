use std::collections::HashSet;

use cryspglib::SpaceGroupNumber;
use cryspglib::database::TRANSLATION_DENOMINATOR;
use cryspglib::exact::{ExactComplex as C, Phase, Surd};
use cryspglib::irrep::LabelConvention::{Bc, Cdml};
use cryspglib::irrep::query::data_hall_number;
use cryspglib::irrep::spinor::{Column, SpinorError, SpinorTable};
use cryspglib::irrep::types::{IrrepId, IrrepSourceIdentity, KVector};
use cryspglib::irrep::wigner::LiftRelation::{EBar, Same};

fn table(sg: u8, label: &str) -> SpinorTable {
    SpaceGroupNumber::new(sg)
        .unwrap()
        .catalog(Cdml)
        .point(label)
        .unwrap()
        .spinor_table()
        .unwrap()
}

fn pauli_product<'t>(a: Column<'t>, b: Column<'t>) -> [Surd; 4] {
    let (u, v) = (a.pauli(), b.pauli());
    let m = |i: usize, j: usize| u[i].checked_mul(v[j]).unwrap();
    let mut q = [m(0, 0); 4];
    for (i, j, k) in [(1, 2, 3), (2, 3, 1), (3, 1, 2)] {
        q[0] = q[0].checked_sub(m(i, i)).unwrap();
        let cross = m(j, k).checked_sub(m(k, j)).unwrap();
        q[i] = m(0, i)
            .checked_add(m(i, 0))
            .unwrap()
            .checked_sub(cross)
            .unwrap();
    }
    q
}

#[test]
fn all_spinor_blocks_retain_their_exact_source_and_product() {
    let mut blocks = 0;
    let mut sources = HashSet::new();
    let mut values = 0;
    let mut dimensions = [0; 5];
    let mut gamma = [0; 2];
    let mut pairs = 0;
    let mut scalar_pairs = 0;
    let mut negative = 0;
    for sg in 1..=230 {
        let group = SpaceGroupNumber::new(sg).unwrap();
        let hall = data_hall_number(group).unwrap();
        let operations: Vec<_> = hall.operations().collect();
        for point in group.catalog(Cdml).points() {
            let records: Vec<_> = point.records().filter(|r| r.spinor).collect();
            let k = point.k_vector();
            if records.is_empty() {
                assert_eq!(point.spinor_table().unwrap_err(), SpinorError::NoSpinors(k));
                continue;
            }
            let table = point
                .spinor_table()
                .unwrap_or_else(|e| panic!("SG {sg} at {k:?}: {e}"));
            assert_eq!(
                (table.group(), table.hall(), table.k_vector()),
                (group, hall, k)
            );
            blocks += 1;
            table.with_scope(|t| {
                let columns: Vec<_> = t.columns().collect();
                assert_eq!(records.len(), t.rows().len());
                let is_gamma = k.numerators == [0; 3];
                if is_gamma {
                    gamma[0] += 1;
                    gamma[1] += columns.len();
                    assert_eq!(columns.len(), operations.len());
                }
                let mut rotations = HashSet::new();
                for (i, &a) in columns.iter().enumerate() {
                    let op = a.operation();
                    rotations.insert(op.rotation());
                    assert_eq!(a.index(), i);
                    assert_eq!(operations[a.hall_index()], op);
                    assert_eq!(t.product(t.identity(), a).rep(), a);
                    for &b in &columns {
                        let p = t.product(a, b);
                        let target = p.rep().operation();
                        for (axis, r) in op.rotation().iter().enumerate() {
                            let t1 = op.translation_numerator()[axis];
                            let t2 = b.operation().translation_numerator();
                            let raw = t1 + r.iter().zip(t2).map(|(x, y)| x * y).sum::<i32>();
                            assert_eq!(
                                raw,
                                target.translation_numerator()[axis]
                                    + TRANSLATION_DENOMINATOR * p.cell_shift()[axis]
                            );
                            for (j, x) in target.rotation()[axis].iter().enumerate() {
                                let product: i32 = r
                                    .iter()
                                    .zip(b.operation().rotation())
                                    .map(|(&u, v)| u * v[j])
                                    .sum();
                                assert_eq!(*x, product);
                            }
                        }
                        let turn: i128 = k
                            .numerators
                            .iter()
                            .zip(p.cell_shift())
                            .map(|(&n, t)| i128::from(n) * i128::from(t))
                            .sum();
                        let mut factor =
                            Phase::from_turns(turn, i128::from(k.denominator)).unwrap();
                        if p.central() == EBar {
                            factor = factor.checked_mul(Phase::NEG_ONE).unwrap();
                            if is_gamma {
                                negative += 1;
                            }
                        }
                        assert_eq!(p.factor(), factor);
                        if is_gamma {
                            let sign = if p.central() == EBar { -1 } else { 1 };
                            let expected = p.rep().pauli().map(|x| x.checked_scale(sign).unwrap());
                            assert_eq!(pauli_product(a, b), expected);
                        }
                        pairs += 1;
                    }
                }
                let squares: usize = t.rows().map(|r| r.dimension().pow(2)).sum();
                assert_eq!(squares, rotations.len());
                for (row, record) in t.rows().zip(records) {
                    assert!(std::ptr::eq(row.irrep(), record));
                    assert!(sources.insert(record.source_identity()));
                    let IrrepSourceIdentity::Spin { sg: owner, .. } = record.source_identity()
                    else {
                        panic!();
                    };
                    assert_eq!(owner, sg);
                    assert_eq!(t.row(record.id()).unwrap().irrep().id(), record.id());
                    dimensions[row.dimension()] += 1;
                    let stored = record.spinor_selected_arm_view().unwrap();
                    assert_eq!(stored.len(), columns.len());
                    assert_eq!(stored.dimension(), row.dimension());
                    assert_eq!(
                        row.character(t.identity()),
                        C::from_integer(row.dimension() as i64)
                    );
                    for &a in &columns {
                        let idx = record.spin_lg_op_indices()[a.index()];
                        assert_eq!(usize::from(idx), a.hall_index());
                        let (value, op) = stored.entry(a.index()).unwrap();
                        assert!((row.character(a).to_complex() - value).norm() < 5e-10);
                        for (x, y) in a.pauli().iter().zip(op.su2) {
                            assert!((x.to_f64() - y).abs() < 5e-11);
                        }
                        values += 1;
                        if row.dimension() == 1 {
                            for &b in &columns {
                                let p = t.product(a, b);
                                let multiplier = p.factor().exact_value().unwrap();
                                assert_eq!(
                                    row.character(a).checked_mul(row.character(b)).unwrap(),
                                    row.character(p.rep()).checked_mul(multiplier).unwrap()
                                );
                                scalar_pairs += 1;
                            }
                        }
                    }
                }
            });
        }
    }
    assert_eq!(gamma, [230, 4425]);
    assert_eq!(negative, 107228);
    assert_eq!((blocks, sources.len(), values), (1350, 3611, 46972));
    assert_eq!(dimensions, [0, 1895, 1609, 14, 93]);
    assert_eq!((pairs, scalar_pairs), (467650, 160822));
}

#[test]
fn noncommuting_lifts_use_matrix_order() {
    table(16, "GM").with_scope(|t| {
        let a: Vec<_> = t.columns().collect();
        let forward = t.product(a[1], a[2]);
        let reverse = t.product(a[2], a[1]);
        assert_eq!((forward.rep().index(), forward.central()), (3, Same));
        assert_eq!((reverse.rep().index(), reverse.central()), (3, EBar));
    });
    table(89, "GM").with_scope(|t| {
        let a: Vec<_> = t.columns().collect();
        let p = t.product(a[1], a[4]);
        assert_eq!((p.rep().index(), p.central()), (7, Same));
        assert_ne!(t.product(a[4], a[1]).rep().index(), 7);
        assert_eq!(
            a[1].matrix()[0][0],
            Phase::pi_fraction(-1, 4).unwrap().exact_value().unwrap()
        );
    });
}

#[test]
fn screw_square_carries_both_the_cell_shift_and_the_central_sign() {
    for (point, phase) in [("GM", Phase::NEG_ONE), ("C", Phase::ONE)] {
        table(4, point).with_scope(|t| {
            let screw = t.columns().nth(1).unwrap();
            let p = t.product(screw, screw);
            assert_eq!(screw.operation().translation_numerator(), [0, 6, 0]);
            assert_eq!(p.rep().index(), 0);
            assert_eq!(p.cell_shift(), [0, 1, 0]);
            assert_eq!(p.central(), EBar);
            assert_eq!(p.factor(), phase);
        });
    }
}

#[test]
fn centering_is_a_character_not_a_duplicate() {
    table(5, "L").with_scope(|t| assert_eq!(t.columns().len(), 2));
    table(23, "W").with_scope(|t| {
        let center = t.columns().nth(4).unwrap();
        assert_eq!(center.operation().translation_numerator(), [6; 3]);
        assert_eq!(
            t.rows().next().unwrap().character(center),
            C::I.checked_scale(-2).unwrap()
        );
    });
    let trigonal = table(146, "T");
    assert_eq!(trigonal.k_vector(), KVector::new([0, 0, 3], 2));
    assert_eq!(trigonal.spin_frame()[2][2], Surd::from_integer(-1));
    trigonal.with_scope(|t| {
        let a: Vec<_> = t.columns().collect();
        let row = t.rows().find(|r| r.irrep().ml == "T4").unwrap();
        assert_eq!(a[3].operation().translation_numerator(), [8, 4, 4]);
        assert_eq!(row.character(a[3]), C::from_integer(-1));
        let root = Phase::pi_fraction(1, 3).unwrap().exact_value().unwrap();
        assert_eq!(a[1].matrix()[0][0], root);
        assert_ne!(row.character(a[3]), root);
    });
}

#[test]
fn no_substitution_for_hidden_or_foreign_sources() {
    let group = SpaceGroupNumber::new(1).unwrap();
    let k = KVector::new([0; 3], 1);
    let point = group.catalog(Bc).at(k).unwrap();
    assert_eq!(point.spinor_table().unwrap_err(), SpinorError::NoSpinors(k));
    let other = group.catalog(Cdml).irrep("Z2").unwrap();
    table(1, "GM").with_scope(|t| {
        assert!(t.row(IrrepId::new(0)).is_none());
        assert!(t.row(other.id()).is_none());
        assert!(t.row(IrrepId::new(u16::MAX)).is_none());
    });
}
