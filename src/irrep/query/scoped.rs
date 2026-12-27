//! Table-local handles for the sparse selected-arm characters of one stored k-point.
//! Use [`CharacterTable::with_scope`] to reuse a column across rows without
//! treating a display position as a source operation index.

use std::marker::PhantomData;

use num_complex::Complex64;

use super::{CharacterTable, CharacterTableRow, CharacterTableRowSource};
use crate::irrep::types::{
    CharacterRow, CompoundSelectedArmCharacter, IrrepRecord, SeitzOperation, SpinCharacterRow,
    SpinSeitzOperation,
};

// Invariance prevents shortening two table lifetimes to a common one.
type Brand<'id> = PhantomData<fn(&'id ()) -> &'id ()>;

/// One borrow of an already validated table, without rebuilding its alignment.
#[derive(Debug, Clone, Copy)]
pub struct Scope<'id> {
    table: &'id CharacterTable,
    brand: Brand<'id>,
}

/// A spatial column of the union, not necessarily present in every row.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Column<'id> {
    index: usize,
    operation: &'id SeitzOperation,
    brand: Brand<'id>,
}

/// A selected-arm row. [`Row::kind`] refines the source while retaining the table identity.
#[derive(Debug, Clone, Copy)]
pub struct Row<'id, S = ()> {
    row: CharacterTableRow<'id>,
    source: S,
    brand: Brand<'id>,
}

/// The three validated source families, each in its own operation order.
#[derive(Debug, Clone, Copy)]
pub enum RowKind<'id> {
    Ordinary(Row<'id, &'id CharacterRow>),
    Compound(Row<'id, &'id CompoundSelectedArmCharacter>),
    Spinor(Row<'id, &'id SpinCharacterRow>),
}

impl CharacterTable {
    /// Each call binds rows and columns to a fresh identity, even for the same table.
    ///
    /// At SG 5 V the single-valued block has exact zeros where the spinor has no lift.
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, irrep::{LabelConvention::Cdml, query::scoped::RowKind}};
    /// let point = SpaceGroupNumber::new(5).unwrap().catalog(Cdml).point("V")?;
    /// let missing = point.character_table()?.with_scope(|t| {
    ///     let mut rows = t.rows();
    ///     let RowKind::Ordinary(v1) = rows.next().unwrap().kind() else { panic!() };
    ///     let RowKind::Spinor(v2) = rows.next().unwrap().kind() else { panic!() };
    ///     assert_eq!((v1.source().len(), v2.source().len()), (4, 2));
    ///     let mut count = 0;
    ///     for c in t.columns() {
    ///         if let Some(lift) = v2.lift(c) {
    ///             assert_eq!(v2.source_operation(c), Some(&lift.seitz));
    ///             assert!(v2.character(c).is_some());
    ///         } else {
    ///             assert_eq!(v2.character(c), None);
    ///             assert_eq!(v1.character(c).unwrap().norm_sqr(), 0.0);
    ///             count += 1;
    ///         }
    ///     }
    ///     count
    /// });
    /// assert_eq!(missing, 2);
    /// # Ok::<(), cryspglib::irrep::CatalogError>(())
    /// ```
    ///
    /// A row cannot use a column from another scope:
    ///
    /// ```compile_fail
    /// # use cryspglib::irrep::query::CharacterTable;
    /// fn mixed(a: &CharacterTable, b: &CharacterTable) {
    ///     a.with_scope(|t| {
    ///         let row = t.rows().next().unwrap();
    ///         b.with_scope(|other| row.character(other.columns().next().unwrap()));
    ///     });
    /// }
    /// ```
    ///
    /// A column cannot leave its callback:
    ///
    /// ```compile_fail
    /// # use cryspglib::irrep::query::CharacterTable;
    /// fn escape(table: &CharacterTable) {
    ///     let column = table.with_scope(|t| t.columns().next().unwrap());
    /// }
    /// ```
    pub fn with_scope<R>(&self, run: impl for<'id> FnOnce(Scope<'id>) -> R) -> R {
        run(Scope {
            table: self,
            brand: PhantomData,
        })
    }
}

impl<'id> Scope<'id> {
    /// Complete Seitz columns in display order, without reducing translations.
    pub fn columns(self) -> impl ExactSizeIterator<Item = Column<'id>> + DoubleEndedIterator {
        self.table
            .columns()
            .iter()
            .enumerate()
            .map(move |(index, operation)| Column {
                index,
                operation,
                brand: self.brand,
            })
    }

    /// Only the original table's visible records, in database order.
    pub fn rows(self) -> impl ExactSizeIterator<Item = Row<'id>> {
        self.table.rows().map(move |row| Row {
            row,
            source: (),
            brand: self.brand,
        })
    }
}

impl<'id> Column<'id> {
    /// Display position for export, not a source index or a reusable column.
    pub fn index(self) -> usize {
        self.index
    }

    /// The first unrounded representative for this table's alignment key.
    pub fn operation(self) -> &'id SeitzOperation {
        self.operation
    }
}

impl<'id, S: Copy> Row<'id, S> {
    /// Original catalogue record, with its global ID and labels.
    pub fn irrep(self) -> &'static IrrepRecord {
        self.row.irrep()
    }

    /// Dimension at the selected arm, not necessarily the full star dimension.
    pub fn dimension(self) -> usize {
        self.row.dimension()
    }

    /// Position in this row's source only. `None` means the column is absent.
    /// A column from an enclosing scope is not valid even on the same table.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::query::CharacterTable;
    /// fn invalid(table: &CharacterTable) {
    ///     table.with_scope(|outer| {
    ///         let col = outer.columns().next().unwrap();
    ///         table.with_scope(|inner| inner.rows().next().unwrap().source_index(col));
    ///     });
    /// }
    /// ```
    pub fn source_index(self, column: Column<'id>) -> Option<usize> {
        self.row.source_index(column.index)
    }

    /// The unrounded value. A defined zero is `Some`, never `None`.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::irrep::query::scoped::Row;
    /// fn invalid(row: Row<'_>) { row.character(0); }
    /// ```
    pub fn character(self, column: Column<'id>) -> Option<Complex64> {
        let index = self.source_index(column)?;
        self.row.source().values().get(index).copied()
    }

    /// The row's actual spatial representative. Its translation can differ in
    /// precision from [`Column::operation`] even when both share a column key.
    pub fn source_operation(self, column: Column<'id>) -> Option<&'id SeitzOperation> {
        let index = self.source_index(column)?;
        match self.row.source() {
            CharacterTableRowSource::Ordinary(row) => row.operations().get(index),
            CharacterTableRowSource::Compound(row) => row.block_trace().operations().get(index),
            CharacterTableRowSource::Spinor(row) => Some(&row.operations().get(index)?.seitz),
        }
    }
}

impl<'id> Row<'id> {
    fn with_source<S>(self, source: S) -> Row<'id, S> {
        Row {
            row: self.row,
            source,
            brand: self.brand,
        }
    }

    /// Refine by the validated source, not by a label or the character value.
    pub fn kind(self) -> RowKind<'id> {
        match self.row.source() {
            CharacterTableRowSource::Ordinary(row) => RowKind::Ordinary(self.with_source(row)),
            CharacterTableRowSource::Compound(row) => {
                RowKind::Compound(self.with_source(row.as_ref()))
            }
            CharacterTableRowSource::Spinor(row) => RowKind::Spinor(self.with_source(row)),
        }
    }
}

impl<'id, T> Row<'id, &'id T> {
    /// The original typed source, available after matching [`Row::kind`].
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::query::scoped::Row;
    /// fn invalid(row: Row<'_>) { row.source(); }
    /// ```
    pub fn source(self) -> &'id T {
        self.source
    }
}

impl<'id> Row<'id, &'id SpinCharacterRow> {
    /// The stored SU(2) lift paired with this spinor character, if present.
    ///
    /// ```compile_fail,E0599
    /// use cryspglib::irrep::query::scoped::{RowKind, Scope};
    /// fn invalid(t: Scope<'_>) {
    ///     if let RowKind::Ordinary(row) = t.rows().next().unwrap().kind() {
    ///         row.lift(t.columns().next().unwrap());
    ///     }
    /// }
    /// ```
    pub fn lift(self, column: Column<'id>) -> Option<&'id SpinSeitzOperation> {
        self.source.operations().get(self.source_index(column)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SpaceGroupNumber;
    use crate::irrep::LabelConvention::{Bc, Cdml};
    use crate::irrep::query::{seitz_column_key, symmetry_operations_of};

    const IDENTITY: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];

    fn table(sg: u8, label: &str) -> CharacterTable {
        SpaceGroupNumber::new(sg)
            .unwrap()
            .catalog(Cdml)
            .point(label)
            .unwrap()
            .character_table()
            .unwrap()
    }

    #[test]
    fn sg5_centering_phase_and_sparse_spinor_columns() {
        table(5, "Y").with_scope(|t| {
            let y1 = t.rows().find(|r| r.irrep().ml == "Y1").unwrap();
            let translations = t
                .columns()
                .filter(|c| c.operation().rotation == IDENTITY)
                .map(|c| (c.operation().translation, y1.character(c).unwrap().re))
                .collect::<Vec<_>>();
            assert_eq!(translations, [([0.; 3], 1.), ([0.5, 0.5, 0.], -1.)]);
        });
        table(5, "V").with_scope(|t| {
            let mut rows = t.rows();
            let RowKind::Ordinary(v1) = rows.next().unwrap().kind() else {
                panic!("expected V1");
            };
            let RowKind::Spinor(v2) = rows.next().unwrap().kind() else {
                panic!("expected V2");
            };
            assert_eq!((v1.dimension(), v1.irrep().dim), (1, 2));
            assert_eq!(
                (t.columns().len(), v1.source().len(), v2.source().len()),
                (4, 4, 2)
            );
            for c in t.columns() {
                if c.operation().rotation == IDENTITY {
                    let lift = v2.lift(c).unwrap();
                    assert_eq!(&lift.seitz, c.operation());
                    assert_eq!(lift.su2, [1., 0., 0., 0.]);
                } else {
                    assert_eq!(v1.character(c), Some(Complex64::new(0., 0.)));
                    assert_eq!(v2.character(c), None);
                    assert_eq!(v2.source_index(c), None);
                    assert_eq!(v2.source_operation(c), None);
                    assert_eq!(v2.lift(c), None);
                }
            }
        });
    }

    #[test]
    fn sg48_columns_keep_the_data_hall_origin() {
        let first = symmetry_operations_of(48).unwrap();
        let inversion = [-1, 0, 0, 0, -1, 0, 0, 0, -1];
        assert!(first.operations.iter().any(|op| {
            op.rotation.iter().flatten().copied().eq(inversion) && op.translation == [0.5; 3]
        }));
        table(48, "GM").with_scope(|t| {
            assert_eq!(t.columns().len(), first.len());
            let gm1 = t.rows().next().unwrap();
            assert_eq!(gm1.irrep().id().index(), 1492);
            let inv = t
                .columns()
                .find(|c| c.operation().rotation == inversion)
                .unwrap();
            assert_eq!(inv.operation().translation, [0.; 3]);
            assert_eq!(gm1.source_index(inv), Some(1));
            assert_eq!(gm1.source_operation(inv), Some(inv.operation()));
            let two_z = t
                .columns()
                .find(|c| c.operation().rotation == [-1, 0, 0, 0, -1, 0, 0, 0, 1])
                .unwrap();
            assert_eq!(two_z.operation().translation, [0.5, 0.5, 0.]);
            assert_eq!(gm1.source_index(two_z), Some(2));
        });
    }

    #[test]
    fn sg144_preserves_source_precision_and_the_matching_spin_lift() {
        table(144, "GM").with_scope(|t| {
            assert_eq!(t.columns().len(), 3);
            let third = t
                .columns()
                .find(|c| c.operation().translation[2] == 1. / 3.)
                .unwrap();
            let row = t.rows().find(|r| r.irrep().ml == "GM4").unwrap();
            let RowKind::Spinor(gm4) = row.kind() else {
                panic!("expected GM4 spinor");
            };
            let lifted = gm4.lift(third).unwrap();
            assert_eq!(lifted.seitz.translation, [0., 0., 0.333_333_333_3]);
            assert_eq!(lifted.su2, [0.5, 0., 0., 0.866_025_403_8]);
            assert_eq!(gm4.source_operation(third), Some(&lifted.seitz));
        });
    }

    #[test]
    fn sg46_compound_keeps_both_constituents_in_source_order() {
        table(46, "W").with_scope(|t| {
            let row = t.rows().find(|r| r.irrep().ml == "W1W2").unwrap();
            let RowKind::Compound(w) = row.kind() else {
                panic!("expected W1W2 compound");
            };
            let CompoundSelectedArmCharacter::DistinctComponentSum { first, second, .. } =
                w.source()
            else {
                panic!("expected two stored constituents");
            };
            assert_eq!((first.irnumber, second.irnumber), (1839, 1840));
            for c in t.columns() {
                let index = w.source_index(c).unwrap();
                let a = first.row.get(index).unwrap();
                let b = second.row.get(index).unwrap();
                assert_eq!(w.character(c), Some(a + b));
            }
        });
    }

    fn check_alignment<'id>(t: Scope<'id>, row: Row<'id>, raw: CharacterTableRow<'_>) {
        assert_eq!(row.dimension(), raw.dimension());
        let mut seen = vec![false; raw.source().values().len()];
        for (c, (op, value)) in t.columns().zip(raw.entries()) {
            assert!(std::ptr::eq(c.operation(), op));
            assert_eq!(row.character(c), value);
            assert_eq!(row.source_index(c), raw.source_index(c.index()));
            let Some(i) = row.source_index(c) else {
                assert_eq!(value, None);
                assert_eq!(row.source_operation(c), None);
                if let RowKind::Spinor(spin) = row.kind() {
                    assert_eq!(spin.lift(c), None);
                }
                continue;
            };
            let visited = seen.get_mut(i).unwrap();
            assert!(!*visited);
            *visited = true;
            let source = row.source_operation(c).unwrap();
            assert_eq!(seitz_column_key(source), seitz_column_key(op));
            let entry = match row.kind() {
                RowKind::Ordinary(r) => r.source().entry(i).unwrap(),
                RowKind::Compound(r) => r.source().block_trace().entry(i).unwrap(),
                RowKind::Spinor(r) => {
                    let (chi, lift) = r.source().entry(i).unwrap();
                    assert_eq!(r.lift(c), Some(&lift));
                    (chi, lift.seitz)
                }
            };
            assert_eq!(entry, (value.unwrap(), *source));
        }
        assert!(seen.into_iter().all(|present| present));
    }

    #[test]
    fn all_visible_rows_recover_their_original_seitz_entries() {
        for (convention, expected) in [(Cdml, (1350, 8388)), (Bc, (1342, 4765))] {
            let mut totals = (0, 0);
            for sg in 1..=230 {
                let catalog = SpaceGroupNumber::new(sg).unwrap().catalog(convention);
                for point in catalog.points() {
                    let table = point.character_table().unwrap();
                    table.with_scope(|t| {
                        totals.0 += 1;
                        totals.1 += t.rows().len();
                        assert_eq!(t.rows().len(), point.records().len());
                        assert_eq!(t.columns().len(), table.columns().len());
                        for ((row, raw), irrep) in t.rows().zip(table.rows()).zip(point.records()) {
                            assert!(std::ptr::eq(row.irrep(), irrep));
                            if convention == Bc {
                                assert!(!irrep.spinor && irrep.bc != "***");
                            }
                            check_alignment(t, row, raw);
                        }
                    });
                }
            }
            assert_eq!(totals, expected);
        }
    }
}
