//! Borrow a strict little-group corepresentation table, one data-Hall point at a time.
//!
//! ```
//! use cryspglib::{UniNumber, irrep::{magnetic_summary::scoped::AntiunitaryValue, types::KVector}};
//! use num_complex::Complex64;
//!
//! let tables = UniNumber::try_from(2)?.corep_tables()?;
//! let gamma = tables.at(KVector::new([0; 3], 1)).unwrap();
//! gamma.with_scope(|table| {
//!     let spinor = table.spinor_rows().next().unwrap();
//!     let identity = table.unitary_columns().next().unwrap();
//!     let theta = table.antiunitary_columns().next().unwrap();
//!     assert_eq!(spinor.character(identity), Complex64::new(2., 0.));
//!     assert_eq!(spinor.antiunitary_value(theta), AntiunitaryValue::Defined(Complex64::ZERO));
//! });
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```

use core::marker::PhantomData;

use num_complex::Complex64;

use super::{
    AlignedColumn, AlignedPoint, AlignedSummary, MagneticCharacterRow, MagneticCorepSummary,
    MagneticIrrepError, MagneticIrrepSummary, MagneticKPointSummary, MagneticLittleGroupOperation,
};
use crate::UniNumber;
use crate::irrep::corep::CorepType;
use crate::irrep::types::KVector;

/// Only a fresh, strict UNI computation can supply these tables.
#[derive(Debug)]
pub struct Tables(MagneticIrrepSummary);

impl UniNumber {
    /// Compute all points once, propagating the first strict summary error.
    pub fn corep_tables(self) -> Result<Tables, MagneticIrrepError> {
        self.irrep_summary().map(Tables)
    }
}

impl Tables {
    pub fn summary(&self) -> &MagneticIrrepSummary {
        &self.0
    }

    pub fn points(&self) -> impl ExactSizeIterator<Item = Point<'_>> + DoubleEndedIterator {
        self.0.kpoints.iter().map(Point)
    }

    /// Match the stored numerator and positive denominator exactly, without reduction.
    pub fn at(&self, k: KVector) -> Option<Point<'_>> {
        self.points().find(|point| point.k_vector() == k)
    }
}

/// A borrowed point, not constructible from editable or partial summary data.
///
/// ```compile_fail
/// use cryspglib::irrep::magnetic_summary::{MagneticKPointSummary, scoped::Point};
/// fn forge(raw: &MagneticKPointSummary) { let _ = Point(raw); }
/// ```
#[derive(Debug, Clone, Copy)]
pub struct Point<'a>(&'a MagneticKPointSummary);

impl<'a> Point<'a> {
    pub fn summary(self) -> &'a MagneticKPointSummary {
        self.0
    }

    pub fn k_vector(self) -> KVector {
        let (x, y, z, d) = self.0.coords;
        KVector::new([x, y, z], d)
    }

    /// Issue a fresh table identity, even when reopening the same point.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::magnetic_summary::scoped::Point;
    /// fn mix(a: Point<'_>, b: Point<'_>) {
    ///     a.with_scope(|first| {
    ///         let row = first.rows().next().unwrap();
    ///         b.with_scope(|second| row.character(second.unitary_columns().next().unwrap()));
    ///     });
    /// }
    /// ```
    /// ```compile_fail
    /// use cryspglib::irrep::magnetic_summary::scoped::Point;
    /// fn escape(p: Point<'_>) { let _ = p.with_scope(|t| t.rows().next().unwrap()); }
    /// ```
    pub fn with_scope<R>(self, run: impl for<'t> FnOnce(Scope<'t>) -> R) -> R {
        self.open((), run)
    }

    fn open<A, R>(self, alignment: A, run: impl for<'t> FnOnce(Scope<'t, A>) -> R) -> R {
        run(Scope {
            point: self.0,
            alignment,
            brand: PhantomData,
        })
    }
}

impl<'g> AlignedSummary<'g> {
    /// Select the exact data-Hall key, not the pulled-back input coordinate.
    pub fn at(&self, k: KVector) -> Option<AlignedPoint<'_, 'g>> {
        self.points().find(|point| point.k_vector() == k)
    }
}

impl AlignedPoint<'_, '_> {
    pub fn k_vector(self) -> KVector {
        Point(self.summary()).k_vector()
    }

    /// Open the same strict table API, retaining the input-group binding for [`Scope::aligned`].
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::magnetic_summary::AlignedPoint;
    /// fn wrong(p: AlignedPoint<'_, '_>) {
    ///     p.with_scope(|first| {
    ///         let column = first.unitary_columns().next().unwrap();
    ///         p.with_scope(|second| { second.aligned(column); });
    ///     });
    /// }
    /// ```
    pub fn with_scope<R>(self, run: impl for<'t> FnOnce(Scope<'t, Self>) -> R) -> R {
        Point(self.summary()).open(self, run)
    }
}

// Invariance keeps a nested callback from shortening two table lifetimes to one.
type Brand<'t, Kind = ()> = PhantomData<fn(&'t ()) -> (&'t (), Kind)>;

/// A single little-group table. Only aligned scopes carry an input-group binding.
#[derive(Debug)]
pub struct Scope<'t, A = ()> {
    point: &'t MagneticKPointSummary,
    alignment: A,
    brand: Brand<'t>,
}

/// All contributing H sources are single-valued, including compound branches.
#[derive(Debug, Clone, Copy)]
pub enum SingleValued {}

/// All contributing H sources are double-valued.
#[derive(Debug, Clone, Copy)]
pub enum Spinor {}

/// A linear operation.
#[derive(Debug, Clone, Copy)]
pub enum Unitary {}

/// A conjugate-linear operation.
#[derive(Debug, Clone, Copy)]
pub enum Antiunitary {}

/// A row with its original index. The default family makes no source claim.
///
/// ```compile_fail,E0308
/// use cryspglib::irrep::magnetic_summary::scoped::{Row, Scope, SingleValued};
/// fn wrong(table: Scope<'_>) {
///     let _: Row<'_, SingleValued> = table.spinor_rows().next().unwrap();
/// }
/// ```
#[derive(Debug, Clone, Copy)]
pub struct Row<'t, Family = ()> {
    raw: MagneticCharacterRow<'t>,
    brand: Brand<'t, Family>,
}

/// One operation in the table's original column order, with its linearity fixed.
#[derive(Debug, Clone, Copy)]
pub struct Column<'t, Role> {
    operation: &'t MagneticLittleGroupOperation,
    brand: Brand<'t, Role>,
}

/// Neither case is a linear trace. A defined zero is not a missing intertwiner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AntiunitaryValue {
    Defined(Complex64),
    Pending,
}

impl<'t, A> Scope<'t, A> {
    pub fn rows(&self) -> impl ExactSizeIterator<Item = Row<'t>> + DoubleEndedIterator {
        self.point.rows().map(|raw| Row {
            raw,
            brand: self.brand,
        })
    }

    pub fn single_valued_rows(&self) -> impl DoubleEndedIterator<Item = Row<'t, SingleValued>> {
        self.family_rows(false)
    }

    pub fn spinor_rows(&self) -> impl DoubleEndedIterator<Item = Row<'t, Spinor>> {
        self.family_rows(true)
    }

    fn family_rows<F>(&self, spinor: bool) -> impl DoubleEndedIterator<Item = Row<'t, F>> {
        self.point.rows().filter_map(move |raw| {
            let sources = &raw.corep().source_irreps;
            (!sources.is_empty() && sources.iter().all(|s| s.spinor == spinor)).then_some(Row {
                raw,
                brand: PhantomData,
            })
        })
    }

    pub fn unitary_columns(&self) -> impl DoubleEndedIterator<Item = Column<'t, Unitary>> {
        self.columns(false)
    }

    pub fn antiunitary_columns(&self) -> impl DoubleEndedIterator<Item = Column<'t, Antiunitary>> {
        self.columns(true)
    }

    fn columns<R>(&self, antiunitary: bool) -> impl DoubleEndedIterator<Item = Column<'t, R>> {
        self.point
            .operations
            .iter()
            .filter(move |op| op.time_reversal == antiunitary)
            .map(|operation| Column {
                operation,
                brand: PhantomData,
            })
    }
}

impl<'t, 'a, 'g> Scope<'t, AlignedPoint<'a, 'g>> {
    /// Recover the original matched input element, shift and residual for this exact column.
    pub fn aligned<Role>(&self, column: Column<'t, Role>) -> AlignedColumn<'a, 'g> {
        self.alignment
            .columns()
            .nth(column.index())
            .expect("the column belongs to this aligned point")
    }
}

impl<'t, Role> Column<'t, Role> {
    pub fn index(self) -> usize {
        self.operation.column
    }

    pub fn operation(self) -> &'t MagneticLittleGroupOperation {
        self.operation
    }
}

impl<'t, Family> Row<'t, Family> {
    pub fn index(self) -> usize {
        self.raw.index()
    }

    pub fn corep(self) -> &'t MagneticCorepSummary {
        self.raw.corep()
    }

    /// Wigner classification exists only when this particular little group
    /// contains an antiunitary coset. It is independent of character completeness.
    ///
    /// ```
    /// use cryspglib::UniNumber;
    /// let points = UniNumber::new(1510).unwrap().corep_tables()?;
    /// let p = points.points().find(|p| p.summary().label == "P").unwrap();
    /// p.with_scope(|t| {
    ///     assert_eq!(t.antiunitary_columns().count(), 0);
    ///     assert!(t.rows().all(|row| row.wigner_type().is_none()));
    /// });
    /// # Ok::<_, cryspglib::irrep::magnetic_summary::MagneticIrrepError>(())
    /// ```
    pub fn wigner_type(self) -> Option<CorepType> {
        self.raw.wigner_type()
    }

    /// A linear character in the stored data-Hall gauge, with no input shift applied.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::irrep::magnetic_summary::scoped::Scope;
    /// fn wrong(t: Scope<'_>) {
    ///     let row = t.rows().next().unwrap();
    ///     row.character(t.antiunitary_columns().next().unwrap());
    /// }
    /// ```
    pub fn character(self, column: Column<'t, Unitary>) -> Complex64 {
        self.corep().characters[column.index()].expect("strict unitary columns are defined")
    }

    pub fn antiunitary_value(self, column: Column<'t, Antiunitary>) -> AntiunitaryValue {
        match self.corep().characters[column.index()] {
            Some(value) => AntiunitaryValue::Defined(value),
            None => AntiunitaryValue::Pending,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coordinates::Transform;
    use crate::irrep::magnetic_summary::{AlignmentError, MagneticCharacter};
    use crate::{SymmetryOps, ValidatedMagneticOperationSet};

    const GAMMA: KVector = KVector::new([0; 3], 1);

    #[test]
    fn grey_and_translated_p1_keep_defined_nonzero_zero_and_pending_separate() {
        use AntiunitaryValue::{Defined, Pending};

        let grey = UniNumber::new(2).unwrap().corep_tables().unwrap();
        assert!(grey.at(KVector::new([0; 3], 0)).is_none());
        assert!(grey.at(KVector::new([0, 0, 2], 4)).is_none());
        let z = grey.at(KVector::new([0, 0, 1], 2)).unwrap();
        assert_eq!(z.summary().label, "Z");
        grey.at(GAMMA).unwrap().with_scope(|table| {
            let scalar = table.single_valued_rows().next().unwrap();
            let spinor = table.spinor_rows().next().unwrap();
            assert_eq!((scalar.index(), spinor.index()), (0, 1));
            let theta = table.antiunitary_columns().next().unwrap();
            assert_eq!(scalar.antiunitary_value(theta), Defined(Complex64::ONE));
            assert_eq!(spinor.antiunitary_value(theta), Defined(Complex64::ZERO));
        });

        let translated = UniNumber::new(3).unwrap().corep_tables().unwrap();
        translated.at(GAMMA).unwrap().with_scope(|table| {
            let scalar = table.single_valued_rows().next().unwrap();
            let anti = table.antiunitary_columns().next().unwrap();
            assert_eq!(scalar.antiunitary_value(anti), Pending);
            let identity = table.unitary_columns().next().unwrap();
            assert_eq!(scalar.character(identity), Complex64::ONE);
        });
    }

    #[test]
    fn scoped_rows_and_columns_reproduce_the_checked_cells_without_copying() {
        let mut complex = false;
        for number in [1, 2, 3, 1066] {
            let tables = UniNumber::new(number).unwrap().corep_tables().unwrap();
            let points = &tables.summary().kpoints;
            assert_eq!(tables.points().len(), points.len());
            for (point, raw) in tables.points().zip(points) {
                assert!(std::ptr::eq(point.summary(), raw));
                let by_key = tables.at(point.k_vector()).unwrap();
                assert!(std::ptr::eq(by_key.summary(), raw));
                point.with_scope(|table| {
                    assert_eq!(table.rows().len(), raw.coreps.len());
                    assert_eq!(table.unitary_columns().count(), raw.unitary_order);
                    assert_eq!(table.antiunitary_columns().count(), raw.antiunitary_order);
                    let mut singles = table.single_valued_rows().map(Row::index);
                    let mut spinors = table.spinor_rows().map(Row::index);
                    for (row, original) in table.rows().zip(raw.rows()) {
                        assert_eq!(row.index(), original.index());
                        assert!(std::ptr::eq(row.corep(), original.corep()));
                        let index = if original.corep().source_irreps[0].spinor {
                            spinors.next()
                        } else {
                            singles.next()
                        };
                        assert_eq!(index, Some(row.index()));
                        let cells: Vec<_> = original.cells().unwrap().collect();
                        for column in table.unitary_columns() {
                            let cell = cells[column.index()];
                            assert!(std::ptr::eq(cell.operation(), column.operation()));
                            let value = row.character(column);
                            assert_eq!(cell.character(), MagneticCharacter::Unitary(value));
                            complex |= number == 1066 && raw.label == "Z" && value.im.abs() > 1.;
                        }
                        for column in table.antiunitary_columns() {
                            let cell = cells[column.index()];
                            assert!(std::ptr::eq(cell.operation(), column.operation()));
                            let value = match row.antiunitary_value(column) {
                                AntiunitaryValue::Defined(z) => MagneticCharacter::Antiunitary(z),
                                AntiunitaryValue::Pending => MagneticCharacter::AntiunitaryPending,
                            };
                            assert_eq!(cell.character(), value);
                        }
                    }
                    assert_eq!(singles.next(), None);
                    assert_eq!(spinors.next(), None);
                });
            }
        }
        assert!(complex, "missing complex compound characters at Z");
    }

    #[test]
    fn coincident_images_keep_distinct_input_elements() -> Result<(), AlignmentError> {
        let frame = Transform::try_new([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [0.; 3])?;
        for number in [3, 22] {
            let uni = UniNumber::new(number).unwrap();
            let mut ops = SymmetryOps::from_magnetic_database(uni.get()).unwrap();
            ops.operations.reverse();
            let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8).unwrap();
            set.with_scope(|group| {
                let bound = group.bind_irreps(uni, &frame, 1e-8)?;
                for point in bound.points() {
                    let key = point.k_vector();
                    bound.at(key).unwrap().with_scope(|table| {
                        let unitary = table.unitary_columns().map(|col| table.aligned(col));
                        let anti = table.antiunitary_columns().map(|col| table.aligned(col));
                        for column in unitary.chain(anti) {
                            let op = column.operation();
                            let element = column.element();
                            let expected = set.len() - 1 - op.magnetic_operation_index;
                            assert_eq!(element.index(), expected);
                            assert_eq!(group.operation(element).time_reversal, op.time_reversal);
                            let original = point.columns().nth(op.column).unwrap();
                            assert!(std::ptr::eq(original.operation(), op));
                            assert_eq!(column.shift(), original.shift());
                            assert_eq!(column.residual(), original.residual());
                            let phase = original.unitary_trace_phase();
                            assert_eq!(column.unitary_trace_phase(), phase);
                        }
                    });
                }
                Ok::<_, AlignmentError>(())
            })?;
        }
        Ok(())
    }
}
