//! Read-only access to the finite magnetic quotient modulo input-cell translations.
//!
//! [`ValidatedMagneticOperationSet::with_scope`] borrows the validated table.
//! Its products identify matched classes, not exact translations: the table
//! stores neither integer cell shifts nor fractional translation residuals.

use core::marker::PhantomData;

use super::{SymmetryOp, ValidatedMagneticOperationSet};
use crate::characters::{self, CharacterError, Table, bloch};

// Invariance prevents shortening distinct scope lifetimes to a common one.
type Brand<'id> = PhantomData<fn(&'id ()) -> &'id ()>;

/// A magnetic quotient class belonging to exactly one [`Scope`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct QuotientElem<'id> {
    index: usize,
    brand: Brand<'id>,
}

impl QuotientElem<'_> {
    fn new(index: usize) -> Self {
        Self {
            index,
            brand: PhantomData,
        }
    }

    /// Export the zero-based input index, which alone carries no scope identity.
    pub fn index(self) -> usize {
        self.index
    }
}

/// A borrowed view of one validated magnetic operation set.
#[derive(Debug)]
pub struct Scope<'id> {
    group: &'id ValidatedMagneticOperationSet,
    brand: Brand<'id>,
}

impl ValidatedMagneticOperationSet {
    /// Run `f` with a fresh scope, even when reopening the same operation set.
    /// Its quotient elements cannot escape the callback or mix with another scope.
    ///
    /// In UNI 3 the primed half translation squares to the identity **class**.
    /// This lookup does not report a lattice shift.
    ///
    /// ```
    /// use cryspglib::{SymmetryOps, ValidatedMagneticOperationSet};
    ///
    /// let ops = SymmetryOps::from_magnetic_database(3).unwrap();
    /// let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8).unwrap();
    /// set.with_scope(|g| {
    ///     let a = g.antiunitary_coset().next().unwrap();
    ///     assert_eq!(g.operation(a).translation, [0.0, 0.0, 0.5]);
    ///     assert_eq!(g.product(a, a), g.identity());
    ///     assert!(g.unitary_kernel().eq([g.identity()]));
    ///     for x in g.elements() {
    ///         assert_eq!(g.product(x, g.inverse(x)), g.identity());
    ///     }
    /// });
    /// ```
    ///
    /// Two calls on the same set still have distinct identities:
    ///
    /// ```compile_fail
    /// # use cryspglib::ValidatedMagneticOperationSet;
    /// # fn example(set: &ValidatedMagneticOperationSet) {
    /// set.with_scope(|outer| {
    ///     set.with_scope(|inner| {
    ///         inner.product(outer.identity(), inner.identity());
    ///     });
    /// });
    /// # }
    /// ```
    ///
    /// Only the index, not the element, can be exported:
    ///
    /// ```compile_fail
    /// # use cryspglib::ValidatedMagneticOperationSet;
    /// # fn example(set: &ValidatedMagneticOperationSet) {
    /// let outside = set.with_scope(|g| g.identity());
    /// # }
    /// ```
    ///
    /// An index cannot be used as an element:
    ///
    /// ```compile_fail
    /// # use cryspglib::ValidatedMagneticOperationSet;
    /// # fn example(set: &ValidatedMagneticOperationSet) {
    /// set.with_scope(|g| {
    ///     g.inverse(g.identity().index());
    /// });
    /// # }
    /// ```
    pub fn with_scope<R>(&self, f: impl for<'id> FnOnce(Scope<'id>) -> R) -> R {
        f(Scope {
            group: self,
            brand: PhantomData,
        })
    }
}

impl<'id> Scope<'id> {
    /// All magnetic quotient classes in input order.
    pub fn elements(
        &self,
    ) -> impl ExactSizeIterator<Item = QuotientElem<'id>> + DoubleEndedIterator {
        (0..self.group.len()).map(QuotientElem::new)
    }

    /// The unprimed identity class, not necessarily the first entry.
    pub fn identity(&self) -> QuotientElem<'id> {
        QuotientElem::new(self.group.identity_index())
    }

    /// The two-sided inverse class in the validated table.
    pub fn inverse(&self, x: QuotientElem<'id>) -> QuotientElem<'id> {
        QuotientElem::new(self.group.inverse_indices[x.index()])
    }

    /// The class of `left * right` (apply `right` first), without a cell-shift witness.
    pub fn product(&self, left: QuotientElem<'id>, right: QuotientElem<'id>) -> QuotientElem<'id> {
        QuotientElem::new(self.group.multiplication_table[left.index()][right.index()])
    }

    /// Borrow the normalized representative stored by the validator.
    pub fn operation(&self, x: QuotientElem<'id>) -> &'id SymmetryOp {
        &self.group.operations()[x.index()]
    }

    /// Solve the ordinary complex character table of the unitary kernel.
    /// The result also classifies the full quotient's Wigner orbits when primed
    /// operations are present. It has no spin lift or nonzero-k phase.
    pub fn with_characters<T>(
        &self,
        run: impl for<'h> FnOnce(Table<'h, QuotientElem<'id>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        characters::open(
            self.elements(),
            self.identity().index(),
            |x| self.operation(x).kind(),
            |x, y| self.product(x, y).index(),
            run,
        )
    }

    /// Exact projective characters of the little group, using **normalized**
    /// representatives. Integer shifts use the quotient's translation tolerance;
    /// the cocycle is checked before solving the character table.
    pub fn with_bloch_characters<T>(
        &self,
        k: bloch::WaveVector,
        run: impl for<'k> FnOnce(bloch::Table<'k, QuotientElem<'id>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        bloch::open(
            k,
            self.elements(),
            self.identity().index(),
            |x| {
                let op = self.operation(x);
                (op.rotation, op.kind())
            },
            |x, y| {
                let rep = self.product(x, y);
                let shift = super::product_cell_shift(
                    self.operation(x),
                    self.operation(y),
                    self.operation(rep).translation,
                    self.group.tolerance(),
                )
                .expect("the product was checked on these representatives");
                (rep.index(), shift)
            },
            run,
        )
    }

    /// The kernel of the magnetic time-reversal bit, in input order.
    /// This is not a spin group's spatial-projection kernel.
    pub fn unitary_kernel(&self) -> impl DoubleEndedIterator<Item = QuotientElem<'id>> {
        self.elements()
            .filter(move |&x| self.operation(x).kind().is_unitary())
    }

    /// All primed classes in input order, empty for a purely unitary group.
    pub fn antiunitary_coset(&self) -> impl DoubleEndedIterator<Item = QuotientElem<'id>> {
        self.elements()
            .filter(move |&x| self.operation(x).kind().is_antiunitary())
    }
}
