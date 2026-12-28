//! Scope-local elements of a validated spin group and its projections.
//!
//! Each call to [`SpinGroup::with_scope`] or [`CoplanarSpinSpaceGroup::with_scope`]
//! gives the view and its elements a fresh identity. Even opening the same
//! certificate twice creates distinct scopes. Within a view, [`Full`],
//! [`Spatial`] and [`Spin`] distinguish three different tables. All lookups
//! borrow the original certificate; no operations are reordered or recomputed.
//!
//! ```
//! use cryspglib::Crystal;
//! use cryspglib::spin_group::{SpinTolerances, detect_coplanar_spin_space_group};
//!
//! let crystal = Crystal::new(
//!     [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]],
//!     vec![[0.0; 3], [0.5, 0.0, 0.0]],
//!     vec![26, 26],
//! ).unwrap();
//! let moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
//! let ssg = detect_coplanar_spin_space_group(&crystal, &moments, SpinTolerances::default())
//!     .unwrap();
//! ssg.with_scope(|g| {
//!     for x in g.elements() {
//!         let y = g.inverse(x);
//!         let xy = g.product(x, y);
//!         assert_eq!(xy.rep(), g.identity());
//!         assert_eq!(g.spatial(xy.rep()), g.spatial_product(g.spatial(x), g.spatial(y)));
//!         assert_eq!(g.spin(xy.rep()), g.spin_product(g.spin(x), g.spin(y)));
//!         assert!(g.lifts(g.spatial(x)).any(|lift| lift == x));
//!     }
//!     assert!(g.kernel().eq(g.lifts(g.spatial(g.identity()))));
//! });
//! let index = ssg.finite_group().with_scope(|g| {
//!     let x = g.elements().next().unwrap();
//!     g.product(x, g.inverse(x)).rep().index()
//! });
//! assert_eq!(index, ssg.finite_group().identity_index());
//! ```
//!
//! Elements from different views cannot be combined:
//!
//! ```compile_fail
//! # use cryspglib::spin_group::CoplanarSpinSpaceGroup;
//! # fn example(ssg: &CoplanarSpinSpaceGroup) {
//! ssg.with_scope(|outer| {
//!     ssg.with_scope(|inner| {
//!         inner.product(outer.identity(), inner.identity());
//!     });
//! });
//! # }
//! ```
//!
//! The two images of the same element still have different roles:
//!
//! ```compile_fail
//! # use cryspglib::spin_group::CoplanarSpinSpaceGroup;
//! # fn example(ssg: &CoplanarSpinSpaceGroup) {
//! ssg.with_scope(|g| {
//!     let x = g.identity();
//!     g.spatial_product(g.spatial(x), g.spin(x));
//! });
//! # }
//! ```
//!
//! A scoped element cannot escape its callback:
//!
//! ```compile_fail
//! # use cryspglib::spin_group::CoplanarSpinSpaceGroup;
//! # fn example(ssg: &CoplanarSpinSpaceGroup) {
//! let outside = ssg.with_scope(|g| g.identity());
//! # }
//! ```
//!
//! A raw index is not an element, even when taken from this very view:
//!
//! ```compile_fail
//! # use cryspglib::spin_group::CoplanarSpinSpaceGroup;
//! # fn example(ssg: &CoplanarSpinSpaceGroup) {
//! ssg.with_scope(|g| {
//!     g.inverse(g.identity().index());
//! });
//! # }
//! ```

use core::marker::PhantomData;

use super::{
    CoplanarAction, CoplanarOrder, CoplanarSpinSpaceGroup, SpinAction, SpinAtomMapping, SpinGroup,
    SpinGroupProduct, SpinOperation,
};
use crate::OperationKind;
use crate::characters::{self, CharacterError, Table, bloch};
use crate::mathfunc::Vec3;

// Invariance prevents shortening two distinct scope lifetimes to a common one.
type Brand<'id> = PhantomData<fn(&'id ()) -> &'id ()>;

/// Role of a full operation, including its spatial part, spin action and unitarity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Full {}

/// Role of a spatial operation modulo input-cell lattice translations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Spatial {}

/// Role of a finite spin point operation (planar action and unitarity).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Spin {}

/// An element of exactly one view and one table, ordered by its table index.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Elem<'id, Role> {
    index: usize,
    brand: Brand<'id>,
    role: PhantomData<Role>,
}

impl<Role> Elem<'_, Role> {
    fn new(index: usize) -> Self {
        Self {
            index,
            brand: PhantomData,
            role: PhantomData,
        }
    }

    /// Export the zero-based index in this role's original table. The number
    /// alone carries neither the role nor the identity of the issuing view.
    pub fn index(self) -> usize {
        self.index
    }
}

/// A full product with the witnesses of its original validated table entry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Product<'id> {
    entry: &'id SpinGroupProduct,
    brand: Brand<'id>,
}

impl<'id> Product<'id> {
    /// The representative of the product in the same full group.
    pub fn rep(self) -> Elem<'id, Full> {
        Elem::new(self.entry.operation_index)
    }

    /// Integer cell shift `q` in `W_left t_right + t_left = t_rep + q + epsilon`.
    pub fn cell_shift(self) -> [i64; 3] {
        self.entry.cell_shift
    }

    /// Fractional translation residual `epsilon` left after the cell shift.
    pub fn translation_residual(self) -> Vec3 {
        self.entry.translation_residual
    }

    /// Residual between the composed spin action and the representative's action.
    pub fn action_residual(self) -> f64 {
        self.entry.action_residual
    }
}

/// Read-only view of a finite spin group. Only a [`CoplanarScope`] also
/// carries the validated projections of a coplanar spin-space group.
#[derive(Debug)]
pub struct Scope<'id, A: SpinAction, O, M, P = ()> {
    group: &'id SpinGroup<A, O, M>,
    projections: P,
    brand: Brand<'id>,
}

/// One view of a coplanar spin-space group and both of its images.
pub type CoplanarScope<'id> =
    Scope<'id, CoplanarAction, CoplanarOrder, Vec3, &'id CoplanarSpinSpaceGroup>;

impl<A: SpinAction, O, M> SpinGroup<A, O, M> {
    /// Run `f` with a fresh view of this validated group's full operations.
    /// The return value cannot contain elements branded by this call.
    pub fn with_scope<R>(&self, f: impl for<'id> FnOnce(Scope<'id, A, O, M>) -> R) -> R {
        f(Scope {
            group: self,
            projections: (),
            brand: PhantomData,
        })
    }
}

impl CoplanarSpinSpaceGroup {
    /// Run `f` with a fresh view sharing one identity across the full group,
    /// its spatial and spin projections, and the lifts of spatial operations.
    /// A separate call, even on `self`, always has a distinct identity.
    pub fn with_scope<R>(&self, f: impl for<'id> FnOnce(CoplanarScope<'id>) -> R) -> R {
        f(Scope {
            group: self.finite_group(),
            projections: self,
            brand: PhantomData,
        })
    }
}

impl<'id, A: SpinAction, O, M, P> Scope<'id, A, O, M, P> {
    /// Iterate over all full elements in the validated operation order.
    pub fn elements(&self) -> impl ExactSizeIterator<Item = Elem<'id, Full>> + DoubleEndedIterator {
        (0..self.group.len()).map(Elem::new)
    }

    /// The identity representative of the full group, not necessarily index zero.
    pub fn identity(&self) -> Elem<'id, Full> {
        Elem::new(self.group.identity_index())
    }

    /// The two-sided inverse in the full group.
    pub fn inverse(&self, x: Elem<'id, Full>) -> Elem<'id, Full> {
        Elem::new(self.group.inverse_indices()[x.index()])
    }

    /// Look up `left * right` (apply `right` first), retaining all witnesses.
    pub fn product(&self, left: Elem<'id, Full>, right: Elem<'id, Full>) -> Product<'id> {
        Product {
            entry: &self.group.multiplication_table()[left.index()][right.index()],
            brand: PhantomData,
        }
    }

    /// Borrow the original operation represented by `x`.
    pub fn operation(&self, x: Elem<'id, Full>) -> &'id SpinOperation<A> {
        &self.group.operations()[x.index()]
    }

    /// Ordinary complex characters of the full finite spin group's unitary kernel.
    /// Spin-channel exchange does not imply conjugate linearity. This quotient
    /// describes neither continuous rotations nor a projective SU(2) action.
    pub fn with_characters<T>(
        &self,
        run: impl for<'h> FnOnce(Table<'h, Elem<'id, Full>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        characters::open(
            self.elements(),
            self.identity().index(),
            |x| self.operation(x).kind,
            |x, y| self.product(x, y).rep().index(),
            run,
        )
    }

    /// Exact projective characters for integer translations of the full spin
    /// quotient. Retains the original section and its integer cocycle. This
    /// uses the discrete shift witnesses, not the floating geometric residuals.
    pub fn with_bloch_characters<T>(
        &self,
        k: bloch::WaveVector,
        run: impl for<'k> FnOnce(bloch::Table<'k, Elem<'id, Full>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        bloch::open(
            k,
            self.elements(),
            self.identity().index(),
            |x| {
                let op = self.operation(x);
                (op.rotation, op.kind)
            },
            |x, y| {
                let product = self.product(x, y);
                (product.rep().index(), product.cell_shift())
            },
            run,
        )
    }

    /// Borrow the validated mappings of `x` in source-atom order.
    pub fn atom_mappings(&self, x: Elem<'id, Full>) -> &'id [SpinAtomMapping<M>] {
        &self.group.atom_mappings[x.index()]
    }
}

impl<'id> CoplanarScope<'id> {
    /// Characters of the spatial image, forgetting both spin action and grade.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::spin_group::scoped::CoplanarScope;
    /// fn wrong(g: CoplanarScope<'_>) {
    ///     let _ = g.with_spatial_characters(|s| {
    ///         Ok(s.element(g.spin(g.identity())).is_some())
    ///     });
    /// }
    /// ```
    pub fn with_spatial_characters<T>(
        &self,
        run: impl for<'h> FnOnce(Table<'h, Elem<'id, Spatial>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        let group = self.projections.spatial_space_group();
        characters::open(
            (0..group.len()).map(Elem::new),
            group.identity_index(),
            |_| OperationKind::Unitary,
            |x, y| self.spatial_product(x, y).index(),
            run,
        )
    }

    /// Characters of the unitary kernel of the spin image, retaining its grading.
    pub fn with_spin_characters<T>(
        &self,
        run: impl for<'h> FnOnce(Table<'h, Elem<'id, Spin>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        let group = self.projections.spin_point_group();
        characters::open(
            (0..group.len()).map(Elem::new),
            group.identity_index(),
            |x| group.operations()[x.index()].kind,
            |x, y| self.spin_product(x, y).index(),
            run,
        )
    }

    /// Project a full element to the spatial space-group quotient.
    pub fn spatial(&self, x: Elem<'id, Full>) -> Elem<'id, Spatial> {
        Elem::new(self.projections.spatial_projection()[x.index()])
    }

    /// Project a full element to its spin action and unitarity.
    pub fn spin(&self, x: Elem<'id, Full>) -> Elem<'id, Spin> {
        Elem::new(self.projections.spin_projection()[x.index()])
    }

    /// Look up `left * right` in the spatial quotient, applying `right` first.
    pub fn spatial_product(
        &self,
        left: Elem<'id, Spatial>,
        right: Elem<'id, Spatial>,
    ) -> Elem<'id, Spatial> {
        let table = self
            .projections
            .spatial_space_group()
            .multiplication_table();
        Elem::new(table[left.index()][right.index()])
    }

    /// Look up `left * right` in the spin point group, applying `right` first.
    pub fn spin_product(&self, left: Elem<'id, Spin>, right: Elem<'id, Spin>) -> Elem<'id, Spin> {
        let table = self.projections.spin_point_group().multiplication_table();
        Elem::new(table[left.index()][right.index()])
    }

    /// Iterate over all full elements projecting to `p` in the original order.
    pub fn lifts(
        &self,
        p: Elem<'id, Spatial>,
    ) -> impl ExactSizeIterator<Item = Elem<'id, Full>> + DoubleEndedIterator {
        self.projections.pairing()[p.index()]
            .iter()
            .copied()
            .map(Elem::new)
    }

    /// The kernel of the spatial projection, as **full** elements in input
    /// order, not the spin point indices of [`CoplanarSpinSpaceGroup::spin_only_kernel`].
    pub fn kernel(&self) -> impl ExactSizeIterator<Item = Elem<'id, Full>> + DoubleEndedIterator {
        self.lifts(self.spatial(self.identity()))
    }
}
