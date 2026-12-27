//! Reciprocal grids in the caller's input-cell frame. A reduction owns its grid
//! and never accepts an editable export as proof of a representative assignment.
//!
//! ```
//! use cryspglib::{SymmetryOps, mesh::{HalfShift, Mesh}};
//! let mesh = Mesh::try_new([4, 1, 1], HalfShift::new([true, false, false]))?;
//! let ops = SymmetryOps::from_database(1)?.grey_extension()?;
//! let reduced = mesh.reduce(&ops)?;
//! reduced.with_scope(|g| {
//!     let p = g.at_address([-1, 0, 0]);
//!     let r = g.representative(p);
//!     assert_eq!(g.momentum(p).fractions()[0], (-1, 8));
//!     assert_eq!(g.momentum(r.point()).fractions()[0], (1, 8));
//!     assert_eq!(g.multiplicity(r), 2);
//! });
//! # Ok::<(), cryspglib::SymError>(())
//! ```

use std::marker::PhantomData;

use crate::coordinates::{InputCell, KPoint};
use crate::exact::Phase;
use crate::mathfunc::{
    Mat3, mat_get_determinant_d3, mat_multiply_matrix_vector_id3, mat_transpose_matrix_i3,
};
use crate::{BzMesh, IrMesh, SymError, SymmetryOps, kgrid, kpoint};

/// Half a grid step on each selected axis, not half a reciprocal lattice vector.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HalfShift([i32; 3]);

impl HalfShift {
    pub const NONE: Self = Self([0; 3]);

    pub fn new(axes: [bool; 3]) -> Self {
        Self(axes.map(i32::from))
    }

    pub fn bits(self) -> [i32; 3] {
        self.0
    }
}

impl TryFrom<[i32; 3]> for HalfShift {
    type Error = SymError;

    fn try_from(bits: [i32; 3]) -> Result<Self, Self::Error> {
        kgrid::validate_shift(&bits)?;
        Ok(Self(bits))
    }
}

/// A positive mesh of at most one million points, including its shift.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mesh {
    dimensions: [i32; 3],
    shift: HalfShift,
    size: usize,
}

impl Mesh {
    pub fn try_new(dimensions: [i32; 3], shift: HalfShift) -> Result<Self, SymError> {
        Ok(Self {
            dimensions,
            shift,
            size: kgrid::validate_mesh(&dimensions)?,
        })
    }

    pub fn dimensions(self) -> [i32; 3] {
        self.dimensions
    }

    pub fn shift(self) -> HalfShift {
        self.shift
    }

    pub fn size(self) -> usize {
        self.size
    }

    /// Use exactly the signed point group of [`SymmetryOps::irreducible_mesh`].
    /// Only on-grid images count. Translations and Seitz closure are not checked.
    pub fn reduce(self, ops: &SymmetryOps) -> Result<Reduction, SymError> {
        let raw = ops.irreducible_mesh(self.dimensions, self.shift.bits())?;
        Ok(Reduction::new(self, raw))
    }

    /// Check the signed point group before filtering it by the supplied q set.
    /// Matching is numerical modulo integers with the component tolerance of
    /// [`crate::stabilized_reciprocal_mesh`]; an empty set imposes no constraint.
    /// At most one million q points are accepted, in the same input-cell frame.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::{SymmetryOps, coordinates::{KPoint, StandardCell}, mesh::Mesh};
    /// fn wrong(mesh: Mesh, ops: &SymmetryOps, q: KPoint<StandardCell>) {
    ///     let _ = mesh.stabilized(ops, &[q]);
    /// }
    /// ```
    pub fn stabilized(
        self,
        ops: &SymmetryOps,
        qpoints: &[KPoint<InputCell>],
    ) -> Result<Reduction, SymError> {
        if qpoints.is_empty() {
            return self.reduce(ops);
        }
        if qpoints.len() > kgrid::MAX_GRID_POINTS {
            return Err(SymError::ArraySizeShortage);
        }
        // The legacy stabilizer transposes the supplied direct-space matrices itself.
        let signed = kpoint::checked_mesh_actions(ops.iter().map(|op| {
            if op.kind().is_antiunitary() {
                kpoint::negate_rotation(op.rotation)
            } else {
                Ok(op.rotation)
            }
        }))?;
        let q: Vec<_> = qpoints
            .iter()
            .map(|k| k.components().map(|x| x - x.round()))
            .collect();
        // mat_rem1 rounds differences to i32; do not let that conversion saturate.
        for rotation in &signed {
            let action = mat_transpose_matrix_i3(rotation);
            if q.iter().any(|point| {
                mat_multiply_matrix_vector_id3(&action, point)
                    .iter()
                    .any(|x| x.abs() >= f64::from(i32::MAX))
            }) {
                return Err(SymError::MathFailed);
            }
        }
        let raw = crate::stabilized_reciprocal_mesh(
            self.dimensions,
            self.shift.bits(),
            false,
            &signed,
            &q,
        )?;
        Ok(Reduction::new(
            self,
            IrMesh {
                grid_addresses: raw.grid_addresses,
                mapping_table: raw.mapping_table,
                num_ir: raw.num_ir,
            },
        ))
    }
}

/// An unwrapped exact wave vector, including the chosen reciprocal lattice image.
#[derive(Clone, Copy, Debug)]
pub struct Momentum {
    mesh: Mesh,
    address: [i32; 3],
}

impl Momentum {
    pub fn address(self) -> [i32; 3] {
        self.address
    }

    /// Unreduced `(2 * address + shift, 2 * dimension)` pairs, in axis order.
    pub fn fractions(self) -> [(i32, i32); 3] {
        std::array::from_fn(|i| {
            (
                2 * self.address[i] + self.mesh.shift.bits()[i],
                2 * self.mesh.dimensions[i],
            )
        })
    }

    /// Round to input-cell reciprocal coordinates without folding.
    pub fn approximate(self) -> KPoint<InputCell> {
        KPoint::try_new(self.fractions().map(|(n, d)| f64::from(n) / f64::from(d)))
            .expect("positive denominators and bounded integer numerators")
    }

    /// `exp(+2πi k·t)` for an integer translation of the input cell.
    pub fn bloch_phase(self, translation: [i64; 3]) -> Phase {
        // Even a boundary image has |k_i| <= 3 and the common denominator is <= 2e6.
        let denominator = 2 * self.mesh.size as i128;
        let numerator = self
            .fractions()
            .into_iter()
            .zip(translation)
            .map(|((n, d), t)| i128::from(n) * (denominator / i128::from(d)) * i128::from(t))
            .sum();
        Phase::from_turns(numerator, denominator).expect("positive mesh size")
    }
}

/// A full grid partitioned into intersections with signed point-group orbits.
#[derive(Debug)]
pub struct Reduction {
    mesh: Mesh,
    raw: IrMesh,
    multiplicity: Vec<usize>,
}

impl Reduction {
    fn new(mesh: Mesh, raw: IrMesh) -> Self {
        let mut multiplicity = vec![0; mesh.size];
        for &root in &raw.mapping_table {
            multiplicity[root] += 1;
        }
        Self {
            mesh,
            raw,
            multiplicity,
        }
    }

    pub fn mesh(&self) -> Mesh {
        self.mesh
    }

    pub fn num_ir(&self) -> usize {
        self.raw.num_ir
    }

    /// Consume this reduction to obtain the editable legacy export.
    pub fn into_raw(self) -> IrMesh {
        self.raw
    }

    fn scope(&self) -> Scope<'_> {
        Scope {
            data: self,
            brand: PhantomData,
        }
    }

    /// Each opening has a fresh identity, even for the same reduction.
    ///
    /// ```compile_fail,E0521
    /// use cryspglib::mesh::Reduction;
    /// fn wrong(grid: &Reduction) {
    ///     grid.with_scope(|a| grid.with_scope(|b| {
    ///         let _ = b.representative(a.at_address([0; 3]));
    ///     }));
    /// }
    /// ```
    pub fn with_scope<R>(&self, run: impl for<'m> FnOnce(Scope<'m>) -> R) -> R {
        run(self.scope())
    }

    /// Open a fresh grid and its BZ images together. Input-cell reciprocal
    /// vectors are columns. The legacy search uses shifts in `[-2, 2]³` and a
    /// numerical tolerance, not a global nearest-image proof for skew lattices.
    /// Ambiguous doubled-grid slots or missing primary images are rejected.
    pub fn with_bz<R>(
        &self,
        reciprocal_lattice: &Mat3,
        run: impl for<'m> FnOnce(BzScope<'m>) -> R,
    ) -> Result<R, SymError> {
        // At large scales even a repeated row can leave a nonzero floating determinant.
        let scale = reciprocal_lattice
            .iter()
            .map(|row| row.iter().map(|v| v.abs()).fold(0.0, f64::max))
            .product::<f64>();
        let threshold = (32.0 * f64::EPSILON * scale).max(f64::EPSILON);
        let determinant = mat_get_determinant_d3(reciprocal_lattice);
        if !determinant.is_finite() || determinant.abs() <= threshold {
            return Err(SymError::InvalidInput);
        }
        let raw = crate::relocate_bz_grid_address(
            &self.raw.grid_addresses,
            self.mesh.dimensions,
            reciprocal_lattice,
            self.mesh.shift.bits(),
        )?;
        let bz = BzScope {
            grid: self.scope(),
            raw: &raw,
        };
        for p in bz.points() {
            if bz.at_address(bz.momentum(p).address()) != Some(p)
                || (p.index < self.mesh.size && bz.source(p).index != p.index)
            {
                return Err(SymError::MathFailed);
            }
        }
        Ok(run(bz))
    }
}

type Brand<'m> = PhantomData<fn(&'m ()) -> &'m ()>;

/// A full-grid point of one opening, not an irreducible ordinal.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point<'m> {
    index: usize,
    brand: Brand<'m>,
}

impl Point<'_> {
    /// Full-grid index for export, with the first axis varying fastest.
    pub fn index(self) -> usize {
        self.index
    }
}

/// The full-grid root of an orbit intersection.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Representative<'m>(Point<'m>);

impl<'m> Representative<'m> {
    pub fn point(self) -> Point<'m> {
        self.0
    }
}

/// Read-only access to one opening of a reduction.
#[derive(Clone, Copy)]
pub struct Scope<'m> {
    data: &'m Reduction,
    brand: Brand<'m>,
}

impl<'m> Scope<'m> {
    fn point(self, index: usize) -> Point<'m> {
        Point {
            index,
            brand: self.brand,
        }
    }

    pub fn points(self) -> impl ExactSizeIterator<Item = Point<'m>> + DoubleEndedIterator {
        (0..self.data.mesh.size).map(move |index| self.point(index))
    }

    /// Reduce an integer address modulo the mesh, before applying the half shift.
    pub fn at_address(self, address: [i32; 3]) -> Point<'m> {
        let index = crate::grid_point_from_address(address, self.data.mesh.dimensions)
            .expect("validated mesh dimensions");
        self.point(index)
    }

    pub fn momentum(self, point: Point<'m>) -> Momentum {
        Momentum {
            mesh: self.data.mesh,
            address: self.data.raw.grid_addresses[point.index],
        }
    }

    pub fn representative(self, point: Point<'m>) -> Representative<'m> {
        Representative(self.point(self.data.raw.mapping_table[point.index]))
    }

    pub fn representatives(self) -> impl DoubleEndedIterator<Item = Representative<'m>> {
        self.points()
            .filter(move |p| self.data.multiplicity[p.index] != 0)
            .map(Representative)
    }

    /// Exact number of full-grid points in this orbit intersection.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::mesh::{Point, Scope};
    /// fn wrong<'m>(g: Scope<'m>, p: Point<'m>) {
    ///     let _ = g.multiplicity(p);
    /// }
    /// ```
    pub fn multiplicity(self, root: Representative<'m>) -> usize {
        self.data.multiplicity[root.point().index]
    }
}

/// A particular relocated image. Boundary images may have the same source point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct BzPoint<'m> {
    index: usize,
    brand: Brand<'m>,
}

impl BzPoint<'_> {
    /// Index in the populated prefix of the legacy BZ address array.
    pub fn index(self) -> usize {
        self.index
    }
}

/// A relocation and its source grid, sharing one fresh scope.
#[derive(Clone, Copy)]
pub struct BzScope<'m> {
    grid: Scope<'m>,
    raw: &'m BzMesh,
}

impl<'m> BzScope<'m> {
    pub fn grid(self) -> Scope<'m> {
        self.grid
    }

    fn point(self, index: usize) -> BzPoint<'m> {
        BzPoint {
            index,
            brand: self.grid.brand,
        }
    }

    pub fn points(self) -> impl ExactSizeIterator<Item = BzPoint<'m>> + DoubleEndedIterator {
        (0..self.raw.num_bz).map(move |index| self.point(index))
    }

    /// Look up the BZ slot modulo twice the mesh dimensions. Empty slots are `None`.
    pub fn at_address(self, address: [i32; 3]) -> Option<BzPoint<'m>> {
        let doubled = self.grid.data.mesh.dimensions.map(|d| 2 * d);
        let slot = crate::grid_point_from_address(address, doubled)
            .expect("doubled mesh has at most eight million slots");
        let index = self.raw.bz_map[slot];
        (index < self.raw.num_bz).then(|| self.point(index))
    }

    /// The chosen image of a full-grid point, not necessarily the only one.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::mesh::{BzPoint, BzScope};
    /// fn wrong<'m>(bz: BzScope<'m>, p: BzPoint<'m>) {
    ///     let _ = bz.primary(p);
    /// }
    /// ```
    pub fn primary(self, point: Point<'m>) -> BzPoint<'m> {
        self.point(point.index)
    }

    pub fn source(self, point: BzPoint<'m>) -> Point<'m> {
        self.grid.at_address(self.raw.grid_addresses[point.index])
    }

    pub fn momentum(self, point: BzPoint<'m>) -> Momentum {
        Momentum {
            mesh: self.grid.data.mesh,
            address: self.raw.grid_addresses[point.index],
        }
    }
}
