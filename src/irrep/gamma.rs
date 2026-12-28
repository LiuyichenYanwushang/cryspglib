//! Ordinary, single-valued complex representations of the finite quotient G/L at Γ.
//!
//! ```
//! use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
//! let catalog = SpaceGroupNumber::try_from(221)?.catalog(Cdml);
//! let (strain, axial) = catalog.with_gamma(|g| {
//!     let polar = g.rep("GM4-")?;
//!     let strain = polar.symmetric_square()?;
//!     let axial = polar.exterior_square()?;
//!     assert_eq!(g.hom_dim(&g.trivial(), &strain)?, 1);
//!     Ok((strain.content()?, axial.content()?))
//! })?;
//! assert_eq!(strain.dimension(), 6);
//! assert_eq!(axial.to_string(), "GM4+");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Named records can be reducible over the complex numbers. [`Rep::content`] reports
//! complex constituents; [`Rep::decompose`] also constructs and verifies a unitary basis.
//! No spin lifts or antiunitary actions enter this quotient. Use the full-star engine
//! for nonzero wave vectors.

use std::borrow::Cow;
use std::fmt;
use std::marker::PhantomData;

use num_complex::Complex64;
use thiserror::Error;

use super::archive::CirNumber;
use super::magnetic_matrix_subduction::MatrixSubductionError;
use super::subduction::{ExactSeitz, SubductionError};
use super::types::{IrrepId, KVector};
use super::{Catalog, CatalogError};
use crate::characters::{self, CharacterError};
use crate::exact::{ExactComplex, ExactError};
use crate::{OperationKind, SpaceGroupNumber};

mod algebra;
mod decomposition;
mod exact;
mod inclusion;
mod table;

pub use decomposition::Decomposition;
pub use inclusion::{Inclusion, SameLattice};
use table::{Basis, Table};

/// The two supported Γ coefficient systems: [`Complex64`] and [`ExactComplex`].
/// Multiplicities require a certified basis; arbitrary slices are not characters.
///
/// ```compile_fail,E0308
/// use cryspglib::irrep::gamma::{Coefficient, GammaError};
/// fn forge<C: Coefficient>(a: &[C], b: &[C]) -> Result<usize, GammaError> {
///     C::multiplicity(a, b)
/// }
/// ```
pub trait Coefficient: algebra::Scalar {}
impl Coefficient for Complex64 {}
impl Coefficient for ExactComplex {}

const GAMMA: KVector = KVector::new([0; 3], 1);
const CHARACTER_TOLERANCE: f64 = 1e-8;
/// Maximum number of `Complex64` entries per dense output. Exact matrices
/// use the same byte budget (64 MiB), with fewer entries.
pub const MAX_COEFFICIENTS: usize = 1 << 22;

/// Failed certification or a request outside the ordinary Γ domain.
#[derive(Debug, Error)]
pub enum GammaError {
    #[error(transparent)]
    Arithmetic(#[from] ExactError),
    #[error("{id:?}: exact Γ certification failed: {reason}")]
    ExactSource { id: IrrepId, reason: &'static str },
    #[error(transparent)]
    Characters(#[from] CharacterError),
    #[error(transparent)]
    Catalog(#[from] CatalogError),
    #[error(transparent)]
    Geometry(#[from] SubductionError),
    #[error("matrix certification failed for {id:?}: {source}")]
    Source {
        id: IrrepId,
        #[source]
        source: Box<MatrixSubductionError>,
    },
    #[error("{id:?} does not name a record of SG {group}")]
    ForeignRecord {
        group: SpaceGroupNumber,
        id: IrrepId,
    },
    #[error("{0:?} is not at Γ")]
    NotGamma(IrrepId),
    #[error("{0:?} is double-valued; the ordinary Γ quotient has no spin lift")]
    Spinor(IrrepId),
    #[error("SG {group}: invalid Γ quotient: {reason}")]
    InvalidGroup {
        group: SpaceGroupNumber,
        reason: &'static str,
    },
    #[error("{id:?} does not define a unique action on the data-Hall translation classes")]
    MisalignedSource { id: IrrepId },
    #[error("embedding {ordinal} does not preserve the quotient action")]
    InvalidInclusion { ordinal: usize },
    #[error("embedding {ordinal} changes the translation lattice; induction need not stay at Γ")]
    LatticeChanged { ordinal: usize },
    #[error("dense representation of dimension {dimension} exceeds the coefficient limit")]
    TooLarge { dimension: usize },
    #[error("character inner product {value} is not a non-negative integer")]
    InvalidMultiplicity { value: Complex64 },
    #[error("exact character inner product ({sum})/{order} is not a non-negative integer")]
    ExactMultiplicity { sum: ExactComplex, order: i64 },
    #[error("SG {group}: irreducible content does not reconstruct the representation")]
    Reconstruction { group: SpaceGroupNumber },
    #[error("no independent columns for copy {copy} of {irrep:?}")]
    MissingCopy { irrep: Irrep, copy: usize },
    #[error("SG {group}: change of basis failed {equation} with residual {residual}")]
    InvalidBasis {
        group: SpaceGroupNumber,
        equation: &'static str,
        residual: f64,
    },
}

// A shared lifetime alone would let two contexts be shortened to a common lifetime.
type Brand<'g> = PhantomData<fn(&'g ()) -> &'g ()>;

/// A Γ quotient in the data Hall setting. [`Gamma::exact`] changes the
/// coefficients without changing the group, ordering, or element identities.
#[derive(Clone, Copy)]
pub struct Gamma<'g, C = Complex64> {
    catalog: Catalog,
    table: &'g Table,
    basis: &'g Basis<C>,
    brand: Brand<'g>,
}

/// A translation class, usable only with the issuing view.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct Element<'g> {
    index: usize,
    brand: Brand<'g>,
}

/// A unitary representation in an ordered orthonormal basis, not necessarily irreducible.
pub struct Rep<'g, C: Copy = Complex64> {
    scope: Gamma<'g, C>,
    dimension: usize,
    matrices: Cow<'g, [C]>,
}

/// One named complex constituent. A physical owner may contain two different CIRs.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub struct Irrep {
    owner: IrrepId,
    cir: CirNumber,
    cdml: &'static str,
    dimension: usize,
}

impl Irrep {
    /// Global ID of the physical database record.
    pub fn owner(self) -> IrrepId {
        self.owner
    }
    /// Typed CIR source number, distinct from PIR and generated table indices.
    pub fn cir(self) -> CirNumber {
        self.cir
    }
    /// Export the raw number for comparison with the source file.
    pub fn irnumber(self) -> u32 {
        self.cir.get()
    }
    /// Miller–Love label of this CIR, not its compound owner's label.
    pub fn cdml(self) -> &'static str {
        self.cdml
    }
    pub fn dimension(self) -> usize {
        self.dimension
    }
}

/// Owned multiplicities, ordered by physical record and then constituent.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Content {
    group: SpaceGroupNumber,
    dimension: usize,
    terms: Vec<(Irrep, usize)>,
}

impl Content {
    pub fn group(&self) -> SpaceGroupNumber {
        self.group
    }
    pub fn dimension(&self) -> usize {
        self.dimension
    }
    /// Nonzero multiplicities only. The zero space has no terms.
    pub fn terms(&self) -> &[(Irrep, usize)] {
        &self.terms
    }

    fn multiplicity(&self, irrep: Irrep) -> usize {
        self.terms
            .iter()
            .find(|(ir, _)| *ir == irrep)
            .map_or(0, |(_, n)| *n)
    }
}

impl fmt::Display for Content {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.terms.is_empty() {
            return f.write_str("0");
        }
        for (index, (irrep, count)) in self.terms.iter().enumerate() {
            if index != 0 {
                f.write_str(" ⊕ ")?;
            }
            if *count > 1 {
                write!(f, "{count} ")?;
            }
            f.write_str(irrep.cdml)?;
        }
        Ok(())
    }
}

impl Catalog {
    /// Open a fresh Γ view. Only owned answers, not its representations, may escape.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::Catalog;
    /// fn invalid(c: Catalog) {
    ///     let _ = c.with_gamma(|g| c.with_gamma(|j| g.trivial().tensor(&j.trivial())?.content()));
    /// }
    /// ```
    /// ```compile_fail
    /// use cryspglib::irrep::Catalog;
    /// fn invalid(c: Catalog) { let _ = c.with_gamma(|g| Ok(g.trivial())); }
    /// ```
    pub fn with_gamma<T>(
        self,
        run: impl for<'g> FnOnce(Gamma<'g>) -> Result<T, GammaError>,
    ) -> Result<T, GammaError> {
        let table = Table::get(self.group())?;
        run(Gamma {
            catalog: self,
            table,
            basis: &table.numeric,
            brand: PhantomData,
        })
    }
}

impl<'g, C: Coefficient> Gamma<'g, C> {
    fn numerical(self) -> Gamma<'g> {
        Gamma {
            catalog: self.catalog,
            table: self.table,
            basis: &self.table.numeric,
            brand: self.brand,
        }
    }

    pub fn group(self) -> SpaceGroupNumber {
        self.catalog.group()
    }

    /// One element per primitive translation class, in data-Hall first-occurrence order.
    pub fn elements(self) -> impl ExactSizeIterator<Item = Element<'g>> + DoubleEndedIterator {
        (0..self.table.operations.len()).map(|index| Element {
            index,
            brand: PhantomData,
        })
    }

    pub fn identity(self) -> Element<'g> {
        Element {
            index: self.table.identity,
            brand: PhantomData,
        }
    }

    /// One exact representative, not a claim of zero translation in the space group.
    pub fn operation(self, x: Element<'g>) -> &'g ExactSeitz {
        &self.table.operations[x.index]
    }

    /// Quotient product, applying `right` first. All lattice translations act trivially at Γ.
    pub fn product(self, left: Element<'g>, right: Element<'g>) -> Element<'g> {
        Element {
            index: self.table.product(left.index, right.index),
            brand: PhantomData,
        }
    }

    /// The inverse class, not necessarily the exact inverse Seitz representative.
    pub fn inverse(self, x: Element<'g>) -> Element<'g> {
        Element {
            index: self.table.inverses[x.index],
            brand: PhantomData,
        }
    }

    /// Open the class algebra of the same primitive quotient, including arbitrary
    /// generated subgroups. Use `g.identify(t, row)` for numerical matching or
    /// `g.exact()?.identify_exact(t, &proof, row)` with a certified table.
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
    /// let db = SpaceGroupNumber::try_from(143)?.catalog(Cdml);
    /// let trivial = db.with_gamma(|g| {
    ///     Ok(g.with_characters(|t| g.identify(t, t.trivial()))?)
    /// })?;
    /// assert_eq!(trivial.cdml(), "GM1");
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_characters<T>(
        self,
        run: impl for<'t> FnOnce(characters::Table<'t, Element<'g>>) -> Result<T, CharacterError>,
    ) -> Result<T, CharacterError> {
        characters::open(
            self.elements(),
            self.identity().index,
            |_| OperationKind::Unitary,
            |x, y| self.product(x, y).index,
            run,
        )
    }
}

impl<'g> Gamma<'g> {
    /// Match every numerical character, not just the dimension or an arbitrary display label.
    pub fn identify<'t>(
        self,
        table: characters::Table<'t, Element<'g>>,
        row: characters::Row<'t>,
    ) -> Result<Irrep, CharacterError> {
        self.irreps()
            .find(|(id, rep)| {
                id.dimension() == row.dimension()
                    && table.elements().all(|x| {
                        (rep.character(table.source(x)) - row.character(x)).norm()
                            <= CHARACTER_TOLERANCE
                    })
            })
            .map(|(id, _)| id)
            .ok_or(CharacterError::Unresolved {
                reason: "no matching Γ constituent",
            })
    }
}

impl<'g, C: Coefficient> Gamma<'g, C> {
    /// The one-dimensional identity action, independent of any label convention.
    pub fn trivial(self) -> Rep<'g, C> {
        Rep {
            scope: self,
            dimension: 1,
            matrices: Cow::Owned(vec![C::ONE; self.elements().len()]),
        }
    }

    /// Resolve a physical record under the selected convention *within* Γ.
    pub fn rep(self, label: &str) -> Result<Rep<'g, C>, GammaError> {
        self.rep_by_id(self.catalog.at(GAMMA)?.irrep(label)?.id())
    }

    /// Select a physical record by global ID, independent of its display labels.
    pub fn rep_by_id(self, id: IrrepId) -> Result<Rep<'g, C>, GammaError> {
        let group = self.group();
        let row = id
            .lookup()
            .filter(|r| usize::from(r.sg) == group.get())
            .ok_or(GammaError::ForeignRecord { group, id })?;
        if row.k_vector() != GAMMA {
            return Err(GammaError::NotGamma(id));
        }
        if row.as_single_valued().is_none() {
            return Err(GammaError::Spinor(id));
        }
        let source = self
            .basis
            .carriers
            .iter()
            .find(|s| s.id == id)
            .ok_or(GammaError::MisalignedSource { id })?;
        Ok(Rep {
            scope: self,
            dimension: row.dim.into(),
            matrices: Cow::Borrowed(&source.matrices),
        })
    }

    /// Complete complex basis, including the separate one-dimensional CIRs of physical pairs.
    pub fn irreps(
        self,
    ) -> impl ExactSizeIterator<Item = (Irrep, Rep<'g, C>)> + DoubleEndedIterator {
        self.basis.simples.iter().map(move |simple| {
            let dimension = simple.irrep.dimension;
            let data = if dimension == 1 {
                &simple.characters
            } else {
                &self.basis.carriers[simple.carrier].matrices
            };
            (
                simple.irrep,
                Rep {
                    scope: self,
                    dimension,
                    matrices: Cow::Borrowed(data),
                },
            )
        })
    }

    /// Realize one exact CIR from a report or a previous view of this group.
    /// For a constituent of a physical pair, [`Self::rep_by_id`] would give the entire pair.
    pub fn realize(self, irrep: Irrep) -> Result<Rep<'g, C>, GammaError> {
        self.irreps()
            .find(|(candidate, _)| *candidate == irrep)
            .map(|(_, rep)| rep)
            .ok_or(GammaError::ForeignRecord {
                group: self.group(),
                id: irrep.owner,
            })
    }

    /// Complex dimension of Hom_G(from, to). Neither argument has to be simple.
    pub fn hom_dim(self, from: &Rep<'g, C>, to: &Rep<'g, C>) -> Result<usize, GammaError> {
        // Orthogonality gives an integer dot product without multiplying two noisy traces.
        let left = from.content()?;
        let right = to.content()?;
        Ok(left
            .terms
            .iter()
            .map(|(ir, n)| n * right.multiplicity(*ir))
            .sum())
    }
}

impl<'g> Rep<'g> {
    pub fn character(&self, x: Element<'g>) -> Complex64 {
        // The inner product multiplies traces; naive sums can lose an integer Hom dimension.
        let mut sum = Complex64::ZERO;
        let mut correction = Complex64::ZERO;
        for &entry in self.matrix(x).iter().step_by(self.dimension + 1) {
            let y = entry - correction;
            let next = sum + y;
            correction = (next - sum) - y;
            sum = next;
        }
        sum
    }
}

impl<'g, C: Coefficient> Rep<'g, C> {
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// Row-major coefficients acting on column vectors.
    pub fn matrix(&self, x: Element<'g>) -> &[C] {
        let len = self.dimension * self.dimension;
        &self.matrices[x.index * len..(x.index + 1) * len]
    }

    fn build(
        scope: Gamma<'g, C>,
        dimension: usize,
        mut fill: impl FnMut(Element<'g>, &mut [C]) -> Result<(), ExactError>,
    ) -> Result<Self, GammaError> {
        let size = dimension
            .checked_mul(dimension)
            .and_then(|n| n.checked_mul(scope.elements().len()))
            .filter(|&n| n <= MAX_COEFFICIENTS * size_of::<Complex64>() / size_of::<C>())
            .ok_or(GammaError::TooLarge { dimension })?;
        let mut matrices = vec![C::ZERO; size];
        let width = dimension * dimension;
        for x in scope.elements() {
            fill(x, &mut matrices[x.index * width..(x.index + 1) * width])?;
        }
        // Scalar powers can amplify phase error without ever growing the matrix size.
        if dimension == 1 {
            let scalar = scope
                .basis
                .simples
                .iter()
                .find(|s| s.irrep.dimension == 1 && C::matches(&matrices, &s.characters))
                .ok_or(GammaError::Reconstruction {
                    group: scope.group(),
                })?;
            return Ok(Self {
                scope,
                dimension,
                matrices: Cow::Borrowed(&scalar.characters),
            });
        }
        Ok(Self {
            scope,
            dimension,
            matrices: Cow::Owned(matrices),
        })
    }

    /// Ordered block sum, left basis first.
    pub fn direct_sum(&self, other: &Self) -> Result<Self, GammaError> {
        let (a, b) = (self.dimension, other.dimension);
        Self::build(self.scope, a + b, |x, out| {
            for (rep, offset) in [(self, 0), (other, a)] {
                let d = rep.dimension;
                for i in 0..d {
                    let start = (i + offset) * (a + b) + offset;
                    out[start..start + d].copy_from_slice(&rep.matrix(x)[i * d..(i + 1) * d]);
                }
            }
            Ok(())
        })
    }

    /// Kronecker product. The right basis index varies fastest.
    pub fn tensor(&self, other: &Self) -> Result<Self, GammaError> {
        let (a, b) = (self.dimension, other.dimension);
        Self::build(self.scope, a * b, |x, out| {
            let (left, right) = (self.matrix(x), other.matrix(x));
            for i in 0..a {
                for k in 0..b {
                    for j in 0..a {
                        for l in 0..b {
                            out[(i * b + k) * a * b + j * b + l] =
                                left[i * a + j].multiply(right[k * b + l])?;
                        }
                    }
                }
            }
            Ok(())
        })
    }
}

impl<'g> Rep<'g> {
    /// Contragredient action `(D⁻¹)ᵀ` in the dual basis of a unitary representation.
    pub fn dual(&self) -> Self {
        Self {
            scope: self.scope,
            dimension: self.dimension,
            matrices: Cow::Owned(self.matrices.iter().map(Complex64::conj).collect()),
        }
    }

    /// Exterior square in lexicographic order of normalized pairs `i < j`.
    pub fn exterior_square(&self) -> Result<Self, GammaError> {
        if self.dimension != 3 {
            return self.square(true);
        }
        // Λ²V ≅ det(V) ⊗ V* avoids exponential roundoff in repeated 3D exterior squares.
        let det = Self::build(self.scope, 1, |x, out| {
            let a = self.matrix(x);
            out[0] = a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6])
                + a[2] * (a[3] * a[7] - a[4] * a[6]);
            Ok(())
        })?;
        Self::build(self.scope, 3, |x, out| {
            let a = self.matrix(x);
            let phase = det.character(x);
            for (index, value) in out.iter_mut().enumerate() {
                // (01, 02, 12) corresponds to (e², −e¹, e⁰) in the dual basis.
                let entry = phase * a[8 - index].conj();
                *value = if index % 2 == 0 { entry } else { -entry };
            }
            Ok(())
        })
    }
}

impl<'g, C: Coefficient> Rep<'g, C> {
    /// Symmetric square in lexicographic order of normalized pairs `i <= j`.
    pub fn symmetric_square(&self) -> Result<Self, GammaError> {
        self.square(false)
    }

    fn square(&self, alternating: bool) -> Result<Self, GammaError> {
        let d = self.dimension;
        let diagonal = usize::from(alternating);
        let pairs = || (0..d).flat_map(|i| (i + diagonal..d).map(move |j| (i, j)));
        let n = if alternating {
            d * d.saturating_sub(1) / 2
        } else {
            d * (d + 1) / 2
        };
        Self::build(self.scope, n, |x, out| {
            let a = self.matrix(x);
            for (row, (i, j)) in pairs().enumerate() {
                for (col, (k, l)) in pairs().enumerate() {
                    let first = a[i * d + k].multiply(a[j * d + l])?;
                    out[row * n + col] = match (i == j, k == l) {
                        (true, true) => first,
                        (false, false) => {
                            let second = a[i * d + l].multiply(a[j * d + k])?;
                            first.add_multiple(second, if alternating { -1 } else { 1 })?
                        }
                        _ => first.multiply(C::SQRT_2)?,
                    };
                }
            }
            Ok(())
        })
    }

    /// Complex irreducible multiplicities, checked against dimension and every character.
    pub fn content(&self) -> Result<Content, GammaError> {
        let group = self.scope.group();
        let traces = self
            .scope
            .elements()
            .map(|x| C::trace(self, x))
            .collect::<Result<Vec<_>, _>>()?;
        let mut reconstructed = vec![C::ZERO; traces.len()];
        let mut terms = Vec::new();
        let mut dimension = 0;
        for simple in &self.scope.basis.simples {
            let n = C::multiplicity(simple, &traces)?;
            if n != 0 {
                dimension += simple.irrep.dimension * n;
                for (value, &chi) in reconstructed.iter_mut().zip(&simple.characters) {
                    *value = value.add_multiple(chi, n as i64)?;
                }
                terms.push((simple.irrep, n));
            }
        }
        if dimension != self.dimension || !C::matches(&traces, &reconstructed) {
            return Err(GammaError::Reconstruction { group });
        }
        Ok(Content {
            group,
            dimension,
            terms,
        })
    }
}
