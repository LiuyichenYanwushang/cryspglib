//! Ordinary complex characters of validated finite quotients.
//!
//! A table belongs to the **unitary kernel** H. Its elements are not bare
//! indices or full operations. [`Table::source`] maps them back to the source
//! quotient; [`Table::element`] is the partial inverse. A second opening,
//! including a subgroup of H, has a new identity. A conjugate-linear operation
//! never has a character in this table.
//!
//! For magnetic and spin groups the quotient is modulo input-cell translations.
//! It retains centring translations present in that cell. Use [`bloch`] for
//! rational k and projective factors. Neither route supplies an SU(2) lift or
//! a continuous spin group.
//! The ordinary space-group Γ quotient instead uses the primitive lattice.
//!
//! ```
//! use cryspglib::{SymmetryOps, UniNumber, ValidatedMagneticOperationSet};
//! let ops = SymmetryOps::from_uni_number(UniNumber::try_from(3)?)?;
//! let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
//! set.with_scope(|g| g.with_characters(|h| {
//!     let a = g.antiunitary_coset().next().unwrap();
//!     assert!(h.element(a).is_none());
//!     assert_eq!(h.source(h.identity()), g.identity());
//!     let square = h.element(g.product(a, a)).unwrap();
//!     assert_eq!(h.trivial().character(square).re, 1.0);
//!     assert_eq!(h.corepresentations().unwrap().len(), 1);
//!     Ok(())
//! }))?;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```

use std::marker::PhantomData;

use num_complex::Complex64;

use crate::OperationKind;
use crate::exact::ExactError;
use solver::Solution;

pub mod bloch;
mod corep;
mod exact;
mod solver;
mod subgroup;

pub use corep::{Corepresentation, WignerType};
pub use exact::{ExactInclusion, ExactTable};
pub use subgroup::Inclusion;

const MAX_ORDER: usize = 768;
const TOLERANCE: f64 = 1e-8;

type Brand<'t> = PhantomData<fn(&'t ()) -> &'t ()>;

/// Rejected input or a failed character certificate. No partial tables are returned.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum CharacterError {
    #[error("quotient order {order} exceeds the computation limit {limit}")]
    TooLarge { order: usize, limit: usize },
    #[error("{count} conjugacy classes exceed the computation limit {limit}")]
    TooManyClasses { count: usize, limit: usize },
    #[error(transparent)]
    Arithmetic(#[from] ExactError),
    #[error("element {index} has order {order}, not a divisor of 24")]
    UnsupportedOrder { index: usize, order: usize },
    /// Indices in the source group, before filtering by momentum.
    #[error(
        "little-group multiplier at source operations ({left}, {right}) has order {order}, not a divisor of 24"
    )]
    UnsupportedMultiplier {
        left: usize,
        right: usize,
        order: u128,
    },
    /// Indices in the source group, before filtering by momentum.
    #[error(
        "cell shifts fail the integer cocycle at source operations ({left}, {middle}, {right})"
    )]
    InvalidCellShift {
        left: usize,
        middle: usize,
        right: usize,
    },
    #[error("the unitary grading is inconsistent at product ({left}, {right})")]
    InvalidGrading { left: usize, right: usize },
    #[error("the proposed subgroup does not contain the identity")]
    MissingIdentity,
    #[error("element {index} occurs twice in the proposed subgroup")]
    Duplicate { index: usize },
    #[error("the proposed subgroup omits the product of elements {left} and {right}")]
    NotClosed { left: usize, right: usize },
    #[error("character inner product {value} is not a nonnegative integer")]
    InvalidMultiplicity { value: Complex64 },
    #[error("row {row} has inconsistent Wigner indicator {indicator} or conjugate partner")]
    Wigner { row: usize, indicator: Complex64 },
    #[error("could not verify the character table: {reason}")]
    Unresolved { reason: &'static str },
}

/// A linear group element, local to one character table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Element<'t> {
    index: usize,
    brand: Brand<'t>,
}

impl Element<'_> {
    fn new(index: usize) -> Self {
        Self {
            index,
            brand: PhantomData,
        }
    }

    /// Local ordinal for export only, not the operation's source index.
    pub fn index(self) -> usize {
        self.index
    }
}

/// A complete conjugacy class of the linear group, not a magnetic conjugacy class.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Class<'t> {
    index: usize,
    members: &'t [usize],
    brand: Brand<'t>,
}

impl<'t> Class<'t> {
    pub fn representative(self) -> Element<'t> {
        Element::new(self.members[0])
    }

    pub fn elements(self) -> impl ExactSizeIterator<Item = Element<'t>> + DoubleEndedIterator {
        self.members.iter().copied().map(Element::new)
    }
}

struct Data {
    identity: usize,
    products: Vec<Vec<usize>>,
    inverses: Vec<usize>,
    solution: Solution,
    trivial: usize,
    coreps: Option<corep::Classification>,
}

/// A certified complete table. `E` is the source operation type, not a local element.
/// The finite solver accepts at most 768 operations and 128 linear classes.
/// It checks a floating-point character basis, not symbolic cyclotomic identities.
#[derive(Clone, Copy)]
pub struct Table<'t, E> {
    data: &'t Data,
    source: &'t [E],
    brand: Brand<'t>,
}

/// An irreducible complex character, with no assumed labelling among equal dimensions.
#[derive(Clone, Copy)]
pub struct Row<'t> {
    basis: &'t Solution,
    index: usize,
    brand: Brand<'t>,
}

impl std::fmt::Debug for Row<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Row")
            .field("index", &self.index)
            .field("dimension", &self.dimension())
            .finish()
    }
}

impl PartialEq for Row<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.index == other.index
    }
}

impl Eq for Row<'_> {}

/// Nonzero irreducible multiplicities in the issuing table, with the total dimension.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Content<'t> {
    dimension: usize,
    terms: Vec<(Row<'t>, usize)>,
}

impl<'t> Content<'t> {
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    pub fn terms(&self) -> &[(Row<'t>, usize)] {
        &self.terms
    }

    pub fn multiplicity(&self, irrep: Row<'t>) -> usize {
        self.terms
            .iter()
            .find(|(row, _)| *row == irrep)
            .map_or(0, |term| term.1)
    }

    pub fn character(&self, x: Element<'t>) -> Complex64 {
        self.terms
            .iter()
            .map(|&(row, n)| row.character(x) * n as f64)
            .sum()
    }
}

impl<'t> Row<'t> {
    /// Position within this table only. Not a database irrep number.
    pub fn index(self) -> usize {
        self.index
    }

    pub fn dimension(self) -> usize {
        self.basis.dimensions[self.index]
    }

    /// A full source element must first be proven unitary in this table.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::ValidatedMagneticOperationSet;
    /// fn wrong(set: &ValidatedMagneticOperationSet) {
    ///     let _ = set.with_scope(|g| g.with_characters(|t| {
    ///         Ok(t.trivial().character(g.identity()))
    ///     }));
    /// }
    /// ```
    pub fn character(self, x: Element<'t>) -> Complex64 {
        self.basis.rows[self.index][self.basis.class_of[x.index]]
    }

    pub fn on_class(self, class: Class<'t>) -> Complex64 {
        self.basis.rows[self.index][class.index]
    }

    /// Decompose the ordinary tensor product without constructing matrices.
    pub fn tensor(self, other: Self) -> Result<Content<'t>, CharacterError> {
        decompose(self.basis, self.dimension() * other.dimension(), |x| {
            self.character(x) * other.character(x)
        })
    }

    pub fn dual(self) -> Result<Self, CharacterError> {
        identify(self.basis, |x| self.character(x).conj())
    }
}

impl<'t, E: Copy> Table<'t, E> {
    /// Largest residual in the unit, inverse, weighted Gram and central character checks.
    pub fn residual(self) -> f64 {
        self.data.solution.residual
    }

    pub fn order(self) -> usize {
        self.source.len()
    }

    pub fn elements(self) -> impl ExactSizeIterator<Item = Element<'t>> + DoubleEndedIterator {
        (0..self.order()).map(Element::new)
    }

    pub fn identity(self) -> Element<'t> {
        Element::new(self.data.identity)
    }

    pub fn inverse(self, x: Element<'t>) -> Element<'t> {
        Element::new(self.data.inverses[x.index])
    }

    pub fn product(self, left: Element<'t>, right: Element<'t>) -> Element<'t> {
        Element::new(self.data.products[left.index][right.index])
    }

    /// Embed this linear element into the original validated quotient or parent table.
    pub fn source(self, x: Element<'t>) -> E {
        self.source[x.index]
    }

    /// Recognize a member of the linear subgroup without silently dropping its grade.
    pub fn element(self, source: E) -> Option<Element<'t>>
    where
        E: Eq,
    {
        self.source
            .iter()
            .position(|&x| x == source)
            .map(Element::new)
    }

    pub fn class(self, x: Element<'t>) -> Class<'t> {
        let index = self.data.solution.class_of[x.index];
        Class {
            index,
            members: &self.data.solution.classes[index],
            brand: self.brand,
        }
    }

    /// The singleton identity class is first; no order of the other classes is required.
    pub fn classes(self) -> impl ExactSizeIterator<Item = Class<'t>> + DoubleEndedIterator {
        self.data
            .solution
            .classes
            .iter()
            .map(move |members| self.class(Element::new(members[0])))
    }

    pub fn rows(self) -> impl ExactSizeIterator<Item = Row<'t>> + DoubleEndedIterator {
        rows(&self.data.solution)
    }

    pub fn trivial(self) -> Row<'t> {
        Row {
            basis: &self.data.solution,
            index: self.data.trivial,
            brand: self.brand,
        }
    }
}

fn rows(basis: &Solution) -> impl ExactSizeIterator<Item = Row<'_>> + DoubleEndedIterator {
    (0..basis.rows.len()).map(|index| Row {
        basis,
        index,
        brand: PhantomData,
    })
}

fn identify<'t>(
    basis: &'t Solution,
    character: impl Fn(Element<'t>) -> Complex64,
) -> Result<Row<'t>, CharacterError> {
    let values: Vec<_> = (0..basis.class_of.len())
        .map(|i| character(Element::new(i)))
        .collect();
    rows(basis)
        .find(|row| {
            values
                .iter()
                .enumerate()
                .all(|(i, &z)| (row.character(Element::new(i)) - z).norm() <= TOLERANCE)
        })
        .ok_or(CharacterError::Unresolved {
            reason: "no matching irreducible character",
        })
}

fn decompose<'t>(
    basis: &'t Solution,
    dimension: usize,
    character: impl Fn(Element<'t>) -> Complex64,
) -> Result<Content<'t>, CharacterError> {
    let values: Vec<_> = (0..basis.class_of.len())
        .map(|i| character(Element::new(i)))
        .collect();
    let mut terms = Vec::new();
    for row in rows(basis) {
        let value = values
            .iter()
            .enumerate()
            .map(|(i, z)| row.character(Element::new(i)).conj() * z)
            .sum::<Complex64>()
            / values.len() as f64;
        let n = value.re.round() as usize;
        if n > dimension || !value.is_finite() || (value - n as f64).norm() > TOLERANCE {
            return Err(CharacterError::InvalidMultiplicity { value });
        }
        if n > 0 {
            terms.push((row, n));
        }
    }
    let result = Content { dimension, terms };
    if result
        .terms
        .iter()
        .map(|(r, n)| r.dimension() * n)
        .sum::<usize>()
        != dimension
        || !values
            .iter()
            .enumerate()
            .all(|(i, &z)| (result.character(Element::new(i)) - z).norm() <= TOLERANCE)
    {
        return Err(CharacterError::Unresolved {
            reason: "multiplicities do not reconstruct all characters",
        });
    }
    Ok(result)
}

impl Data {
    // A closed subset inherits associativity from the validated source; no raw tables enter here.
    fn subgroup(
        members: &[usize],
        identity: usize,
        local: &[Option<usize>],
        product: impl Fn(usize, usize) -> usize,
    ) -> Result<Self, CharacterError> {
        let identity = local[identity].ok_or(CharacterError::MissingIdentity)?;
        let products = members
            .iter()
            .map(|&left| {
                members
                    .iter()
                    .map(|&right| {
                        local[product(left, right)].ok_or(CharacterError::NotClosed { left, right })
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let inverses = products
            .iter()
            .enumerate()
            .map(|(x, row)| {
                row.iter()
                    .enumerate()
                    .position(|(y, &xy)| xy == identity && products[y][x] == identity)
                    .ok_or(CharacterError::Unresolved {
                        reason: "missing two-sided inverse",
                    })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let solution = solver::solve(&products, identity, &inverses)?;
        let trivial = identify(&solution, |_| Complex64::ONE)?.index;
        Ok(Self {
            identity,
            products,
            inverses,
            solution,
            trivial,
            coreps: None,
        })
    }
}

// Called only by the scoped adapters of the validated operation, spin and Γ quotients.
pub(crate) fn open<E: Copy, T>(
    elements: impl ExactSizeIterator<Item = E>,
    identity: usize,
    kind: impl Fn(E) -> OperationKind,
    product: impl Fn(E, E) -> usize,
    run: impl for<'t> FnOnce(Table<'t, E>) -> Result<T, CharacterError>,
) -> Result<T, CharacterError> {
    let order = elements.len();
    if order > MAX_ORDER {
        return Err(CharacterError::TooLarge {
            order,
            limit: MAX_ORDER,
        });
    }
    let all: Vec<_> = elements.collect();
    let grades: Vec<_> = all.iter().copied().map(kind).collect();
    let product = |i: usize, j: usize| product(all[i], all[j]);
    let mut local = vec![None; order];
    let mut members = Vec::new();
    for (i, grade) in grades.iter().enumerate() {
        if grade.is_unitary() {
            local[i] = Some(members.len());
            members.push(i);
        }
    }
    if members.len() != order {
        for left in 0..order {
            for right in 0..order {
                if grades[product(left, right)] != grades[left].compose(grades[right]) {
                    return Err(CharacterError::InvalidGrading { left, right });
                }
            }
        }
    }
    let mut data = Data::subgroup(&members, identity, &local, product)?;
    if members.len() != order {
        data.coreps = Some(corep::classify(
            &data.solution,
            identity,
            &members,
            &local,
            product,
        )?);
    }
    let source: Vec<_> = members.iter().map(|&x| all[x]).collect();
    run(Table {
        data: &data,
        source: &source,
        brand: PhantomData,
    })
}
