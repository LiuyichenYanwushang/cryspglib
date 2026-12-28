//! Single-valued projective characters for the little group of a rational
//! input-cell wave vector. Cell translations act by `exp(+2πi k·q)`.
//! Centering translations inside this cell remain distinct. These rows do not
//! assert a database label, a primitive-cell sector, or a spinor lift.
//!
//! The finite extension includes all powers of the multipliers, with primed
//! elements acting by complex conjugation. Its order must not exceed 768;
//! linear element orders must divide 24. Only exact certificates are returned.
//! A section can represent the identity by a nonzero cell translation. In that
//! case its character includes that phase rather than just the dimension.
//!
//! ```
//! use cryspglib::{SymmetryOps, ValidatedMagneticOperationSet};
//! use cryspglib::characters::{WignerType, bloch::WaveVector};
//! let ops = SymmetryOps::from_magnetic_database(3)?;
//! let group = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
//! let z = WaveVector::new([0,0,1], 2)?;
//! group.with_scope(|g| g.with_bloch_characters(z, |t| {
//!     let c = t.corepresentations().unwrap().next().unwrap();
//!     assert_eq!(c.kind(), WignerType::B);
//!     assert_eq!(c.dimension(), 2);
//!     Ok(())
//! }))?;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ```compile_fail
//! use cryspglib::characters::bloch::{Row, Linear};
//! fn wrong<'a, 'b>(r: Row<'a>, x: Linear<'b>) { let _ = r.character(x); }
//! ```

use super::{Brand, CharacterError, MAX_ORDER, WignerType};
use crate::OperationKind;
use crate::exact::{ExactComplex, ExactError, Phase};
use crate::mathfunc::Mat3I;
use std::marker::PhantomData;

/// Character of the three **integer** input-cell translations, modulo the
/// reciprocal cell. Never use the reduced phases for a fractional translation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct WaveVector([Phase; 3]);

impl WaveVector {
    pub const GAMMA: Self = Self([Phase::ONE; 3]);

    pub const fn from_phases(phases: [Phase; 3]) -> Self {
        Self(phases)
    }

    pub fn new([x, y, z]: [i128; 3], denominator: i128) -> Result<Self, ExactError> {
        Ok(Self([
            Phase::from_turns(x, denominator)?,
            Phase::from_turns(y, denominator)?,
            Phase::from_turns(z, denominator)?,
        ]))
    }

    pub const fn phases(self) -> [Phase; 3] {
        self.0
    }

    pub fn translation_phase(self, shift: [i64; 3]) -> Result<Phase, ExactError> {
        let mut value = Phase::ONE;
        for (axis, q) in self.0.into_iter().zip(shift) {
            if q != 0 && axis != Phase::ONE {
                value = value.checked_mul(axis.pow(i128::from(q)))?;
            }
        }
        Ok(value)
    }

    /// `Wᵀ k = ε k (mod Z³)`, where only conjugate-linear operations have ε = −1.
    fn fixes(self, rotation: Mat3I, kind: OperationKind) -> Result<bool, ExactError> {
        for (j, phase) in self.0.into_iter().enumerate() {
            let image = self.translation_phase(rotation.map(|row| i64::from(row[j])))?;
            if image
                != if kind.is_unitary() {
                    phase
                } else {
                    phase.conjugate()
                }
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl From<crate::mesh::Momentum> for WaveVector {
    fn from(k: crate::mesh::Momentum) -> Self {
        Self(k.fractions().map(|(n, d)| {
            Phase::from_turns(i128::from(n), i128::from(d)).expect("positive mesh dimensions")
        }))
    }
}

/// An element of this little group, possibly antiunitary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Element<'k> {
    index: usize,
    brand: Brand<'k>,
}

/// A linear column, issued only after checking grade and membership.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Linear<'k> {
    element: Element<'k>,
    column: usize,
}

impl<'k> Linear<'k> {
    pub fn element(self) -> Element<'k> {
        self.element
    }
}

/// The product of the chosen representatives: `s(g)s(h) = T(q)s(gh)`
/// up to the geometric residual of the source certificate.
#[derive(Clone, Copy, Debug)]
pub struct Product<'k> {
    rep: Element<'k>,
    shift: [i64; 3],
    factor: Phase,
}

impl<'k> Product<'k> {
    pub fn rep(self) -> Element<'k> {
        self.rep
    }
    pub fn cell_shift(self) -> [i64; 3] {
        self.shift
    }
    pub fn factor(self) -> Phase {
        self.factor
    }
}

/// One irreducible projective character of the linear little group.
/// Its tensor square need not have the same multiplier, so this is not
/// an ordinary [`super::Row`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Row<'k> {
    dimension: usize,
    values: &'k [ExactComplex],
    brand: Brand<'k>,
}

impl<'k> Row<'k> {
    pub fn dimension(self) -> usize {
        self.dimension
    }

    /// Trace of the chosen representative, including its Bloch phase.
    /// ```compile_fail,E0308
    /// use cryspglib::characters::bloch::{Row, Element};
    /// fn wrong<'k>(row: Row<'k>, x: Element<'k>) { let _ = row.character(x); }
    /// ```
    pub fn character(self, x: Linear<'k>) -> ExactComplex {
        self.values[x.column]
    }
}

/// An irreducible semilinear orbit. There is no trace on a primed operation.
#[derive(Debug, Clone, Copy)]
pub struct Corepresentation<'k> {
    kind: WignerType,
    first: Row<'k>,
    second: Option<Row<'k>>,
}

impl<'k> Corepresentation<'k> {
    pub fn kind(self) -> WignerType {
        self.kind
    }
    pub fn dimension(self) -> usize {
        self.first.dimension + self.second.map_or(0, |row| row.dimension)
    }

    /// Linear constituents with repetition: one for A, two equal for B, two distinct for C.
    pub fn restriction(self) -> impl Iterator<Item = Row<'k>> {
        std::iter::once(self.first).chain(self.second)
    }

    pub fn character(self, x: Linear<'k>) -> Result<ExactComplex, ExactError> {
        self.restriction()
            .try_fold(ExactComplex::ZERO, |sum, r| sum.checked_add(r.character(x)))
    }
}

struct Action<E> {
    source: E,
    source_index: usize,
    rotation: Mat3I,
    kind: OperationKind,
    column: Option<usize>,
}

struct Entry {
    rep: usize,
    shift: [i64; 3],
    exponent: usize,
}

struct Orbit {
    kind: WignerType,
    first: usize,
    second: Option<usize>,
}

struct Sector {
    values: Vec<(usize, Vec<ExactComplex>)>,
    orbits: Option<Vec<Orbit>>,
}

/// Exact single-valued little-group data in the input section. `E` belongs to
/// the original magnetic or spin group, not this opening of the little group.
#[derive(Clone, Copy)]
pub struct Table<'k, E> {
    wave_vector: WaveVector,
    actions: &'k [Action<E>],
    entries: &'k [Vec<Entry>],
    identity: usize,
    period: usize,
    sector: &'k Sector,
    brand: Brand<'k>,
}

impl<'k, E: Copy> Table<'k, E> {
    pub fn wave_vector(self) -> WaveVector {
        self.wave_vector
    }
    pub fn order(self) -> usize {
        self.actions.len()
    }
    /// Order of the cyclic group generated by the actual multipliers.
    pub fn period(self) -> usize {
        self.period
    }
    fn at(self, index: usize) -> Element<'k> {
        Element {
            index,
            brand: self.brand,
        }
    }
    pub fn identity(self) -> Element<'k> {
        self.at(self.identity)
    }
    pub fn elements(self) -> impl ExactSizeIterator<Item = Element<'k>> + DoubleEndedIterator {
        (0..self.order()).map(move |index| self.at(index))
    }
    pub fn source(self, x: Element<'k>) -> E {
        self.actions[x.index].source
    }
    pub fn element(self, source: E) -> Option<Element<'k>>
    where
        E: Eq,
    {
        self.actions
            .iter()
            .position(|a| a.source == source)
            .map(|index| self.at(index))
    }
    pub fn kind(self, x: Element<'k>) -> OperationKind {
        self.actions[x.index].kind
    }
    pub fn linear(self, x: Element<'k>) -> Option<Linear<'k>> {
        self.actions[x.index]
            .column
            .map(|column| Linear { element: x, column })
    }
    pub fn columns(self) -> impl DoubleEndedIterator<Item = Linear<'k>> {
        self.elements().filter_map(move |x| self.linear(x))
    }
    pub fn product(self, left: Element<'k>, right: Element<'k>) -> Product<'k> {
        let item = &self.entries[left.index][right.index];
        Product {
            rep: self.at(item.rep),
            shift: item.shift,
            factor: Phase::from_turns(item.exponent as i128, self.period as i128)
                .expect("nonzero period"),
        }
    }
    fn row(self, i: usize) -> Row<'k> {
        let (dimension, values) = &self.sector.values[i];
        Row {
            dimension: *dimension,
            values,
            brand: self.brand,
        }
    }
    pub fn rows(self) -> impl ExactSizeIterator<Item = Row<'k>> + DoubleEndedIterator {
        (0..self.sector.values.len()).map(move |i| self.row(i))
    }
    /// Absent if the little group has no antiunitary element, even if the parent does.
    pub fn corepresentations(
        self,
    ) -> Option<impl ExactSizeIterator<Item = Corepresentation<'k>> + DoubleEndedIterator> {
        Some(
            self.sector
                .orbits
                .as_ref()?
                .iter()
                .map(move |orbit| Corepresentation {
                    kind: orbit.kind,
                    first: self.row(orbit.first),
                    second: orbit.second.map(|r| self.row(r)),
                }),
        )
    }
}

const INVALID: CharacterError = CharacterError::Unresolved {
    reason: "inconsistent projective character sector",
};

pub(crate) fn open<E: Copy, T>(
    wave_vector: WaveVector,
    source: impl ExactSizeIterator<Item = E>,
    identity: usize,
    action: impl Fn(E) -> (Mat3I, OperationKind),
    product: impl Fn(E, E) -> (usize, [i64; 3]),
    run: impl for<'k> FnOnce(Table<'k, E>) -> Result<T, CharacterError>,
) -> Result<T, CharacterError> {
    let mut actions = Vec::new();
    let mut local = vec![None; source.len()];
    let mut linear = 0;
    for (i, x) in source.enumerate() {
        let (rotation, kind) = action(x);
        if wave_vector.fixes(rotation, kind)? {
            local[i] = Some(actions.len());
            let column = kind.is_unitary().then(|| {
                let c = linear;
                linear += 1;
                c
            });
            actions.push(Action {
                source: x,
                source_index: i,
                rotation,
                kind,
                column,
            });
        }
    }
    let identity = local[identity].ok_or(CharacterError::MissingIdentity)?;
    let n = actions.len();
    if n > MAX_ORDER {
        return Err(CharacterError::TooLarge {
            order: n,
            limit: MAX_ORDER,
        });
    }
    let mut entries = Vec::with_capacity(n);
    let mut step = 24;
    for x in &actions {
        let mut row = Vec::with_capacity(n);
        for y in &actions {
            let (left, right) = (x.source_index, y.source_index);
            let (original, shift) = product(x.source, y.source);
            let rep = local[original].ok_or(CharacterError::NotClosed { left, right })?;
            let (num, den) = wave_vector.translation_phase(shift)?.turns();
            if !24u128.is_multiple_of(den) {
                return Err(CharacterError::UnsupportedMultiplier {
                    left,
                    right,
                    order: den,
                });
            }
            let exponent = (num * (24 / den)) as usize;
            step = crate::exact::gcd(step as u128, exponent as u128) as usize;
            row.push(Entry {
                rep,
                shift,
                exponent,
            });
        }
        entries.push(row);
    }
    let period = 24 / step;
    let order = n * period;
    if order > MAX_ORDER {
        return Err(CharacterError::TooLarge {
            order,
            limit: MAX_ORDER,
        });
    }
    for x in entries.iter_mut().flatten() {
        x.exponent /= step;
    }
    verify_shifts(&actions, &entries)?;
    // If the identity representative is T(t), its lift needs the compensating phase −k·t.
    let e = (period - entries[identity][identity].exponent) % period;
    let z = ((e + 1) % period) * n + identity;
    let sector = super::open(
        0..order,
        e * n + identity,
        |i| actions[i % n].kind,
        |i, j| {
            let (x, y) = (i % n, j % n);
            let b = if actions[x].kind.is_unitary() {
                j / n
            } else {
                period - j / n
            };
            let op = &entries[x][y];
            ((i / n + b + op.exponent) % period) * n + op.rep
        },
        |table| select_sector(table, z, n, linear, period),
    )?;
    run(Table {
        wave_vector,
        actions: &actions,
        entries: &entries,
        identity,
        period,
        sector: &sector,
        brand: PhantomData,
    })
}

// Discrete associativity of representatives alone does not imply this integer cocycle.
fn verify_shifts<E>(actions: &[Action<E>], table: &[Vec<Entry>]) -> Result<(), CharacterError> {
    // If the cocycle holds for left factors a and b, associativity and W(ab)=W(a)W(b) imply it for ab.
    let mut proved = vec![false; table.len()];
    let mut pending = Vec::new();
    for (x, row) in table.iter().enumerate() {
        if proved[x] {
            continue;
        }
        for (y, xy) in row.iter().enumerate() {
            for (z, yz) in table[y].iter().enumerate() {
                let lhs = &table[xy.rep][z];
                let rhs = &row[yz.rep];
                for (i, r) in actions[x].rotation.iter().enumerate() {
                    let shift: i128 = r
                        .iter()
                        .zip(yz.shift)
                        .map(|(&a, b)| i128::from(a) * i128::from(b))
                        .sum();
                    if i128::from(xy.shift[i]) + i128::from(lhs.shift[i])
                        != shift + i128::from(rhs.shift[i])
                    {
                        return Err(CharacterError::InvalidCellShift {
                            left: actions[x].source_index,
                            middle: actions[y].source_index,
                            right: actions[z].source_index,
                        });
                    }
                }
            }
        }
        pending.push(x);
        proved[x] = true;
        while let Some(a) = pending.pop() {
            for (b, ab) in table[a].iter().enumerate() {
                if proved[b] {
                    for product in [ab.rep, table[b][a].rep] {
                        if !proved[product] {
                            proved[product] = true;
                            pending.push(product);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

// A character of the extension descends to this multiplier exactly when z acts by exp(2πi/period).
fn select_sector(
    table: super::Table<'_, usize>,
    z: usize,
    n: usize,
    linear: usize,
    period: usize,
) -> Result<Sector, CharacterError> {
    let exact = table.exact()?;
    let generator = table.element(z).ok_or(INVALID)?;
    let root = Phase::from_turns(1, period as i128)?
        .exact_value()
        .ok_or(INVALID)?;
    let mut ids = vec![None; table.rows().len()];
    let mut values = Vec::new();
    for row in table.rows() {
        if exact.character(row, generator) != root.checked_scale(row.dimension() as i64)? {
            continue;
        }
        let chars = table
            .elements()
            .take_while(|&x| table.source(x) < n)
            .map(|x| exact.character(row, x))
            .collect::<Vec<_>>();
        if chars.len() != linear {
            return Err(INVALID);
        }
        ids[row.index()] = Some(values.len());
        values.push((row.dimension(), chars));
    }
    if values.iter().map(|(d, _)| d * d).sum::<usize>() != linear {
        return Err(INVALID);
    }
    let mut orbits = None;
    if let Some(coreps) = table.corepresentations() {
        let mut selected = Vec::new();
        for rep in coreps {
            let down = rep.restriction();
            let mut constituents = down
                .terms()
                .iter()
                .flat_map(|(r, m)| std::iter::repeat_n(ids[r.index()], *m));
            let first = constituents.next().ok_or(INVALID)?;
            let second = constituents.next();
            if second.is_some_and(|s| s.is_some() != first.is_some()) {
                return Err(INVALID);
            }
            if let Some(i) = first {
                selected.push(Orbit {
                    kind: rep.kind(),
                    first: i,
                    second: second.flatten(),
                });
            }
        }
        orbits = Some(selected);
    }
    Ok(Sector { values, orbits })
}
