//! Exact double-valued characters at a stored arm in its data-Hall setting.
//! The columns retain centering copies. A product carries both a cell shift
//! and the sign of the pinned lift. These are not magnetic corepresentations
//! or full-star matrices.
//!
//! ```
//! use cryspglib::{SpaceGroupNumber, exact::ExactComplex, irrep::LabelConvention::Cdml};
//! let point = SpaceGroupNumber::new(23).unwrap().catalog(Cdml).point("W")?;
//! let id = point.irrep("W5")?.id();
//! let table = point.spinor_table()?;
//! let chi = table.with_scope(|t| {
//!     let center = t.columns().find(|x| x.operation().translation_numerator() == [6; 3]).unwrap();
//!     t.row(id).unwrap().character(center)
//! });
//! assert_eq!(chi, ExactComplex::I.checked_scale(-2)?);
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```

use std::marker::PhantomData;

use super::CatalogPoint;
use super::query::data_hall_number;
use super::types::{IrrepId, IrrepKind, IrrepRecord, IrrepSourceIdentity, KVector};
use super::wigner::{ExactSeitzError, ExactSeitzOp, LiftRelation, reduce_exact_seitz};
use crate::database::{DatabaseOperation, TRANSLATION_DENOMINATOR as D};
use crate::exact::{ExactComplex, ExactError, Phase, Surd};
use crate::mathfunc::{
    Mat3I, mat_get_determinant_i3, mat_multiply_matrix_vector_i3, mat_transpose_matrix_i3,
};
use crate::{HallNumber, SpaceGroupNumber};

const ID: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const _: () = assert!(D == super::wigner::EXACT_SEITZ_TRANSLATION_DENOMINATOR);
type Matrix = [[ExactComplex; 2]; 2];
type Brand<'t> = PhantomData<fn(&'t ()) -> &'t ()>;

#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum SpinorError {
    #[error("no visible spinor records at {0:?}")]
    NoSpinors(KVector),
    #[error("{id:?}: invalid spinor row: {reason}")]
    InvalidRow { id: IrrepId, reason: &'static str },
    #[error("Hall {hall}, column {index}: inconsistent Seitz representative or SU(2) lift")]
    InvalidOperation { hall: HallNumber, index: usize },
    #[error("inconsistent double-valued little group: {0}")]
    InvalidTable(&'static str),
    #[error(transparent)]
    Geometry(#[from] ExactSeitzError),
    #[error(transparent)]
    Arithmetic(#[from] ExactError),
}

#[derive(Debug, PartialEq, Eq)]
struct Representative {
    operation: DatabaseOperation<HallNumber>,
    hall_index: usize,
    matrix: Matrix,
    class: usize,
    offset: Phase,
}

#[derive(Debug)]
struct Character {
    record: &'static IrrepRecord,
    values: Vec<ExactComplex>,
}

#[derive(Debug)]
struct Entry {
    target: usize,
    shift: [i32; 3],
    central: LiftRelation,
    factor: Phase,
}

/// One certified spinor sector. The sum of the squared dimensions counts
/// distinct rotations, not all the conventional-cell columns.
#[derive(Debug)]
pub struct SpinorTable {
    group: SpaceGroupNumber,
    hall: HallNumber,
    k: KVector,
    frame: [[Surd; 3]; 3],
    columns: Vec<Representative>,
    products: Vec<Entry>,
    rows: Vec<Character>,
}

/// A fresh opening of one exact table.
#[derive(Debug, Clone, Copy)]
pub struct Scope<'t> {
    table: &'t SpinorTable,
    brand: Brand<'t>,
}

/// A canonical Hall representative and its particular lift, tied to this opening.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Column<'t> {
    index: usize,
    data: &'t Representative,
    brand: Brand<'t>,
}

/// A named spinor character in the same gauge as the columns.
#[derive(Debug, Clone, Copy)]
pub struct Row<'t> {
    data: &'t Character,
    brand: Brand<'t>,
}

/// Unwrapped product of two lifted representatives, reduced once to this table.
#[derive(Debug, Clone, Copy)]
pub struct Product<'t> {
    rep: Column<'t>,
    entry: &'t Entry,
}

impl CatalogPoint {
    /// Certify the complete visible spinor block, without substituting hidden
    /// CDML records when the label convention does not expose spinors.
    pub fn spinor_table(self) -> Result<SpinorTable, SpinorError> {
        let k = self.k_vector();
        let mut records = self
            .records()
            .filter(|r| matches!(r.kind(), IrrepKind::Spinor(_)))
            .peekable();
        let first = records.peek().ok_or(SpinorError::NoSpinors(k))?;
        let group = SpaceGroupNumber::new(first.sg)
            .ok_or(SpinorError::InvalidTable("invalid space-group number"))?;
        let hall = data_hall_number(group).ok_or(SpinorError::InvalidTable("missing data Hall"))?;
        if k.denominator <= 0 {
            return Err(SpinorError::InvalidTable("invalid wave vector"));
        }
        let frame = spin_frame(group)?;
        let (columns, bases) = representatives(group, hall, k, &frame)?;
        let products = products(&columns, k)?;
        let algebra = co_group(&columns, &products, &bases)?;
        let mut rows: Vec<Character> = Vec::new();
        for record in records {
            let row = decode_row(record, group, k, &columns)?;
            verify_row(&row, &columns, &bases, &algebra)?;
            for previous in &rows {
                if previous.record.source_identity() == record.source_identity()
                    || inner(&row, previous, &bases)? != ExactComplex::ZERO
                {
                    return Err(SpinorError::InvalidRow {
                        id: record.id(),
                        reason: "duplicate source or nonorthogonal rows",
                    });
                }
            }
            rows.push(row);
        }
        let dimension_sum: usize = rows.iter().map(|r| usize::from(r.record.dim).pow(2)).sum();
        if dimension_sum != bases.len() || regular_weight(&algebra) != bases.len() * rows.len() {
            return Err(SpinorError::InvalidTable(
                "incomplete twisted character basis",
            ));
        }
        Ok(SpinorTable {
            group,
            hall,
            k,
            frame,
            columns,
            products,
            rows,
        })
    }
}

impl SpinorTable {
    pub fn group(&self) -> SpaceGroupNumber {
        self.group
    }

    pub fn hall(&self) -> HallNumber {
        self.hall
    }

    /// Stored reciprocal coordinates, not reduced component by component.
    pub fn k_vector(&self) -> KVector {
        self.k
    }

    /// One fractional-to-spin Cartesian frame B witnessing
    /// `U σ(Bv) U† = σ(det(W) B Wv)`. Not a metric for an input crystal.
    pub fn spin_frame(&self) -> [[Surd; 3]; 3] {
        self.frame
    }

    /// Each call issues distinct, non-escaping column and row identities.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::spinor::SpinorTable;
    /// fn mix(a: &SpinorTable, b: &SpinorTable) {
    ///     a.with_scope(|s| b.with_scope(|t| s.rows().next().unwrap().character(t.identity())));
    /// }
    /// ```
    pub fn with_scope<T>(&self, run: impl for<'t> FnOnce(Scope<'t>) -> T) -> T {
        run(Scope {
            table: self,
            brand: PhantomData,
        })
    }
}

impl<'t> Scope<'t> {
    fn at(self, index: usize) -> Column<'t> {
        Column {
            index,
            data: &self.table.columns[index],
            brand: self.brand,
        }
    }

    pub fn identity(self) -> Column<'t> {
        self.at(0)
    }

    pub fn columns(self) -> impl ExactSizeIterator<Item = Column<'t>> + DoubleEndedIterator {
        (0..self.table.columns.len()).map(move |i| self.at(i))
    }

    pub fn rows(self) -> impl ExactSizeIterator<Item = Row<'t>> + DoubleEndedIterator {
        self.table.rows.iter().map(move |data| Row {
            data,
            brand: self.brand,
        })
    }

    /// Match by global database identity, not a label or local ordinal.
    pub fn row(self, id: IrrepId) -> Option<Row<'t>> {
        self.rows().find(|r| r.irrep().id() == id)
    }

    /// Compose in matrix order: `left` acts after `right`.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::spinor::{Scope, Column};
    /// fn wrong<'a, 'b>(t: Scope<'a>, x: Column<'b>) { t.product(t.identity(), x); }
    /// ```
    pub fn product(self, left: Column<'t>, right: Column<'t>) -> Product<'t> {
        let entry = &self.table.products[left.index * self.table.columns.len() + right.index];
        Product {
            rep: self.at(entry.target),
            entry,
        }
    }
}

impl Column<'_> {
    /// Position in the selected-arm row.
    pub fn index(self) -> usize {
        self.index
    }

    /// Position in the complete data-Hall table, before little-group selection.
    pub fn hall_index(self) -> usize {
        self.data.hall_index
    }

    pub fn operation(self) -> DatabaseOperation<HallNumber> {
        self.data.operation
    }

    /// Coefficients of `U = q₀ I + i(q₁ σx + q₂ σy + q₃ σz)`.
    pub fn pauli(self) -> [Surd; 4] {
        let [a, b] = self.data.matrix[0];
        [a.re, b.im, b.re, a.im]
    }

    /// Spin-½ lift, not a realization of a named irrep.
    pub fn matrix(self) -> [[ExactComplex; 2]; 2] {
        self.data.matrix
    }
}

impl<'t> Row<'t> {
    /// Original record with its global ID and pinned raw source ordinal.
    pub fn irrep(self) -> &'static IrrepRecord {
        self.data.record
    }

    pub fn dimension(self) -> usize {
        self.irrep().dim.into()
    }

    /// Trace of the chosen representative, including its translation.
    pub fn character(self, column: Column<'t>) -> ExactComplex {
        self.data.values[column.index]
    }
}

impl<'t> Product<'t> {
    pub fn rep(self) -> Column<'t> {
        self.rep
    }

    /// Integer L such that `t_left + W_left t_right = L + t_rep`.
    pub fn cell_shift(self) -> [i32; 3] {
        self.entry.shift
    }

    /// `Same` for `U_left U_right = U_rep`, `EBar` for its negative.
    pub fn central(self) -> LiftRelation {
        self.entry.central
    }

    /// Combined multiplier `±exp(+2πi k·L)` on the selected spinor sector.
    pub fn factor(self) -> Phase {
        self.entry.factor
    }
}

// The generator serialized ten significant digits. Match those bits, never nearest radicals.
fn coefficient(x: f64) -> Option<Surd> {
    let y = match x.abs() {
        0.0 => return (x.to_bits() == 0).then_some(Surd::ZERO),
        0.5 => Surd::new([1, 0, 0, 0], 2).ok()?,
        1.0 => Surd::ONE,
        2.0 => Surd::from_integer(2),
        3.0 => Surd::from_integer(3),
        4.0 => Surd::from_integer(4),
        v => match v.to_bits() {
            0x3fe6_a09e_6681_151e => Surd::new([0, 1, 0, 0], 2).ok()?,
            0x3feb_b67a_e85a_702f => Surd::new([0, 0, 1, 0], 2).ok()?,
            0x3ff6_a09e_6665_983e => Surd::SQRT_2,
            0x3ffb_b67a_e875_ed0f => Surd::SQRT_3,
            _ => return None,
        },
    };
    if x.is_sign_negative() {
        y.checked_neg().ok()
    } else {
        Some(y)
    }
}

fn translation_matches(x: f64, numerator: i32) -> bool {
    let expected: f64 = match numerator {
        0 => 0.0,
        2 => 0.1666666667,
        3 => 0.25,
        4 => 0.3333333333,
        6 => 0.5,
        8 => 0.6666666667,
        9 => 0.75,
        10 => 0.8333333333,
        _ => return false,
    };
    x.to_bits() == expected.to_bits()
}

fn spin_frame(group: SpaceGroupNumber) -> Result<[[Surd; 3]; 3], ExactError> {
    if (143..=194).contains(&group.get()) {
        // The pinned trigonal and hexagonal lifts use (y, x, −z) after hexagonal orthogonalization.
        Ok([
            [Surd::ZERO, Surd::new([0, 0, 1, 0], 2)?, Surd::ZERO],
            [Surd::ONE, Surd::new([-1, 0, 0, 0], 2)?, Surd::ZERO],
            [Surd::ZERO, Surd::ZERO, Surd::from_integer(-1)],
        ])
    } else {
        Ok(ID.map(|r| r.map(|n| Surd::from_integer(n.into()))))
    }
}

fn matrix([a, b, c, d]: [Surd; 4]) -> Result<Matrix, ExactError> {
    Ok([
        [ExactComplex::new(a, d), ExactComplex::new(c, b)],
        [
            ExactComplex::new(c.checked_neg()?, b),
            ExactComplex::new(a, d.checked_neg()?),
        ],
    ])
}

fn multiply(a: &Matrix, b: &Matrix) -> Result<Matrix, ExactError> {
    let mut out = [[ExactComplex::ZERO; 2]; 2];
    for (r, [x, y]) in out.iter_mut().zip(a) {
        for (j, value) in r.iter_mut().enumerate() {
            *value = x
                .checked_mul(b[0][j])?
                .checked_add(y.checked_mul(b[1][j])?)?;
        }
    }
    Ok(out)
}

fn axial(w: Mat3I, u: &Matrix, frame: &[[Surd; 3]; 3]) -> Result<bool, ExactError> {
    let sign = i64::from(mat_get_determinant_i3(&w));
    if sign.abs() != 1 {
        return Ok(false);
    }
    for j in 0..3 {
        let mut v = [Surd::ZERO; 4];
        let mut image = v;
        for (axis, row) in frame.iter().enumerate() {
            v[axis + 1] = row[j];
            for (&b, r) in row.iter().zip(w) {
                let term = b.checked_scale(sign * i64::from(r[j]))?;
                image[axis + 1] = image[axis + 1].checked_add(term)?;
            }
        }
        if multiply(u, &matrix(v)?)? != multiply(&matrix(image)?, u)? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn fixes(k: KVector, w: Mat3I, centers: &[[i32; 3]]) -> bool {
    let v = k.numerators.map(i32::from);
    let wt = mat_multiply_matrix_vector_i3(&mat_transpose_matrix_i3(&w), &v);
    let delta: [i32; 3] = std::array::from_fn(|i| wt[i] - v[i]);
    let den = i32::from(k.denominator);
    delta.iter().all(|x| x % den == 0)
        && centers
            .iter()
            .all(|t| delta.iter().zip(t).map(|(a, b)| a * b).sum::<i32>() % (D * den) == 0)
}

fn phase(k: KVector, shift: [i32; 3], denominator: i32) -> Result<Phase, ExactError> {
    let dot = k
        .numerators
        .iter()
        .zip(shift)
        .map(|(&a, b)| i128::from(a) * i128::from(b))
        .sum();
    Phase::from_turns(dot, i128::from(denominator) * i128::from(k.denominator))
}

fn representatives(
    group: SpaceGroupNumber,
    hall: HallNumber,
    k: KVector,
    frame: &[[Surd; 3]; 3],
) -> Result<(Vec<Representative>, Vec<usize>), SpinorError> {
    let (rotations, translations, lifts) = IrrepRecord::spin_ops_for_sg(group.get() as u8);
    let count = hall.operations().len();
    if (rotations.len(), translations.len(), lifts.len()) != (9 * count, 3 * count, 4 * count) {
        return Err(SpinorError::InvalidTable("misaligned Hall operations"));
    }
    let centers: Vec<_> = hall
        .operations()
        .filter(|x| x.rotation() == ID)
        .map(|x| x.translation_numerator())
        .collect();
    let mut columns: Vec<Representative> = Vec::new();
    let mut bases: Vec<usize> = Vec::new();
    for (index, operation) in hall.operations().enumerate() {
        let w = operation.rotation();
        if !fixes(k, w, &centers) {
            continue;
        }
        let invalid = SpinorError::InvalidOperation { hall, index };
        let t = operation.translation_numerator();
        if rotations[9 * index..9 * index + 9] != *w.as_flattened()
            || !translations[3 * index..3 * index + 3]
                .iter()
                .zip(t)
                .all(|(&x, n)| translation_matches(x, n))
        {
            return Err(invalid);
        }
        let mut q = [Surd::ZERO; 4];
        let mut norm = Surd::ZERO;
        for (value, &raw) in q.iter_mut().zip(&lifts[4 * index..]) {
            *value = coefficient(raw).ok_or(invalid)?;
            norm = norm.checked_add(value.checked_mul(*value)?)?;
        }
        let matrix = matrix(q)?;
        if norm != Surd::ONE || !axial(w, &matrix, frame)? {
            return Err(invalid);
        }
        if columns.is_empty() && (w != ID || t != [0; 3] || q[0] != Surd::ONE) {
            return Err(invalid);
        }
        let (class, offset) = match bases
            .iter()
            .position(|&i| columns[i].operation.rotation() == w)
        {
            None => {
                bases.push(columns.len());
                (bases.len() - 1, Phase::ONE)
            }
            Some(class) => {
                let base = &columns[bases[class]];
                let t0 = base.operation.translation_numerator();
                let delta = std::array::from_fn(|i| t[i] - t0[i]);
                if matrix != base.matrix || !centers.contains(&delta.map(|n| n.rem_euclid(D))) {
                    return Err(invalid);
                }
                (class, phase(k, delta, D)?)
            }
        };
        columns.push(Representative {
            operation,
            hall_index: index,
            matrix,
            class,
            offset,
        });
    }
    if columns.is_empty() || columns.len() != bases.len() * centers.len() {
        return Err(SpinorError::InvalidTable("incomplete centering copies"));
    }
    Ok((columns, bases))
}

fn products(columns: &[Representative], k: KVector) -> Result<Vec<Entry>, SpinorError> {
    let operations: Vec<_> = columns
        .iter()
        .map(|x| ExactSeitzOp {
            rot: x.operation.rotation(),
            translation_numerator: x.operation.translation_numerator(),
            timerev: false,
        })
        .collect();
    let mut entries = Vec::with_capacity(columns.len().pow(2));
    for (i, a) in operations.iter().enumerate() {
        for (j, b) in operations.iter().enumerate() {
            let raw = a.compose_raw(b)?;
            let reduced = reduce_exact_seitz(&raw, &operations)?;
            let target = reduced.op_index;
            let shift = reduced.lattice_shift;
            let mut factor = phase(k, shift, 1)?;
            let u = multiply(&columns[i].matrix, &columns[j].matrix)?;
            let v = &columns[target].matrix;
            let central = if u == *v {
                LiftRelation::Same
            } else {
                for (x, y) in u.as_flattened().iter().zip(v.as_flattened()) {
                    if *x != y.checked_neg()? {
                        return Err(SpinorError::InvalidTable("unrelated product lift"));
                    }
                }
                factor = factor.checked_mul(Phase::NEG_ONE)?;
                LiftRelation::EBar
            };
            entries.push(Entry {
                target,
                shift,
                central,
                factor,
            });
        }
    }
    Ok(entries)
}

#[derive(Clone, Copy)]
struct Term {
    target: usize,
    factor: ExactComplex,
}

fn exact(p: Phase) -> Result<ExactComplex, SpinorError> {
    p.exact_value()
        .ok_or(SpinorError::InvalidTable("phase outside the 24th roots"))
}

fn co_group(
    columns: &[Representative],
    products: &[Entry],
    bases: &[usize],
) -> Result<Vec<Vec<Term>>, SpinorError> {
    let mut algebra = Vec::with_capacity(bases.len());
    for &i in bases {
        let mut row = Vec::with_capacity(bases.len());
        for &j in bases {
            let e = &products[i * columns.len() + j];
            let rep = &columns[e.target];
            row.push(Term {
                target: rep.class,
                factor: exact(e.factor.checked_mul(rep.offset)?)?,
            });
        }
        algebra.push(row);
    }
    Ok(algebra)
}

// Each regular conjugacy class contributes |G| to the sum of its centralizer orders.
fn regular_weight(algebra: &[Vec<Term>]) -> usize {
    let mut weight = 0;
    'element: for (i, row) in algebra.iter().enumerate() {
        let mut centralizer = 0;
        for (j, xy) in row.iter().enumerate() {
            let yx = algebra[j][i];
            if xy.target == yx.target {
                if xy.factor != yx.factor {
                    continue 'element;
                }
                centralizer += 1;
            }
        }
        weight += centralizer;
    }
    weight
}

fn decode_row(
    record: &'static IrrepRecord,
    group: SpaceGroupNumber,
    k: KVector,
    columns: &[Representative],
) -> Result<Character, SpinorError> {
    let invalid = SpinorError::InvalidRow {
        id: record.id(),
        reason: "misaligned spinor source",
    };
    let IrrepSourceIdentity::Spin { sg, .. } = record.source_identity() else {
        return Err(invalid);
    };
    let n = columns.len();
    if record.table_record().is_none()
        || !record.spinor
        || sg != record.sg
        || usize::from(sg) != group.get()
        || record.k_vector() != k
        || record.dim == 0
        || record.spin_lg_char_count() != n
        || record.characters().len() != n
        || record.spin_character_imag().len() != n
        || !record
            .spin_lg_op_indices()
            .iter()
            .map(|&x| usize::from(x))
            .eq(columns.iter().map(|x| x.hall_index))
    {
        return Err(invalid);
    }
    let mut values = Vec::with_capacity(n);
    for (&re, &im) in record.characters().iter().zip(record.spin_character_imag()) {
        values.push(ExactComplex::new(
            coefficient(re).ok_or(invalid)?,
            coefficient(im).ok_or(invalid)?,
        ));
    }
    Ok(Character { record, values })
}

fn inner(a: &Character, b: &Character, bases: &[usize]) -> Result<ExactComplex, ExactError> {
    bases.iter().try_fold(ExactComplex::ZERO, |sum, &i| {
        sum.checked_add(a.values[i].checked_conj()?.checked_mul(b.values[i])?)
    })
}

fn verify_row(
    row: &Character,
    columns: &[Representative],
    bases: &[usize],
    algebra: &[Vec<Term>],
) -> Result<(), SpinorError> {
    let invalid = |reason| SpinorError::InvalidRow {
        id: row.record.id(),
        reason,
    };
    let d = i64::from(row.record.dim);
    let order = bases.len() as i64;
    if row.values[0] != ExactComplex::from_integer(d)
        || inner(row, row, bases)? != ExactComplex::from_integer(order)
    {
        return Err(invalid("wrong dimension or norm"));
    }
    let chi = |i: usize| row.values[bases[i]];
    for (op, &value) in columns.iter().zip(&row.values) {
        if value != exact(op.offset)?.checked_mul(chi(op.class))? {
            return Err(invalid("inconsistent centering phase"));
        }
    }
    // Trace cyclicity makes (d/|G|) Σ conj(χ(g)) u_g central; its square must equal itself.
    let mut square = vec![ExactComplex::ZERO; bases.len()];
    for (i, line) in algebra.iter().enumerate() {
        for (j, xy) in line.iter().enumerate() {
            let yx = algebra[j][i];
            if i < j
                && xy.factor.checked_mul(chi(xy.target))?
                    != yx.factor.checked_mul(chi(yx.target))?
            {
                return Err(invalid("not a twisted trace"));
            }
            let term = chi(i)
                .checked_mul(chi(j))?
                .checked_conj()?
                .checked_mul(xy.factor)?;
            square[xy.target] = square[xy.target].checked_add(term)?;
        }
    }
    for (i, coefficient) in square.into_iter().enumerate() {
        if coefficient.checked_scale(d)? != chi(i).checked_conj()?.checked_scale(order)? {
            return Err(invalid("non-idempotent twisted central projector"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::irrep::LabelConvention::Cdml;

    #[test]
    fn only_pinned_spellings_decode() {
        let tag = f64::from_bits(0x3fe6_a09e_6681_151e);
        assert_eq!(coefficient(tag), Surd::new([0, 1, 0, 0], 2).ok());
        for bad in [
            tag.next_up(),
            tag.next_down(),
            -0.0,
            f64::INFINITY,
            f64::NAN,
        ] {
            assert!(coefficient(bad).is_none());
        }
        assert!(translation_matches(0.3333333333, 4));
        assert!(!translation_matches(0.3333333333_f64.next_up(), 4));
        assert!(!translation_matches(0.3333333333, 8));
    }

    #[test]
    fn norm_preserving_sign_changes_are_not_a_certificate() {
        for (sg, label, column, reason) in [
            (23, "W5", 4, "inconsistent centering phase"),
            (89, "GM6", 1, "not a twisted trace"),
            (143, "GM4", 1, "non-idempotent twisted central projector"),
        ] {
            let group = SpaceGroupNumber::new(sg).unwrap();
            let record = group.catalog(Cdml).irrep(label).unwrap();
            let k = record.k_vector();
            let hall = data_hall_number(group).unwrap();
            let frame = spin_frame(group).unwrap();
            let (columns, bases) = representatives(group, hall, k, &frame).unwrap();
            let entries = products(&columns, k).unwrap();
            let algebra = co_group(&columns, &entries, &bases).unwrap();
            let mut row = decode_row(record, group, k, &columns).unwrap();
            verify_row(&row, &columns, &bases, &algebra).unwrap();
            row.values[column] = row.values[column].checked_neg().unwrap();
            assert_eq!(
                verify_row(&row, &columns, &bases, &algebra),
                Err(SpinorError::InvalidRow {
                    id: record.id(),
                    reason,
                })
            );
        }
    }
}
