use super::{
    Brand, CharacterError, Class, Content, Data, Element, Inclusion, Row, TOLERANCE, Table, rows,
};
use crate::exact::{ExactComplex, ExactError, Phase};
use num_complex::Complex64;

/// An exact complex character table over `Q(√2, √3, i)`. Its handles retain
/// the identity of the original table. No tolerance enters the final proof.
///
/// ```
/// use cryspglib::{SymmetryOps, ValidatedMagneticOperationSet, exact::ExactComplex};
/// let ops = SymmetryOps::from_database(2)?;
/// let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
/// set.with_scope(|s| s.with_characters(|t| {
///     let exact = t.exact()?;
///     let odd = t.rows().find(|r| *r != t.trivial()).unwrap();
///     let inversion = t.elements().find(|x| *x != t.identity()).unwrap();
///     assert_eq!(exact.character(odd, inversion), ExactComplex::from_integer(-1));
///     assert_eq!(exact.tensor(odd, odd)?.terms(), &[(t.trivial(), 1)]);
///     let regular = t.with_generated_subgroup([], |h, i| {
///         let child = h.exact()?;
///         let inc = i.exact(&exact, &child);
///         assert_eq!(inc.restrict(odd)?.terms(), &[(h.trivial(), 1)]);
///         inc.induce(h.trivial())
///     })?;
///     assert_eq!(exact.content_character(&regular, inversion)?, ExactComplex::ZERO);
///     Ok(())
/// }))?;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub struct ExactTable<'t> {
    data: &'t Data,
    values: Vec<Vec<ExactComplex>>,
    brand: Brand<'t>,
}

const INVALID: CharacterError = CharacterError::Unresolved {
    reason: "exact character certificate failed",
};

impl<'t, E: Copy> Table<'t, E> {
    /// Recover candidate eigenvalue multiplicities on cyclic subgroups, then
    /// prove the class equations, Gram matrix and any Wigner pairing exactly.
    /// Reject groups with element orders not dividing 24, even if some of their
    /// characters happen to be rational.
    pub fn exact(self) -> Result<ExactTable<'t>, CharacterError> {
        let mut values = vec![Vec::with_capacity(self.classes().len()); self.rows().len()];
        for class in self.classes() {
            let g = class.representative();
            let mut powers = vec![self.identity()];
            let mut x = g;
            while x != self.identity() {
                powers.push(x);
                x = self.product(x, g);
            }
            let n = powers.len();
            if !24usize.is_multiple_of(n) {
                return Err(CharacterError::UnsupportedOrder {
                    index: g.index(),
                    order: n,
                });
            }
            let roots: Vec<_> = (0..n)
                .map(|i| {
                    Phase::from_turns(i as i128, n as i128)?
                        .exact_value()
                        .ok_or(INVALID)
                })
                .collect::<Result<_, CharacterError>>()?;
            let approximations: Vec<_> = roots.iter().map(|z| z.to_complex()).collect();
            for row in self.rows() {
                let mut trace = ExactComplex::ZERO;
                let mut remaining = row.dimension();
                for (j, root) in roots.iter().enumerate() {
                    let m = powers
                        .iter()
                        .enumerate()
                        .map(|(k, &x)| row.character(x) * approximations[j * k % n].conj())
                        .sum::<Complex64>()
                        / n as f64;
                    let count = m.re.round() as usize;
                    if count > remaining || !m.is_finite() || (m - count as f64).norm() > TOLERANCE
                    {
                        return Err(CharacterError::InvalidMultiplicity { value: m });
                    }
                    if count != 0 {
                        remaining -= count;
                        trace = trace.checked_add(root.checked_scale(count as i64)?)?;
                    }
                }
                if remaining != 0 || (trace.to_complex() - row.on_class(class)).norm() > TOLERANCE {
                    return Err(INVALID);
                }
                values[row.index()].push(trace);
            }
        }
        let result = ExactTable {
            data: self.data,
            values,
            brand: self.brand,
        };
        result.verify()?;
        Ok(result)
    }
}

impl<'t> ExactTable<'t> {
    pub fn character(&self, row: Row<'t>, element: Element<'t>) -> ExactComplex {
        self.values[row.index][self.data.solution.class_of[element.index]]
    }

    pub fn on_class(&self, row: Row<'t>, class: Class<'t>) -> ExactComplex {
        self.values[row.index][class.index]
    }

    /// Evaluate the given multiplicities on a linear element of this table.
    /// ```compile_fail
    /// use cryspglib::characters::{Content, Element, ExactTable};
    /// fn wrong<'t, 'u>(table: &ExactTable<'t>, content: &Content<'u>, x: Element<'t>) {
    ///     let _ = table.content_character(content, x);
    /// }
    /// ```
    pub fn content_character(
        &self,
        content: &Content<'t>,
        element: Element<'t>,
    ) -> Result<ExactComplex, CharacterError> {
        let mut sum = ExactComplex::ZERO;
        for &(row, n) in content.terms() {
            sum = sum.checked_add(self.character(row, element).checked_scale(n as i64)?)?;
        }
        Ok(sum)
    }

    /// Identify the dual by exact conjugation on every class.
    pub fn dual(&self, row: Row<'t>) -> Result<Row<'t>, CharacterError> {
        let conjugate = self.values[row.index]
            .iter()
            .map(|z| z.checked_conj())
            .collect::<Result<Vec<_>, _>>()?;
        rows(&self.data.solution)
            .find(|other| self.values[other.index] == conjugate)
            .ok_or(INVALID)
    }

    /// Tensor-product multiplicities by exact class sums, with no rounding to integers.
    pub fn tensor(&self, left: Row<'t>, right: Row<'t>) -> Result<Content<'t>, CharacterError> {
        self.decompose(left.dimension() * right.dimension(), |x| {
            self.character(left, x)
                .checked_mul(self.character(right, x))
        })
    }

    fn decompose(
        &self,
        dimension: usize,
        character: impl Fn(Element<'t>) -> Result<ExactComplex, ExactError>,
    ) -> Result<Content<'t>, CharacterError> {
        let classes = &self.data.solution.classes;
        let values = classes
            .iter()
            .map(|class| character(Element::new(class[0])))
            .collect::<Result<Vec<_>, _>>()?;
        if values[0] != ExactComplex::from_integer(dimension as i64) {
            return Err(INVALID);
        }
        let mut terms = Vec::new();
        let order = self.data.products.len() as i64;
        for row in rows(&self.data.solution) {
            let sum = self.inner_sum(&self.values[row.index], &values)?;
            let n = sum.re.coefficients()[0] / order;
            if n < 0 || sum != ExactComplex::from_integer(n * order) {
                return Err(INVALID);
            }
            if n > 0 {
                terms.push((row, n as usize));
            }
        }
        let result = Content { dimension, terms };
        for (class, value) in classes.iter().zip(values) {
            if self.content_character(&result, Element::new(class[0]))? != value {
                return Err(INVALID);
            }
        }
        Ok(result)
    }

    fn inner_sum(
        &self,
        left: &[ExactComplex],
        right: &[ExactComplex],
    ) -> Result<ExactComplex, CharacterError> {
        let mut sum = ExactComplex::ZERO;
        for ((&x, &y), class) in left.iter().zip(right).zip(&self.data.solution.classes) {
            let term = x
                .checked_conj()?
                .checked_mul(y)?
                .checked_scale(class.len() as i64)?;
            sum = sum.checked_add(term)?;
        }
        Ok(sum)
    }

    fn verify(&self) -> Result<(), CharacterError> {
        let basis = &self.data.solution;
        let order = self.data.products.len();
        if self.values.len() != basis.classes.len()
            || basis.dimensions.iter().map(|d| d * d).sum::<usize>() != order
        {
            return Err(INVALID);
        }
        for (r, row) in self.values.iter().enumerate() {
            let d = basis.dimensions[r] as i64;
            if row[0] != ExactComplex::from_integer(d) {
                return Err(INVALID);
            }
            for (s, other) in self.values[..=r].iter().enumerate() {
                let expected = if r == s { order as i64 } else { 0 };
                if self.inner_sum(row, other)? != ExactComplex::from_integer(expected) {
                    return Err(INVALID);
                }
            }
            // Gram alone cannot certify a table: permuting two equal-sized columns preserves it.
            for (i, class) in basis.classes.iter().enumerate() {
                for (j, right) in basis.classes.iter().enumerate() {
                    let mut sum = ExactComplex::ZERO;
                    for &x in class {
                        let product = self.data.products[x][right[0]];
                        sum = sum.checked_add(row[basis.class_of[product]])?;
                    }
                    if sum.checked_scale(d)?
                        != row[i]
                            .checked_mul(row[j])?
                            .checked_scale(class.len() as i64)?
                    {
                        return Err(INVALID);
                    }
                }
            }
        }
        if let Some(classification) = &self.data.coreps {
            classification.verify(&self.values, &basis.class_of)?;
        }
        Ok(())
    }
}

/// A linear subgroup inclusion paired with its two certified character tables.
pub struct ExactInclusion<'a, 'h, 'g> {
    inclusion: &'a Inclusion<'h, 'g>,
    parent: &'a ExactTable<'g>,
    child: &'a ExactTable<'h>,
}

impl<'h, 'g> Inclusion<'h, 'g> {
    /// Bind the exact parent and child in that order, without re-solving either table.
    /// ```compile_fail
    /// use cryspglib::characters::Table;
    /// fn wrong<E: Copy>(g: Table<'_, E>) {
    ///     let _ = g.with_subgroup([g.identity()], |_, i| {
    ///         let parent = g.exact()?;
    ///         let _ = i.exact(&parent, &parent);
    ///         Ok(())
    ///     });
    /// }
    /// ```
    /// ```compile_fail,E0308
    /// use cryspglib::characters::{Element, ExactTable, Inclusion, Table};
    /// fn unverified<'g, 'h>(i: &Inclusion<'h, 'g>, g: &ExactTable<'g>, h: &Table<'h, Element<'g>>) {
    ///     let _ = i.exact(g, h);
    /// }
    /// ```
    pub fn exact<'a>(
        &'a self,
        parent: &'a ExactTable<'g>,
        child: &'a ExactTable<'h>,
    ) -> ExactInclusion<'a, 'h, 'g> {
        ExactInclusion {
            inclusion: self,
            parent,
            child,
        }
    }
}

impl<'h, 'g> ExactInclusion<'_, 'h, 'g> {
    /// Pull back along this embedding and decompose on the child's classes.
    /// ```compile_fail
    /// use cryspglib::characters::{ExactInclusion, Row};
    /// fn wrong<'h, 'g>(i: &ExactInclusion<'_, 'h, 'g>, child: Row<'h>) {
    ///     let _ = i.restrict(child);
    /// }
    /// ```
    pub fn restrict(&self, row: Row<'g>) -> Result<Content<'h>, CharacterError> {
        self.child.decompose(row.dimension(), |h| {
            Ok(self.parent.character(row, self.inclusion.embed(h)))
        })
    }

    /// Sum traces on the fixed left cosets; normality is not required.
    /// ```compile_fail
    /// use cryspglib::characters::{ExactInclusion, Row};
    /// fn wrong<'h, 'g>(i: &ExactInclusion<'_, 'h, 'g>, parent: Row<'g>) {
    ///     let _ = i.induce(parent);
    /// }
    /// ```
    pub fn induce(&self, row: Row<'h>) -> Result<Content<'g>, CharacterError> {
        self.parent
            .decompose(self.inclusion.index() * row.dimension(), |x| {
                self.inclusion
                    .fixed_coset_factors(x)
                    .try_fold(ExactComplex::ZERO, |sum, h| {
                        sum.checked_add(self.child.character(row, h))
                    })
            })
    }
}

#[cfg(test)]
#[test]
fn exact_multiplicities_reject_fractional_negative_and_nonreal_weights() {
    super::open(
        0..2,
        0,
        |_| crate::OperationKind::Unitary,
        |x, y| x ^ y,
        |table| {
            let exact = table.exact()?;
            for z in [
                ExactComplex::ZERO,
                ExactComplex::from_integer(3),
                ExactComplex::I,
            ] {
                let result = exact.decompose(1, |x| {
                    Ok(if x == table.identity() {
                        ExactComplex::ONE
                    } else {
                        z
                    })
                });
                assert_eq!(result, Err(INVALID));
            }
            Ok(())
        },
    )
    .unwrap();
}

#[cfg(test)]
#[test]
fn exact_certificate_rejects_a_gram_preserving_column_exchange() {
    use crate::OperationKind;
    super::open(
        0..6,
        0,
        |_| OperationKind::Unitary,
        |x, y| (x + y) % 6,
        |table| {
            let mut exact = table.exact()?;
            for row in &mut exact.values {
                row.swap(1, 2);
            }
            assert_eq!(exact.verify(), Err(INVALID));
            Ok(())
        },
    )
    .unwrap();
}
