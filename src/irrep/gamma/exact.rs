use std::borrow::Cow;

use super::table::{Basis, Carrier, Simple, Table};
use super::{Element, Gamma, GammaError, Irrep, IrrepId, Rep};
use crate::characters::{self, CharacterError, ExactTable};
use crate::exact::{ExactComplex, ExactError, Surd};
use num_complex::Complex64;

impl<'g> Gamma<'g> {
    /// Recover the recorded Γ matrices over `Q(√2, √3, i)`. The stored numerical
    /// entries must match the finite source alphabet. The resulting actions,
    /// their unitarity, and the complete CIR character basis are proved exactly.
    /// This does not infer exact entries for user-supplied floating matrices.
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, exact::ExactComplex, irrep::LabelConvention::Cdml};
    /// let db = SpaceGroupNumber::try_from(143)?.catalog(Cdml);
    /// db.with_gamma(|g| {
    ///     let exact = g.exact()?;
    ///     let pair = exact.rep("GM2GM3")?;
    ///     let (ir, _) = pair.content()?.terms()[0];
    ///     let a = exact.realize(ir)?;
    ///     let cube = a.tensor(&a)?.tensor(&a)?;
    ///     for x in g.elements() {
    ///         assert_eq!(cube.matrix(x), &[ExactComplex::ONE]);
    ///     }
    ///     assert_eq!(cube.content()?, exact.trivial().content()?);
    ///     Ok(())
    /// })?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::irrep::Catalog;
    /// fn mixed(c: Catalog) {
    ///     let _ = c.with_gamma(|g| g.exact()?.trivial().tensor(&g.trivial())?.content());
    /// }
    /// ```
    pub fn exact(self) -> Result<Gamma<'g, ExactComplex>, GammaError> {
        let slot = &self.table.exact;
        let basis = match slot.get() {
            Some(basis) => basis,
            None => {
                let certified = certify(self)?;
                slot.get_or_init(|| certified)
            }
        };
        Ok(Gamma {
            catalog: self.catalog,
            table: self.table,
            basis,
            brand: self.brand,
        })
    }
}

impl<'g> Gamma<'g, ExactComplex> {
    /// Match a certified class-algebra row against every exact named character.
    pub fn identify_exact<'t>(
        self,
        table: characters::Table<'t, Element<'g>>,
        proof: &ExactTable<'t>,
        row: characters::Row<'t>,
    ) -> Result<Irrep, CharacterError> {
        self.basis
            .simples
            .iter()
            .find(|s| {
                s.irrep.dimension == row.dimension()
                    && table
                        .elements()
                        .all(|x| s.characters[table.source(x).index] == proof.character(row, x))
            })
            .map(|s| s.irrep)
            .ok_or(CharacterError::Unresolved {
                reason: "no matching exact Γ constituent",
            })
    }
}

impl<'g> Rep<'g, ExactComplex> {
    /// Exact trace. An unrepresentable intermediate sum is an error, not a rounded trace.
    pub fn character(&self, x: Element<'g>) -> Result<ExactComplex, ExactError> {
        trace(self.matrix(x), self.dimension)
    }

    /// Contragredient in the dual basis, without a numerical matrix inversion.
    pub fn dual(&self) -> Result<Self, GammaError> {
        let matrices = self
            .matrices
            .iter()
            .map(|z| z.checked_conj())
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            scope: self.scope,
            dimension: self.dimension,
            matrices: Cow::Owned(matrices),
        })
    }

    /// Exterior square in lexicographic order of normalized pairs `i < j`.
    pub fn exterior_square(&self) -> Result<Self, GammaError> {
        self.square(true)
    }

    /// Explicit numerical boundary for e.g. a unitary change of basis. Its
    /// normalization constants need not belong to the coefficient field.
    ///
    /// ```compile_fail,E0599
    /// use cryspglib::irrep::Catalog;
    /// fn needs_numerical_basis(c: Catalog) {
    ///     let _ = c.with_gamma(|g| g.exact()?.trivial().decompose());
    /// }
    /// ```
    pub fn to_numeric(&self) -> Rep<'g> {
        Rep {
            scope: self.scope.numerical(),
            dimension: self.dimension,
            matrices: Cow::Owned(self.matrices.iter().map(|z| z.to_complex()).collect()),
        }
    }
}

fn trace(matrix: &[ExactComplex], d: usize) -> Result<ExactComplex, ExactError> {
    matrix
        .iter()
        .step_by(d + 1)
        .copied()
        .try_fold(ExactComplex::ZERO, ExactComplex::checked_add)
}

pub(super) fn inner_sum(
    a: &[ExactComplex],
    b: &[ExactComplex],
) -> Result<ExactComplex, ExactError> {
    a.iter()
        .zip(b)
        .try_fold(ExactComplex::ZERO, |sum, (&x, &y)| {
            sum.checked_add(x.checked_conj()?.checked_mul(y)?)
        })
}

fn decode(id: IrrepId, values: &[Complex64]) -> Result<Vec<ExactComplex>, GammaError> {
    let half = Surd::new([1, 0, 0, 0], 2)?;
    let sine = Surd::new([0, 0, 1, 0], 2)?;
    let component = |x: f64| -> Result<Surd, GammaError> {
        let positive = match x.abs() {
            0.0 => Surd::ZERO,
            0.5 => half,
            1.0 => Surd::ONE,
            y if y == sine.to_f64() => sine,
            _ => {
                return Err(GammaError::ExactSource {
                    id,
                    reason: "unrecognized matrix coefficient",
                });
            }
        };
        Ok(if x < 0.0 {
            positive.checked_neg()?
        } else {
            positive
        })
    };
    values
        .iter()
        .map(|z| Ok(ExactComplex::new(component(z.re)?, component(z.im)?)))
        .collect()
}

fn certify(group: Gamma<'_>) -> Result<Basis<ExactComplex>, GammaError> {
    let table = group.table;
    let order = group.elements().len();
    let mut carriers = Vec::with_capacity(table.numeric.carriers.len());
    let mut simples = Vec::with_capacity(table.numeric.simples.len());
    for (carrier, source) in table.numeric.carriers.iter().enumerate() {
        let id = source.id;
        let d = usize::from(id.lookup().ok_or(GammaError::MisalignedSource { id })?.dim);
        let matrices = decode(id, &source.matrices)?;
        check_action(table, id, d, &matrices)?;
        let traces = matrices
            .chunks_exact(d * d)
            .map(|m| trace(m, d))
            .collect::<Result<Vec<_>, _>>()?;
        let mut combined = vec![ExactComplex::ZERO; order];
        for s in table
            .numeric
            .simples
            .iter()
            .filter(|s| s.carrier == carrier)
        {
            let characters = if s.irrep.dimension == d {
                traces.clone()
            } else if s.irrep.dimension == 1 {
                let component = decode(id, &s.characters)?;
                check_action(table, id, 1, &component)?;
                component
            } else {
                return Err(GammaError::ExactSource {
                    id,
                    reason: "missing constituent matrices",
                });
            };
            if !characters
                .iter()
                .map(|z| z.to_complex())
                .eq(s.characters.iter().copied())
            {
                return Err(GammaError::ExactSource {
                    id,
                    reason: "constituent trace differs from the source",
                });
            }
            for (sum, &chi) in combined.iter_mut().zip(&characters) {
                *sum = sum.checked_add(chi)?;
            }
            simples.push(Simple {
                irrep: s.irrep,
                carrier,
                characters,
            });
        }
        if combined != traces {
            return Err(GammaError::ExactSource {
                id,
                reason: "constituents do not reconstruct the physical character",
            });
        }
        carriers.push(Carrier { id, matrices });
    }
    for (i, a) in simples.iter().enumerate() {
        for (j, b) in simples[..=i].iter().enumerate() {
            let expected = if i == j { order as i64 } else { 0 };
            if inner_sum(&a.characters, &b.characters)? != ExactComplex::from_integer(expected) {
                return Err(GammaError::ExactSource {
                    id: a.irrep.owner,
                    reason: "nonorthonormal CIR basis",
                });
            }
        }
    }
    if simples
        .iter()
        .map(|r| r.irrep.dimension.pow(2))
        .sum::<usize>()
        != order
    {
        return Err(GammaError::InvalidGroup {
            group: group.group(),
            reason: "incomplete exact CIR basis",
        });
    }
    Ok(Basis { carriers, simples })
}

fn check_action(
    table: &Table,
    id: IrrepId,
    d: usize,
    matrices: &[ExactComplex],
) -> Result<(), GammaError> {
    let order = table.operations.len();
    let invalid = |reason| GammaError::ExactSource { id, reason };
    if d == 0 || matrices.len() != order * d * d {
        return Err(invalid("matrix shape"));
    }
    let at = |x: usize, i: usize, j: usize| matrices[(x * d + i) * d + j];
    for i in 0..d {
        for j in 0..d {
            if at(table.identity, i, j) != ExactComplex::from_integer(i64::from(i == j)) {
                return Err(invalid("identity"));
            }
            for x in 0..order {
                if at(table.inverses[x], j, i) != at(x, i, j).checked_conj()? {
                    return Err(invalid("adjoint is not the inverse"));
                }
                for y in 0..order {
                    let mut value = ExactComplex::ZERO;
                    for k in 0..d {
                        let (left, right) = (at(x, i, k), at(y, k, j));
                        if left != ExactComplex::ZERO && right != ExactComplex::ZERO {
                            value = value.checked_add(left.checked_mul(right)?)?;
                        }
                    }
                    if value != at(table.product(x, y), i, j) {
                        return Err(invalid("matrix product"));
                    }
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SpaceGroupNumber;

    #[test]
    fn a_close_alphabet_value_or_a_unitary_non_action_is_not_an_exact_source() {
        let table = Table::get(SpaceGroupNumber::new(143).unwrap()).unwrap();
        let id = table.numeric.carriers[0].id;
        for x in [
            f64::from_bits(1),
            0.5_f64.next_up(),
            (3.0_f64.sqrt() / 2.).next_down(),
        ] {
            assert!(matches!(
                decode(id, &[Complex64::from(x)]),
                Err(GammaError::ExactSource { .. })
            ));
        }
        let mut false_sign = vec![ExactComplex::from_integer(-1); 3];
        false_sign[table.identity] = ExactComplex::ONE;
        assert!(matches!(
            check_action(table, id, 1, &false_sign),
            Err(GammaError::ExactSource {
                reason: "matrix product",
                ..
            })
        ));
    }
}
