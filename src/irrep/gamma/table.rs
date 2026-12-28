use std::sync::OnceLock;

use super::{
    CHARACTER_TOLERANCE, Complex64, ExactSeitz, GAMMA, GammaError, Irrep, IrrepId, SpaceGroupNumber,
};
use crate::exact::ExactComplex;
use crate::irrep::archive::CirNumber;
use crate::irrep::magnetic_matrix_subduction::{
    MatrixRows, MatrixSubductionError, check_matrix_product, gamma_rows,
};
use crate::irrep::query::irreps_of;
use crate::irrep::subduction::{Lattice, Mat3R, Vec3R, exact_primitive_basis, strict_sg_hall_ops};
use crate::irrep::types::{CompoundConstituentCharacter, IrrepRecord, IrrepSourceIdentity};

pub(super) struct Table {
    pub operations: Vec<ExactSeitz>,
    pub identity: usize,
    pub inverses: Vec<usize>,
    products: Vec<usize>,
    pub numeric: Basis<Complex64>,
    pub exact: OnceLock<Basis<ExactComplex>>,
}

pub(super) struct Basis<C> {
    pub carriers: Vec<Carrier<C>>,
    pub simples: Vec<Simple<C>>,
}

pub(super) struct Carrier<C> {
    pub id: IrrepId,
    pub matrices: Vec<C>,
}

pub struct Simple<C> {
    pub(super) irrep: Irrep,
    pub(super) carrier: usize,
    pub(super) characters: Vec<C>,
}

pub(super) fn inner(a: &[Complex64], b: &[Complex64]) -> Complex64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| x.conj() * y)
        .sum::<Complex64>()
        / a.len() as f64
}

impl Table {
    pub fn get(group: SpaceGroupNumber) -> Result<&'static Self, GammaError> {
        static TABLES: [OnceLock<Table>; SpaceGroupNumber::MAX] =
            [const { OnceLock::new() }; SpaceGroupNumber::MAX];
        let slot = &TABLES[group.get() - 1];
        if let Some(table) = slot.get() {
            return Ok(table);
        }
        let table = Self::new(group)?;
        Ok(slot.get_or_init(|| table))
    }

    pub fn product(&self, left: usize, right: usize) -> usize {
        self.products[left * self.operations.len() + right]
    }

    fn new(group: SpaceGroupNumber) -> Result<Self, GammaError> {
        let sg = group.get() as u8;
        let invalid = |reason| GammaError::InvalidGroup { group, reason };
        let lattice = Lattice::new(exact_primitive_basis(sg)?)?;
        let operations = lattice.deduplicate(&strict_sg_hall_ops(sg)?.operations)?;
        let identity = operations
            .iter()
            .position(|op| *op == ExactSeitz::identity())
            .ok_or_else(|| invalid("missing identity"))?;
        let n = operations.len();
        let mut products = Vec::with_capacity(n * n);
        for (i, x) in operations.iter().enumerate() {
            if operations[..i]
                .iter()
                .any(|op| op.rotation() == x.rotation())
            {
                return Err(invalid("multiple primitive classes for one rotation"));
            }
            let rotation = Mat3R::from_ints(x.rotation());
            for &row in lattice.rows().rows() {
                if !lattice.contains(&rotation.checked_mul_vector(&Vec3R::new(row))?)? {
                    return Err(invalid("rotation changes the primitive lattice"));
                }
            }
            for y in &operations {
                let xy = x.compose(y)?.reduce(&lattice)?;
                products.push(
                    operations
                        .iter()
                        .position(|op| *op == xy)
                        .ok_or_else(|| invalid("unmatched Seitz product"))?,
                );
            }
        }
        let inverses = (0..n)
            .map(|i| {
                (0..n)
                    .find(|&j| products[i * n + j] == identity && products[j * n + i] == identity)
                    .ok_or_else(|| invalid("missing two-sided inverse"))
            })
            .collect::<Result<_, _>>()?;
        let mut table = Self {
            operations,
            identity,
            inverses,
            products,
            numeric: Basis {
                carriers: Vec::new(),
                simples: Vec::new(),
            },
            exact: OnceLock::new(),
        };
        for row in irreps_of(sg) {
            if row.k_vector() == GAMMA && row.as_single_valued().is_some() {
                table.add_source(row, &lattice)?;
            }
        }
        for (i, a) in table.numeric.simples.iter().enumerate() {
            for (j, b) in table.numeric.simples[..=i].iter().enumerate() {
                let expected = if i == j { 1.0 } else { 0.0 };
                let error = (inner(&a.characters, &b.characters) - expected).norm();
                if !error.is_finite() || error > CHARACTER_TOLERANCE {
                    return Err(invalid("complex character basis is not orthonormal"));
                }
            }
        }
        if table
            .numeric
            .simples
            .iter()
            .map(|s| s.irrep.dimension.pow(2))
            .sum::<usize>()
            != n
        {
            return Err(invalid("incomplete complex character basis"));
        }
        Ok(table)
    }

    fn certify_action(
        &self,
        row: &IrrepRecord,
        table: &MatrixRows,
        lattice: &Lattice,
        components: Option<&[CompoundConstituentCharacter; 2]>,
    ) -> Result<Vec<usize>, GammaError> {
        let id = row.id();
        let mismatch = || GammaError::MisalignedSource { id };
        let mut order: Vec<Option<usize>> = vec![None; self.operations.len()];
        for (j, &(r, t)) in table.operations.iter().enumerate() {
            let op = ExactSeitz::new(r, Vec3R::new(t)).reduce(lattice)?;
            let index = self
                .operations
                .iter()
                .position(|x| *x == op)
                .ok_or_else(mismatch)?;
            // Conventional centred cells repeat the same primitive class.
            let i = *order[index].get_or_insert(j);
            if table.matrices[i] != table.matrices[j]
                || components.is_some_and(|parts| {
                    !parts.iter().all(|p| {
                        (p.row.values()[i] - p.row.values()[j]).norm() <= CHARACTER_TOLERANCE
                    })
                })
            {
                return Err(mismatch());
            }
        }
        let order = order
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or_else(mismatch)?;
        // All duplicates agree, so one exact primitive product checks the whole class pair.
        for (i, &left) in order.iter().enumerate() {
            for (j, &right) in order.iter().enumerate() {
                check_matrix_product(
                    &table.matrices,
                    row.dim.into(),
                    left,
                    right,
                    order[self.product(i, j)],
                )
                .map_err(|problem| GammaError::Source {
                    id,
                    source: Box::new(MatrixSubductionError::SourceMatrixUncertified {
                        sg: row.sg,
                        label: row.ml,
                        problem,
                    }),
                })?;
            }
        }
        Ok(order)
    }

    fn add_source(
        &mut self,
        row: &'static IrrepRecord,
        lattice: &Lattice,
    ) -> Result<(), GammaError> {
        let id = row.id();
        let dimension = usize::from(row.dim);
        let (table, components) = gamma_rows(row).map_err(|error| GammaError::Source {
            id,
            source: Box::new(error),
        })?;
        let order = self.certify_action(row, &table, lattice, components.as_ref())?;
        let carrier = self.numeric.carriers.len();
        match (row.source_identity(), components) {
            (IrrepSourceIdentity::OrdinaryScalar { cir_irnumber }, None) => {
                self.numeric.simples.push(Simple {
                    irrep: Irrep {
                        owner: id,
                        cir: CirNumber::new(cir_irnumber)
                            .ok_or(GammaError::MisalignedSource { id })?,
                        cdml: row.ml,
                        dimension,
                    },
                    carrier,
                    characters: order
                        .iter()
                        .map(|&i| {
                            Complex64::from(
                                table.matrices[i].iter().step_by(dimension + 1).sum::<f64>(),
                            )
                        })
                        .collect(),
                });
            }
            (IrrepSourceIdentity::Compound { .. }, Some(parts)) => {
                for p in parts.iter() {
                    self.numeric.simples.push(Simple {
                        irrep: Irrep {
                            owner: id,
                            cir: p.cir_number().ok_or(GammaError::MisalignedSource { id })?,
                            cdml: p.label,
                            dimension: p.dimension,
                        },
                        carrier,
                        characters: order.iter().map(|&i| p.row.values()[i]).collect(),
                    });
                }
            }
            _ => return Err(GammaError::MisalignedSource { id }),
        }
        self.numeric.carriers.push(Carrier {
            id,
            matrices: order
                .iter()
                .flat_map(|&i| table.matrices[i].iter().copied().map(Complex64::from))
                .collect(),
        });
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::irrep::magnetic_matrix_subduction::MatrixCertificationProblem;
    use crate::irrep::subduction::Rat;

    #[test]
    fn quotient_law_rejects_equal_trace_row_swaps() -> Result<(), GammaError> {
        for (sg, label, other) in [(89, "GM5", 3), (156, "GM3", 2)] {
            let group = SpaceGroupNumber::new(sg).unwrap();
            let lattice = Lattice::new(exact_primitive_basis(sg)?)?;
            let table = Table::get(group)?;
            let row = irreps_of(sg).iter().find(|r| r.ml == label).unwrap();
            let (mut rows, _) = gamma_rows(row).unwrap();
            let tr = |i: usize| rows.matrices[i][0] + rows.matrices[i][3];
            assert_eq!(tr(1), tr(other));
            rows.matrices.swap(1, other);
            let error = table
                .certify_action(row, &rows, &lattice, None)
                .unwrap_err();
            assert!(
                matches!(error, GammaError::Source { source, .. } if matches!(*source,
                MatrixSubductionError::SourceMatrixUncertified { problem: MatrixCertificationProblem::LawViolated { .. }, .. }))
            );
        }
        Ok(())
    }

    #[test]
    fn centred_duplicates_must_agree_in_translation_and_action() -> Result<(), GammaError> {
        let lattice = Lattice::new(exact_primitive_basis(196)?)?;
        let table = Table::get(SpaceGroupNumber::new(196).unwrap())?;
        assert_eq!(table.operations.len(), 12);
        let row = irreps_of(196).iter().find(|r| r.ml == "GM4").unwrap();
        let (mut rows, _) = gamma_rows(row).unwrap();
        let (r, t) = rows.operations[0];
        rows.operations.push((r, t));
        let last = rows.matrices.len();
        rows.matrices.push(rows.matrices[0].clone());
        table.certify_action(row, &rows, &lattice, None)?;
        rows.matrices[last][0] += 1.0;
        assert!(matches!(
            table.certify_action(row, &rows, &lattice, None),
            Err(GammaError::MisalignedSource { .. })
        ));
        rows.matrices[last] = rows.matrices[0].clone();
        rows.operations[last].1[0] = Rat::new(1, 7)?;
        assert!(matches!(
            table.certify_action(row, &rows, &lattice, None),
            Err(GammaError::MisalignedSource { .. })
        ));
        Ok(())
    }
}
