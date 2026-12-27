use std::ops::Range;

use super::{Complex64, Content, GammaError, Irrep, Rep};

const BASIS_TOLERANCE: f64 = 1e-8;

/// A verified unitary change of basis from irreducible blocks to the input basis.
/// Phases and the basis in a multiplicity space are not canonical.
#[derive(Debug)]
pub struct Decomposition {
    content: Content,
    basis: Vec<Complex64>,
    residual: f64,
}

impl Decomposition {
    pub fn content(&self) -> &Content {
        &self.content
    }

    /// Row-major U. Column j is the j-th symmetry-adapted vector in input coordinates.
    /// For a tensor product these are Clebsch–Gordan coefficients in the chosen bases.
    pub fn basis(&self) -> &[Complex64] {
        &self.basis
    }

    /// One column range for each copy, in the order of [`Content::terms`].
    pub fn blocks(&self) -> impl Iterator<Item = (Irrep, Range<usize>)> + '_ {
        let mut offset = 0;
        self.content.terms().iter().flat_map(move |&(ir, count)| {
            let start = offset;
            offset += count * ir.dimension();
            (start..offset)
                .step_by(ir.dimension())
                .map(move |i| (ir, i..i + ir.dimension()))
        })
    }

    /// Largest absolute entry of U†U − I and all D(g)U − U D_blocks(g).
    pub fn residual(&self) -> f64 {
        self.residual
    }
}

impl<'g> Rep<'g> {
    /// Compute a symmetry-adapted basis and verify every block on every group element.
    /// Prefer [`Self::content`] for multiplicities alone: this dense check can cost O(|G| n³).
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
    /// let db = SpaceGroupNumber::try_from(221)?.catalog(Cdml);
    /// let result = db.with_gamma(|g| {
    ///     let v = g.rep("GM4-")?;
    ///     v.tensor(&v)?.decompose()
    /// })?;
    /// let (scalar, columns) = result.blocks().next().unwrap();
    /// assert_eq!((scalar.cdml(), columns), ("GM1+", 0..1));
    /// assert!(result.residual() < 1e-10);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn decompose(&self) -> Result<Decomposition, GammaError> {
        let content = self.content()?;
        let n = self.dimension;
        let mut basis = vec![Complex64::ZERO; n * n];
        let mut start = 0;
        for &(ir, count) in content.terms() {
            let simple = self.scope.realize(ir)?;
            self.extract_copies(ir, &simple, count, start, &mut basis)?;
            start += ir.dimension() * count;
        }
        let mut result = Decomposition {
            content,
            basis,
            residual: 0.0,
        };
        result.residual = self.verify_basis(&result)?;
        Ok(result)
    }

    fn extract_copies(
        &self,
        ir: Irrep,
        simple: &Self,
        count: usize,
        start: usize,
        u: &mut [Complex64],
    ) -> Result<(), GammaError> {
        let n = self.dimension;
        let d = ir.dimension();
        let scale = d as f64 / self.scope.elements().len() as f64;
        // E_ij = d/|G| Σ conj(D_ir(g)_ij) D(g) = Σ_c u_ci u_cj†.
        let mut diagonal = vec![0.0; n];
        for x in self.scope.elements() {
            let weight = simple.matrix(x)[0].conj() * scale;
            for (p, entry) in diagonal.iter_mut().enumerate() {
                *entry += (weight * self.matrix(x)[p * n + p]).re;
            }
        }
        for copy in 0..count {
            let col = start + copy * d;
            // A common pivot and normalization for all i leave the irrep basis intact.
            let (pivot, &norm_sq) = diagonal
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .unwrap();
            if !norm_sq.is_finite() || norm_sq <= BASIS_TOLERANCE {
                return Err(GammaError::MissingCopy { irrep: ir, copy });
            }
            for x in self.scope.elements() {
                let action = self.matrix(x);
                let block = simple.matrix(x);
                for row in 0..n {
                    let entry = action[row * n + pivot] * scale;
                    for i in 0..d {
                        u[row * n + col + i] += entry * block[i * d].conj();
                    }
                }
            }
            let norm = norm_sq.sqrt();
            for row in 0..n {
                for prev in (start..col).step_by(d) {
                    let overlap = u[pivot * n + prev].conj();
                    for i in 0..d {
                        let projection = u[row * n + prev + i] * overlap;
                        u[row * n + col + i] -= projection;
                    }
                }
                for i in 0..d {
                    u[row * n + col + i] /= norm;
                }
                diagonal[row] -= u[row * n + col].norm_sqr();
            }
        }
        Ok(())
    }

    fn verify_basis(&self, result: &Decomposition) -> Result<f64, GammaError> {
        let n = self.dimension;
        let u = result.basis();
        let mut maximum: f64 = 0.0;
        let mut check = |equation, delta: Complex64| {
            let residual = delta.norm();
            if !residual.is_finite() || residual > BASIS_TOLERANCE {
                return Err(GammaError::InvalidBasis {
                    group: self.scope.group(),
                    equation,
                    residual,
                });
            }
            maximum = maximum.max(residual);
            Ok(())
        };
        for i in 0..n {
            for j in 0..=i {
                let gram: Complex64 = (0..n).map(|k| u[k * n + i].conj() * u[k * n + j]).sum();
                check("U†U = I", gram - f64::from(i == j))?;
            }
        }
        for (ir, columns) in result.blocks() {
            let simple = self.scope.realize(ir)?;
            for x in self.scope.elements() {
                let action = self.matrix(x);
                let block = simple.matrix(x);
                for r in 0..n {
                    for (j, col) in columns.clone().enumerate() {
                        let left: Complex64 =
                            (0..n).map(|k| action[r * n + k] * u[k * n + col]).sum();
                        let right: Complex64 = columns
                            .clone()
                            .enumerate()
                            .map(|(k, c)| u[r * n + c] * block[k * ir.dimension() + j])
                            .sum();
                        check("D(g) U = U D_blocks(g)", left - right)?;
                    }
                }
            }
        }
        Ok(maximum)
    }
}
