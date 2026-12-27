use super::CharacterError;
use num_complex::Complex64;

const MAX_CLASSES: usize = 128;
const TOLERANCE: f64 = 1e-11;

type Matrix = Vec<Vec<Complex64>>;

pub(super) struct Solution {
    pub(super) classes: Vec<Vec<usize>>,
    pub(super) class_of: Vec<usize>,
    pub(super) rows: Matrix,
    pub(super) dimensions: Vec<usize>,
    pub(super) residual: f64,
}

pub(super) fn solve(
    products: &[Vec<usize>],
    identity: usize,
    inverses: &[usize],
) -> Result<Solution, CharacterError> {
    let n = products.len();
    let mut class_of = vec![usize::MAX; n];
    let mut classes = Vec::new();
    for x in std::iter::once(identity).chain(0..n) {
        if class_of[x] != usize::MAX {
            continue;
        }
        for (g, &inv) in inverses.iter().enumerate() {
            class_of[products[products[g][x]][inv]] = classes.len();
        }
        classes.push(Vec::new());
    }
    let count = classes.len();
    if count > MAX_CLASSES {
        return Err(CharacterError::TooManyClasses {
            count,
            limit: MAX_CLASSES,
        });
    }
    for (x, &c) in class_of.iter().enumerate() {
        classes[c].push(x);
    }
    let roots: Vec<_> = classes.iter().map(|c| (c.len() as f64).sqrt()).collect();
    let mut solution = Solution {
        classes,
        class_of,
        rows: Vec::new(),
        dimensions: Vec::new(),
        residual: 0.0,
    };

    // Fixed xorshift stream: a repeated eigenvalue calls for a different central element.
    let mut state = 0x243f_6a88_85a3_08d3_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    };
    for _ in 0..4 {
        let weights: Vec<_> = roots
            .iter()
            .map(|r| Complex64::new(next(), next()) / r)
            .collect();
        let matrix = hermitian(products, &solution.class_of, &roots, &weights);
        let Some(vectors) = jacobi(matrix) else {
            continue;
        };
        let mut rows: Vec<_> = vectors
            .iter()
            .map(|v| solution.character(products, &roots, v))
            .collect();
        rows.sort_by_key(|(d, row)| (*d, row.iter().any(|&z| (z - 1.0).norm() > TOLERANCE)));
        (solution.dimensions, solution.rows) = rows.into_iter().unzip();
        if let Some(residual) = solution.verify(products, inverses) {
            solution.residual = residual;
            return Ok(solution);
        }
    }
    Err(CharacterError::Unresolved {
        reason: "could not certify a complete irreducible character basis",
    })
}

// In the orthonormal basis K_i / sqrt(|C_i|), the adjoint of convolution is conjugate transpose.
fn hermitian(
    products: &[Vec<usize>],
    class_of: &[usize],
    roots: &[f64],
    weights: &[Complex64],
) -> Matrix {
    let k = roots.len();
    let mut matrix = vec![vec![Complex64::ZERO; k]; k];
    for (x, row) in products.iter().enumerate() {
        let w = weights[class_of[x]];
        for (&xy, &j) in row.iter().zip(class_of) {
            matrix[class_of[xy]][j] += w;
        }
    }
    for i in 0..k {
        for j in 0..=i {
            let z = (matrix[i][j] + matrix[j][i].conj()) / (roots[i] * roots[j]);
            matrix[i][j] = z;
            matrix[j][i] = z.conj();
        }
    }
    matrix
}

// The eigenvectors are stored contiguously, one column per inner Vec.
fn jacobi(mut a: Matrix) -> Option<Matrix> {
    let n = a.len();
    let mut vectors = vec![vec![Complex64::ZERO; n]; n];
    for (i, v) in vectors.iter_mut().enumerate() {
        v[i] = Complex64::ONE;
    }
    for _ in 0..32 {
        let mut changed = false;
        for p in 0..n {
            for q in p + 1..n {
                let r = a[p][q].norm();
                if r <= f64::EPSILON {
                    continue;
                }
                changed = true;
                let gap = (a[q][q].re - a[p][p].re) * 0.5;
                let t = r / (gap + gap.hypot(r).copysign(gap));
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = a[p][q] * (c * t / r);
                a[p][p].re -= t * r;
                a[q][q].re += t * r;
                a[p][q] = Complex64::ZERO;
                a[q][p] = Complex64::ZERO;
                for k in 0..n {
                    let (x, y) = (vectors[p][k], vectors[q][k]);
                    vectors[p][k] = x * c - y * s.conj();
                    vectors[q][k] = x * s + y * c;
                    if k != p && k != q {
                        let (x, y) = (a[k][p], a[k][q]);
                        a[k][p] = x * c - y * s.conj();
                        a[k][q] = x * s + y * c;
                        a[p][k] = a[k][p].conj();
                        a[q][k] = a[k][q].conj();
                    }
                }
            }
        }
        if !changed {
            return Some(vectors);
        }
    }
    None
}

impl Solution {
    fn character(
        &self,
        products: &[Vec<usize>],
        roots: &[f64],
        v: &[Complex64],
    ) -> (usize, Vec<Complex64>) {
        // For f(g) ∝ conj(χ(g)), d⟨f,L_x f⟩/‖f‖² gives χ(x) with second-order mixing error.
        let d = (v[0].norm() * (products.len() as f64).sqrt()).round() as usize;
        let f: Vec<_> = self.class_of.iter().map(|&i| v[i] / roots[i]).collect();
        let norm: f64 = f.iter().map(|z| z.norm_sqr()).sum();
        let row = self
            .classes
            .iter()
            .map(|class| {
                products[class[0]]
                    .iter()
                    .zip(&f)
                    .map(|(&xy, y)| f[xy].conj() * y)
                    .sum::<Complex64>()
                    / norm
                    * d as f64
            })
            .collect();
        (d, row)
    }

    fn verify(&self, products: &[Vec<usize>], inverses: &[usize]) -> Option<f64> {
        let n = products.len();
        if self.rows.len() != self.classes.len()
            || self.dimensions.len() != self.classes.len()
            || self.rows.iter().any(|row| row.len() != self.classes.len())
            || self.dimensions.iter().any(|&d| d == 0 || d > n)
            || self.dimensions.iter().map(|d| d * d).sum::<usize>() != n
        {
            return None;
        }
        let mut worst = 0.0_f64;
        let mut check = |error: Complex64| {
            let square = error.norm_sqr();
            if !square.is_finite() || square > TOLERANCE * TOLERANCE {
                return None;
            }
            worst = worst.max(square);
            Some(())
        };
        for (r, row) in self.rows.iter().enumerate() {
            let d = self.dimensions[r] as f64;
            check(row[0] - d)?;
            for (s, other) in self.rows[..=r].iter().enumerate() {
                let inner = self
                    .classes
                    .iter()
                    .enumerate()
                    .map(|(i, class)| row[i].conj() * other[i] * class.len() as f64)
                    .sum::<Complex64>()
                    / n as f64;
                check(inner - if r == s { 1.0 } else { 0.0 })?;
            }
            for (i, class) in self.classes.iter().enumerate() {
                check(row[self.class_of[inverses[class[0]]]] - row[i].conj())?;
                // The average over C_i is constant on C_j, so one representative of C_j suffices.
                for (j, right) in self.classes.iter().enumerate() {
                    let avg = class
                        .iter()
                        .map(|&x| row[self.class_of[products[x][right[0]]]])
                        .sum::<Complex64>()
                        / class.len() as f64;
                    check(avg - row[i] * row[j] / d)?;
                }
            }
        }
        Some(worst.sqrt())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(
        n: usize,
        identity: usize,
        multiply: impl Fn(usize, usize) -> usize,
    ) -> (Vec<Vec<usize>>, Vec<usize>) {
        let products: Vec<Vec<_>> = (0..n)
            .map(|x| (0..n).map(|y| multiply(x, y)).collect())
            .collect();
        let inverses = products
            .iter()
            .map(|r| r.iter().position(|&v| v == identity).unwrap())
            .collect();
        (products, inverses)
    }

    #[test]
    fn cyclic_pair_has_both_phases_and_correct_left_action() {
        let (p, inv) = table(3, 1, |x, y| (x + y + 2) % 3);
        let s = solve(&p, 1, &inv).unwrap();
        assert_eq!(s.classes, [vec![1], vec![0], vec![2]]);
        assert_eq!(s.class_of, [1, 0, 2]);
        assert_eq!(s.dimensions, [1, 1, 1]);
        assert!(s.rows[0].iter().all(|&z| (z - 1.0).norm() < 1e-13));
        let w = Complex64::new(-0.5, 3.0_f64.sqrt() / 2.0);
        for phase in [w, w.conj()] {
            let v = [Complex64::ONE, phase.conj(), phase].map(|z| z / 3.0_f64.sqrt());
            let (d, row) = s.character(&p, &[1.0; 3], &v);
            assert_eq!(d, 1);
            assert!((row[1] - phase).norm() < 1e-13);
            assert!((row[2] - phase.conj()).norm() < 1e-13);
            assert!(s.rows.iter().any(|r| (r[1] - phase).norm() < 1e-13));
        }
    }

    #[test]
    fn nonabelian_d3_and_q8_have_distinct_frobenius_schur_signs() {
        for (m, twist, expected, indicator) in [
            (3, 0, &[2.0, -1.0, 0.0][..], 1.0),
            (4, 2, &[2.0, 0.0, -2.0, 0.0, 0.0][..], -1.0),
        ] {
            // Elements r^i s^j with s r s^-1 = r^-1 and s² = r^twist.
            let (p, inv) = table(2 * m, 0, |x, y| {
                let (a, b) = (x / m, y / m);
                let k = if a == 0 { y % m } else { m - y % m };
                (x + k + twist * a * b) % m + m * (a ^ b)
            });
            let s = solve(&p, 0, &inv).unwrap();
            assert_eq!(s.rows.len(), expected.len());
            let last = s.rows.len() - 1;
            assert_eq!(s.dimensions[last], 2);
            assert!(s.dimensions[..last].iter().all(|&d| d == 1));
            let row = &s.rows[last];
            for (&z, &want) in row.iter().zip(expected) {
                assert!((z - want).norm() < 1e-13);
            }
            let fs = (0..2 * m)
                .map(|g| row[s.class_of[p[g][g]]])
                .sum::<Complex64>()
                / (2 * m) as f64;
            assert!((fs - indicator).norm() < 1e-13);
            assert!(s.residual < 1e-13);
        }
    }

    #[test]
    fn real_degenerate_eigenbasis_does_not_certify_complex_c3() {
        let (p, inv) = table(3, 0, |x, y| (x + y) % 3);
        let mut s = solve(&p, 0, &inv).unwrap();
        let real = hermitian(&p, &s.class_of, &[1.0; 3], &[Complex64::ONE; 3]);
        let vectors = jacobi(real).unwrap();
        (s.dimensions, s.rows) = vectors
            .iter()
            .map(|v| s.character(&p, &[1.0; 3], v))
            .unzip();
        assert!(s.verify(&p, &inv).is_none());
    }

    #[test]
    fn reject_corrupted_basis_and_excess_classes() {
        let (p, inv) = table(5, 0, |x, y| (x + y) % 5);
        let mut s = solve(&p, 0, &inv).unwrap();
        // Swapping one inverse pair preserves Gram and inversion, but not multiplication.
        for row in &mut s.rows {
            row.swap(1, 4);
        }
        assert!(s.verify(&p, &inv).is_none());
        for row in &mut s.rows {
            row.swap(1, 4);
        }
        assert!(s.verify(&p, &inv).is_some());
        let original = s.rows[1].clone();
        s.rows[1] = s.rows[2].clone();
        assert!(s.verify(&p, &inv).is_none());
        s.rows[1] = original;
        s.dimensions[1] = 2;
        assert!(s.verify(&p, &inv).is_none());
        s.dimensions[1] = 1;
        assert!(s.verify(&p, &inv).is_some());
        s.rows[0][0].im = f64::NAN;
        assert!(s.verify(&p, &inv).is_none());

        let n = MAX_CLASSES + 1;
        let (p, inv) = table(n, 0, |x, y| (x + y) % n);
        assert!(matches!(
            solve(&p, 0, &inv),
            Err(CharacterError::TooManyClasses { count, limit: MAX_CLASSES }) if count == n
        ));
    }
}
