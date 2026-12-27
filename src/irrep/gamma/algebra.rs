use super::{CHARACTER_TOLERANCE, Element, Gamma, GammaError, Rep, exact, table};
use crate::exact::{ExactComplex, ExactError, Surd};
use num_complex::Complex64;

pub trait Scalar: Copy + 'static {
    const ZERO: Self;
    const ONE: Self;
    const SQRT_2: Self;

    fn select(g: Gamma<'_>) -> Result<Gamma<'_, Self>, GammaError>;
    fn trace<'g>(rep: &Rep<'g, Self>, x: Element<'g>) -> Result<Self, ExactError>;
    fn multiply(self, other: Self) -> Result<Self, ExactError>;
    fn add_multiple(self, other: Self, n: i64) -> Result<Self, ExactError>;
    fn matches(a: &[Self], b: &[Self]) -> bool;
    fn multiplicity(simple: &table::Simple<Self>, traces: &[Self]) -> Result<usize, GammaError>;
}

impl Scalar for Complex64 {
    const ZERO: Self = Self::ZERO;
    const ONE: Self = Self::ONE;
    const SQRT_2: Self = Self::new(std::f64::consts::SQRT_2, 0.0);

    fn select(g: Gamma<'_>) -> Result<Gamma<'_>, GammaError> {
        Ok(g)
    }

    fn trace<'g>(rep: &Rep<'g>, x: Element<'g>) -> Result<Self, ExactError> {
        Ok(rep.character(x))
    }

    fn multiply(self, other: Self) -> Result<Self, ExactError> {
        Ok(self * other)
    }

    fn add_multiple(self, other: Self, n: i64) -> Result<Self, ExactError> {
        Ok(self + other * n as f64)
    }

    fn matches(a: &[Self], b: &[Self]) -> bool {
        a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|(x, y)| (x - y).norm() <= CHARACTER_TOLERANCE)
    }

    fn multiplicity(simple: &table::Simple<Self>, traces: &[Self]) -> Result<usize, GammaError> {
        let value = table::inner(&simple.characters, traces);
        let n = value.re.round();
        if n >= 0.0 && (value - n).norm() <= CHARACTER_TOLERANCE {
            Ok(n as usize)
        } else {
            Err(GammaError::InvalidMultiplicity { value })
        }
    }
}

impl Scalar for ExactComplex {
    const ZERO: Self = Self::ZERO;
    const ONE: Self = Self::ONE;
    const SQRT_2: Self = Self::new(Surd::SQRT_2, Surd::ZERO);

    fn select(g: Gamma<'_>) -> Result<Gamma<'_, Self>, GammaError> {
        g.exact()
    }

    fn trace<'g>(rep: &Rep<'g, Self>, x: Element<'g>) -> Result<Self, ExactError> {
        rep.character(x)
    }

    fn multiply(self, other: Self) -> Result<Self, ExactError> {
        self.checked_mul(other)
    }

    fn add_multiple(self, other: Self, n: i64) -> Result<Self, ExactError> {
        match n {
            -1 => self.checked_sub(other),
            1 => self.checked_add(other),
            _ => self.checked_add(other.checked_scale(n)?),
        }
    }

    fn matches(a: &[Self], b: &[Self]) -> bool {
        a == b
    }

    fn multiplicity(simple: &table::Simple<Self>, traces: &[Self]) -> Result<usize, GammaError> {
        let sum = exact::inner_sum(&simple.characters, traces)?;
        let order = simple.characters.len() as i64;
        let n = sum.re.coefficients()[0] / order;
        if n < 0 || sum != Self::from_integer(n * order) {
            return Err(GammaError::ExactMultiplicity { sum, order });
        }
        Ok(n as usize)
    }
}
