use super::ExactError;
use num_complex::Complex64;
use std::fmt;

pub(crate) const fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// `(a + b√2 + c√3 + d√6) / n` with `n > 0` and `gcd(a,b,c,d,n) = 1`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Surd {
    coefficients: [i64; 4],
    denominator: u64,
}

// Reduce each product before finding a common denominator, but narrow only after cancellation.
struct WideSurd {
    coefficients: [i128; 4],
    denominator: u128,
}

impl WideSurd {
    fn new(mut coefficients: [i128; 4], denominator: u128) -> Result<Self, ExactError> {
        let denominator = cancel(&mut coefficients, denominator)?;
        Ok(Self {
            coefficients,
            denominator,
        })
    }

    fn narrow(self) -> Result<Surd, ExactError> {
        let mut coefficients = [0; 4];
        for (out, value) in coefficients.iter_mut().zip(self.coefficients) {
            *out = i64::try_from(value).map_err(|_| ExactError::Overflow)?;
        }
        let denominator = u64::try_from(self.denominator).map_err(|_| ExactError::Overflow)?;
        Ok(Surd::reduced(coefficients, denominator))
    }

    fn combine(mut self, mut other: Self, subtract: bool) -> Result<Surd, ExactError> {
        if other.coefficients == [0; 4] {
            return self.narrow();
        }
        let (a, b) = (self.denominator, other.denominator);
        if a != b {
            let common = gcd(a, b);
            let (left, right) = (b / common, a / common);
            self.denominator = a.checked_mul(left).ok_or(ExactError::Overflow)?;
            for (part, scale) in [(&mut self, left), (&mut other, right)] {
                let scale = i128::try_from(scale).map_err(|_| ExactError::Overflow)?;
                for x in &mut part.coefficients {
                    *x = x.checked_mul(scale).ok_or(ExactError::Overflow)?;
                }
            }
        }
        for (x, y) in self.coefficients.iter_mut().zip(other.coefficients) {
            *x = if subtract {
                x.checked_sub(y)
            } else {
                x.checked_add(y)
            }
            .ok_or(ExactError::Overflow)?;
        }
        Self::new(self.coefficients, self.denominator)?.narrow()
    }
}

impl Surd {
    pub const ZERO: Self = Self::from_integer(0);
    pub const ONE: Self = Self::from_integer(1);
    pub const SQRT_2: Self = Self::reduced([0, 1, 0, 0], 1);
    pub const SQRT_3: Self = Self::reduced([0, 0, 1, 0], 1);
    pub const SQRT_6: Self = Self::reduced([0, 0, 0, 1], 1);

    const fn reduced(coefficients: [i64; 4], denominator: u64) -> Self {
        Self {
            coefficients,
            denominator,
        }
    }

    pub const fn from_integer(n: i64) -> Self {
        Self::reduced([n, 0, 0, 0], 1)
    }

    /// Reduce the coefficients in basis order `1, √2, √3, √6` over a common denominator.
    pub fn new(coefficients: [i64; 4], denominator: u64) -> Result<Self, ExactError> {
        if denominator == 0 {
            return Err(ExactError::ZeroDenominator);
        }
        WideSurd::new(coefficients.map(i128::from), denominator.into())?.narrow()
    }

    fn wide(self) -> WideSurd {
        WideSurd {
            coefficients: self.coefficients.map(i128::from),
            denominator: self.denominator.into(),
        }
    }

    pub const fn coefficients(self) -> [i64; 4] {
        self.coefficients
    }

    pub const fn denominator(self) -> u64 {
        self.denominator
    }

    pub fn checked_add(self, other: Self) -> Result<Self, ExactError> {
        if self == Self::ZERO {
            return Ok(other);
        }
        self.combine(other, false)
    }

    pub fn checked_sub(self, other: Self) -> Result<Self, ExactError> {
        self.combine(other, true)
    }

    fn combine(self, other: Self, subtract: bool) -> Result<Self, ExactError> {
        if other == Self::ZERO {
            return Ok(self);
        }
        self.wide().combine(other.wide(), subtract)
    }

    pub fn checked_mul(self, other: Self) -> Result<Self, ExactError> {
        self.product(other)?.narrow()
    }

    fn product(self, other: Self) -> Result<WideSurd, ExactError> {
        if self == Self::ZERO || other == Self::ZERO {
            return Ok(Self::ZERO.wide());
        }
        if self == Self::ONE {
            return Ok(other.wide());
        }
        if other == Self::ONE {
            return Ok(self.wide());
        }
        let mut a = self.coefficients.map(i128::from);
        let mut b = other.coefficients.map(i128::from);
        let left = cancel(&mut b, self.denominator.into())?;
        let right = cancel(&mut a, other.denominator.into())?;
        let mut values = [0_i128; 4];
        for (i, x) in a.into_iter().enumerate() {
            if x == 0 {
                continue;
            }
            for (j, y) in b.into_iter().enumerate() {
                if y == 0 {
                    continue;
                }
                // Bits encode √2 and √3: shared factors square out, the rest survive.
                let factor = [1, 2, 3, 6][i & j];
                let term = (x * y).checked_mul(factor).ok_or(ExactError::Overflow)?;
                values[i ^ j] = values[i ^ j]
                    .checked_add(term)
                    .ok_or(ExactError::Overflow)?;
            }
        }
        WideSurd::new(values, left * right)
    }

    pub fn checked_neg(self) -> Result<Self, ExactError> {
        self.checked_scale(-1)
    }

    pub fn checked_scale(self, n: i64) -> Result<Self, ExactError> {
        let values = self.coefficients.map(|x| i128::from(x) * i128::from(n));
        WideSurd::new(values, self.denominator.into())?.narrow()
    }

    /// Approximate only at the numerical boundary. Cancellation is resolved before
    /// rounding, but the last bit of the quotient is not guaranteed correctly rounded.
    pub fn to_f64(self) -> f64 {
        let numerator = if self.coefficients.iter().any(|&n| n < 0)
            && self.coefficients.iter().any(|&n| n > 0)
        {
            mixed_sign_numerator(self.coefficients)
        } else {
            let [a, b, c, d] = self.coefficients.map(|x| x as f64);
            a + b * std::f64::consts::SQRT_2 + c * 3_f64.sqrt() + d * 6_f64.sqrt()
        };
        numerator / self.denominator as f64
    }
}

// The three other conjugates are < 2^66 in magnitude; an integral nonzero norm gives |x| > 2^-198.
fn mixed_sign_numerator(coefficients: [i64; 4]) -> f64 {
    // floor(2^384 √m), m = 1,2,3,6, little endian. The total truncation error is < 2^-319.
    const ROOTS: [[u64; 8]; 4] = [
        [0, 0, 0, 0, 0, 0, 1, 0],
        [
            0x5163fcdfb907b672,
            0x95f9060875714587,
            0xda2f590b0667322a,
            0x3adec17512775099,
            0xb2fb1366ea957d3e,
            0x6a09e667f3bcc908,
            1,
            0,
        ],
        [
            0xa9930aae12228f87,
            0x490bcfd95ef15dbd,
            0xc720a6486e45a6e2,
            0x25d834cc53da4798,
            0x25742d7078b83b89,
            0xbb67ae8584caa73b,
            1,
            0,
        ],
        [
            0x0cd0d63b2c30bc41,
            0xdd2e76cba691e5bf,
            0xe8fb23908d9f06f1,
            0xb60450e9ef68b7c1,
            0x6432286434aac8e7,
            0x7311c2812425cfa0,
            2,
            0,
        ],
    ];
    let mut sum = [0_u64; 8];
    for (coefficient, root) in coefficients.into_iter().zip(ROOTS) {
        if coefficient == 0 {
            continue;
        }
        let mut carry = 0_i128;
        for (limb, digit) in sum.iter_mut().zip(root) {
            let value = i128::from(digit) * i128::from(coefficient) + carry + i128::from(*limb);
            *limb = value as u64;
            carry = value >> 64;
        }
    }
    let negative = sum[7] >> 63 != 0;
    if negative {
        let mut carry = true;
        for limb in &mut sum {
            (*limb, carry) = (!*limb).overflowing_add(u64::from(carry));
        }
    }
    let magnitude = sum
        .iter()
        .rev()
        .fold(0.0, |value, &digit| value * 2f64.powi(64) + digit as f64)
        * 2f64.powi(-384);
    if negative { -magnitude } else { magnitude }
}

// Cancel common factors before multiplying and before narrowing a result.
fn cancel(values: &mut [i128; 4], denominator: u128) -> Result<u128, ExactError> {
    if denominator == 1 || *values == [0; 4] {
        return Ok(1);
    }
    let mut common = denominator;
    for &x in values.iter() {
        common = gcd(common, x.unsigned_abs());
        if common == 1 {
            return Ok(denominator);
        }
    }
    let divisor = i128::try_from(common).map_err(|_| ExactError::Overflow)?;
    for x in values {
        *x /= divisor;
    }
    Ok(denominator / common)
}

/// Exact Cartesian coordinates in `Q(√2, √3, i)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ExactComplex {
    pub re: Surd,
    pub im: Surd,
}

impl ExactComplex {
    pub const ZERO: Self = Self::from_integer(0);
    pub const ONE: Self = Self::from_integer(1);
    pub const I: Self = Self::new(Surd::ZERO, Surd::ONE);

    pub const fn new(re: Surd, im: Surd) -> Self {
        Self { re, im }
    }

    pub const fn from_integer(n: i64) -> Self {
        Self::new(Surd::from_integer(n), Surd::ZERO)
    }

    pub fn checked_add(self, other: Self) -> Result<Self, ExactError> {
        Ok(Self::new(
            self.re.checked_add(other.re)?,
            self.im.checked_add(other.im)?,
        ))
    }

    pub fn checked_sub(self, other: Self) -> Result<Self, ExactError> {
        Ok(Self::new(
            self.re.checked_sub(other.re)?,
            self.im.checked_sub(other.im)?,
        ))
    }

    /// Combine products before narrowing; the `i128` numerators and `u128` denominators must fit.
    pub fn checked_mul(self, other: Self) -> Result<Self, ExactError> {
        if self == Self::ZERO || other == Self::ZERO {
            return Ok(Self::ZERO);
        }
        if self.im == Surd::ZERO && other.im == Surd::ZERO {
            return Ok(Self::new(self.re.checked_mul(other.re)?, Surd::ZERO));
        }
        let re = self
            .re
            .product(other.re)?
            .combine(self.im.product(other.im)?, true)?;
        let im = self
            .re
            .product(other.im)?
            .combine(self.im.product(other.re)?, false)?;
        Ok(Self::new(re, im))
    }

    pub fn checked_neg(self) -> Result<Self, ExactError> {
        self.checked_scale(-1)
    }

    pub fn checked_scale(self, n: i64) -> Result<Self, ExactError> {
        Ok(Self::new(
            self.re.checked_scale(n)?,
            self.im.checked_scale(n)?,
        ))
    }

    pub fn checked_conj(self) -> Result<Self, ExactError> {
        Ok(Self::new(self.re, self.im.checked_neg()?))
    }

    pub fn to_complex(self) -> Complex64 {
        Complex64::new(self.re.to_f64(), self.im.to_f64())
    }
}

pub(super) const fn root24(index: u8) -> ExactComplex {
    // cos(kπ/12), k = 0..6. Quarter turns generate the other quadrants at compile time.
    const COS: [Surd; 7] = [
        Surd::ONE,
        Surd::reduced([0, 1, 0, 1], 4),
        Surd::reduced([0, 0, 1, 0], 2),
        Surd::reduced([0, 1, 0, 0], 2),
        Surd::reduced([1, 0, 0, 0], 2),
        Surd::reduced([0, -1, 0, 1], 4),
        Surd::ZERO,
    ];
    static ROOTS: [ExactComplex; 24] = {
        let mut roots = [ExactComplex::ZERO; 24];
        let mut i = 0;
        while i < 6 {
            roots[i] = ExactComplex::new(COS[i], COS[6 - i]);
            i += 1;
        }
        while i < 24 {
            let z = roots[i - 6];
            let [a, b, c, d] = z.im.coefficients;
            roots[i] = ExactComplex::new(Surd::reduced([-a, -b, -c, -d], z.im.denominator), z.re);
            i += 1;
        }
        roots
    };
    ROOTS[index as usize % 24]
}

impl Surd {
    fn fmt_component(
        self,
        f: &mut fmt::Formatter<'_>,
        imaginary: bool,
        mut plus: bool,
    ) -> fmt::Result {
        let count = self.coefficients.iter().filter(|&&x| x != 0).count();
        if count == 0 {
            return f.write_str("0");
        }
        let wrap = count > 1 && (imaginary || self.denominator != 1);
        if wrap {
            f.write_str(if plus { "+(" } else { "(" })?;
            plus = false;
        }
        for (x, radical) in self.coefficients.into_iter().zip(["", "√2", "√3", "√6"]) {
            if x == 0 {
                continue;
            }
            if x < 0 {
                f.write_str("-")?;
            } else if plus {
                f.write_str("+")?;
            }
            let magnitude = x.unsigned_abs();
            if magnitude != 1 || (radical.is_empty() && !(imaginary && count == 1)) {
                write!(f, "{magnitude}")?;
            }
            f.write_str(radical)?;
            plus = true;
        }
        if wrap {
            f.write_str(")")?;
        }
        if imaginary {
            f.write_str("i")?;
        }
        if self.denominator != 1 {
            write!(f, "/{}", self.denominator)?;
        }
        Ok(())
    }
}

impl fmt::Display for Surd {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.fmt_component(f, false, false)
    }
}

impl fmt::Display for ExactComplex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let has_real = self.re != Surd::ZERO;
        if has_real || self.im == Surd::ZERO {
            self.re.fmt(f)?;
        }
        if self.im != Surd::ZERO {
            self.im.fmt_component(f, true, has_real)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn canonical_components_and_display() -> Result<(), ExactError> {
        let x = Surd::new([8, -2, 4, -6], 10)?;
        let y = Surd::new([4, -1, 2, -3], 5)?;
        assert_eq!(x.coefficients(), [4, -1, 2, -3]);
        assert_eq!(x.denominator(), 5);
        assert_eq!(HashSet::from([x, y]).len(), 1);
        assert_eq!(Surd::new([0; 4], u64::MAX)?, Surd::ZERO);
        assert_eq!(
            Surd::new([i64::MIN, 0, 0, 0], 1 << 63)?,
            Surd::from_integer(-1)
        );
        assert_eq!(x.to_string(), "(4-√2+2√3-3√6)/5");
        assert_eq!(
            Surd::from_integer(i64::MIN).to_string(),
            i64::MIN.to_string()
        );
        assert_eq!(ExactComplex::ZERO.to_string(), "0");
        assert_eq!(
            ExactComplex::ONE.checked_sub(ExactComplex::I)?.to_string(),
            "1-i"
        );
        assert_eq!(root24(1).to_string(), "(√2+√6)/4+(-√2+√6)i/4");
        Ok(())
    }

    #[test]
    fn dense_products_and_conjugation() -> Result<(), ExactError> {
        let x = Surd::new([1, 2, -3, 4], 5)?;
        let y = Surd::new([-2, 1, 1, -1], 3)?;
        assert_eq!(x.checked_add(y)?, Surd::new([-7, 11, -4, 7], 15)?);
        assert_eq!(x.checked_sub(y)?, Surd::new([13, 1, -14, 17], 15)?);
        assert_eq!(x.checked_mul(y)?, Surd::new([-31, 18, 11, -10], 15)?);
        assert_eq!(Surd::SQRT_2.checked_mul(Surd::SQRT_3)?, Surd::SQRT_6);
        let z = ExactComplex::new(Surd::SQRT_2, Surd::SQRT_3);
        assert_eq!(
            z.checked_mul(z.checked_conj()?)?,
            ExactComplex::from_integer(5)
        );
        assert_eq!(z.checked_add(z)?, z.checked_scale(2)?);
        assert_eq!(z.checked_neg()?.checked_add(z)?, ExactComplex::ZERO);
        assert!((z.to_complex().norm_sqr() - 5.0).abs() < 1e-14);
        Ok(())
    }

    #[test]
    fn reduce_before_narrowing_and_reject_overflows() -> Result<(), ExactError> {
        let (m, n) = (i64::MAX, i64::MAX as u64);
        let x = Surd::new([m - 2, 0, 0, 0], 2 * n)?;
        assert_eq!(x.checked_add(x)?, Surd::new([m - 2, 0, 0, 0], n)?);
        let a = Surd::new([0, 0, 0, m], n - 1)?;
        let b = Surd::new([0, 0, 0, m - 1], n)?;
        assert_eq!(a.checked_mul(b)?, Surd::from_integer(6));
        let min = Surd::from_integer(i64::MIN);
        assert_eq!(min.checked_sub(min)?, Surd::ZERO);
        assert_eq!(Surd::new([0; 4], 0), Err(ExactError::ZeroDenominator));
        assert_eq!(min.checked_neg(), Err(ExactError::Overflow));
        assert_eq!(min.checked_sub(Surd::ONE), Err(ExactError::Overflow));
        assert_eq!(a.checked_mul(a), Err(ExactError::Overflow));
        let tiny = Surd::new([1, 0, 0, 0], u64::MAX)?;
        assert_eq!(tiny.checked_mul(tiny), Err(ExactError::Overflow));
        let z = ExactComplex::new(Surd::ONE, min);
        assert_eq!(z.checked_conj(), Err(ExactError::Overflow));
        assert_eq!(z.checked_scale(2), Err(ExactError::Overflow));
        Ok(())
    }

    #[test]
    fn exact_roots_form_the_full_cyclic_group() -> Result<(), ExactError> {
        assert_eq!(root24(0), ExactComplex::ONE);
        assert_eq!(root24(6), ExactComplex::I);
        assert_eq!(root24(1).im, Surd::new([0, -1, 0, 1], 4)?);
        let mut roots = HashSet::new();
        for i in 0..24 {
            let z = root24(i);
            assert!(roots.insert(z));
            for part in [z.re, z.im] {
                assert_eq!(part, Surd::new(part.coefficients(), part.denominator())?);
            }
            assert_eq!(z.checked_conj()?, root24((24 - i) % 24));
            let mut power = ExactComplex::ONE;
            for j in 0..24 {
                assert_eq!(z.checked_mul(root24(j))?, root24((i + j) % 24));
                power = power.checked_mul(z)?;
            }
            assert_eq!(power, ExactComplex::ONE);
        }
        Ok(())
    }
}
