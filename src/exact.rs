//! Exact rational phases and crystallographic radicals, independent of the irrep database.
//!
//! [`Phase`] stores a rotation modulo one turn, not a floating-point angle.
//! [`Surd`] stores `(a + b√2 + c√3 + d√6) / n` in canonical form. This is the
//! real field needed for all 24th roots of unity. More general rational phases
//! still compose exactly even if their components are outside this field.
//!
//! ```
//! use cryspglib::exact::{ExactComplex, ExactError, Phase, Surd};
//! let z = Phase::pi_fraction(1, 3)?;
//! assert_eq!(z, Phase::from_turns(1, 6)?);
//! assert_eq!(z.pow(3), Phase::NEG_ONE);
//! assert_eq!(z.checked_mul(z.conjugate())?, Phase::ONE);
//! let value = z.exact_value().unwrap();
//! assert_eq!(value.im, Surd::new([0, 0, 1, 0], 2)?);
//! assert_eq!(value.checked_mul(value.checked_conj()?)?, ExactComplex::ONE);
//! assert_eq!(Surd::SQRT_2.checked_mul(Surd::SQRT_2)?, Surd::from_integer(2));
//! let seventh = Phase::from_turns(1, 7)?;
//! assert!(seventh.exact_value().is_none());
//! assert_eq!(seventh.pow(7), Phase::ONE);
//! # Ok::<_, ExactError>(())
//! ```

use num_complex::Complex64;

mod radical;
pub(crate) use radical::gcd;
pub use radical::{ExactComplex, Surd};

/// A rational phase, coefficient or intermediate product is not representable.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum ExactError {
    #[error("zero denominator")]
    ZeroDenominator,
    #[error("exact arithmetic overflow")]
    Overflow,
}

/// A signed rational multiple of π, **without** reduction modulo a turn.
/// Keep the angle until after taking any half angle: `2π` and `0` have
/// identical phases but opposite half-angle phases.
///
/// ```
/// use cryspglib::exact::{ExactError, Phase, PiAngle, Surd};
/// const THIRD: PiAngle = PiAngle::ratio::<1, 3>();
/// const SIXTY: Phase = THIRD.phase();
/// assert_eq!(SIXTY.exact_value().unwrap().im, Surd::new([0, 0, 1, 0], 2)?);
/// let turn = THIRD.checked_scale(6)?;
/// assert_ne!(turn, PiAngle::ZERO);
/// assert_eq!(turn.phase(), Phase::ONE);
/// assert_eq!(turn.half_phase(), Phase::NEG_ONE);
/// # Ok::<(), ExactError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PiAngle {
    numerator: i64,
    denominator: u64,
}

impl PiAngle {
    pub const ZERO: Self = Self {
        numerator: 0,
        denominator: 1,
    };
    pub const PI: Self = Self {
        numerator: 1,
        denominator: 1,
    };

    /// An angle `Nπ/D` known at compile time. Use [`Self::new`] for runtime ratios.
    ///
    /// ```compile_fail,E0080
    /// use cryspglib::exact::PiAngle;
    /// const INVALID: PiAngle = PiAngle::ratio::<1, 0>();
    /// ```
    pub const fn ratio<const N: i64, const D: u64>() -> Self {
        const {
            match Self::new(N, D) {
                Ok(angle) => angle,
                Err(_) => panic!("an angle needs a nonzero denominator"),
            }
        }
    }

    /// `numerator * π / denominator`, with the sign in the numerator.
    pub const fn new(numerator: i64, denominator: u64) -> Result<Self, ExactError> {
        if denominator == 0 {
            return Err(ExactError::ZeroDenominator);
        }
        let common = gcd(numerator.unsigned_abs() as u128, denominator as u128);
        Ok(Self {
            numerator: (numerator as i128 / common as i128) as i64,
            denominator: denominator / common as u64,
        })
    }

    /// The normalized coefficient of π, not a number of turns.
    pub const fn fraction(self) -> (i64, u64) {
        (self.numerator, self.denominator)
    }

    pub const fn phase(self) -> Phase {
        self.exponential(2)
    }

    /// `exp(i θ/2)`, retaining the sign determined by the winding of θ.
    pub const fn half_phase(self) -> Phase {
        self.exponential(4)
    }

    const fn exponential(self, divisor: u128) -> Phase {
        let period = divisor * self.denominator as u128;
        let value = Phase::reduce(self.numerator.unsigned_abs() as u128 % period, period);
        if self.numerator < 0 {
            value.conjugate()
        } else {
            value
        }
    }

    pub fn checked_add(self, other: Self) -> Result<Self, ExactError> {
        self.combine(other, false)
    }

    pub fn checked_sub(self, other: Self) -> Result<Self, ExactError> {
        self.combine(other, true)
    }

    fn combine(self, other: Self, subtract: bool) -> Result<Self, ExactError> {
        let (a, b) = (self.denominator, other.denominator);
        let g = gcd(a.into(), b.into()) as u64;
        let x = i128::from(self.numerator) * i128::from(b / g);
        let y = i128::from(other.numerator) * i128::from(a / g);
        let n = if subtract {
            x.checked_sub(y)
        } else {
            x.checked_add(y)
        }
        .ok_or(ExactError::Overflow)?;
        let reduce = gcd(n.unsigned_abs(), g.into()) as u64;
        let numerator = i64::try_from(n / i128::from(reduce)).map_err(|_| ExactError::Overflow)?;
        let denominator = (a / g)
            .checked_mul(b / reduce)
            .ok_or(ExactError::Overflow)?;
        Ok(Self {
            numerator,
            denominator,
        })
    }

    pub fn checked_scale(self, factor: i64) -> Result<Self, ExactError> {
        let reduce = gcd(factor.unsigned_abs().into(), self.denominator.into()) as u64;
        let product = i128::from(self.numerator) * (i128::from(factor) / i128::from(reduce));
        let numerator = i64::try_from(product).map_err(|_| ExactError::Overflow)?;
        Ok(Self {
            numerator,
            denominator: self.denominator / reduce,
        })
    }

    /// Convert the unwrapped angle to numerical degrees.
    pub fn to_degrees(self) -> f64 {
        (i128::from(self.numerator) * 180) as f64 / self.denominator as f64
    }
}

/// `exp(2πi · numerator / order)`, with a reduced exponent in `[0, 1)`.
/// No constructor accepts an approximate floating-point input.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Phase {
    numerator: u128,
    order: u128,
}

impl Phase {
    pub const ONE: Self = Self {
        numerator: 0,
        order: 1,
    };
    pub const NEG_ONE: Self = Self {
        numerator: 1,
        order: 2,
    };
    pub const I: Self = Self {
        numerator: 1,
        order: 4,
    };

    /// `exp(2πi · n/d)`; whole turns are discarded before any numerical evaluation.
    pub fn from_turns(n: i128, d: i128) -> Result<Self, ExactError> {
        let phase = Self::from_turns_with_order(n, d.unsigned_abs())?;
        Ok(if d < 0 { phase.conjugate() } else { phase })
    }

    pub(crate) fn from_turns_with_order(n: i128, order: u128) -> Result<Self, ExactError> {
        if order == 0 {
            return Err(ExactError::ZeroDenominator);
        }
        let phase = Self::reduce(n.unsigned_abs() % order, order);
        Ok(if n < 0 { phase.conjugate() } else { phase })
    }

    /// `exp(iπ · n/d)`. The rational is halved **before** reducing modulo a turn.
    pub fn pi_fraction(n: i128, d: i128) -> Result<Self, ExactError> {
        if n % 2 == 0 {
            return Self::from_turns(n / 2, d);
        }
        if d == 0 {
            return Err(ExactError::ZeroDenominator);
        }
        let order = d
            .unsigned_abs()
            .checked_mul(2)
            .ok_or(ExactError::Overflow)?;
        let phase = Self::reduce(n.unsigned_abs() % order, order);
        Ok(if (n < 0) != (d < 0) {
            phase.conjugate()
        } else {
            phase
        })
    }

    const fn reduce(numerator: u128, order: u128) -> Self {
        let common = gcd(numerator, order);
        Self {
            numerator: numerator / common,
            order: order / common,
        }
    }

    /// Reduced, nonnegative fraction of a full turn.
    pub const fn turns(self) -> (u128, u128) {
        (self.numerator, self.order)
    }

    /// Least positive power equal to one.
    pub const fn order(self) -> u128 {
        self.order
    }

    pub const fn conjugate(self) -> Self {
        if self.numerator == 0 {
            self
        } else {
            Self {
                numerator: self.order - self.numerator,
                ..self
            }
        }
    }

    /// Compose phases. The common period must fit `u128`.
    pub fn checked_mul(self, other: Self) -> Result<Self, ExactError> {
        let common = gcd(self.order, other.order);
        let scale = other.order / common;
        let order = self.order.checked_mul(scale).ok_or(ExactError::Overflow)?;
        let left = self.numerator * scale;
        let right = other.numerator * (self.order / common);
        Ok(Self::reduce(add_mod(left, right, order), order))
    }

    /// Raise to a signed integer power without ever multiplying two large unreduced integers.
    pub fn pow(self, exponent: i128) -> Self {
        let mut k = exponent.unsigned_abs() % self.order;
        let mut factor = self.numerator;
        let mut n = 0;
        while k != 0 {
            if k & 1 == 1 {
                n = add_mod(n, factor, self.order);
            }
            factor = add_mod(factor, factor, self.order);
            k >>= 1;
        }
        let value = Self::reduce(n, self.order);
        if exponent < 0 {
            value.conjugate()
        } else {
            value
        }
    }

    /// Cartesian components in `Q(√2,√3,i)` precisely when the order divides 24.
    pub const fn exact_value(self) -> Option<ExactComplex> {
        if 24u128.is_multiple_of(self.order) {
            Some(radical::root24((self.numerator * (24 / self.order)) as u8))
        } else {
            None
        }
    }

    /// Explicitly round to a numerical complex value. Axial zeros stay exactly zero.
    pub fn to_complex(self) -> Complex64 {
        if let Some(value) = self.exact_value() {
            return value.to_complex();
        }
        // Fold into the first octant in integers, preserving small deviations from an axis.
        let d = self.order;
        let mut n = self.numerator;
        let mut fold = || {
            let reflect = n > d - n;
            if reflect {
                n = d - n;
            }
            n *= 2;
            reflect
        };
        let neg_im = fold();
        let neg_re = fold();
        let swap = fold();
        let angle = std::f64::consts::FRAC_PI_4 * (n as f64 / d as f64);
        let (mut im, mut re) = angle.sin_cos();
        if swap {
            std::mem::swap(&mut re, &mut im);
        }
        Complex64::new(if neg_re { -re } else { re }, if neg_im { -im } else { im })
    }
}

fn add_mod(a: u128, b: u128, modulus: u128) -> u128 {
    if a >= modulus - b {
        a - (modulus - b)
    } else {
        a + b
    }
}

impl std::fmt::Display for Phase {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            Self::ONE => f.write_str("1"),
            Self::NEG_ONE => f.write_str("-1"),
            Self::I => f.write_str("i"),
            p if p == Self::I.conjugate() => f.write_str("-i"),
            p => write!(f, "exp(2πi·{}/{})", p.numerator, p.order),
        }
    }
}
