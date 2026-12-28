use cryspglib::exact::{ExactComplex, ExactError, Phase, PiAngle, Surd};
use num_complex::Complex64;

#[test]
fn unwrapped_angles_retain_half_angle_signs_and_exact_ratios() -> Result<(), ExactError> {
    const THIRD: PiAngle = PiAngle::ratio::<1, 3>();
    const SIXTY: ExactComplex = THIRD.phase().exact_value().unwrap();
    assert_eq!(SIXTY.re, Surd::new([1, 0, 0, 0], 2)?);
    assert_eq!(THIRD.to_degrees(), 60.);
    assert_eq!(THIRD.checked_add(PiAngle::new(2, 3)?)?, PiAngle::PI);
    let turn = PiAngle::PI.checked_scale(2)?;
    assert_eq!(turn.phase(), PiAngle::ZERO.phase());
    assert_ne!(turn, PiAngle::ZERO);
    assert_eq!(turn.half_phase(), Phase::NEG_ONE);
    assert_eq!(
        turn.checked_sub(THIRD)?.half_phase(),
        Phase::pi_fraction(5, 6)?
    );
    let min = PiAngle::new(i64::MIN, 1)?;
    assert_eq!(min.checked_sub(min)?, PiAngle::ZERO);
    assert_eq!(min.checked_scale(-1), Err(ExactError::Overflow));
    assert_eq!(PiAngle::new(i64::MIN, 1 << 63)?.fraction(), (-1, 1));
    assert_eq!(PiAngle::new(0, 0), Err(ExactError::ZeroDenominator));
    assert_eq!(PiAngle::new(0, u64::MAX)?, PiAngle::ZERO);
    for d in 1..=48 {
        for n in -128..128 {
            let x = PiAngle::new(n, d)?;
            let y = PiAngle::new(2 * n, 2 * d)?;
            assert_eq!(x, y);
            assert_eq!(x.phase(), Phase::pi_fraction(n.into(), d.into())?);
            assert_eq!(x.half_phase().pow(2), x.phase());
            assert_eq!(x.checked_sub(THIRD)?.checked_add(THIRD)?, x);
            assert_eq!(
                x.checked_add(THIRD)?.phase(),
                x.phase().checked_mul(THIRD.phase())?
            );
        }
    }
    Ok(())
}

#[test]
fn angles_are_reduced_in_turns_before_numerical_evaluation() -> Result<(), ExactError> {
    let sixty = Phase::pi_fraction(1, 3)?;
    assert_eq!(sixty.turns(), (1, 6));
    assert_eq!(sixty, Phase::from_turns(-5, 6)?);
    assert_eq!(sixty, Phase::pi_fraction(-7, -3)?);
    assert_eq!(sixty.checked_mul(Phase::pi_fraction(1, 6)?)?, Phase::I);
    assert_eq!(sixty.checked_mul(sixty.conjugate())?, Phase::ONE);
    assert_eq!(sixty.pow(i128::MIN), Phase::from_turns(-1, 3)?);
    assert_eq!(sixty.pow(-3), Phase::NEG_ONE);
    assert_eq!(Phase::from_turns(1, 0), Err(ExactError::ZeroDenominator));
    assert_eq!(Phase::pi_fraction(1, 0), Err(ExactError::ZeroDenominator));
    assert_eq!(Phase::from_turns(i128::MIN, i128::MIN)?, Phase::ONE);
    assert_eq!(Phase::pi_fraction(i128::MIN, i128::MIN)?, Phase::NEG_ONE);
    assert_eq!(Phase::pi_fraction(1, i128::MIN), Err(ExactError::Overflow));
    let huge = Phase::pi_fraction(1, i128::MAX)?;
    assert_eq!(huge.order(), 2 * i128::MAX as u128);
    assert_eq!(huge.pow(i128::MAX), Phase::NEG_ONE);
    assert_eq!(huge.checked_mul(huge.conjugate())?, Phase::ONE);
    assert_eq!(huge.checked_mul(Phase::I), Err(ExactError::Overflow));
    let tiny = huge.to_complex();
    assert!(tiny.im > 0. && tiny.im < 2e-38);
    assert_eq!(huge.conjugate().to_complex(), tiny.conj());
    assert_eq!(huge.checked_mul(Phase::NEG_ONE)?.to_complex(), -tiny);
    Ok(())
}

#[test]
fn exact_cartesian_components_handle_cancellation_without_an_epsilon() -> Result<(), ExactError> {
    let eighth = Phase::pi_fraction(1, 4)?.exact_value().unwrap();
    let s = Surd::new([0, 1, 0, 0], 2)?;
    assert_eq!(eighth, ExactComplex::new(s, s));
    assert_eq!(eighth.checked_mul(eighth)?, ExactComplex::I);
    let third = Phase::from_turns(1, 3)?.exact_value().unwrap();
    assert_eq!(
        third
            .checked_mul(third)?
            .checked_add(third)?
            .checked_add(ExactComplex::ONE)?,
        ExactComplex::ZERO
    );
    assert_eq!(Phase::I.to_complex(), Complex64::I);
    assert_eq!(Phase::NEG_ONE.to_complex(), -Complex64::ONE);
    for denominator in 1..=129 {
        for numerator in -denominator..=denominator {
            let x = Phase::from_turns(numerator, denominator)?;
            assert_eq!(x.pow(denominator), Phase::ONE);
            assert_eq!(x.exact_value().is_some(), 24 % x.order() == 0);
            let angle = std::f64::consts::TAU * numerator as f64 / denominator as f64;
            assert!((x.to_complex() - Complex64::from_polar(1.0, angle)).norm() < 2e-15);
            for k in [-13, -1, 0, 3, 17] {
                assert_eq!(x.pow(k), Phase::from_turns(numerator * k, denominator)?);
            }
        }
    }
    Ok(())
}

#[test]
fn complex_products_cancel_before_narrowing() -> Result<(), ExactError> {
    let h = 1_i64 << 62;
    let x = ExactComplex::new(Surd::from_integer(h), Surd::ONE);
    let y = ExactComplex::new(Surd::from_integer(2), Surd::ONE);
    let expected = ExactComplex::new(Surd::from_integer(i64::MAX), Surd::from_integer(h + 2));
    assert_eq!(x.re.checked_mul(y.re), Err(ExactError::Overflow));
    assert_eq!(x.checked_mul(y), Ok(expected));
    assert_eq!(y.checked_mul(x), Ok(expected));

    // (h√2/3 + i)(−1 + i√2) = −(h+3)√2/3 + i(2h−3)/3.
    let x = ExactComplex::new(Surd::new([0, h, 0, 0], 3)?, Surd::ONE);
    let y = ExactComplex::new(Surd::from_integer(-1), Surd::SQRT_2);
    let expected = ExactComplex::new(
        Surd::new([0, -h - 3, 0, 0], 3)?,
        Surd::new([i64::MAX - 2, 0, 0, 0], 3)?,
    );
    assert_eq!(x.checked_mul(y), Ok(expected));
    assert_eq!(y.checked_mul(x), Ok(expected));

    let min_i = ExactComplex::new(Surd::ZERO, Surd::from_integer(i64::MIN));
    assert_eq!(
        min_i.checked_mul(ExactComplex::I.checked_neg()?)?,
        ExactComplex::from_integer(i64::MIN)
    );
    assert_eq!(
        min_i.checked_mul(ExactComplex::I),
        Err(ExactError::Overflow)
    );
    let t = Surd::new([1, 0, 0, 0], 1 << 32)?;
    let z = ExactComplex::new(t, t);
    assert_eq!(t.checked_mul(t), Err(ExactError::Overflow));
    assert_eq!(
        z.checked_mul(z)?,
        ExactComplex::new(Surd::ZERO, Surd::new([1, 0, 0, 0], 1 << 63)?)
    );
    Ok(())
}

#[test]
fn complex_products_reduce_before_scaling_and_check_limits() -> Result<(), ExactError> {
    // m² − 2k² = n²; scaling the unreduced product by 4 would overflow i128.
    let u = 3_000_000_001_i64;
    let (m, k, n) = (u * u + 2, 2 * u, (u * u - 2) as u64);
    assert_eq!(
        i128::from(m).pow(2) - 2 * i128::from(k).pow(2),
        i128::from(n).pow(2)
    );
    let half = Surd::new([1, 0, 0, 0], 2)?;
    let x = ExactComplex::new(Surd::new([m, k, 0, 0], n)?, half);
    let y = ExactComplex::new(Surd::new([m, -k, 0, 0], n)?, half);
    assert_eq!(
        x.checked_mul(y)?,
        ExactComplex::new(Surd::new([3, 0, 0, 0], 4)?, Surd::new([m, 0, 0, 0], n)?)
    );

    // The result is −3 + 4i/n, but the √6 product −6k² is below i128::MIN.
    let k = 5_904_283_700_961_130_691_i64;
    let n = 10_226_519_352_365_486_021_u64;
    let term = 6 * (k as u128).pow(2);
    assert_eq!(term - 4, 2 * u128::from(n).pow(2));
    assert!(term > i128::MIN.unsigned_abs());
    let x = ExactComplex::new(Surd::new([2, 0, 0, k], n)?, Surd::ONE);
    let y = ExactComplex::new(Surd::new([2, 0, 0, -k], n)?, Surd::ONE);
    assert_eq!(x.checked_mul(y), Err(ExactError::Overflow));

    let min = Surd::from_integer(i64::MIN);
    let tiny = |d| Surd::new([1, 0, 0, 0], d);
    for z in [
        ExactComplex::new(min, min),
        ExactComplex::new(min, half),
        ExactComplex::new(tiny(u64::MAX)?, tiny(u64::MAX - 1)?),
    ] {
        assert_eq!(z.checked_mul(z), Err(ExactError::Overflow));
    }
    Ok(())
}

#[test]
fn rounding_large_opposite_terms_preserves_the_sign() -> Result<(), ExactError> {
    let x = Surd::new([-6521908912666391832, 4611686018427388417, 0, 0], 1)?;
    assert!((x.to_f64() + 0.3336565994759858).abs() < 1e-16);
    let (a, b) = (6882627592338442563i64, 4866752642924153522i64);
    assert_eq!(i128::from(a).pow(2) - 2 * i128::from(b).pow(2), 1);
    let small = Surd::new([a, -b, 0, 0], 1)?;
    let large = Surd::new([a, b, 0, 0], 1)?;
    assert_eq!(small.checked_mul(large)?, Surd::ONE);
    assert!((small.to_f64() * large.to_f64() - 1.).abs() < 4e-16);
    assert_eq!(small.checked_neg()?.to_f64(), -small.to_f64());
    for mask in 1..15 {
        let coefficients = std::array::from_fn(|i| {
            if mask & (1 << i) != 0 {
                i64::MIN
            } else {
                i64::MAX
            }
        });
        let z = Surd::new(coefficients, u64::MAX)?;
        assert!(z.to_f64().is_finite());
    }
    Ok(())
}

#[cfg(feature = "irrep")]
#[test]
fn exact_bloch_factors_include_full_translations_and_signed_phases()
-> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::{
        subduction::{Rat, Vec3R, bloch_phase, exact_bloch_phase},
        types::KVector,
        wigner,
    };
    let k = KVector::new([1, 1, 0], 3);
    let delta = Vec3R::new([Rat::new(1, 4)?, Rat::new(1, 4)?, Rat::ZERO]);
    assert_eq!(k.translation_phase(&delta)?, Phase::pi_fraction(1, 3)?);
    let translated = Vec3R::new([Rat::new(1 + (1i128 << 107), 4)?, Rat::ZERO, Rat::ZERO]);
    let x = Vec3R::from_ints([1, 0, 0]);
    assert_eq!(exact_bloch_phase(&translated, &x)?, Phase::I);
    assert_eq!(bloch_phase(&translated, &x)?, Complex64::I);
    assert_eq!(
        wigner::bloch_phase(127, 0, 0, 4, &[i32::MAX, 0, 0]),
        Complex64::I
    );
    assert!(KVector::new([0; 3], 0).translation_phase(&x).is_err());
    assert!(KVector::new([1; 3], -1).exact().is_err());
    Ok(())
}

#[cfg(feature = "irrep")]
#[test]
fn bloch_products_reduce_only_complete_turns() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::subduction::{Rat, SubductionError, Vec3R, exact_bloch_phase};
    use cryspglib::irrep::types::KVector;

    let axis = |r| Vec3R::new([r, Rat::ZERO, Rat::ZERO]);
    let m = i128::MAX;
    let numerators = [i128::MIN, -m, -3, -1, 0, 1, 2, 3, m - 1, m];
    for b in 1..=4 {
        for d in 1..=4 {
            let period = b * d;
            for a in numerators {
                for c in numerators {
                    let residue = a.rem_euclid(period) * c.rem_euclid(period);
                    assert_eq!(
                        exact_bloch_phase(&axis(Rat::new(a, b)?), &axis(Rat::new(c, d)?))?,
                        Phase::from_turns(residue, period)?,
                        "{a}/{b} times {c}/{d}"
                    );
                }
            }
        }
    }
    let k = Vec3R::new([Rat::new(m, 2)?, Rat::new(m, 3)?, Rat::new(-m, 4)?]);
    assert_eq!(
        exact_bloch_phase(&k, &Vec3R::from_ints([1; 3]))?,
        Phase::from_turns(1, 12)?
    );
    assert_eq!(
        KVector::new([3, 0, 0], 4).translation_phase(&axis(Rat::from_integer(m)))?,
        Phase::I
    );
    assert_eq!(
        Rat::new(i128::MIN, 3)?.checked_mul(Rat::from_integer(-1)),
        Err(SubductionError::RationalOverflow {
            operation: "multiply"
        })
    );
    Ok(())
}

#[cfg(feature = "irrep")]
#[test]
fn bloch_products_use_the_unsigned_period_and_check_its_limits()
-> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::subduction::{Rat, SubductionError, Vec3R, exact_bloch_phase};

    let axis = |r| Vec3R::new([r, Rat::ZERO, Rat::ZERO]);
    let m = i128::MAX;
    let x = 1i128 << 64;
    // (2^64 - 1)(2^64 + 1) = 2^128 - 1, and 2^254 is congruent to 2^126.
    let k = axis(Rat::new(i128::MIN, x - 1)?);
    let t = axis(Rat::new(i128::MIN, x + 1)?);
    assert_eq!(exact_bloch_phase(&k, &t)?.turns(), (1 << 126, u128::MAX));
    let k = axis(Rat::new(m, 3)?);
    let t = axis(Rat::new(2, m)?);
    for (left, right) in [(&k, &t), (&t, &k)] {
        assert_eq!(exact_bloch_phase(left, right)?, Phase::from_turns(2, 3)?);
    }
    let k = axis(Rat::new(i128::MIN, m)?);
    let t = axis(Rat::new(m, 1 << 126)?);
    assert_eq!(exact_bloch_phase(&k, &t)?, Phase::ONE);
    let tiny = Rat::new(1, m)?;
    let sum = |r| exact_bloch_phase(&Vec3R::new([tiny, r, Rat::ZERO]), &Vec3R::from_ints([1; 3]));
    assert_eq!(
        sum(Rat::new(1, 2)?)?.turns(),
        (m as u128 + 2, 2 * m as u128)
    );
    let third = Rat::new(1, 3)?;
    assert_eq!(
        exact_bloch_phase(&axis(tiny), &axis(third)),
        Err(SubductionError::RationalOverflow {
            operation: "multiply"
        })
    );
    assert_eq!(
        sum(third),
        Err(SubductionError::RationalOverflow { operation: "add" })
    );
    Ok(())
}
