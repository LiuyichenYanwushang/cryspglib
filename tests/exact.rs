use cryspglib::exact::{ExactComplex, ExactError, Phase, Surd};
use num_complex::Complex64;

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
