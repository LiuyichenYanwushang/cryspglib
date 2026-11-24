//! Certified tables indexed by the ordered finite twisted group algebra.

use super::{
    Lattice, LittleCoGroup, ProjectiveTarget, Rat, StarError, Vec3R, bloch_phase, little_co_group,
};
use crate::irrep::subduction::star::arm_wave_vector;
use num_complex::Complex64;

#[path = "subduction_catalogue_finite_data.rs"]
mod data;

struct Character {
    dimension: u8,
    /// The eigenvalue turns are concatenated in representative order.
    exponents: &'static [u16],
}

struct Table {
    /// Product index and multiplier numerator over |P|, row-major.
    key: &'static [[u8; 2]],
    root_modulus: u16,
    characters: &'static [Character],
}

fn invalid(q: &Vec3R) -> StarError {
    StarError::LittleCoGroupNotClosed { q: *q.as_array() }
}

/// v = q − avg_P(R⁻ᵀq), where P is the little co-group of q, not of v.
/// The winding differences q − R⁻ᵀq are all in L*. Their sum w = n v
/// therefore pairs integrally with each product defect in L.
fn finite_key(group: &LittleCoGroup) -> Result<(Vec3R, Vec<[u8; 2]>), StarError> {
    let q = &group.q;
    let n = group.order() as i128;
    let mut winding = Vec3R::zero();
    for op in &group.representatives {
        winding = winding.checked_add(&q.checked_sub(&arm_wave_vector(q, op)?)?)?;
    }
    let order = Rat::from_integer(n);
    let [a, b, c] = *winding.as_array();
    let v = Vec3R::new([
        a.checked_div(order)?,
        b.checked_div(order)?,
        c.checked_div(order)?,
    ]);
    let mut key = Vec::with_capacity(group.order() * group.order());
    for left in &group.representatives {
        for right in &group.representatives {
            let product = left.compose(right)?;
            let i = group
                .position(product.rotation())
                .ok_or_else(|| invalid(q))?;
            let defect = product
                .translation()
                .checked_sub(group.representatives[i].translation())?;
            let mut turn = Rat::ZERO;
            for (&a, &b) in winding.as_array().iter().zip(defect.as_array()) {
                turn = turn.checked_add(a.checked_mul(b)?)?;
            }
            if turn.denominator() != 1 {
                return Err(invalid(q));
            }
            let product_index = u8::try_from(i).map_err(|_| invalid(q))?;
            let exponent = u8::try_from(turn.numerator().rem_euclid(n)).map_err(|_| invalid(q))?;
            key.push([product_index, exponent]);
        }
    }
    Ok((v, key))
}

/// Section phase C_R = χ_v(R) exp(−2πi v·t_R); multiplying by the full
/// Bloch phase at q restores the invariant part of the shift. This is not
/// an eigensolver: unknown signatures return no targets.
pub(in super::super) fn finite_projective_targets(
    child_sg: u8,
    q: &Vec3R,
    reciprocal: &Lattice,
) -> Result<Vec<ProjectiveTarget>, StarError> {
    let group = little_co_group(child_sg, q, reciprocal)?;
    let (v, key) = finite_key(&group)?;
    let Some(table) = data::TABLES.iter().find(|row| row.key == key) else {
        return Ok(Vec::new());
    };
    let phases = group
        .representatives
        .iter()
        .map(|op| bloch_phase(&v, op.translation()).map(|p| p.conj()))
        .collect::<Result<Vec<_>, _>>()?;
    let mut targets = Vec::with_capacity(table.characters.len());
    for row in table.characters {
        let d = usize::from(row.dimension);
        if d == 0 || row.exponents.len() != group.order() * d || table.root_modulus == 0 {
            return Err(invalid(q));
        }
        let constants = group
            .representatives
            .iter()
            .zip(&phases)
            .zip(row.exponents.chunks_exact(d))
            .map(|((op, phase), exponents)| {
                let chi: Complex64 = exponents
                    .iter()
                    .map(|&a| {
                        let theta =
                            std::f64::consts::TAU * f64::from(a) / f64::from(table.root_modulus);
                        Complex64::from_polar(1.0, theta)
                    })
                    .sum();
                (op.rotation(), chi * phase)
            })
            .collect();
        targets.push(ProjectiveTarget {
            dimension: row.dimension,
            constants,
        });
    }
    Ok(targets)
}
