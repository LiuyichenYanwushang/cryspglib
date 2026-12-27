use crate::exact::ExactComplex;
use num_complex::Complex64;

use super::{CharacterError, Content, Element, Row, Solution, TOLERANCE, Table, identify, rows};

/// Dimmock–Wheeler type for the untwisted finite quotient, not a spinor type.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WignerType {
    /// Indicator +1: one copy of a self-partnered row.
    A,
    /// Indicator −1: two copies of a self-partnered row.
    B,
    /// Indicator 0: two inequivalent partner rows, each once.
    C,
}

pub(super) struct Classification {
    orbits: Vec<Orbit>,
    conjugates: Vec<usize>,
    squares: Vec<usize>,
}

struct Orbit {
    row: usize,
    partner: usize,
    kind: WignerType,
    indicator: Complex64,
}

/// One irreducible corepresentation, specified by its linear restriction and
/// Wigner type. No gauge-dependent matrix or antiunitary trace is inferred.
#[derive(Clone, Copy, Debug)]
pub struct Corepresentation<'h> {
    row: Row<'h>,
    partner: Row<'h>,
    kind: WignerType,
    indicator: Complex64,
}

impl<'h> Corepresentation<'h> {
    pub fn kind(self) -> WignerType {
        self.kind
    }

    /// The computed, unrounded sum of χ(a²)/|H| over the antiunitary coset.
    pub fn indicator(self) -> Complex64 {
        self.indicator
    }

    pub fn dimension(self) -> usize {
        match self.kind {
            WignerType::A => self.row.dimension(),
            WignerType::B | WignerType::C => 2 * self.row.dimension(),
        }
    }

    pub fn restriction(self) -> Content<'h> {
        let terms = match self.kind {
            WignerType::A => vec![(self.row, 1)],
            WignerType::B => vec![(self.row, 2)],
            WignerType::C => vec![(self.row, 1), (self.partner, 1)],
        };
        Content {
            dimension: self.dimension(),
            terms,
        }
    }

    /// The trace only exists on linear elements of this same kernel.
    pub fn character(self, h: Element<'h>) -> Complex64 {
        match self.kind {
            WignerType::A => self.row.character(h),
            WignerType::B | WignerType::C => self.row.character(h) + self.partner.character(h),
        }
    }
}

impl<'h, E: Copy> Table<'h, E> {
    /// `None` for a purely unitary source; there is then no antiunitary coset.
    /// Each type-C orbit appears only once.
    pub fn corepresentations(
        self,
    ) -> Option<impl ExactSizeIterator<Item = Corepresentation<'h>> + DoubleEndedIterator> {
        let orbits = &self.data.coreps.as_ref()?.orbits;
        let row = move |index| Row {
            basis: &self.data.solution,
            index,
            brand: self.brand,
        };
        Some(orbits.iter().map(move |orbit| Corepresentation {
            row: row(orbit.row),
            partner: row(orbit.partner),
            kind: orbit.kind,
            indicator: orbit.indicator,
        }))
    }
}

pub(super) fn classify(
    basis: &Solution,
    identity: usize,
    members: &[usize],
    local: &[Option<usize>],
    product: impl Fn(usize, usize) -> usize,
) -> Result<Classification, CharacterError> {
    let anti: Vec<_> = (0..local.len()).filter(|&x| local[x].is_none()).collect();
    let invalid = CharacterError::Unresolved {
        reason: "invalid antiunitary coset",
    };
    if anti.len() != members.len() {
        return Err(invalid);
    }
    let a = anti[0];
    let inv = *anti
        .iter()
        .find(|&&x| product(x, a) == identity && product(a, x) == identity)
        .ok_or(invalid)?;
    let conjugates: Vec<_> = members
        .iter()
        .map(|&h| {
            Element::new(
                local[product(inv, product(h, a))].expect("conjugation preserves the grade"),
            )
        })
        .collect();
    let squares: Vec<_> = anti
        .iter()
        .map(|&x| Element::new(local[product(x, x)].expect("a square is linear")))
        .collect();
    let mut orbits = Vec::new();
    let mut partners = Vec::new();
    for row in rows(basis) {
        let i = row.index();
        let j = identify(basis, |x| row.character(conjugates[x.index]).conj())?.index();
        let indicator =
            squares.iter().map(|&x| row.character(x)).sum::<Complex64>() / members.len() as f64;
        let kind = if i == j && (indicator - 1.).norm() <= TOLERANCE {
            WignerType::A
        } else if i == j && (indicator + 1.).norm() <= TOLERANCE {
            WignerType::B
        } else if i != j && indicator.norm() <= TOLERANCE {
            WignerType::C
        } else {
            return Err(CharacterError::Wigner { row: i, indicator });
        };
        partners.push(j);
        if i <= j {
            orbits.push(Orbit {
                row: i,
                partner: j,
                indicator,
                kind,
            });
        }
    }
    if partners.iter().enumerate().any(|(i, &j)| partners[j] != i) {
        return Err(CharacterError::Unresolved {
            reason: "conjugate partners are not an involution",
        });
    }
    Ok(Classification {
        orbits,
        conjugates: conjugates.into_iter().map(Element::index).collect(),
        squares: squares.into_iter().map(Element::index).collect(),
    })
}

impl Classification {
    pub(super) fn verify(
        &self,
        rows: &[Vec<ExactComplex>],
        class_of: &[usize],
    ) -> Result<(), CharacterError> {
        let invalid = || CharacterError::Unresolved {
            reason: "exact Wigner certificate failed",
        };
        for orbit in &self.orbits {
            let expected = match orbit.kind {
                WignerType::A => class_of.len() as i64,
                WignerType::B => -(class_of.len() as i64),
                WignerType::C => 0,
            };
            for (i, j) in [(orbit.row, orbit.partner), (orbit.partner, orbit.row)] {
                let mut sum = ExactComplex::ZERO;
                for &square in &self.squares {
                    sum = sum.checked_add(rows[i][class_of[square]])?;
                }
                if sum != ExactComplex::from_integer(expected) {
                    return Err(invalid());
                }
                for (x, &conjugate) in self.conjugates.iter().enumerate() {
                    if rows[i][class_of[conjugate]].checked_conj()? != rows[j][class_of[x]] {
                        return Err(invalid());
                    }
                }
                if i == j {
                    break;
                }
            }
        }
        Ok(())
    }
}
