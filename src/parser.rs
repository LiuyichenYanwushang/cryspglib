//! Parser for POSCAR-like structure files.

use std::str::SplitWhitespace;

use crate::SymError::{self, InvalidInput};
use crate::mathfunc::{
    Mat3, Vec3, mat_get_determinant_d3, mat_inverse_matrix_d3, mat_multiply_matrix_vector_d3,
    mat_norm_squared_d3, mat_transpose_matrix_d3,
};

/// Parsed contents of a POSCAR-like structure file.
pub struct ParsedPoscar {
    pub lattice: Mat3,
    pub positions: Vec<Vec3>,
    pub types: Vec<i32>,
    pub magnetic_moments: Option<Vec<Vec3>>,
}

fn number(field: &str) -> Result<f64, SymError> {
    let value = field.parse::<f64>().map_err(|_| InvalidInput)?;
    let underflow = value == 0.0
        && field
            .bytes()
            .take_while(|&b| !matches!(b, b'e' | b'E'))
            .any(|b| matches!(b, b'1'..=b'9'));
    if !value.is_finite() || underflow {
        return Err(InvalidInput);
    }
    Ok(value)
}

fn vector(fields: &mut SplitWhitespace<'_>) -> Result<Vec3, SymError> {
    let mut values = [0.0; 3];
    for value in &mut values {
        *value = number(fields.next().ok_or(InvalidInput)?)?;
    }
    Ok(values)
}

/// Positive length factors along the Cartesian axes, resolved from the POSCAR scale line.
struct Scale(Vec3);

impl Scale {
    fn parse(line: &str, vectors: &Mat3) -> Result<Self, SymError> {
        let mut fields = line.split_whitespace();
        let factors = match fields.clone().count() {
            1 => {
                let value = number(line)?;
                let length = if value < 0.0 {
                    let volume = mat_get_determinant_d3(vectors).abs();
                    if !volume.is_normal() {
                        return Err(InvalidInput);
                    }
                    // The volume ratio can overflow even when the length ratio is finite.
                    (-value).cbrt() / volume.cbrt()
                } else {
                    value
                };
                [length; 3]
            }
            3 => vector(&mut fields)?,
            _ => return Err(InvalidInput),
        };
        if factors.iter().any(|&x| !x.is_finite() || x <= 0.0) {
            return Err(InvalidInput);
        }
        Ok(Self(factors))
    }

    fn apply(&self, mut xyz: Vec3) -> Result<Vec3, SymError> {
        for (value, factor) in xyz.iter_mut().zip(self.0) {
            let scaled = *value * factor;
            if !scaled.is_finite() || (*value != 0.0 && scaled == 0.0) {
                return Err(InvalidInput);
            }
            *value = scaled;
        }
        Ok(xyz)
    }
}

enum CoordinateMode {
    Direct,
    Cartesian { scale: Scale, inverse: Mat3 },
}

impl CoordinateMode {
    fn fractional(&self, xyz: Vec3) -> Result<Vec3, SymError> {
        let point = match self {
            Self::Direct => xyz,
            Self::Cartesian { scale, inverse } => {
                mat_multiply_matrix_vector_d3(inverse, &scale.apply(xyz)?)
            }
        };
        // Keep the input representative exportable with a signed 32-bit cell shift.
        let shifts = f64::from(i32::MIN)..=f64::from(i32::MAX);
        if point.iter().any(|x| !shifts.contains(&x.round())) {
            return Err(InvalidInput);
        }
        Ok(point)
    }
}

/// Parse a POSCAR structure into a column-vector lattice and fractional positions.
///
/// ```text
/// comment line
/// scale_factor
/// a1x a1y a1z
/// a2x a2y a2z
/// a3x a3y a3z
/// atom_types  (e.g. "Fe O" or "26 8")
/// atom_counts (e.g. "2 1")
/// [Selective dynamics]
/// Direct|Cartesian
/// x y z [T F T] [mx my mz]
/// ```
///
/// A negative scale specifies the target volume. One or three positive factors
/// scale both the lattice and Cartesian coordinates, never the magnetic moments.
/// Selective dynamics requires three T/F flags per atom; they are not retained.
/// An omitted moment is zero if any atom supplies one, otherwise the array is `None`.
/// `!` and `#` introduce comments. Additional data blocks are not supported.
///
/// # Errors
/// Returns [`SymError::InvalidInput`] on malformed or numerically invalid input.
pub fn parse_poscar(data: &str) -> Result<ParsedPoscar, SymError> {
    let mut lines = data
        .lines()
        .skip(1)
        .map(|line| line.split(['!', '#']).next().unwrap_or_default().trim());
    let mut header = || lines.next().ok_or(InvalidInput);
    let scale_line = header()?;
    let mut vectors = [[0.0; 3]; 3];
    for row in &mut vectors {
        let mut fields = header()?.split_whitespace();
        *row = vector(&mut fields)?;
        if fields.next().is_some() {
            return Err(InvalidInput);
        }
    }
    let scale = Scale::parse(scale_line, &vectors)?;
    for vector in &mut vectors {
        *vector = scale.apply(*vector)?;
    }
    let lattice = mat_transpose_matrix_d3(&vectors);
    if !mat_get_determinant_d3(&lattice).is_normal() {
        return Err(InvalidInput);
    }
    let largest = lattice
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let normalized = lattice.map(|row| row.map(|x| x / largest));
    if mat_get_determinant_d3(&normalized).abs() <= 32.0 * f64::EPSILON {
        return Err(InvalidInput);
    }

    let mut names = header()?.split_whitespace();
    let mut groups = Vec::new();
    let mut n_atoms = 0usize;
    for field in header()?.split_whitespace() {
        let count = field.parse::<usize>().map_err(|_| InvalidInput)?;
        n_atoms = n_atoms.checked_add(count).ok_or(InvalidInput)?;
        groups.push((element_to_number(names.next().ok_or(InvalidInput)?)?, count));
    }
    if names.next().is_some() || n_atoms == 0 || i32::try_from(n_atoms).is_err() {
        return Err(InvalidInput);
    }

    let mut label = header()?.to_ascii_lowercase();
    let selective = matches!(label.as_str(), "s" | "selective")
        || label.split_whitespace().eq(["selective", "dynamics"]);
    if selective {
        label = header()?.to_ascii_lowercase();
    }
    let mut words = label.split_whitespace();
    let keyword = words.next().ok_or(InvalidInput)?;
    if words.next().is_some_and(|suffix| suffix != "coordinates") || words.next().is_some() {
        return Err(InvalidInput);
    }
    let mode = match keyword {
        "d" | "direct" => CoordinateMode::Direct,
        "c" | "cartesian" | "k" | "kartesian" => CoordinateMode::Cartesian {
            scale,
            inverse: mat_inverse_matrix_d3(&lattice, f64::MIN_POSITIVE)
                .map_err(|_| InvalidInput)?,
        },
        _ => return Err(InvalidInput),
    };
    if n_atoms > lines.clone().count() {
        return Err(InvalidInput);
    }

    let mut types = Vec::with_capacity(n_atoms);
    let mut positions = Vec::with_capacity(n_atoms);
    let mut magnetic_moments = None;
    for (species, count) in groups {
        for _ in 0..count {
            let mut fields = lines.next().ok_or(InvalidInput)?.split_whitespace();
            let position = mode.fractional(vector(&mut fields)?)?;
            if selective {
                for _ in 0..3 {
                    if !matches!(fields.next(), Some("T" | "t" | "F" | "f")) {
                        return Err(InvalidInput);
                    }
                }
            }
            if fields.clone().next().is_some() {
                let moment = vector(&mut fields)?;
                if fields.next().is_some() || !mat_norm_squared_d3(&moment).is_finite() {
                    return Err(InvalidInput);
                }
                let moments = magnetic_moments.get_or_insert_with(|| vec![[0.0; 3]; n_atoms]);
                moments[positions.len()] = moment;
            }
            positions.push(position);
            types.push(species);
        }
    }
    if lines.any(|line| !line.is_empty()) {
        return Err(InvalidInput);
    }
    Ok(ParsedPoscar {
        lattice,
        positions,
        types,
        magnetic_moments,
    })
}

fn element_to_number(symbol: &str) -> Result<i32, SymError> {
    Ok(match symbol {
        "H" => 1,
        "He" => 2,
        "Li" => 3,
        "Be" => 4,
        "B" => 5,
        "C" => 6,
        "N" => 7,
        "O" => 8,
        "F" => 9,
        "Ne" => 10,
        "Na" => 11,
        "Mg" => 12,
        "Al" => 13,
        "Si" => 14,
        "P" => 15,
        "S" => 16,
        "Cl" => 17,
        "Ar" => 18,
        "K" => 19,
        "Ca" => 20,
        "Sc" => 21,
        "Ti" => 22,
        "V" => 23,
        "Cr" => 24,
        "Mn" => 25,
        "Fe" => 26,
        "Co" => 27,
        "Ni" => 28,
        "Cu" => 29,
        "Zn" => 30,
        "Ga" => 31,
        "Ge" => 32,
        "As" => 33,
        "Se" => 34,
        "Br" => 35,
        "Kr" => 36,
        "Rb" => 37,
        "Sr" => 38,
        "Y" => 39,
        "Zr" => 40,
        "Nb" => 41,
        "Mo" => 42,
        "Tc" => 43,
        "Ru" => 44,
        "Rh" => 45,
        "Pd" => 46,
        "Ag" => 47,
        "Cd" => 48,
        "In" => 49,
        "Sn" => 50,
        "Sb" => 51,
        "Te" => 52,
        "I" => 53,
        "Xe" => 54,
        "Cs" => 55,
        "Ba" => 56,
        "La" => 57,
        "Ce" => 58,
        "Pr" => 59,
        "Nd" => 60,
        "Pm" => 61,
        "Sm" => 62,
        "Eu" => 63,
        "Gd" => 64,
        "Tb" => 65,
        "Dy" => 66,
        "Ho" => 67,
        "Er" => 68,
        "Tm" => 69,
        "Yb" => 70,
        "Lu" => 71,
        "Hf" => 72,
        "Ta" => 73,
        "W" => 74,
        "Re" => 75,
        "Os" => 76,
        "Ir" => 77,
        "Pt" => 78,
        "Au" => 79,
        "Hg" => 80,
        "Tl" => 81,
        "Pb" => 82,
        "Bi" => 83,
        "Po" => 84,
        "At" => 85,
        "Rn" => 86,
        "Fr" => 87,
        "Ra" => 88,
        "Ac" => 89,
        "Th" => 90,
        "Pa" => 91,
        "U" => 92,
        "Np" => 93,
        "Pu" => 94,
        "Am" => 95,
        "Cm" => 96,
        "Bk" => 97,
        "Cf" => 98,
        "Es" => 99,
        "Fm" => 100,
        "Md" => 101,
        "No" => 102,
        "Lr" => 103,
        "Rf" => 104,
        "Db" => 105,
        "Sg" => 106,
        "Bh" => 107,
        "Hs" => 108,
        "Mt" => 109,
        "Ds" => 110,
        "Rg" => 111,
        "Cn" => 112,
        "Nh" => 113,
        "Fl" => 114,
        "Mc" => 115,
        "Lv" => 116,
        "Ts" => 117,
        "Og" => 118,
        _ => match symbol.parse::<i32>() {
            Ok(number @ 1..=118) => number,
            _ => return Err(InvalidInput),
        },
    })
}

#[cfg(test)]
mod tests {
    fn poscar_with_counts(counts: &str, coordinates: &str) -> String {
        format!(
            "test\n\
             1.0\n\
             1 0 0\n\
             0 1 0\n\
             0 0 1\n\
             H He\n\
             {counts}\n\
             Direct\n\
             {coordinates}"
        )
    }

    fn assert_rejected(input: &str) {
        assert!(
            matches!(
                super::parse_poscar(input),
                Err(crate::SymError::InvalidInput)
            ),
            "accepted malformed POSCAR: {input}"
        );
    }

    #[test]
    fn poscar_scales_skew_lattice_and_cartesian_positions_together() {
        for (scale, expected) in [
            ("2", [[4., 2., 2.], [0., 2., 4.], [0., 0., 8.]]),
            ("-64", [[4., 2., 2.], [0., 2., 4.], [0., 0., 8.]]),
            ("2 3 4", [[4., 2., 2.], [0., 3., 6.], [0., 0., 16.]]),
        ] {
            let header = format!("skew\n{scale}\n2 0 0\n1 1 0\n1 2 4\nFe\n1\n");
            let direct = super::parse_poscar(&format!("{header}Direct\n.25 .5 .75")).unwrap();
            assert_eq!(direct.lattice, expected);
            assert_eq!(direct.positions, [[0.25, 0.5, 0.75]]);
            assert!(direct.magnetic_moments.is_none());
            for mode in ["Cartesian", "c", "K", "kartesian"] {
                let input = format!("{header}{mode}\n1.75 2 3 1 -2 3");
                let cart = super::parse_poscar(&input).unwrap();
                assert_eq!(cart.lattice, expected);
                assert_eq!(cart.magnetic_moments, Some(vec![[1., -2., 3.]]));
                for (actual, expected) in cart.positions[0].iter().zip(direct.positions[0]) {
                    assert!((actual - expected).abs() < 1e-14, "{input}");
                }
            }
        }
    }

    #[test]
    fn poscar_target_volume_preserves_handedness_and_unwrapped_positions() {
        let input = "left\n-192\n-2 0 0\n0 3 0\n0 0 4\nSi\n1\nCartesian\n1 4.5 0";
        let parsed = super::parse_poscar(input).unwrap();
        assert_eq!(parsed.lattice, [[-4., 0., 0.], [0., 6., 0.], [0., 0., 8.]]);
        assert_eq!(parsed.positions, [[-0.5, 1.5, 0.]]);
        assert_eq!(parsed.types, [14]);
    }

    #[test]
    fn poscar_resolves_length_even_when_the_volume_ratio_overflows() {
        let input = "tiny\n-1e30\n1e-100 0 0\n0 1e-100 0\n0 0 1e-100\nC\n1\nCartesian coordinates\n5e-101 0e+10 0";
        let parsed = super::parse_poscar(input).unwrap();
        assert!((parsed.lattice[0][0] / 1e10 - 1.0).abs() < 1e-14);
        assert!((parsed.positions[0][0] - 0.5).abs() < 1e-14);
    }

    #[test]
    fn poscar_selective_flags_do_not_shift_site_moments_or_species() {
        let input = "oxide\n1\n1 0 0\n0 1 0\n0 0 1\n26 O\n2 1\nSelective\tDynamics\nd\n\
                     0 0 0 F T F ! 1 2 3\n.25 .5 .75 t f t 1 2 -3\n1 1 1 T T T # 4 5 6\n";
        let parsed = super::parse_poscar(input).unwrap();
        assert_eq!(parsed.types, [26, 26, 8]);
        assert_eq!(parsed.positions, [[0.; 3], [0.25, 0.5, 0.75], [1.; 3]]);
        assert_eq!(
            parsed.magnetic_moments,
            Some(vec![[0.; 3], [1., 2., -3.], [0.; 3]])
        );
        let crystal = crate::Crystal::from_poscar(input).unwrap();
        assert_eq!(crystal.types(), parsed.types);
        assert_eq!(crystal.moments(), parsed.magnetic_moments.as_deref());
        let no_moments = input
            .replace("Selective\tDynamics\nd", "s\nC")
            .replace("t f t 1 2 -3", "t f t");
        assert!(
            super::parse_poscar(&no_moments)
                .unwrap()
                .magnetic_moments
                .is_none()
        );
    }

    #[test]
    fn poscar_rejects_bad_headers_and_unsupported_blocks() {
        let input = poscar_with_counts("1 1", "0 0 0\n.5 .5 .5");
        for label in [
            "",
            "unknown",
            "Directly",
            "Carrot",
            "Kpoints",
            "S\nD",
            "Selective dynamics\nbad",
        ] {
            assert_rejected(&input.replace("Direct", label));
        }
        for names in ["", "H", "H He Li", "Xx He", "0 He", "H 119", "H -1"] {
            assert_rejected(&input.replace("H He", names));
        }
        assert_rejected(&poscar_with_counts("1 2", "0 0 0\n.5 .5 .5"));
        assert_rejected(&format!("{input}\n0 0 0"));
    }

    #[test]
    fn poscar_rejects_unresolved_lattices_and_bad_scales_in_both_modes() {
        for mode in ["Direct", "Cartesian"] {
            let input = poscar_with_counts("0 1", "0 0 0").replace("Direct", mode);
            for scale in [
                "0", "NaN", "inf", "-inf", "1e200", "1e-200", "1 2", "1 -2 3", "1 2 0", "1 2 3 4",
            ] {
                assert_rejected(&input.replace("1.0", scale));
            }
            for row in [
                "0 0 0",
                "0 1 0",
                "1e-20 1 0",
                "1 bad 0 0",
                "1 0 0 2",
                "NaN 0 0",
            ] {
                assert_rejected(&input.replacen("1 0 0", row, 1));
            }
        }
    }

    #[test]
    fn poscar_rejects_misaligned_partial_and_out_of_range_components() {
        for row in [
            "1 2",
            "bad 1 2 3",
            "1 bad 2 3 4 5 6",
            "0 0 NaN",
            "0 0 1e999",
            "0 0 1e-999",
            "0 0 0 1",
            "0 0 0 1 2",
            "0 0 0 1 2 3 4",
            "0 0 0 1 bad 2 3",
            "0 0 0 1 inf 3",
            "0 0 0 1 2 1e300",
            "0 0 0 T F T",
            "0 0 2147483647.5",
            "0 0 -2147483648.5",
        ] {
            assert_rejected(&poscar_with_counts("1 0", row));
        }
        for row in [
            "0 0 0",
            "0 0 0 T F",
            "0 0 0 T X F",
            "0 0 0 1 2 3",
            "0 0 0 T F F 1 2",
        ] {
            assert_rejected(&poscar_with_counts("0 1", row).replace("Direct", "S\nCartesian"));
        }
        assert_rejected("overflow\n10\n1 0 0\n0 1 0\n0 0 1\nO\n1\nC\n1e308 0 0");
        assert_rejected("underflow\n1e-40\n1 0 0\n0 1 0\n0 0 1\nO\n1\nC\n1e-300 0 0");
    }

    #[test]
    fn poscar_rejects_negative_and_malformed_counts() {
        for counts in ["-1", "2 -1", "-2147483648", "2 x 1", "2 1.5", "1e3"] {
            let input = poscar_with_counts(counts, "0 0 0\n0.5 0.5 0.5");
            assert!(super::parse_poscar(&input).is_err(), "counts={counts}");
        }
    }

    #[test]
    fn poscar_rejects_count_overflow_before_allocation() {
        for counts in [
            "18446744073709551615",
            "18446744073709551616",
            "18446744073709551615 1",
        ] {
            let input = poscar_with_counts(counts, "0 0 0");
            assert!(super::parse_poscar(&input).is_err(), "counts={counts}");
        }
    }

    #[test]
    fn poscar_rejects_zero_total_and_truncated_coordinates() {
        assert!(super::parse_poscar(&poscar_with_counts("0 0", "")).is_err());
        assert!(super::parse_poscar(&poscar_with_counts("3", "0 0 0\n0.5 0.5 0.5")).is_err());
    }

    #[test]
    fn poscar_accepts_zero_species_count_when_total_is_nonzero() {
        let parsed = super::parse_poscar(&poscar_with_counts("0 2", "0 0 0\n0.5 0.5 0.5"))
            .expect("a zero-count species does not make the structure empty");

        assert_eq!(parsed.positions.len(), 2);
        assert_eq!(parsed.types, vec![2, 2]);
    }

    #[test]
    fn poscar_valid_input_preserves_types_and_moments() {
        let parsed =
            super::parse_poscar(&poscar_with_counts("1 1", "0 0 0 1 2 3\n0.5 0.5 0.5 4 5 6"))
                .unwrap();

        assert_eq!(parsed.positions.len(), 2);
        assert_eq!(parsed.types, vec![1, 2]);
        assert_eq!(
            parsed.magnetic_moments,
            Some(vec![[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        );
    }
}
