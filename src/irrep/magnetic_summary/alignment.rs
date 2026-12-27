use num_complex::Complex64;
use thiserror::Error;

use super::{
    MagneticIrrepError, MagneticIrrepSummary, MagneticKPointSummary, MagneticLittleGroupOperation,
    TRANSLATION_TOLERANCE,
};
use crate::coordinates::{DataHall, FrameError, InputCell, KPoint, Transform};
use crate::exact::Phase;
use crate::irrep::corep::cached_unitary_subgroup_with_hall;
use crate::irrep::subduction::{
    Lattice, Mat3R, Rat, SOURCE_TRANSLATION_GRID, SubductionError, Vec3R, exact_primitive_basis,
};
use crate::irrep::types::KVector;
use crate::irrep::wigner::SettingTransform;
use crate::mathfunc::{Mat3, Vec3, mat_get_determinant_i3_wide, mat_multiply_matrix_vector_d3};
use crate::operation_group::MagneticOperationSetError;
use crate::operation_group::scoped::{QuotientElem, Scope};
use crate::{SymmetryOp, SymmetryOps, UniNumber, ValidatedMagneticOperationSet};

/// The first magnetic database Hall setting of a UNI, not the unitary subgroup's data Hall.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MagneticHall {}

/// Why a magnetic table could not be aligned with the supplied input operations.
#[derive(Debug, Error)]
pub enum AlignmentError {
    #[error(transparent)]
    Summary(#[from] MagneticIrrepError),
    #[error(transparent)]
    Frame(#[from] FrameError),
    #[error(transparent)]
    Geometry(#[from] SubductionError),
    #[error("invalid magnetic database group: {0}")]
    Database(#[from] Box<MagneticOperationSetError>),
    #[error("matching tolerance must be finite, positive and at most {TRANSLATION_TOLERANCE}")]
    InvalidTolerance,
    #[error("input to first magnetic Hall must preserve the conventional cell lattice (GL(3,Z))")]
    ChangedCell,
    #[error("UNI {uni} requires {expected} magnetic representatives, received {actual}")]
    Order {
        uni: UniNumber,
        expected: usize,
        actual: usize,
    },
    #[error("input operation {index} cannot be resolved in the first magnetic Hall setting")]
    Transform { index: usize },
    #[error("database operation {index} has {count} input matches, expected exactly one")]
    Matches { index: usize, count: usize },
    #[error("input operation {index} matches more than one database operation")]
    Reused { index: usize },
    #[error("alignment does not preserve database product ({left}, {right})")]
    Product { left: usize, right: usize },
    #[error("operation {index} does not give a lattice shift in the unitary data Hall")]
    Shift { index: usize },
}

/// Strict UNI summary with a complete first-Hall bijection to one magnetic input group.
#[derive(Debug)]
pub struct AlignedSummary<'g> {
    summary: MagneticIrrepSummary,
    input_to_data: Transform<InputCell, DataHall>,
    matches: Vec<Matched<'g>>,
}

#[derive(Debug, Clone, Copy)]
struct Matched<'g> {
    element: QuotientElem<'g>,
    shift: Vec3R,
    residual: Vec3,
}

/// One generated point, without exposing a mutable copy of its column map.
#[derive(Debug, Clone, Copy)]
pub struct AlignedPoint<'a, 'g> {
    binding: &'a AlignedSummary<'g>,
    point: &'a MagneticKPointSummary,
}

/// One table column paired with the actual normalized input representative.
#[derive(Debug, Clone, Copy)]
pub struct AlignedColumn<'a, 'g> {
    operation: &'a MagneticLittleGroupOperation,
    matched: Matched<'g>,
    coords: (i8, i8, i8, i8),
}

impl<'g> AlignedSummary<'g> {
    pub fn summary(&self) -> &MagneticIrrepSummary {
        &self.summary
    }

    /// The composed map; its origin has not been reduced modulo the cell.
    pub fn input_to_data(&self) -> &Transform<InputCell, DataHall> {
        &self.input_to_data
    }

    pub fn points(
        &self,
    ) -> impl ExactSizeIterator<Item = AlignedPoint<'_, 'g>> + DoubleEndedIterator {
        self.summary.kpoints.iter().map(|point| AlignedPoint {
            binding: self,
            point,
        })
    }
}

impl<'a, 'g> AlignedPoint<'a, 'g> {
    pub fn summary(self) -> &'a MagneticKPointSummary {
        self.point
    }

    /// Pull back the unitary subgroup's data-Hall wave vector without wrapping.
    pub fn input_coordinate(self) -> Result<KPoint<InputCell>, FrameError> {
        let (x, y, z, d) = self.point.coords;
        let k = KPoint::try_new([x, y, z].map(|n| f64::from(n) / f64::from(d)))?;
        self.binding.input_to_data.pullback_k(k)
    }

    /// In the original character-column order, not input or conjugacy-class order.
    pub fn columns(
        self,
    ) -> impl ExactSizeIterator<Item = AlignedColumn<'a, 'g>> + DoubleEndedIterator {
        self.point
            .operations
            .iter()
            .map(move |operation| AlignedColumn {
                operation,
                matched: self.binding.matches[operation.magnetic_operation_index],
                coords: self.point.coords,
            })
    }
}

impl<'a, 'g> AlignedColumn<'a, 'g> {
    pub fn operation(self) -> &'a MagneticLittleGroupOperation {
        self.operation
    }

    /// The element in the caller's validated group, not the database index.
    pub fn element(self) -> QuotientElem<'g> {
        self.matched.element
    }

    /// `t_transformed = t_column + shift + residual`. A centring vector may be fractional.
    pub fn shift(self) -> Vec3R {
        self.matched.shift
    }

    /// Translation matching residual in data-Hall coordinates.
    pub fn residual(self) -> Vec3 {
        self.matched.residual
    }

    /// The geometric factor φ = exp(+2πi k·shift), excluding the matching residual.
    /// With positive translation phases, χ(transformed) = φ χ(column); with negative
    /// phases it is χ(column) = φ χ(transformed). This does not fix spinor gauges.
    /// Antiunitary columns have no linear trace to rephase.
    pub fn unitary_trace_phase(self) -> Option<Complex64> {
        self.exact_trace_phase().map(Phase::to_complex)
    }

    /// The same factor as an exact root of unity, before evaluating any trigonometry.
    pub fn exact_trace_phase(self) -> Option<Phase> {
        if self.operation.time_reversal {
            return None;
        }
        let (x, y, z, d) = self.coords;
        Some(
            KVector::new([x, y, z], d)
                .translation_phase(&self.matched.shift)
                .expect("verified i8 k and bounded twelfth-grid shifts fit i128"),
        )
    }
}

impl<'g> Scope<'g> {
    /// Align a strict UNI table with this group's normalized representatives.
    /// `input_to_msg` must end at the UNI's **first** magnetic Hall setting. Its linear
    /// part must be integral and unimodular; this is a passive coordinate change, not
    /// a test of physical mirror symmetry. Each translation component must match in
    /// that frame within `0 < tolerance <= 1e-5`, including a roundoff allowance.
    /// No setting search, unfolding, spin lift or orbital sewing is done.
    ///
    /// ```
    /// use cryspglib::{SymmetryOps, UniNumber, ValidatedMagneticOperationSet};
    /// use cryspglib::coordinates::Transform;
    /// use cryspglib::irrep::magnetic_summary::AlignmentError;
    /// let uni = UniNumber::try_from(22)?;
    /// let mut ops = SymmetryOps::from_magnetic_database(uni.get())?;
    /// ops.operations.reverse();
    /// let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    /// let frame = Transform::try_new([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]], [0.;3])?;
    /// set.with_scope(|g| {
    ///     let table = g.bind_irreps(uni, &frame, 1e-8)?;
    ///     for point in table.points() {
    ///         let k = point.input_coordinate()?;
    ///         for column in point.columns() {
    ///             let op = g.operation(column.element());
    ///             assert_eq!(op.time_reversal, column.unitary_trace_phase().is_none());
    ///             println!("{k:?} {:?} {:?}", op.rotation, column.shift());
    ///         }
    ///     }
    ///     Ok::<_, AlignmentError>(())
    /// })?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    /// ```compile_fail,E0308
    /// use cryspglib::{UniNumber, operation_group::scoped::Scope};
    /// use cryspglib::coordinates::{InputCell, StandardCell, Transform};
    /// fn wrong(g: Scope<'_>, u: UniNumber, t: Transform<InputCell, StandardCell>) {
    ///     let _ = g.bind_irreps(u, &t, 1e-8);
    /// }
    /// ```
    pub fn bind_irreps(
        &self,
        uni: UniNumber,
        input_to_msg: &Transform<InputCell, MagneticHall>,
        tolerance: f64,
    ) -> Result<AlignedSummary<'g>, AlignmentError> {
        if !(tolerance > 0.0 && tolerance <= TRANSLATION_TOLERANCE) {
            return Err(AlignmentError::InvalidTolerance);
        }
        let database = SymmetryOps::from_uni_number(uni)
            .map_err(|_| MagneticIrrepError::MissingMagneticOperations(uni.get()))?;
        let actual = self.elements().len();
        if actual != database.len() {
            return Err(AlignmentError::Order {
                uni,
                expected: database.len(),
                actual,
            });
        }
        let input = self.first_hall_images(input_to_msg, tolerance)?;
        let subgroup = cached_unitary_subgroup_with_hall(uni.get())
            .ok_or(MagneticIrrepError::MissingUnitarySubgroup(uni.get()))?;
        let data = subgroup.msg_to_data.as_ref().ok_or(
            MagneticIrrepError::OperationSettingTransformFailed(uni.get()),
        )?;
        let input_to_data = input_to_msg.then(Transform::try_new(data.basis, data.origin)?)?;
        let lattice = Lattice::new(exact_primitive_basis(subgroup.sg as u8)?)?;
        let linear = exact_linear(&data.basis)?;
        let mut matches = Vec::with_capacity(actual);
        let mut used = vec![false; actual];
        // Match before changing cells: two distinct UNI 22 operations reduce to the same data-Hall Seitz pair.
        for (index, op) in database.iter().enumerate() {
            let mut hits = input
                .iter()
                .filter(|candidate| candidate.matches(op, tolerance));
            let Some(&FirstHallImage { element, image, .. }) = hits.next() else {
                return Err(AlignmentError::Matches { index, count: 0 });
            };
            let count = 1 + hits.count();
            if count != 1 {
                return Err(AlignmentError::Matches { index, count });
            }
            if std::mem::replace(&mut used[element.index()], true) {
                return Err(AlignmentError::Reused {
                    index: element.index(),
                });
            }
            let delta: Vec3 = std::array::from_fn(|j| image.translation[j] - op.translation[j]);
            let n = delta.map(f64::round);
            let integer_shift = n.map(|v| v as i32);
            if integer_shift.map(f64::from) != n {
                return Err(AlignmentError::Shift { index });
            }
            let (_, unreduced) = data
                .transform_seitz_unreduced(&op.rotation, &op.translation)
                .ok_or(AlignmentError::Shift { index })?;
            let cell = unreduced.map(|t| (t - t.rem_euclid(1.)).round() as i32);
            let shift = linear
                .checked_mul_vector(&Vec3R::from_ints(integer_shift))?
                .checked_add(&Vec3R::from_ints(cell))?;
            if !lattice.contains(&shift)? {
                return Err(AlignmentError::Shift { index });
            }
            let residual = mat_multiply_matrix_vector_d3(
                &data.basis,
                &std::array::from_fn(|j| delta[j] - n[j]),
            );
            matches.push(Matched {
                element,
                shift,
                residual,
            });
        }
        let canonical =
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&database, TRANSLATION_TOLERANCE)
                .map_err(Box::new)?;
        canonical.with_scope(|db| {
            for a in db.elements() {
                for b in db.elements() {
                    let left = a.index();
                    let right = b.index();
                    if self.product(matches[left].element, matches[right].element)
                        != matches[db.product(a, b).index()].element
                    {
                        return Err(AlignmentError::Product { left, right });
                    }
                }
            }
            Ok(())
        })?;
        Ok(AlignedSummary {
            summary: uni.irrep_summary()?,
            input_to_data,
            matches,
        })
    }

    fn first_hall_images(
        &self,
        frame: &Transform<InputCell, MagneticHall>,
        tolerance: f64,
    ) -> Result<Vec<FirstHallImage<'g>>, AlignmentError> {
        let basis = *frame.matrix();
        let integer = basis.map(|row| row.map(|x| x as i32));
        if integer.map(|row| row.map(f64::from)) != basis
            || mat_get_determinant_i3_wide(&integer).abs() != 1
        {
            return Err(AlignmentError::ChangedCell);
        }
        let p = Mat3R::from_ints(integer);
        let origin = *frame.origin_shift();
        let change = SettingTransform { basis, origin };
        self.elements()
            .map(|element| {
                let op = self.operation(element);
                let index = element.index();
                let (rotation, translation) = change
                    .transform_seitz_unreduced(&op.rotation, &op.translation)
                    .ok_or(AlignmentError::Transform { index })?;
                if Mat3R::from_ints(rotation).checked_mul(&p)?
                    != p.checked_mul(&Mat3R::from_ints(op.rotation))?
                {
                    return Err(AlignmentError::Transform { index });
                }
                // Two length-three dot products and the shifts can erase a fractional mismatch.
                let roundoff: Vec3 = std::array::from_fn(|i| {
                    let magnitude: f64 = (0..3)
                        .map(|j| {
                            (basis[i][j] * op.translation[j]).abs()
                                + (f64::from(rotation[i][j]) * origin[j]).abs()
                        })
                        .sum();
                    16.0 * f64::EPSILON * (1.0 + origin[i].abs() + magnitude)
                });
                if roundoff.iter().any(|&bound| bound > tolerance) {
                    return Err(AlignmentError::Transform { index });
                }
                Ok(FirstHallImage {
                    element,
                    image: SymmetryOp::new(rotation, translation, op.kind()),
                    roundoff,
                })
            })
            .collect()
    }
}

struct FirstHallImage<'g> {
    element: QuotientElem<'g>,
    image: SymmetryOp,
    roundoff: Vec3,
}

impl FirstHallImage<'_> {
    fn matches(&self, op: &SymmetryOp, tolerance: f64) -> bool {
        self.image.rotation == op.rotation
            && self.image.kind() == op.kind()
            && (0..3).all(|j| {
                let delta = self.image.translation[j] - op.translation[j];
                (delta - delta.round()).abs() + self.roundoff[j] <= tolerance
            })
    }
}

fn exact_linear(basis: &Mat3) -> Result<Mat3R, SubductionError> {
    let mut rows = [[Rat::ZERO; 3]; 3];
    for (row, source) in rows.iter_mut().zip(basis) {
        for (value, &entry) in row.iter_mut().zip(source) {
            *value = Rat::from_grid(entry, SOURCE_TRANSLATION_GRID)?;
        }
    }
    Ok(Mat3R::new(rows))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ID: Mat3 = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    const TOLERANCE: f64 = 1e-8;

    #[test]
    fn first_hall_distinguishes_operations_identical_in_the_unitary_cell()
    -> Result<(), AlignmentError> {
        let uni = UniNumber::new(22).unwrap();
        let mut ops = SymmetryOps::from_magnetic_database(uni.get()).unwrap();
        ops.operations.reverse();
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
        set.with_scope(|g| {
            let bound = g.bind_irreps(uni, &Transform::try_new(ID, [0.; 3])?, TOLERANCE)?;
            let x = bound.points().find(|p| p.summary().label == "X").unwrap();
            let columns: Vec<_> = x.columns().collect();
            let [identity, centring] = columns[..] else {
                panic!("two X columns")
            };
            assert_eq!(identity.operation().rotation, centring.operation().rotation);
            assert_eq!(
                identity.operation().translation,
                centring.operation().translation
            );
            assert_eq!(identity.element(), g.identity());
            assert_eq!(centring.element().index(), 2);
            assert_eq!(g.operation(centring.element()).translation, [0.5, 0.5, 0.]);
            assert_eq!(identity.shift(), Vec3R::zero());
            assert_eq!(centring.shift(), Vec3R::from_ints([-1, 0, 0]));
            assert_eq!(identity.unitary_trace_phase(), Some(Complex64::ONE));
            assert!((centring.unitary_trace_phase().unwrap() + 1.).norm() < 1e-12);
            Ok(())
        })
    }

    #[test]
    fn positive_bloch_phase_uses_the_unwrapped_image_and_dual_k() -> Result<(), AlignmentError> {
        let third = 1. / 3.;
        let ops = SymmetryOps::from_parallel(
            &[
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                [[-1, -1, 0], [1, 0, 0], [0, 0, 1]],
                [[0, 1, 0], [-1, -1, 0], [0, 0, 1]],
            ],
            &[[0.; 3], [third, third, 0.], [2. * third, 2. * third, 0.]],
            &[false; 3],
        )
        .unwrap();
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
        set.with_scope(|g| {
            let frame =
                Transform::try_new([[1., 1., 0.], [0., 1., 0.], [0., 0., 1.]], [third, 0., 0.])?;
            let bound = g.bind_irreps(UniNumber::new(1231).unwrap(), &frame, TOLERANCE)?;
            let k = bound.points().find(|p| p.summary().label == "K").unwrap();
            assert_eq!(k.input_coordinate()?.components(), [third, 2. * third, 0.]);
            let c3 = k.columns().nth(1).unwrap();
            assert_eq!(c3.shift(), Vec3R::from_ints([1, 0, 0]));
            assert_eq!(
                c3.exact_trace_phase(),
                Some(Phase::from_turns(1, 3).unwrap())
            );
            let expected = Complex64::new(-0.5, 3.0_f64.sqrt() / 2.);
            assert!((c3.unitary_trace_phase().unwrap() - expected).norm() < 1e-12);
            Ok(())
        })
    }

    #[test]
    fn integer_input_shifts_can_be_fractional_data_lattice_vectors() -> Result<(), AlignmentError> {
        let uni = UniNumber::new(751).unwrap();
        let mut ops = SymmetryOps::from_magnetic_database(uni.get()).unwrap();
        for op in &mut ops.operations {
            op.translation =
                std::array::from_fn(|j| f64::from(op.rotation[j][0] - i32::from(j == 0)) / 2.);
        }
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
        set.with_scope(|g| {
            let frame = Transform::try_new(ID, [0.5, 0., 0.])?;
            let bound = g.bind_irreps(uni, &frame, TOLERANCE)?;
            let y = bound.points().find(|p| p.summary().label == "Y").unwrap();
            let c2 = y.columns().nth(1).unwrap();
            let half = Rat::new(1, 2)?;
            assert_eq!(c2.shift(), Vec3R::new([half, half, Rat::ZERO]));
            assert!((c2.unitary_trace_phase().unwrap() + 1.).norm() < 1e-12);
            assert_eq!(y.columns().nth(2).unwrap().unitary_trace_phase(), None);
            Ok(())
        })
    }

    #[test]
    fn wrong_cells_and_false_anti_translations_do_not_bind() -> Result<(), AlignmentError> {
        let uni = UniNumber::new(3).unwrap();
        let ops = SymmetryOps::from_magnetic_database(uni.get()).unwrap();
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
        set.with_scope(|g| {
            let identity = Transform::try_new(ID, [0.; 3])?;
            for tol in [0., f64::NAN, 0.5] {
                assert!(matches!(
                    g.bind_irreps(uni, &identity, tol),
                    Err(AlignmentError::InvalidTolerance)
                ));
            }
            for scale in [0.5, 2.] {
                let mut p = ID;
                p[0][0] = scale;
                let changed = Transform::try_new(p, [0.; 3])?;
                assert!(matches!(
                    g.bind_irreps(uni, &changed, TOLERANCE),
                    Err(AlignmentError::ChangedCell)
                ));
            }
            assert!(matches!(
                g.bind_irreps(UniNumber::new(2).unwrap(), &identity, TOLERANCE),
                Err(AlignmentError::Matches { count: 0, .. })
            ));
            assert!(matches!(
                g.bind_irreps(UniNumber::new(1).unwrap(), &identity, TOLERANCE),
                Err(AlignmentError::Order { .. })
            ));
            Ok(())
        })
    }

    #[test]
    fn a_large_origin_or_shear_must_not_hide_a_nonintegral_translation() {
        let uni = UniNumber::new(4).unwrap();
        let mut shear = ID;
        shear[0][1] = 2f64.powi(30);
        for (basis, origin, y) in [
            (ID, [2f64.powi(29), 0., 0.], 0.),
            (shear, [0., 0.25, 0.], 0.5),
        ] {
            let mut ops = SymmetryOps::from_magnetic_database(uni.get()).unwrap();
            let inversion = ops
                .operations
                .iter_mut()
                .find(|x| x.rotation[0][0] == -1)
                .unwrap();
            inversion.translation = [2f64.powi(-25), y, 0.];
            let set =
                ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
            let frame = Transform::try_new(basis, origin).unwrap();
            set.with_scope(|g| {
                assert!(matches!(
                    g.bind_irreps(uni, &frame, TOLERANCE),
                    Err(AlignmentError::Transform { .. })
                ));
            });
        }
    }

    #[test]
    fn a_loose_tolerance_cannot_identify_opposite_screws() {
        let ops = SymmetryOps::from_magnetic_database(1234).unwrap();
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
        let identity = Transform::try_new(ID, [0.; 3]).unwrap();
        let opposite = UniNumber::new(1237).unwrap();
        set.with_scope(|g| {
            assert!(matches!(
                g.bind_irreps(opposite, &identity, 0.34),
                Err(AlignmentError::InvalidTolerance)
            ));
            assert!(matches!(
                g.bind_irreps(opposite, &identity, TRANSLATION_TOLERANCE),
                Err(AlignmentError::Matches { count: 0, .. })
            ));
            let mut reversed = ID;
            reversed[2][2] = -1.;
            let passive = Transform::try_new(reversed, [0.; 3]).unwrap();
            g.bind_irreps(opposite, &passive, TOLERANCE).unwrap();
        });
    }

    #[test]
    #[ignore = "align all 1651 UNI tables against reversed input representatives"]
    fn audit_magnetic_column_alignment() {
        let mut points = 0;
        let mut columns = 0;
        let mut nontrivial = 0;
        let mut repeated = 0;
        let frame = Transform::try_new(ID, [0.; 3]).unwrap();
        for number in 1..=1651usize {
            let uni = UniNumber::try_from(number).unwrap();
            let mut ops = SymmetryOps::from_magnetic_database(number).unwrap();
            ops.operations.reverse();
            let set =
                ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, TOLERANCE).unwrap();
            set.with_scope(|g| {
                let bound = g
                    .bind_irreps(uni, &frame, TOLERANCE)
                    .unwrap_or_else(|e| panic!("UNI {uni}: {e}"));
                assert_eq!(bound.summary().uni, number);
                let p = bound.input_to_data().matrix();
                let s = bound.input_to_data().origin_shift();
                for k in bound.points() {
                    points += 1;
                    let point = k.summary();
                    let (a, b, c, d) = point.coords;
                    let wave = [a, b, c].map(|v| f64::from(v) / f64::from(d));
                    let expected_k: Vec3 =
                        std::array::from_fn(|i| (0..3).map(|j| wave[j] * p[j][i]).sum());
                    assert_eq!(k.input_coordinate().unwrap().components(), expected_k);
                    assert_eq!(k.columns().len(), point.operations.len());
                    if point.coords == (0, 0, 0, 1) {
                        assert_eq!(point.operations.len(), set.len());
                        repeated +=
                            usize::from(point.operations.iter().enumerate().any(|(i, x)| {
                                point.operations[..i].iter().any(|y| {
                                    y.rotation == x.rotation
                                        && y.time_reversal == x.time_reversal
                                        && y.translation == x.translation
                                })
                            }));
                    }
                    for (j, column) in k.columns().enumerate() {
                        let dst = column.operation();
                        let src = g.operation(column.element());
                        assert_eq!(dst.column, j);
                        assert_eq!(
                            dst.magnetic_operation_index + column.element().index() + 1,
                            set.len()
                        );
                        assert_eq!(src.time_reversal, dst.time_reversal);
                        let mut turns = 0.;
                        for i in 0..3 {
                            let delta = s[i] - dst.translation[i]
                                + (0..3)
                                    .map(|j| {
                                        p[i][j] * src.translation[j]
                                            - f64::from(dst.rotation[i][j]) * s[j]
                                    })
                                    .sum::<f64>();
                            assert!(
                                (delta - column.shift().get(i).to_f64() - column.residual()[i])
                                    .abs()
                                    < 1e-12
                            );
                            turns += wave[i] * delta;
                        }
                        match column.unitary_trace_phase() {
                            None => assert!(src.time_reversal),
                            Some(phase) => {
                                assert!(!src.time_reversal);
                                let expected =
                                    Complex64::from_polar(1., std::f64::consts::TAU * turns);
                                assert!((phase - expected).norm() < 1e-12);
                                nontrivial += usize::from((phase - 1.).norm() > 1e-8);
                            }
                        }
                        columns += 1;
                    }
                }
            });
        }
        eprintln!(
            "UNI alignment: points={points} columns={columns} nontrivial_phases={nontrivial} repeated={repeated}"
        );
        assert_eq!(
            (points, columns, nontrivial, repeated),
            (10390, 145192, 5662, 27)
        );
    }
}
