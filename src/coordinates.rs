//! Fractional coordinates and changes of frame.
//!
//! [`Point`] and [`Translation`] live in direct space; [`KPoint`] is a
//! reciprocal-space covector. All components are column vectors. No operation
//! wraps them into a unit cell or folds them into a Brillouin zone.
//!
//! Frame tags record the convention chosen by the caller, not the identity
//! of a particular crystal or proof that two Hall settings coincide.
//!
//! ```
//! use cryspglib::coordinates::{InputCell, KPoint, Point, StandardCell, Transform, Translation};
//!
//! let change = Transform::<InputCell, StandardCell>::try_new(
//!     [[1.0, 2.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
//!     [0.25, 0.0, 0.0],
//! )?;
//! let x = Point::try_new([0.0, 0.5, 0.0])?;
//! let t = Translation::try_new([0.0, 0.5, 0.0])?;
//! assert_eq!(change.map_point(x)?.components(), [1.25, 0.5, 0.0]);
//! assert_eq!(change.map_translation(t)?.components(), [1.0, 0.5, 0.0]);
//! let k = KPoint::<StandardCell>::try_new([0.5, 0.0, 0.0])?;
//! assert_eq!(change.pullback_k(k)?.components(), [0.5, 1.0, 0.0]);
//! # Ok::<(), cryspglib::coordinates::FrameError>(())
//! ```
//!
//! A displacement cannot be mapped as a point, even in the same frame:
//!
//! ```compile_fail,E0308
//! use cryspglib::coordinates::{InputCell, StandardCell, Transform, Translation};
//! fn wrong(change: Transform<InputCell, StandardCell>, t: Translation<InputCell>) {
//!     let _ = change.map_point(t);
//! }
//! ```
//!
//! A pullback takes a wave vector in the **destination** frame:
//!
//! ```compile_fail,E0308
//! use cryspglib::coordinates::{InputCell, KPoint, StandardCell, Transform};
//! fn wrong(change: Transform<InputCell, StandardCell>, k: KPoint<InputCell>) {
//!     let _ = change.pullback_k(k);
//! }
//! ```
//!
//! A data-table Hall setting is not implicitly the standardized setting:
//!
//! ```compile_fail,E0277
//! use cryspglib::coordinates::{DataHall, KPoint, StandardCell};
//! let k = KPoint::<DataHall>::try_new([0.0; 3]).unwrap();
//! let _: KPoint<StandardCell> = k.into();
//! ```

use std::marker::PhantomData;

use crate::mathfunc::{
    Mat3, Vec3, mat_get_determinant_d3, mat_inverse_matrix_d3, mat_multiply_matrix_d3,
    mat_multiply_matrix_vector_d3, mat_transpose_matrix_d3,
};

/// Frame of the cell supplied by the caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputCell {}

/// Frame of the structural primitive cell before standardization.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PrimitiveCell {}

/// Frame of the standardized cell returned by a symmetry analysis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StandardCell {}

/// Cartesian axes associated with a particular direct-space frame `F`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cartesian<F>(PhantomData<F>);

/// Frame of the Hall setting used by a crystallographic data table.
/// This tag alone does not verify a space-group or Hall number.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataHall {}

/// Invalid coordinate or change of frame. All indices are zero-based.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum FrameError {
    /// An input or mapped coordinate contains a NaN or infinity.
    #[error("non-finite coordinate at axis {axis}")]
    NonFiniteCoordinate {
        /// Index of the invalid component.
        axis: usize,
    },
    /// The linear part of a transform contains a NaN or infinity.
    #[error("non-finite transform matrix entry at ({row}, {column})")]
    NonFiniteMatrix {
        /// Output axis of the invalid entry.
        row: usize,
        /// Input axis of the invalid entry.
        column: usize,
    },
    /// The origin shift contains a NaN or infinity.
    #[error("non-finite origin shift at axis {axis}")]
    NonFiniteOriginShift {
        /// Index of the invalid shift component in the destination frame.
        axis: usize,
    },
    /// The linear part is singular or its determinant is numerically unresolved.
    #[error("singular or numerically degenerate transform matrix")]
    SingularMatrix,
}

fn non_finite_axis(components: &Vec3) -> Option<usize> {
    components.iter().position(|x| !x.is_finite())
}

macro_rules! coordinate {
    ($name:ident, $docs:literal) => {
        #[doc = $docs]
        #[repr(transparent)]
        #[derive(Debug, PartialEq)]
        pub struct $name<F> {
            components: Vec3,
            frame: PhantomData<F>,
        }

        // The tag need not itself be Copy.
        impl<F> Copy for $name<F> {}

        impl<F> Clone for $name<F> {
            fn clone(&self) -> Self {
                *self
            }
        }

        impl<F> $name<F> {
            /// Store the supplied components in frame `F` without reduction.
            ///
            /// # Errors
            /// Returns [`FrameError::NonFiniteCoordinate`] for a NaN or infinity.
            pub fn try_new(components: Vec3) -> Result<Self, FrameError> {
                if let Some(axis) = non_finite_axis(&components) {
                    return Err(FrameError::NonFiniteCoordinate { axis });
                }
                Ok(Self {
                    components,
                    frame: PhantomData,
                })
            }

            /// Copy the components out of their frame-tagged wrapper.
            pub const fn components(&self) -> Vec3 {
                self.components
            }

            /// Borrow the three components without allowing mutation.
            pub const fn as_array(&self) -> &Vec3 {
                &self.components
            }
        }
    };
}

coordinate!(
    Point,
    "A position relative to the origin of frame `F` (fractional for cell frames)."
);
coordinate!(
    Translation,
    "A fractional displacement independent of the origin of frame `F`."
);
coordinate!(
    KPoint,
    "A wave vector in reciprocal lattice units of frame `F`."
);

#[cfg(feature = "irrep")]
impl KPoint<DataHall> {
    /// Reuse the checked components after the caller has verified that the
    /// data Hall setting and the standardized setting coincide.
    pub(crate) const fn in_standard(self) -> KPoint<StandardCell> {
        KPoint {
            components: self.components,
            frame: PhantomData,
        }
    }
}

/// A direct lattice with columns in Cartesian coordinates. Reciprocal basis
/// vectors do not include `2π`; their dot products with direct vectors are turns.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lattice<F> {
    direct: Transform<F, Cartesian<F>>,
}

impl<F> Lattice<F> {
    pub fn try_new(columns: Mat3) -> Result<Self, FrameError> {
        Ok(Self {
            direct: Transform::try_new(columns, [0.0; 3])?,
        })
    }

    pub fn columns(&self) -> &Mat3 {
        self.direct.matrix()
    }

    pub fn reciprocal_columns(&self) -> Result<Mat3, FrameError> {
        Ok(mat_transpose_matrix_d3(self.direct.inverse()?.matrix()))
    }

    pub fn to_cartesian(&self) -> &Transform<F, Cartesian<F>> {
        &self.direct
    }

    /// Transform a fractional wave vector by the inverse transpose.
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::coordinates::{InputCell, StandardCell, KPoint, Lattice};
    /// fn wrong(input: Lattice<InputCell>, k: KPoint<StandardCell>) {
    ///     let _ = input.cartesian_k(k);
    /// }
    /// ```
    pub fn cartesian_k(&self, k: KPoint<F>) -> Result<KPoint<Cartesian<F>>, FrameError> {
        self.direct.inverse()?.pullback_k(k)
    }
}

/// An affine change of coordinates from frame `A` to frame `B`.
///
/// With `x_B = P x_A + p`, displacements map as `t_B = P t_A`, whereas
/// wave vectors pull back as `k_A = Pᵀ k_B`. The origin shift affects only
/// points. Construction checks numerical validity, not crystallographic
/// equivalence of the two frames.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transform<A, B> {
    matrix: Mat3,
    origin_shift: Vec3,
    frames: PhantomData<(A, B)>,
}

impl<A, B> Transform<A, B> {
    /// Construct a change of frame with `matrix = P` and `origin_shift = p`
    /// expressed in frame `B`. Matrix indices are `[output][input]`.
    ///
    /// # Errors
    /// Rejects non-finite entries, zero rows, or an absolute determinant
    /// at most `32 * f64::EPSILON` after dividing each row by its largest
    /// absolute entry. Only the check uses this scaling.
    pub fn try_new(matrix: Mat3, origin_shift: Vec3) -> Result<Self, FrameError> {
        if let Some(axis) = non_finite_axis(&origin_shift) {
            return Err(FrameError::NonFiniteOriginShift { axis });
        }

        // Scaling prevents determinant overflow/underflow from the units alone.
        let mut scaled = matrix;
        for (i, row) in scaled.iter_mut().enumerate() {
            if let Some(column) = non_finite_axis(row) {
                return Err(FrameError::NonFiniteMatrix { row: i, column });
            }
            let scale = row.iter().fold(0.0_f64, |max, v| max.max(v.abs()));
            if scale == 0.0 {
                return Err(FrameError::SingularMatrix);
            }
            for value in row {
                *value /= scale;
            }
        }
        // Six signed triple products, each bounded by one after scaling.
        if mat_get_determinant_d3(&scaled).abs() <= 32.0 * f64::EPSILON {
            return Err(FrameError::SingularMatrix);
        }
        Ok(Self {
            matrix,
            origin_shift,
            frames: PhantomData,
        })
    }

    /// Linear part P of `x_B = P x_A + p`, indexed `[output][input]`.
    pub const fn matrix(&self) -> &Mat3 {
        &self.matrix
    }

    /// Origin shift p in the destination frame, without lattice reduction.
    pub const fn origin_shift(&self) -> &Vec3 {
        &self.origin_shift
    }

    fn affine(&self, components: &Vec3) -> Vec3 {
        let linear = mat_multiply_matrix_vector_d3(&self.matrix, components);
        std::array::from_fn(|i| linear[i] + self.origin_shift[i])
    }

    /// Map a position forward as `x_B = P x_A + p`.
    ///
    /// # Errors
    /// Returns [`FrameError::NonFiniteCoordinate`] if the result is not finite.
    pub fn map_point(&self, point: Point<A>) -> Result<Point<B>, FrameError> {
        Point::try_new(self.affine(point.as_array()))
    }

    /// Map a displacement forward as `t_B = P t_A`, with no origin shift.
    ///
    /// # Errors
    /// Returns [`FrameError::NonFiniteCoordinate`] if the result is not finite.
    pub fn map_translation(&self, t: Translation<A>) -> Result<Translation<B>, FrameError> {
        Translation::try_new(mat_multiply_matrix_vector_d3(&self.matrix, t.as_array()))
    }

    /// Pull a wave vector back as `k_A = Pᵀ k_B` so `k_A · t_A = k_B · t_B`.
    /// The origin shift does not enter the wave vector.
    ///
    /// # Errors
    /// Returns [`FrameError::NonFiniteCoordinate`] if the result is not finite.
    pub fn pullback_k(&self, k: KPoint<B>) -> Result<KPoint<A>, FrameError> {
        let transpose = mat_transpose_matrix_d3(&self.matrix);
        KPoint::try_new(mat_multiply_matrix_vector_d3(&transpose, k.as_array()))
    }

    /// Reverse the change of frame without wrapping the origin shift.
    pub fn inverse(&self) -> Result<Transform<B, A>, FrameError> {
        // P = diag(scales) S. Invert S so a change of length units cannot overflow det(P).
        let scales = self
            .matrix
            .map(|row| row.into_iter().map(f64::abs).fold(0., f64::max));
        let normalized = std::array::from_fn(|i| self.matrix[i].map(|x| x / scales[i]));
        let mut matrix =
            mat_inverse_matrix_d3(&normalized, 0.).map_err(|_| FrameError::SingularMatrix)?;
        for row in &mut matrix {
            for (entry, scale) in row.iter_mut().zip(scales) {
                *entry /= scale;
            }
        }
        let shift = mat_multiply_matrix_vector_d3(&matrix, &self.origin_shift).map(|x| -x);
        Transform::try_new(matrix, shift)
    }

    /// Apply `self` first, then `next`. For `(P, p)` followed by `(Q, q)`,
    /// the result is `(Q P, Q p + q)`. Wave vectors pull back in reverse order.
    ///
    /// The intermediate frames must match:
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::coordinates::{InputCell, StandardCell, Transform};
    /// fn wrong(change: Transform<InputCell, StandardCell>) {
    ///     let _ = change.then(change);
    /// }
    /// ```
    ///
    /// # Errors
    /// Returns the same errors as [`Self::try_new`] for the composed values.
    pub fn then<C>(&self, next: Transform<B, C>) -> Result<Transform<A, C>, FrameError> {
        let matrix = mat_multiply_matrix_d3(&next.matrix, &self.matrix);
        Transform::try_new(matrix, next.affine(&self.origin_shift))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const P: Mat3 = [[1.0, 2.0, 0.0], [0.0, 1.0, -1.0], [0.0, 0.0, 0.5]];
    const SHIFT: Vec3 = [0.25, -0.5, 1.0];
    const X: Vec3 = [0.5, -0.25, 0.75];

    #[test]
    fn only_points_receive_the_origin_shift() -> Result<(), FrameError> {
        let change = Transform::<InputCell, StandardCell>::try_new(P, SHIFT)?;
        let x = Point::try_new(X)?;
        let t = Translation::try_new(X)?;
        let k = KPoint::try_new([0.125, 0.5, -0.25])?;
        let mapped_x: Point<StandardCell> = change.map_point(x)?;
        let mapped_t: Translation<StandardCell> = change.map_translation(t)?;
        let pulled_k: KPoint<InputCell> = change.pullback_k(k)?;
        assert_eq!(mapped_x.components(), [0.25, -1.5, 1.375]);
        assert_eq!(mapped_t.components(), [0.0, -1.0, 0.375]);
        assert_eq!(pulled_k.components(), [0.125, 0.75, -0.625]);
        let dot = |a: Vec3, b: Vec3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        assert_eq!(
            dot(pulled_k.components(), t.components()),
            dot(k.components(), mapped_t.components())
        );
        Ok(())
    }

    #[test]
    fn composition_is_forward_for_points_and_reversed_for_covectors() -> Result<(), FrameError> {
        let ab = Transform::<InputCell, StandardCell>::try_new(P, SHIFT)?;
        let bc = Transform::<StandardCell, DataHall>::try_new(
            [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]],
            [0.5, 0.25, -0.125],
        )?;
        let ac: Transform<InputCell, DataHall> = ab.then(bc)?;
        let x = Point::try_new(X)?;
        let t = Translation::try_new(X)?;
        let k = KPoint::try_new([-0.5, 0.25, 0.125])?;
        assert_eq!(ac.map_point(x)?.components(), [-1.0, 0.5, -0.25]);
        assert_eq!(ac.map_point(x)?, bc.map_point(ab.map_point(x)?)?);
        assert_eq!(
            ac.map_translation(t)?,
            bc.map_translation(ab.map_translation(t)?)?
        );
        assert_eq!(ac.pullback_k(k)?.components(), [0.25, 0.125, 0.4375]);
        assert_eq!(ac.pullback_k(k)?, ab.pullback_k(bc.pullback_k(k)?)?);
        Ok(())
    }

    #[test]
    fn non_finite_inputs_are_rejected_at_the_boundary() {
        type Change = Transform<InputCell, StandardCell>;
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let bad = [1.0, value, 0.0];
            let error = FrameError::NonFiniteCoordinate { axis: 1 };
            assert_eq!(Point::<InputCell>::try_new(bad), Err(error));
            assert_eq!(Translation::<StandardCell>::try_new(bad), Err(error));
            assert_eq!(KPoint::<DataHall>::try_new(bad), Err(error));
            assert_eq!(
                Change::try_new(P, bad),
                Err(FrameError::NonFiniteOriginShift { axis: 1 })
            );
            let mut matrix = P;
            matrix[2] = bad;
            assert_eq!(
                Change::try_new(matrix, SHIFT),
                Err(FrameError::NonFiniteMatrix { row: 2, column: 1 })
            );
        }
    }

    #[test]
    fn determinant_check_is_relative_to_the_rows() {
        type Change = Transform<InputCell, StandardCell>;
        for matrix in [
            [P[0], [0.0; 3], P[2]],
            [P[0], P[1], [2.0, 4.0, 0.0]],
            [P[0], [1.0 + f64::EPSILON, 2.0, 0.0], P[2]],
        ] {
            assert_eq!(
                Change::try_new(matrix, SHIFT),
                Err(FrameError::SingularMatrix)
            );
        }
        for scale in [1e-200, 1e200] {
            let matrix = P.map(|row| row.map(|v| v * scale));
            assert!(Change::try_new(matrix, SHIFT).is_ok());
        }
    }

    #[test]
    fn arithmetic_cannot_create_non_finite_coordinates_or_transforms() -> Result<(), FrameError> {
        type Change = Transform<InputCell, InputCell>;
        let scale = |s| [[s, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let twice = Change::try_new(scale(2.0), [0.0; 3])?;
        let huge = [f64::MAX, 0.0, 0.0];
        let error = FrameError::NonFiniteCoordinate { axis: 0 };
        assert_eq!(twice.map_point(Point::try_new(huge)?), Err(error));
        assert_eq!(
            twice.map_translation(Translation::try_new(huge)?),
            Err(error)
        );
        assert_eq!(twice.pullback_k(KPoint::try_new(huge)?), Err(error));
        let large = Change::try_new(scale(f64::MAX), [0.0; 3])?;
        assert_eq!(
            large.then(twice),
            Err(FrameError::NonFiniteMatrix { row: 0, column: 0 })
        );
        let shifted = Change::try_new(scale(1.0), huge)?;
        assert_eq!(
            shifted.then(twice),
            Err(FrameError::NonFiniteOriginShift { axis: 0 })
        );
        let tiny = Change::try_new(scale(1e-200), [0.0; 3])?;
        assert_eq!(tiny.then(tiny), Err(FrameError::SingularMatrix));
        Ok(())
    }
}
