//! Coplanar spin group: moments in a common plane and a full unitary+anti-unitary
//! finite quotient with an O(2) action on the planar order parameter.
//!
//! The magnetic order parameter is a set of vectors $\mathbf m_i$ lying in a
//! common plane.  A spin-group element is written
//! `g = [A || {W|t}] T^theta`, where `A` is the net O(2) action on the planar
//! moments (already including the sign of time reversal) and `theta` is the
//! unitary/anti-unitary flag.  Continuous spin rotations that leave the
//! moments invariant are not sampled; the returned group is the finite
//! quotient modulo that kernel.
//!
//! As for the collinear module, every physical coplanar structure has a
//! spin-only anti-unitary partner `A0 = [C2_normal T || E]`, which preserves
//! the planar moments.  The detected group contains both the unitary finite
//! quotient and its `n` anti-unitary partners.  Whether a Hamiltonian actually
//! realizes these operations (in particular the anti-unitary partners) requires
//! the absence of SOC/orbital time-reversal breaking, which the consumer
//! (Rustb) verifies separately.

use super::*;
use crate::Crystal;
use crate::cell::{Cell, TensorRank};
use crate::exact::{ExactError, Phase, Surd};
use crate::mathfunc::{
    Mat3, Mat3I, Vec3, mat_get_determinant_d3, mat_get_metric, mat_inverse_matrix_d3,
};
use crate::symmetry::get_lattice_symmetry;
use rayon::prelude::*;
use std::collections::HashMap;

const IDENTITY: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const MAX_CELL_INTEGER: f64 = (1_u64 << 52) as f64;
const MAX_IMAGES: u64 = 4096;
const ANGLE_NUMERICAL_SLACK: f64 = 512.0 * f64::EPSILON;

/// Rational-turn O(2) action on `z = x + iy` in the [`CoplanarOrder::plane_basis`] coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ExactCoplanarAction {
    multiplier: Phase,
    reflection: bool,
}

impl ExactCoplanarAction {
    pub const IDENTITY: Self = Self::rotation(Phase::ONE);

    /// Rotate by the full moment angle `θ` via `z ↦ exp(iθ) z`, not a spinor half-angle.
    pub const fn rotation(phase: Phase) -> Self {
        Self {
            multiplier: phase,
            reflection: false,
        }
    }

    /// Fix the axis `exp(iθ)` and reverse its in-plane normal via `z ↦ exp(2iθ) conj(z)`.
    pub fn reflection_about_axis(axis: Phase) -> Self {
        Self {
            multiplier: axis.pow(2),
            reflection: true,
        }
    }

    /// Image of the first basis vector, i.e. the multiplier of `z` or `conj(z)`.
    pub const fn multiplier(self) -> Phase {
        self.multiplier
    }

    /// Whether the planar coordinates are reflected, independent of [`OperationKind`].
    pub const fn is_reflection(self) -> bool {
        self.reflection
    }

    /// Act on a moment direction, subject to the common-period bound of [`Phase::checked_mul`].
    pub fn checked_apply(self, direction: Phase) -> Result<Phase, ExactError> {
        self.multiplier.checked_mul(if self.reflection {
            direction.conjugate()
        } else {
            direction
        })
    }

    /// Apply `right` first; a reflecting `self` conjugates the multiplier of `right`.
    pub fn checked_compose(self, right: Self) -> Result<Self, ExactError> {
        Ok(Self {
            multiplier: self.checked_apply(right.multiplier)?,
            reflection: self.reflection ^ right.reflection,
        })
    }

    pub const fn inverse(self) -> Self {
        if self.reflection {
            self
        } else {
            Self::rotation(self.multiplier.conjugate())
        }
    }

    /// Images of `1` and `i` as columns, available exactly when the multiplier's order divides 24.
    pub fn exact_matrix(self) -> Option<[[Surd; 2]; 2]> {
        let x = self.multiplier.exact_value()?;
        let y = self.checked_apply(Phase::I).ok()?.exact_value()?;
        Some([[x.re, y.re], [x.im, y.im]])
    }

    /// Round to a candidate for [`validate_coplanar_spin_group`], without inferring any angles.
    pub fn to_numeric(self) -> CoplanarAction {
        let u = self.multiplier.to_complex();
        CoplanarAction::from_matrix(if self.reflection {
            [[u.re, u.im], [u.im, -u.re]]
        } else {
            [[u.re, -u.im], [u.im, u.re]]
        })
    }
}

/// Net O(2) action on a coplanar magnetic order parameter.
///
/// The matrix multiplies two-component moment coordinates expressed in the
/// canonical plane basis reported by [`CoplanarOrder::plane_basis`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoplanarAction {
    matrix: [[f64; 2]; 2],
}

impl CoplanarAction {
    /// Identity on the planar order parameter.
    pub const IDENTITY: Self = Self {
        matrix: [[1.0, 0.0], [0.0, 1.0]],
    };

    /// Construct an unchecked candidate. Group validation checks `AᵀA − I` per [`SpinTolerances`].
    pub const fn from_matrix(matrix: [[f64; 2]; 2]) -> Self {
        Self { matrix }
    }

    /// The 2x2 action matrix.
    pub const fn matrix(self) -> [[f64; 2]; 2] {
        self.matrix
    }

    /// Apply the action to a two-component planar vector.
    pub fn apply(self, vector: [f64; 2]) -> [f64; 2] {
        [
            self.matrix[0][0] * vector[0] + self.matrix[0][1] * vector[1],
            self.matrix[1][0] * vector[0] + self.matrix[1][1] * vector[1],
        ]
    }

    /// Determinant of the action matrix.
    pub fn determinant(self) -> f64 {
        self.matrix[0][0] * self.matrix[1][1] - self.matrix[0][1] * self.matrix[1][0]
    }

    /// Maximum absolute entry of `A^T A - I`, or infinity for a nonfinite result.
    pub fn orthogonality_residual(self) -> f64 {
        let [[a, b], [c, d]] = self.matrix;
        let cross = a * b + c * d;
        let gram = Self::from_matrix([[a * a + c * c, cross], [cross, b * b + d * d]]);
        gram.residual(Self::IDENTITY)
    }
}

impl SpinAction for CoplanarAction {
    fn identity() -> Self {
        Self::IDENTITY
    }

    fn compose(self, right: Self) -> Self {
        let left = self.matrix;
        let right = right.matrix;
        Self {
            matrix: [
                [
                    left[0][0] * right[0][0] + left[0][1] * right[1][0],
                    left[0][0] * right[0][1] + left[0][1] * right[1][1],
                ],
                [
                    left[1][0] * right[0][0] + left[1][1] * right[1][0],
                    left[1][0] * right[0][1] + left[1][1] * right[1][1],
                ],
            ],
        }
    }

    fn inverse(self) -> Self {
        // Validated coplanar actions are orthogonal, so the inverse is the
        // transpose.  Validation rejects non-orthogonal actions explicitly.
        Self {
            matrix: [
                [self.matrix[0][0], self.matrix[1][0]],
                [self.matrix[0][1], self.matrix[1][1]],
            ],
        }
    }

    fn residual(self, other: Self) -> f64 {
        let mut residual = 0.0_f64;
        for row in 0..2 {
            for column in 0..2 {
                let difference = self.matrix[row][column] - other.matrix[row][column];
                if !difference.is_finite() {
                    return f64::INFINITY;
                }
                residual = residual.max(difference.abs());
            }
        }
        residual
    }
}

/// Validated coplanar order-parameter metadata.
#[derive(Debug, Clone)]
pub struct CoplanarOrder {
    normal: Vec3,
    basis: [Vec3; 2],
    in_plane: Vec<[f64; 2]>,
    out_of_plane: Vec<f64>,
}

impl CoplanarOrder {
    /// Unit normal to the common moment plane.
    pub const fn plane_normal(&self) -> Vec3 {
        self.normal
    }

    /// Right-handed orthonormal plane basis `[e1, e2]` with `e1 x e2 = normal`.
    pub const fn plane_basis(&self) -> [Vec3; 2] {
        self.basis
    }

    /// Moment coordinates in the canonical plane basis, in input atom order.
    pub fn in_plane_moments(&self) -> &[[f64; 2]] {
        &self.in_plane
    }

    /// Absolute out-of-plane moment residual per atom.
    pub fn out_of_plane_residuals(&self) -> &[f64] {
        &self.out_of_plane
    }
}

/// Validated full coplanar spin group (unitary and anti-unitary).
pub type CoplanarSpinGroup = SpinGroup<CoplanarAction, CoplanarOrder, Vec3>;

/// Detect the full coplanar spin group (unitary and anti-unitary) from a
/// crystal and Cartesian moments.
///
/// The moments must span a common plane; all-zero, collinear-degenerate, and
/// non-coplanar inputs are rejected.  The unitary finite quotient is found by
/// testing every lattice isometry and atom permutation, fitting the O(2)
/// action over all moments on both determinant branches and validating the
/// complete set.
/// The anti-unitary half is the spin-only partner coset `g A0` with
/// `A0 = [C2_normal T || E]`, which preserves every coplanar moment pattern.
pub fn detect_coplanar_spin_group(
    crystal: &Crystal,
    moments: &[Vec3],
    tolerances: SpinTolerances,
) -> Result<CoplanarSpinGroup, SpinGroupError> {
    let prepared = Prepared::new(crystal, moments, tolerances)?;
    prepared.map_atoms(&prepared.identity_operation(), 0)?;
    let rotations = get_lattice_symmetry(&prepared.cell, tolerances.position, -1.0);
    if rotations.is_empty() {
        return Err(SpinGroupError::StructuralSearchFailed);
    }
    let types = crystal.types();
    let anchor = (0..types.len())
        .min_by_key(|&i| types.iter().filter(|&&t| t == types[i]).count())
        .ok_or(SpinGroupError::InvalidInput {
            reason: "empty structure",
        })?;
    let mut operations = Vec::new();
    for rotation in rotations.rot {
        for target in 0..types.len() {
            if types[target] != types[anchor] {
                continue;
            }
            let affine = bounded_affine(
                &rotation,
                prepared.cell.position[anchor],
                [0.0; 3],
                prepared.cell.position[target],
            );
            if !prepared.within_position(&affine.map(|v| Bounded {
                value: 0.0,
                error: v.error * 16.0,
            }))? {
                return Err(SpinGroupError::NumericalRange {
                    context: "constructing structural candidates",
                });
            }
            let translation = affine.map(|v| (-v.value).rem_euclid(1.0));
            let operation = SpinOperation {
                rotation,
                translation,
                action: CoplanarAction::IDENTITY,
                kind: OperationKind::Unitary,
            };
            let mapping = match prepared.map_atoms(&operation, operations.len()) {
                Ok(mapping) => mapping,
                Err(SpinGroupError::AtomMappingMissing { .. }) => continue,
                Err(error) => return Err(error),
            };
            let Some(action) = prepared.solve_action(&mapping)? else {
                continue;
            };
            operations.push(SpinOperation {
                rotation,
                translation,
                action,
                kind: OperationKind::Unitary,
            });
        }
    }
    let validated = prepared.validate_operations(&operations)?;
    Ok(prepared.extend_full(validated))
}

/// Validate an explicit complete coplanar spin-group operation set.
///
/// The target may be the detected full group (unitary plus its spin-only
/// `g A0` anti-unitary partners), a closed unitary subgroup, or another closed
/// coplanar subgroup that does not contain `A0`.  The set is never pruned or
/// extended to a larger group, and its input order is retained in the returned
/// certificate.
pub fn validate_coplanar_spin_group(
    crystal: &Crystal,
    moments: &[Vec3],
    target: &[SpinOperation<CoplanarAction>],
    tolerances: SpinTolerances,
) -> Result<CoplanarSpinGroup, SpinGroupError> {
    let prepared = Prepared::new(crystal, moments, tolerances)?;
    let validated = prepared.validate_operations(target)?;
    Ok(prepared.finish_group(validated))
}

struct ValidatedCoplanar {
    operations: Vec<SpinOperation<CoplanarAction>>,
    atom_mappings: Vec<Vec<SpinAtomMapping<Vec3>>>,
    multiplication_table: Vec<Vec<SpinGroupProduct>>,
    identity_index: usize,
    inverse_indices: Vec<usize>,
}

struct Prepared<'a> {
    crystal: &'a Crystal,
    cell: Cell,
    inverse_row_bounds: Vec3,
    positions: Vec<SplitVector>,
    targets_by_type: HashMap<i32, Vec<usize>>,
    order: CoplanarOrder,
    tolerances: SpinTolerances,
    action_tolerance: f64,
}

impl<'a> Prepared<'a> {
    fn identity_operation(&self) -> SpinOperation<CoplanarAction> {
        SpinOperation {
            rotation: IDENTITY,
            translation: [0.0; 3],
            action: CoplanarAction::IDENTITY,
            kind: OperationKind::Unitary,
        }
    }

    fn new(
        crystal: &'a Crystal,
        moments: &[Vec3],
        tolerances: SpinTolerances,
    ) -> Result<Self, SpinGroupError> {
        tolerances.validate()?;
        if crystal.natom() == 0 || crystal.aperiodic_axis().is_some() {
            return Err(SpinGroupError::InvalidInput {
                reason: "need a nonempty 3D periodic cell",
            });
        }
        if moments.len() != crystal.natom() || moments.iter().flatten().any(|v| !v.is_finite()) {
            return Err(SpinGroupError::InvalidInput {
                reason: "invalid vector moment array",
            });
        }
        let lattice = crystal.lattice();
        if lattice.iter().flatten().any(|x| !x.is_finite())
            || crystal
                .positions()
                .iter()
                .flatten()
                .any(|x| !x.is_finite() || x.abs() > MAX_CELL_INTEGER)
        {
            return Err(SpinGroupError::InvalidInput {
                reason: "nonfinite lattice or unresolvable positions",
            });
        }
        let determinant = mat_get_determinant_d3(&lattice);
        if !determinant.is_finite() || determinant == 0.0 {
            return Err(SpinGroupError::InvalidInput {
                reason: "singular or unresolvable lattice",
            });
        }
        let inverse_lattice =
            mat_inverse_matrix_d3(&lattice, 0.0).map_err(|_| SpinGroupError::InvalidInput {
                reason: "singular lattice",
            })?;
        if inverse_lattice.iter().flatten().any(|x| !x.is_finite())
            || mat_get_metric(&lattice)
                .iter()
                .flatten()
                .any(|x| !x.is_finite())
        {
            return Err(SpinGroupError::InvalidInput {
                reason: "unresolvable lattice metric",
            });
        }
        let lengths = moments.iter().map(norm).collect::<Vec<_>>();
        if lengths.iter().any(|v| !v.is_finite()) {
            return Err(SpinGroupError::NumericalRange {
                context: "measuring vector moments",
            });
        }
        let mut largest = 0usize;
        for index in 1..lengths.len() {
            if lengths[index] > lengths[largest] {
                largest = index;
            }
        }
        if lengths[largest] <= tolerances.moment {
            return Err(SpinGroupError::AllZeroMoments);
        }
        if lengths[largest].is_subnormal() {
            return Err(SpinGroupError::NumericalRange {
                context: "normalizing subnormal vector moments",
            });
        }
        let e1 = moments[largest].map(|v| v / lengths[largest]);
        let mut second = None;
        let mut max_perpendicular = 0.0_f64;
        for (atom_index, moment) in moments.iter().enumerate() {
            let projection = moment[0] * e1[0] + moment[1] * e1[1] + moment[2] * e1[2];
            let perpendicular = [
                moment[0] - projection * e1[0],
                moment[1] - projection * e1[1],
                moment[2] - projection * e1[2],
            ];
            let length = norm(&perpendicular);
            if length > max_perpendicular {
                max_perpendicular = length;
                second = Some(atom_index);
            }
        }
        let degeneracy_tolerance = tolerances
            .direction
            .max(64.0 * f64::EPSILON * lengths[largest]);
        let Some(second) = second.filter(|_| max_perpendicular > degeneracy_tolerance) else {
            return Err(SpinGroupError::AmbiguousClassification {
                reason: "all moments are collinear within the coplanarity tolerance; use the collinear spin-group entry point",
            });
        };
        let projection =
            moments[second][0] * e1[0] + moments[second][1] * e1[1] + moments[second][2] * e1[2];
        let mut e2 = [
            moments[second][0] - projection * e1[0],
            moments[second][1] - projection * e1[1],
            moments[second][2] - projection * e1[2],
        ];
        let e2_length = norm(&e2);
        if !e2_length.is_finite() || e2_length == 0.0 {
            return Err(SpinGroupError::NumericalRange {
                context: "constructing the moment plane basis",
            });
        }
        e2 = e2.map(|v| v / e2_length);
        let normal = [
            e1[1] * e2[2] - e1[2] * e2[1],
            e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0],
        ];
        let normal_length = norm(&normal);
        if !normal_length.is_finite() || normal_length == 0.0 {
            return Err(SpinGroupError::NumericalRange {
                context: "constructing the moment plane normal",
            });
        }
        let normal = normal.map(|v| v / normal_length);
        let mut in_plane = Vec::with_capacity(moments.len());
        let mut out_of_plane = Vec::with_capacity(moments.len());
        for (atom_index, moment) in moments.iter().enumerate() {
            let x = moment[0] * e1[0] + moment[1] * e1[1] + moment[2] * e1[2];
            let y = moment[0] * e2[0] + moment[1] * e2[1] + moment[2] * e2[2];
            let z = moment[0] * normal[0] + moment[1] * normal[1] + moment[2] * normal[2];
            if !x.is_finite() || !y.is_finite() || !z.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "projecting vector moments onto the coplanar basis",
                });
            }
            let residual = z.abs();
            if exceeds(
                residual,
                tolerances.direction,
                "checking moment coplanarity",
            )? {
                return Err(SpinGroupError::NonCoplanar {
                    atom_index,
                    residual,
                });
            }
            in_plane.push([x, y]);
            out_of_plane.push(residual);
        }
        let positions = crystal
            .positions()
            .iter()
            .map(|&r| SplitVector::new(r))
            .collect::<Result<Vec<_>, _>>()?;
        let fractions = positions.iter().map(|r| r.fractional).collect::<Vec<_>>();
        let inverse_row_bounds = inverse_row_bounds(&lattice, &inverse_lattice)?;
        let mut cell = Cell::new(crystal.natom(), TensorRank::NoSpin);
        cell.set_cell(&lattice, &fractions, crystal.types())
            .map_err(|_| SpinGroupError::InvalidInput {
                reason: "invalid structural arrays",
            })?;
        Ok(Self {
            crystal,
            cell,
            inverse_row_bounds,
            positions,
            targets_by_type: {
                let mut targets = HashMap::<i32, Vec<usize>>::new();
                for (index, &atom_type) in crystal.types().iter().enumerate() {
                    targets.entry(atom_type).or_default().push(index);
                }
                targets
            },
            order: CoplanarOrder {
                normal,
                basis: [e1, e2],
                in_plane,
                out_of_plane,
            },
            tolerances,
            action_tolerance: tolerances.coplanar_action_tolerance(),
        })
    }

    fn image(&self, difference: Vec3) -> Result<Option<([i64; 3], Vec3)>, SpinGroupError> {
        self.image_bounded(difference.map(Bounded::exact))
    }

    fn image_bounded(
        &self,
        difference: [Bounded; 3],
    ) -> Result<Option<([i64; 3], Vec3)>, SpinGroupError> {
        let mut bounds = [[0_i64; 2]; 3];
        let mut count = 1_u64;
        for j in 0..3 {
            let radius = up_add(
                (self.inverse_row_bounds[j] * self.tolerances.position).next_up(),
                difference[j].error,
            );
            let lo = integer((difference[j].value - radius).next_down().ceil())?;
            let hi = integer((difference[j].value + radius).next_up().floor())?;
            if hi < lo {
                return Ok(None);
            }
            count = count
                .checked_mul((hi - lo + 1) as u64)
                .ok_or(SpinGroupError::ImageSearchLimit)?;
            if count > MAX_IMAGES {
                return Err(SpinGroupError::ImageSearchLimit);
            }
            bounds[j] = [lo, hi];
        }
        let mut found = None;
        for x in bounds[0][0]..=bounds[0][1] {
            for y in bounds[1][0]..=bounds[1][1] {
                for z in bounds[2][0]..=bounds[2][1] {
                    let shift = [x, y, z];
                    let residual = std::array::from_fn(|j| {
                        difference[j].add(Bounded::exact(-(shift[j] as f64)))
                    });
                    if self.within_position(&residual)? {
                        if found.is_some() {
                            return Err(SpinGroupError::AmbiguousPeriodicImage);
                        }
                        found = Some((shift, residual.map(|v| v.value)));
                    }
                }
            }
        }
        Ok(found)
    }

    fn within_position(&self, value: &[Bounded; 3]) -> Result<bool, SpinGroupError> {
        if let Some(result) =
            fast_position_decision(&self.cell.lattice, value, self.tolerances.position)
        {
            return Ok(result);
        }
        let cart = self
            .cell
            .lattice
            .map(|row| bounded_dot(row.map(Bounded::exact), *value));
        let length = bounded_norm(cart);
        if !length.value.is_finite() || !length.error.is_finite() {
            return Err(SpinGroupError::NumericalRange {
                context: "measuring a geometric residual",
            });
        }
        if length.within(self.tolerances.position) {
            return Ok(true);
        }
        if (length.value - length.error).next_down() > self.tolerances.position {
            return Ok(false);
        }
        Err(SpinGroupError::NumericalRange {
            context: "resolving distance at the tolerance boundary",
        })
    }

    fn map_atoms(
        &self,
        operation: &SpinOperation<CoplanarAction>,
        operation_index: usize,
    ) -> Result<Vec<SpinAtomMapping<Vec3>>, SpinGroupError> {
        let mut mapping = Vec::with_capacity(self.crystal.natom());
        let mut used = vec![false; self.crystal.natom()];
        let translation = SplitVector::new(operation.translation)?;
        let types = self.crystal.types();
        for (atom_index, position) in self.positions.iter().enumerate() {
            let integral = rotate_shift(&operation.rotation, position.integral);
            let predicted = bounded_affine(
                &operation.rotation,
                position.fractional,
                translation.fractional,
                [0.0; 3],
            );
            let mut found = None;
            let Some(targets) = self.targets_by_type.get(&types[atom_index]) else {
                return Err(SpinGroupError::AtomMappingMissing {
                    operation_index,
                    atom_index,
                });
            };
            for &target in targets {
                let target_position = &self.positions[target];
                let mut possible = true;
                for j in 0..3 {
                    let difference = predicted[j].value - target_position.fractional[j];
                    let residual = difference - difference.round();
                    let radius = (self.inverse_row_bounds[j] * self.tolerances.position).next_up()
                        + predicted[j].error
                        + (predicted[j].value.abs()
                            + target_position.fractional[j].abs()
                            + difference.abs())
                            * 16.0
                            * f64::EPSILON
                        + 32.0 * f64::EPSILON;
                    if difference.is_finite()
                        && residual.is_finite()
                        && radius.is_finite()
                        && residual.abs() > radius
                    {
                        possible = false;
                        break;
                    }
                }
                if !possible {
                    continue;
                }
                let difference = bounded_affine(
                    &operation.rotation,
                    position.fractional,
                    translation.fractional,
                    target_position.fractional,
                );
                if let Some((image_shift, position_residual)) = self.image_bounded(difference)? {
                    let cell_shift = checked_shift(std::array::from_fn(|j| {
                        integral[j] + i128::from(translation.integral[j])
                            - i128::from(target_position.integral[j])
                            + i128::from(image_shift[j])
                    }))?;
                    if found.is_some() {
                        return Err(SpinGroupError::AtomMappingAmbiguous {
                            operation_index,
                            atom_index,
                        });
                    }
                    found = Some(SpinAtomMapping {
                        target,
                        cell_shift,
                        position_residual,
                        moment_residual: [0.0; 3],
                    });
                }
            }
            let found = found.ok_or(SpinGroupError::AtomMappingMissing {
                operation_index,
                atom_index,
            })?;
            if used[found.target] {
                return Err(SpinGroupError::NotPermutation {
                    operation_index,
                    target_index: found.target,
                });
            }
            used[found.target] = true;
            mapping.push(found);
        }
        Ok(mapping)
    }

    fn translation_equivalent_splits(
        &self,
        left: SplitVector,
        right: SplitVector,
    ) -> Result<bool, SpinGroupError> {
        Ok(self
            .image_bounded(bounded_affine(
                &IDENTITY,
                [0.0; 3],
                left.fractional,
                right.fractional,
            ))?
            .is_some())
    }

    fn solve_action(
        &self,
        mapping: &[SpinAtomMapping<Vec3>],
    ) -> Result<Option<CoplanarAction>, SpinGroupError> {
        let moment_tolerance = self.tolerances.moment;

        // An orthogonal action cannot change moment magnitudes.  Check this
        // independently so a near-orthogonal stretch can never absorb a
        // magnitude mismatch.
        for (atom_index, atom) in mapping.iter().enumerate() {
            let source = self.order.in_plane[atom_index];
            let target = self.order.in_plane[atom.target];
            let source_magnitude = source[0].hypot(source[1]);
            let target_magnitude = target[0].hypot(target[1]);
            if !source_magnitude.is_finite() || !target_magnitude.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "measuring coplanar moment magnitudes",
                });
            }
            let difference = (source_magnitude - target_magnitude).abs();
            if !difference.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "measuring coplanar moment magnitudes",
                });
            }
            if exceeds(
                difference,
                moment_tolerance,
                "comparing coplanar moment magnitudes",
            )? {
                return Ok(None);
            }
        }

        // Orthogonal Procrustes on both determinant branches.  The cross
        // covariance only needs the in-plane moments; using all atoms avoids
        // amplifying noise through a two-anchor linear solve.
        let mut cross = [[0.0_f64; 2]; 2];
        for (atom_index, atom) in mapping.iter().enumerate() {
            let source = self.order.in_plane[atom_index];
            let target = self.order.in_plane[atom.target];
            for row in 0..2 {
                for column in 0..2 {
                    let term = source[row] * target[column];
                    if !term.is_finite() {
                        return Err(SpinGroupError::NumericalRange {
                            context: "solving a coplanar spin action",
                        });
                    }
                    cross[row][column] += term;
                    if !cross[row][column].is_finite() {
                        return Err(SpinGroupError::NumericalRange {
                            context: "solving a coplanar spin action",
                        });
                    }
                }
            }
        }

        let mut best: Option<(f64, f64, CoplanarAction)> = None;
        let branches = [
            (cross[0][0] + cross[1][1], cross[0][1] - cross[1][0], true),
            (cross[0][0] - cross[1][1], cross[0][1] + cross[1][0], false),
        ];
        for (a, b, determinant_positive) in branches {
            if !a.is_finite() || !b.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "solving a coplanar spin action",
                });
            }
            let norm = a.hypot(b);
            if !norm.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "solving a coplanar spin action",
                });
            }
            if norm == 0.0 {
                continue;
            }
            let cosine = a / norm;
            let sine = b / norm;
            let matrix = if determinant_positive {
                [[cosine, -sine], [sine, cosine]]
            } else {
                [[cosine, sine], [sine, -cosine]]
            };
            self.consider_action(mapping, CoplanarAction::from_matrix(matrix), &mut best)?;
        }
        if let Some((_, _, action)) = best {
            return Ok(Some(action));
        }

        // Test exact signed-permutation actions at 0, pi/2, pi and 3pi/2
        // before interval arithmetic.  Reconstructing these angles through
        // sin/cos can inject rounding (for example sin(pi) != 0) that flips
        // a residual sitting exactly on the user tolerance.
        for action in Self::principal_actions() {
            self.consider_action(mapping, action, &mut best)?;
        }

        // Procrustes minimizes the sum of squared residuals.  If its optimum
        // misses a narrow per-atom feasibility window, intersect the circular
        // angle constraints exactly and try an interior point of the
        // intersection.
        let mut constraints = Vec::new();
        for (atom_index, atom) in mapping.iter().enumerate() {
            let source = self.order.in_plane[atom_index];
            let target = self.order.in_plane[atom.target];
            let source_magnitude = source[0].hypot(source[1]);
            let target_magnitude = target[0].hypot(target[1]);
            if source_magnitude == 0.0 || target_magnitude == 0.0 {
                continue;
            }
            let radial_difference = (source_magnitude - target_magnitude).abs();
            let numerator =
                moment_tolerance * moment_tolerance - radial_difference * radial_difference;
            let denominator = 4.0 * source_magnitude * target_magnitude;
            if !numerator.is_finite() || !denominator.is_finite() || denominator <= 0.0 {
                return Err(SpinGroupError::NumericalRange {
                    context: "solving a coplanar spin action",
                });
            }
            let sine_half_squared = (numerator.max(0.0) / denominator).clamp(0.0, 1.0);
            if !sine_half_squared.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "solving a coplanar spin action",
                });
            }
            let alpha = 2.0 * sine_half_squared.sqrt().asin();
            if alpha >= std::f64::consts::PI {
                continue;
            }
            let source_angle = source[1].atan2(source[0]);
            let target_angle = target[1].atan2(target[0]);
            if !source_angle.is_finite() || !target_angle.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "solving a coplanar spin action",
                });
            }
            constraints.push((source_angle, target_angle, alpha));
        }
        if !constraints.is_empty() {
            let mut uncertain_feasibility = false;
            for determinant_positive in [true, false] {
                let mut intervals = vec![(0.0_f64, std::f64::consts::TAU)];
                let mut conservative = vec![(0.0_f64, std::f64::consts::TAU)];
                for &(source_angle, target_angle, alpha) in &constraints {
                    let center = if determinant_positive {
                        target_angle - source_angle
                    } else {
                        target_angle + source_angle
                    };
                    if !center.is_finite() {
                        return Err(SpinGroupError::NumericalRange {
                            context: "solving a coplanar spin action",
                        });
                    }
                    let allowed = Self::circular_arc_intervals(center, alpha);
                    let expanded_alpha = alpha + ANGLE_NUMERICAL_SLACK;
                    let expanded_allowed = if expanded_alpha >= std::f64::consts::PI {
                        vec![(0.0_f64, std::f64::consts::TAU)]
                    } else {
                        Self::circular_arc_intervals(center, expanded_alpha)
                    };
                    intervals = Self::intersect_circular_intervals(&intervals, &allowed);
                    conservative =
                        Self::intersect_circular_intervals(&conservative, &expanded_allowed);
                    if conservative.is_empty() {
                        break;
                    }
                }
                if !intervals.is_empty() {
                    let had_best = best.is_some();
                    self.consider_interval_actions(
                        mapping,
                        determinant_positive,
                        &intervals,
                        &mut best,
                    )?;
                    if !had_best && best.is_none() {
                        uncertain_feasibility = true;
                    }
                } else if !conservative.is_empty() {
                    uncertain_feasibility = true;
                    self.consider_interval_actions(
                        mapping,
                        determinant_positive,
                        &conservative,
                        &mut best,
                    )?;
                }
            }
            if best.is_none() && uncertain_feasibility {
                return Err(SpinGroupError::NumericalRange {
                    context: "resolving a coplanar spin action at the tolerance boundary",
                });
            }
        }
        Ok(best.map(|(_, _, action)| action))
    }

    fn circular_arc_intervals(center: f64, alpha: f64) -> Vec<(f64, f64)> {
        const TAU: f64 = std::f64::consts::TAU;
        let center = center.rem_euclid(TAU);
        let low = center - alpha;
        let high = center + alpha;
        let mut intervals = Vec::with_capacity(2);
        if low < 0.0 {
            intervals.push((0.0, high));
            intervals.push((low + TAU, TAU));
        } else if high > TAU {
            intervals.push((low, TAU));
            intervals.push((0.0, high - TAU));
        } else {
            intervals.push((low, high));
            if low == 0.0 {
                intervals.push((TAU, TAU));
            }
            if high == TAU {
                intervals.push((0.0, 0.0));
            }
        }
        intervals
    }

    fn principal_actions() -> [CoplanarAction; 8] {
        [
            CoplanarAction::from_matrix([[1.0, 0.0], [0.0, 1.0]]),
            CoplanarAction::from_matrix([[0.0, -1.0], [1.0, 0.0]]),
            CoplanarAction::from_matrix([[-1.0, 0.0], [0.0, -1.0]]),
            CoplanarAction::from_matrix([[0.0, 1.0], [-1.0, 0.0]]),
            CoplanarAction::from_matrix([[1.0, 0.0], [0.0, -1.0]]),
            CoplanarAction::from_matrix([[0.0, 1.0], [1.0, 0.0]]),
            CoplanarAction::from_matrix([[-1.0, 0.0], [0.0, 1.0]]),
            CoplanarAction::from_matrix([[0.0, -1.0], [-1.0, 0.0]]),
        ]
    }

    fn intersect_circular_intervals(
        intervals: &[(f64, f64)],
        allowed: &[(f64, f64)],
    ) -> Vec<(f64, f64)> {
        let mut next = Vec::new();
        for &(lo, hi) in intervals {
            for &(allowed_lo, allowed_hi) in allowed {
                let intersection_lo = lo.max(allowed_lo);
                let intersection_hi = hi.min(allowed_hi);
                if intersection_lo <= intersection_hi {
                    next.push((intersection_lo, intersection_hi));
                }
            }
        }
        next.sort_by(|left, right| left.0.total_cmp(&right.0));
        let mut merged: Vec<(f64, f64)> = Vec::new();
        for (lo, hi) in next {
            if let Some(last) = merged.last_mut()
                && lo <= last.1
            {
                if hi > last.1 {
                    last.1 = hi;
                }
            } else {
                merged.push((lo, hi));
            }
        }
        merged
    }

    fn consider_interval_actions(
        &self,
        mapping: &[SpinAtomMapping<Vec3>],
        determinant_positive: bool,
        intervals: &[(f64, f64)],
        best: &mut Option<(f64, f64, CoplanarAction)>,
    ) -> Result<(), SpinGroupError> {
        for &(lo, hi) in intervals {
            let midpoint = lo + (hi - lo) * 0.5;
            let angle = if midpoint == std::f64::consts::TAU {
                0.0
            } else {
                midpoint
            };
            let cosine = angle.cos();
            let sine = angle.sin();
            let matrix = if determinant_positive {
                [[cosine, -sine], [sine, cosine]]
            } else {
                [[cosine, sine], [sine, -cosine]]
            };
            self.consider_action(mapping, CoplanarAction::from_matrix(matrix), best)?;
        }
        Ok(())
    }

    fn consider_action(
        &self,
        mapping: &[SpinAtomMapping<Vec3>],
        action: CoplanarAction,
        best: &mut Option<(f64, f64, CoplanarAction)>,
    ) -> Result<(), SpinGroupError> {
        if exceeds(
            action.orthogonality_residual(),
            self.action_tolerance,
            "certifying a coplanar spin action",
        )? {
            return Ok(());
        }
        let moment_tolerance = self.tolerances.moment;
        let mut max_residual = 0.0_f64;
        let mut sum_residual = 0.0_f64;
        for (atom_index, atom) in mapping.iter().enumerate() {
            let residual = moment_residual(&self.order, atom_index, atom.target, action);
            if !residual.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "comparing coplanar moments",
                });
            }
            if exceeds(residual, moment_tolerance, "comparing coplanar moments")? {
                return Ok(());
            }
            max_residual = max_residual.max(residual);
            sum_residual += residual;
        }
        if !max_residual.is_finite() || !sum_residual.is_finite() {
            return Err(SpinGroupError::NumericalRange {
                context: "comparing coplanar moments",
            });
        }
        let replace = match *best {
            None => true,
            Some((best_max, best_sum, _)) => {
                max_residual < best_max || (max_residual == best_max && sum_residual < best_sum)
            }
        };
        if replace {
            *best = Some((max_residual, sum_residual, action));
        }
        Ok(())
    }

    fn check_moments(
        &self,
        operation: &SpinOperation<CoplanarAction>,
        mapping: &[SpinAtomMapping<Vec3>],
        operation_index: usize,
    ) -> Result<Vec<Vec3>, SpinGroupError> {
        let mut residuals = Vec::with_capacity(mapping.len());
        for (atom_index, atom) in mapping.iter().enumerate() {
            let source = self.order.in_plane[atom_index];
            let target = self.order.in_plane[atom.target];
            let source_magnitude = source[0].hypot(source[1]);
            let target_magnitude = target[0].hypot(target[1]);
            if !source_magnitude.is_finite() || !target_magnitude.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "measuring coplanar moment magnitudes",
                });
            }
            let magnitude_residual = (source_magnitude - target_magnitude).abs();
            if !magnitude_residual.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "measuring coplanar moment magnitudes",
                });
            }
            if exceeds(
                magnitude_residual,
                self.tolerances.moment,
                "comparing coplanar moment magnitudes",
            )? {
                return Err(SpinGroupError::MomentMismatch {
                    operation_index,
                    atom_index,
                    residual: magnitude_residual,
                });
            }
            let residual = moment_residual(&self.order, atom_index, atom.target, operation.action);
            if !residual.is_finite() {
                return Err(SpinGroupError::NumericalRange {
                    context: "comparing coplanar moments",
                });
            }
            if exceeds(
                residual,
                self.tolerances.moment,
                "comparing coplanar moments",
            )? {
                return Err(SpinGroupError::MomentMismatch {
                    operation_index,
                    atom_index,
                    residual,
                });
            }
            let predicted = operation.action.apply(source);
            let delta = [target[0] - predicted[0], target[1] - predicted[1]];
            let basis = self.order.basis;
            residuals.push([
                delta[0] * basis[0][0] + delta[1] * basis[1][0],
                delta[0] * basis[0][1] + delta[1] * basis[1][1],
                delta[0] * basis[0][2] + delta[1] * basis[1][2],
            ]);
        }
        Ok(residuals)
    }

    fn validate_rotation(
        &self,
        rotation: &Mat3I,
        operation_index: usize,
    ) -> Result<(), SpinGroupError> {
        let det = crate::mathfunc::mat_get_determinant_i3_wide(rotation);
        if det != 1 && det != -1 {
            return Err(SpinGroupError::InvalidRotation { operation_index });
        }
        let columns: [[Bounded; 3]; 3] =
            std::array::from_fn(|j| self.cell.lattice.map(|row| Bounded::exact(row[j])));
        let transformed: [[Bounded; 3]; 3] = std::array::from_fn(|j| {
            self.cell.lattice.map(|row| {
                bounded_dot(
                    row.map(Bounded::exact),
                    rotation.map(|r| Bounded::exact(f64::from(r[j]))),
                )
            })
        });
        let lengths = columns.map(|c| norm(&c.map(|v| v.value)));
        for i in 0..3 {
            for j in 0..3 {
                let bound = self.tolerances.position * (lengths[i] + lengths[j])
                    + self.tolerances.position.powi(2);
                let residual = bounded_dot(columns[i], columns[j])
                    .add(bounded_dot(transformed[i], transformed[j]).neg());
                if !bound.is_finite() || !residual.value.is_finite() || !residual.error.is_finite()
                {
                    return Err(SpinGroupError::NumericalRange {
                        context: "certifying the lattice metric",
                    });
                }
                if up_add(residual.value.abs(), residual.error)
                    <= (bound * (1.0 - 16.0 * f64::EPSILON)).next_down()
                {
                    continue;
                }
                if (residual.value.abs() - residual.error).next_down()
                    > (bound * (1.0 + 16.0 * f64::EPSILON)).next_up()
                {
                    return Err(SpinGroupError::InvalidRotation { operation_index });
                }
                return Err(SpinGroupError::NumericalRange {
                    context: "certifying the lattice metric",
                });
            }
        }
        Ok(())
    }

    fn validate_operations(
        &self,
        operations: &[SpinOperation<CoplanarAction>],
    ) -> Result<ValidatedCoplanar, SpinGroupError> {
        if operations.is_empty() {
            return Err(SpinGroupError::Empty);
        }
        let mut mapped = Vec::with_capacity(operations.len());
        let mut identity = None;
        let mut seen: HashMap<(Mat3I, OperationKind), Vec<usize>> = HashMap::new();
        let mut translation_splits: Vec<SplitVector> = Vec::with_capacity(operations.len());
        for (operation_index, operation) in operations.iter().enumerate() {
            if operation
                .translation
                .iter()
                .any(|v| !v.is_finite() || v.abs() > MAX_CELL_INTEGER)
            {
                return Err(SpinGroupError::InvalidTranslation { operation_index });
            }
            self.validate_rotation(&operation.rotation, operation_index)?;
            let orthogonality = operation.action.orthogonality_residual();
            if exceeds(
                orthogonality,
                self.action_tolerance,
                "certifying coplanar spin actions",
            )? {
                return Err(SpinGroupError::NonOrthogonalSpinAction {
                    operation_index,
                    residual: orthogonality,
                });
            }
            let split = SplitVector::new(operation.translation)?;
            if let Some(earlier_indices) = seen.get(&(operation.rotation, operation.kind)) {
                for &first_index in earlier_indices {
                    let earlier = &operations[first_index];
                    if earlier.action.residual(operation.action) <= self.action_tolerance
                        && self
                            .translation_equivalent_splits(translation_splits[first_index], split)?
                    {
                        return Err(SpinGroupError::Duplicate {
                            first_index,
                            duplicate_index: operation_index,
                        });
                    }
                }
            }
            translation_splits.push(split);
            seen.entry((operation.rotation, operation.kind))
                .or_default()
                .push(operation_index);
            let mut atom_mapping = self.map_atoms(operation, operation_index)?;
            let residuals = self.check_moments(operation, &atom_mapping, operation_index)?;
            for (atom, residual) in atom_mapping.iter_mut().zip(residuals) {
                atom.moment_residual = residual;
            }
            if operation.kind.is_unitary()
                && operation.rotation == IDENTITY
                && operation.action.residual(CoplanarAction::IDENTITY) <= self.action_tolerance
            {
                let translation = SplitVector::new(operation.translation)?;
                if let Some((image_shift, _)) = self.image(translation.fractional)? {
                    let shift = checked_shift(std::array::from_fn(|j| {
                        i128::from(translation.integral[j]) + i128::from(image_shift[j])
                    }))?;
                    for (atom_index, atom) in atom_mapping.iter().enumerate() {
                        if atom.target != atom_index || atom.cell_shift != shift {
                            return Err(SpinGroupError::IdentityMapping { atom_index });
                        }
                    }
                    if let Some(first_index) = identity {
                        return Err(SpinGroupError::Duplicate {
                            first_index,
                            duplicate_index: operation_index,
                        });
                    }
                    identity = Some(operation_index);
                }
            }
            mapped.push((*operation, atom_mapping));
        }
        let identity_index = identity.ok_or(SpinGroupError::MissingIdentity)?;
        let mapping_bounds =
            MappingBounds::new(&self.cell.lattice, &mapped, self.tolerances.position);
        let buckets: HashMap<(Mat3I, OperationKind), Vec<usize>> = {
            let mut buckets = HashMap::<(Mat3I, OperationKind), Vec<usize>>::new();
            for (index, operation) in operations.iter().enumerate() {
                buckets
                    .entry((operation.rotation, operation.kind))
                    .or_default()
                    .push(index);
            }
            buckets
        };
        let mut table = Vec::with_capacity(operations.len());
        for (left_index, left) in operations.iter().enumerate() {
            let mut row = Vec::with_capacity(operations.len());
            for (right_index, right) in operations.iter().enumerate() {
                let product = compose(left, right)?;
                let mut found = None;
                let key = (product.operation.rotation, product.operation.kind);
                let candidates = buckets.get(&key).map(Vec::as_slice).unwrap_or(&[]);
                for &operation_index in candidates {
                    let candidate = &operations[operation_index];
                    let action_residual = candidate.action.residual(product.operation.action);
                    if action_residual > self.action_tolerance {
                        continue;
                    }
                    let candidate_translation = translation_splits[operation_index];
                    if let Some((image_shift, translation_residual)) =
                        self.image_bounded(std::array::from_fn(|j| {
                            Bounded {
                                value: product.operation.translation[j],
                                error: product.translation_error[j],
                            }
                            .add(Bounded::exact(-candidate_translation.fractional[j]))
                        }))?
                    {
                        let cell_shift = checked_shift(std::array::from_fn(|j| {
                            product.integral[j] - i128::from(candidate_translation.integral[j])
                                + i128::from(image_shift[j])
                        }))?;
                        if found.is_some() {
                            return Err(SpinGroupError::AmbiguousProduct {
                                left_index,
                                right_index,
                            });
                        }
                        found = Some(SpinGroupProduct {
                            operation_index,
                            cell_shift,
                            translation_residual,
                            action_residual,
                        });
                    }
                }
                let product = found.ok_or(SpinGroupError::NotClosed {
                    left_index,
                    right_index,
                })?;
                self.check_mapping_product(
                    &mapped,
                    &mapping_bounds,
                    left_index,
                    right_index,
                    product,
                )?;
                row.push(product);
            }
            table.push(row);
        }
        let mut inverse_indices = Vec::with_capacity(operations.len());
        for i in 0..operations.len() {
            if table[identity_index][i].operation_index != i
                || table[i][identity_index].operation_index != i
            {
                return Err(SpinGroupError::MissingIdentity);
            }
            let inverse = (0..operations.len())
                .find(|&j| {
                    table[i][j].operation_index == identity_index
                        && table[j][i].operation_index == identity_index
                })
                .ok_or(SpinGroupError::MissingInverse { operation_index: i })?;
            inverse_indices.push(inverse);
        }
        if let Some((g, h, k)) = associativity_violation(&table, operations) {
            return Err(SpinGroupError::NotAssociative {
                left_index: g,
                middle_index: h,
                right_index: k,
            });
        }
        Ok(ValidatedCoplanar {
            operations: operations.to_vec(),
            atom_mappings: mapped.into_iter().map(|(_, mapping)| mapping).collect(),
            multiplication_table: table,
            identity_index,
            inverse_indices,
        })
    }

    fn finish_group(&self, validated: ValidatedCoplanar) -> CoplanarSpinGroup {
        SpinGroup {
            input_cell: InputCell::new(self.crystal),
            kind: SpinGroupKind::Coplanar,
            operations: validated.operations,
            atom_mappings: validated.atom_mappings,
            multiplication_table: validated.multiplication_table,
            identity_index: validated.identity_index,
            inverse_indices: validated.inverse_indices,
            tolerances: self.tolerances,
            order: self.order.clone(),
        }
    }

    fn extend_full(&self, unitary: ValidatedCoplanar) -> CoplanarSpinGroup {
        let n = unitary.operations.len();
        let mut operations = Vec::with_capacity(2 * n);
        for operation in &unitary.operations {
            operations.push(SpinOperation {
                kind: OperationKind::Unitary,
                ..*operation
            });
        }
        for operation in &unitary.operations {
            operations.push(SpinOperation {
                kind: OperationKind::Antiunitary,
                ..*operation
            });
        }
        let mut atom_mappings = Vec::with_capacity(2 * n);
        for mapping in &unitary.atom_mappings {
            atom_mappings.push(mapping.clone());
        }
        for mapping in &unitary.atom_mappings {
            atom_mappings.push(mapping.clone());
        }
        let mut multiplication_table = Vec::with_capacity(2 * n);
        for left in 0..2 * n {
            let mut row = Vec::with_capacity(2 * n);
            for right in 0..2 * n {
                let base = unitary.multiplication_table[left % n][right % n];
                let antiunitary = (left >= n) ^ (right >= n);
                row.push(SpinGroupProduct {
                    operation_index: base.operation_index + if antiunitary { n } else { 0 },
                    cell_shift: base.cell_shift,
                    translation_residual: base.translation_residual,
                    action_residual: base.action_residual,
                });
            }
            multiplication_table.push(row);
        }
        let mut inverse_indices = Vec::with_capacity(2 * n);
        inverse_indices.extend_from_slice(&unitary.inverse_indices);
        inverse_indices.extend(unitary.inverse_indices.iter().map(|&index| index + n));
        self.finish_group(ValidatedCoplanar {
            operations,
            atom_mappings,
            multiplication_table,
            identity_index: unitary.identity_index,
            inverse_indices,
        })
    }

    fn check_mapping_product(
        &self,
        mapped: &[(SpinOperation<CoplanarAction>, Vec<SpinAtomMapping<Vec3>>)],
        bounds: &MappingBounds,
        g: usize,
        h: usize,
        product: SpinGroupProduct,
    ) -> Result<(), SpinGroupError> {
        let all_positions_fit = bounds.positions_fit(g, h, product);
        for (atom_index, hi) in mapped[h].1.iter().enumerate() {
            let gi = mapped[g].1[hi.target];
            let pi = mapped[product.operation_index].1[atom_index];
            let shift = rotate_shift(&mapped[g].0.rotation, hi.cell_shift);
            if gi.target != pi.target
                || (0..3).any(|j| {
                    i128::from(gi.cell_shift[j]) + shift[j]
                        != i128::from(pi.cell_shift[j]) + i128::from(product.cell_shift[j])
                })
            {
                return Err(SpinGroupError::MappingComposition {
                    left_index: g,
                    right_index: h,
                    atom_index,
                });
            }
            if all_positions_fit {
                continue;
            }
            let residual = bounded_affine(
                &mapped[g].0.rotation,
                hi.position_residual,
                gi.position_residual,
                pi.position_residual,
            );
            let residual = std::array::from_fn(|j| {
                residual[j].add(Bounded::exact(-product.translation_residual[j]))
            });
            if !self.within_position(&residual)? {
                return Err(SpinGroupError::MappingComposition {
                    left_index: g,
                    right_index: h,
                    atom_index,
                });
            }
        }
        Ok(())
    }
}

struct MappingBounds {
    max_residual_norm: Vec<f64>,
    rotation_bound: Vec<f64>,
    lattice_bound: f64,
    tolerance: f64,
}

impl MappingBounds {
    fn new(
        lattice: &Mat3,
        mapped: &[(SpinOperation<CoplanarAction>, Vec<SpinAtomMapping<Vec3>>)],
        tolerance: f64,
    ) -> Self {
        let slack = 1.0 + 64.0 * f64::EPSILON;
        let lattice_bound = frobenius_bound(lattice) * slack;
        let max_residual_norm = mapped
            .iter()
            .map(|(_, mapping)| {
                mapping
                    .iter()
                    .map(|atom| norm(&atom.position_residual))
                    .fold(0.0_f64, f64::max)
                    * slack
            })
            .collect::<Vec<_>>();
        let rotation_bound = mapped
            .iter()
            .map(|(operation, _)| {
                let mut product = [[0.0_f64; 3]; 3];
                for row in 0..3 {
                    for column in 0..3 {
                        product[row][column] = (0..3)
                            .map(|inner| {
                                lattice[row][inner] * f64::from(operation.rotation[inner][column])
                            })
                            .sum();
                    }
                }
                frobenius_bound(&product) * slack
            })
            .collect::<Vec<_>>();
        Self {
            max_residual_norm,
            rotation_bound,
            lattice_bound,
            tolerance,
        }
    }

    fn positions_fit(&self, g: usize, h: usize, product: SpinGroupProduct) -> bool {
        let bound = self.rotation_bound[g] * self.max_residual_norm[h]
            + self.lattice_bound
                * (self.max_residual_norm[g] + norm(&product.translation_residual));
        bound.is_finite() && bound < self.tolerance
    }
}

fn frobenius_bound(matrix: &Mat3) -> f64 {
    let mut sum = 0.0_f64;
    for row in matrix {
        for value in row {
            sum += value * value;
        }
    }
    sum.sqrt()
}

fn moment_residual(
    order: &CoplanarOrder,
    source_atom: usize,
    target_atom: usize,
    action: CoplanarAction,
) -> f64 {
    let source = order.in_plane[source_atom];
    let target = order.in_plane[target_atom];
    let predicted = action.apply(source);
    (target[0] - predicted[0]).hypot(target[1] - predicted[1])
}

fn exceeds(value: f64, tolerance: f64, context: &'static str) -> Result<bool, SpinGroupError> {
    if !value.is_finite() || !tolerance.is_finite() {
        return Err(SpinGroupError::NumericalRange { context });
    }
    if value <= tolerance {
        return Ok(false);
    }
    let slack = (value.abs().max(tolerance.abs()) * 32.0 * f64::EPSILON).max(f64::MIN_POSITIVE);
    if value > tolerance + slack {
        Ok(true)
    } else {
        Err(SpinGroupError::NumericalRange { context })
    }
}

fn norm(v: &Vec3) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

fn fast_position_decision(lattice: &Mat3, value: &[Bounded; 3], tolerance: f64) -> Option<bool> {
    let mut values = [0.0; 3];
    let mut errors = [0.0; 3];
    for row in 0..3 {
        let mut sum = 0.0;
        let mut error = 0.0;
        for column in 0..3 {
            let coefficient = lattice[row][column];
            let term = coefficient * value[column].value;
            sum += term;
            error += coefficient.abs() * value[column].error + term.abs() * 16.0 * f64::EPSILON;
        }
        values[row] = sum;
        errors[row] = error + sum.abs() * 16.0 * f64::EPSILON;
    }
    let length = norm(&values);
    let error = errors[0].hypot(errors[1]).hypot(errors[2]) + length * 16.0 * f64::EPSILON;
    if !length.is_finite() || !error.is_finite() {
        return None;
    }
    if length + error < tolerance {
        Some(true)
    } else if length - error > tolerance {
        Some(false)
    } else {
        None
    }
}

#[derive(Clone, Copy)]
struct Bounded {
    value: f64,
    error: f64,
}

fn up_add(a: f64, b: f64) -> f64 {
    (a + b).next_up()
}

impl Bounded {
    fn exact(value: f64) -> Self {
        Self { value, error: 0.0 }
    }
    fn neg(self) -> Self {
        Self {
            value: -self.value,
            ..self
        }
    }
    fn within(self, tolerance: f64) -> bool {
        if self.error == 0.0 {
            self.value.abs() <= tolerance
        } else {
            up_add(self.value.abs(), self.error) <= tolerance
        }
    }
    fn add(self, right: Self) -> Self {
        if self.value == 0.0 && self.error == 0.0 {
            return right;
        }
        if right.value == 0.0 && right.error == 0.0 {
            return self;
        }
        if self.value == -right.value && self.error == 0.0 && right.error == 0.0 {
            return Self::exact(0.0);
        }
        let value = self.value + right.value;
        let virtual_right = value - self.value;
        let remainder = (self.value - (value - virtual_right)) + (right.value - virtual_right);
        Self {
            value,
            error: up_add(up_add(self.error, right.error), remainder.abs().next_up()),
        }
    }
    fn mul(self, right: Self) -> Self {
        if (self.value == 0.0 && self.error == 0.0) || (right.value == 0.0 && right.error == 0.0) {
            return Self::exact(0.0);
        }
        if self.error == 0.0 && self.value.abs() == 1.0 {
            return if self.value > 0.0 { right } else { right.neg() };
        }
        if right.error == 0.0 && right.value.abs() == 1.0 {
            return if right.value > 0.0 { self } else { self.neg() };
        }
        let value = self.value * right.value;
        let remainder = self.value.mul_add(right.value, -value).abs().next_up();
        let propagated = up_add(
            (self.value.abs() * right.error).next_up(),
            (right.value.abs() * self.error).next_up(),
        );
        Self {
            value,
            error: up_add(
                remainder,
                up_add(propagated, (self.error * right.error).next_up()),
            ),
        }
    }
}

fn bounded_dot(left: [Bounded; 3], right: [Bounded; 3]) -> Bounded {
    left.into_iter()
        .zip(right)
        .fold(Bounded::exact(0.0), |sum, (a, b)| sum.add(a.mul(b)))
}

fn bounded_norm(value: [Bounded; 3]) -> Bounded {
    if value.iter().all(|v| v.value.is_finite() && v.error == 0.0)
        && value.iter().filter(|v| v.value != 0.0).count() <= 1
    {
        return Bounded::exact(value.iter().map(|v| v.value.abs()).fold(0.0_f64, f64::max));
    }
    let length = norm(&value.map(|v| v.value));
    Bounded {
        value: length,
        error: up_add(
            norm(&value.map(|v| v.error)) * (1.0 + 8.0 * f64::EPSILON),
            (length * 8.0 * f64::EPSILON).next_up(),
        ),
    }
}

fn bounded_affine(
    rotation: &Mat3I,
    position: Vec3,
    translation: Vec3,
    target: Vec3,
) -> [Bounded; 3] {
    std::array::from_fn(|j| {
        bounded_dot(
            rotation[j].map(|v| Bounded::exact(f64::from(v))),
            position.map(Bounded::exact),
        )
        .add(Bounded::exact(translation[j]))
        .add(Bounded::exact(-target[j]))
    })
}

fn integer(value: f64) -> Result<i64, SpinGroupError> {
    if !value.is_finite() || value.abs() > MAX_CELL_INTEGER {
        return Err(SpinGroupError::NumericalRange {
            context: "resolving integer cell shifts",
        });
    }
    Ok(value as i64)
}

fn rotate_shift(rotation: &Mat3I, shift: [i64; 3]) -> [i128; 3] {
    rotation.map(|row| {
        (0..3)
            .map(|j| i128::from(row[j]) * i128::from(shift[j]))
            .sum()
    })
}

#[derive(Clone, Copy)]
struct SplitVector {
    integral: [i64; 3],
    fractional: Vec3,
}

impl SplitVector {
    fn new(value: Vec3) -> Result<Self, SpinGroupError> {
        let mut integral = [0; 3];
        for j in 0..3 {
            integral[j] = integer(value[j].round())?;
        }
        Ok(Self {
            integral,
            fractional: std::array::from_fn(|j| value[j] - integral[j] as f64),
        })
    }
}

fn checked_shift(value: [i128; 3]) -> Result<[i64; 3], SpinGroupError> {
    let mut shift = [0; 3];
    for (dst, component) in shift.iter_mut().zip(value) {
        *dst = i64::try_from(component).map_err(|_| SpinGroupError::NumericalRange {
            context: "combining exact integer cell shifts",
        })?;
    }
    Ok(shift)
}

fn inverse_row_bounds(lattice: &Mat3, inverse: &Mat3) -> Result<Vec3, SpinGroupError> {
    let mut error = 0.0_f64;
    for (i, row) in inverse.iter().enumerate() {
        let mut row_error = 0.0;
        for (j, _) in lattice[0].iter().enumerate() {
            let terms = std::array::from_fn::<_, 3, _>(|k| row[k] * lattice[k][j]);
            let sum: f64 = terms.iter().sum();
            let magnitude: f64 = terms.iter().map(|v| v.abs()).sum();
            row_error += (sum - f64::from(i == j)).abs()
                + 16.0 * f64::EPSILON * (magnitude + 1.0)
                + 16.0 * f64::MIN_POSITIVE;
        }
        if !row_error.is_finite() || row_error >= 0.25 {
            return Err(SpinGroupError::InvalidInput {
                reason: "lattice inverse cannot be certified",
            });
        }
        error = error.max(row_error);
    }
    let rows = inverse.map(|row| norm(&row) * (1.0 + 8.0 * f64::EPSILON));
    let largest = rows.into_iter().fold(0.0_f64, f64::max);
    let padding = error / (1.0 - error) * largest;
    let bounds = rows.map(|n| (n + padding) * (1.0 + 8.0 * f64::EPSILON));
    if bounds.iter().any(|n| !n.is_finite()) {
        return Err(SpinGroupError::NumericalRange {
            context: "bounding the inverse lattice",
        });
    }
    Ok(bounds)
}

struct ComposedOperation {
    operation: SpinOperation<CoplanarAction>,
    integral: [i128; 3],
    translation_error: Vec3,
}

fn compose(
    left: &SpinOperation<CoplanarAction>,
    right: &SpinOperation<CoplanarAction>,
) -> Result<ComposedOperation, SpinGroupError> {
    let mut rotation = [[0; 3]; 3];
    for (i, row) in rotation.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            let sum: i128 = (0..3)
                .map(|k| i128::from(left.rotation[i][k]) * i128::from(right.rotation[k][j]))
                .sum();
            *value = i32::try_from(sum).map_err(|_| SpinGroupError::NumericalRange {
                context: "composing integer rotations",
            })?;
        }
    }
    let left_translation = SplitVector::new(left.translation)?;
    let right_translation = SplitVector::new(right.translation)?;
    let raw_translation = bounded_affine(
        &left.rotation,
        right_translation.fractional,
        left_translation.fractional,
        [0.0; 3],
    );
    let translation = SplitVector::new(raw_translation.map(|v| v.value))?;
    let rotated_integral = rotate_shift(&left.rotation, right_translation.integral);
    Ok(ComposedOperation {
        operation: SpinOperation {
            rotation,
            translation: translation.fractional,
            action: left.action.compose(right.action),
            kind: left.kind.compose(right.kind),
        },
        integral: std::array::from_fn(|j| {
            i128::from(left_translation.integral[j])
                + rotated_integral[j]
                + i128::from(translation.integral[j])
        }),
        translation_error: raw_translation.map(|v| v.error),
    })
}

fn associativity_violation(
    table: &[Vec<SpinGroupProduct>],
    operations: &[SpinOperation<CoplanarAction>],
) -> Option<(usize, usize, usize)> {
    let n = operations.len();
    let check = |g: usize| -> Option<(usize, usize, usize)> {
        let g_rotation = &operations[g].rotation;
        for h in 0..n {
            let gh = table[g][h];
            let gh_row = &table[gh.operation_index];
            for k in 0..n {
                let hk = table[h][k];
                let lhs = gh_row[k];
                let rhs = table[g][hk.operation_index];
                let rotated_shift = rotate_shift(g_rotation, hk.cell_shift);
                if lhs.operation_index != rhs.operation_index
                    || (0..3).any(|j| {
                        i128::from(gh.cell_shift[j]) + i128::from(lhs.cell_shift[j])
                            != rotated_shift[j] + i128::from(rhs.cell_shift[j])
                    })
                {
                    return Some((g, h, k));
                }
            }
        }
        None
    };
    if n >= 64 {
        (0..n).into_par_iter().filter_map(check).min()
    } else {
        (0..n).find_map(check)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn coplanar_fixture() -> (Crystal, Vec<Vec3>) {
        let crystal = Crystal::new(
            [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]],
            vec![
                [0.0, 0.0, 0.0],
                [1.0 / 3.0, 0.0, 0.0],
                [2.0 / 3.0, 0.0, 0.0],
            ],
            vec![26, 26, 26],
        )
        .unwrap();
        let angles = [
            0.0,
            2.0 * std::f64::consts::PI / 3.0,
            4.0 * std::f64::consts::PI / 3.0,
        ];
        let moments = angles
            .into_iter()
            .map(|angle| [angle.cos(), angle.sin(), 0.0])
            .collect();
        (crystal, moments)
    }

    fn close(left: f64, right: f64) -> bool {
        (left - right).abs() < 1e-9
    }

    fn close_matrix(left: [[f64; 2]; 2], right: [[f64; 2]; 2]) -> bool {
        (0..2).all(|row| (0..2).all(|column| close(left[row][column], right[row][column])))
    }

    #[test]
    fn coplanar_detection_exposes_independent_spin_actions() {
        let (crystal, moments) = coplanar_fixture();
        let group =
            detect_coplanar_spin_group(&crystal, &moments, SpinTolerances::default()).unwrap();
        assert_eq!(group.kind(), SpinGroupKind::Coplanar);
        let basis = group.order().plane_basis();
        assert!(close(basis[0][0], 1.0) && close(basis[0][1], 0.0));
        assert!(close(basis[1][0], 0.0) && close(basis[1][1], 1.0));
        let normal = group.order().plane_normal();
        assert!(close(normal[2], 1.0));
        assert_eq!(group.len() % 2, 0);
        let unitary = group
            .operations()
            .iter()
            .filter(|operation| operation.kind.is_unitary())
            .count();
        assert_eq!(unitary, group.len() / 2);
        // Translation permutes the three sites and rotates the spins by 120 deg,
        // even though the spatial rotation is the identity.
        let translation = group
            .operations()
            .iter()
            .find(|operation| {
                operation.kind.is_unitary()
                    && operation.rotation == IDENTITY
                    && close(operation.translation[0], 1.0 / 3.0)
                    && close(operation.translation[1], 0.0)
                    && close(operation.translation[2], 0.0)
            })
            .expect("the 1/3 translation is a unitary spin-group operation");
        let threefold = [[-0.5, -3.0_f64.sqrt() / 2.0], [3.0_f64.sqrt() / 2.0, -0.5]];
        assert!(close_matrix(translation.action.matrix(), threefold));
        // Spatial inversion carries an independent spin-plane reflection.
        let inversion_rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let inversion = group
            .operations()
            .iter()
            .find(|operation| {
                operation.kind.is_unitary()
                    && operation.rotation == inversion_rotation
                    && operation.translation.iter().all(|value| close(*value, 0.0))
            })
            .expect("inversion is a unitary spin-group operation");
        assert!(close_matrix(
            inversion.action.matrix(),
            [[1.0, 0.0], [0.0, -1.0]]
        ));
        // The anti-unitary half is exactly the spin-only partner coset.
        for pair in 0..group.len() / 2 {
            let unitary = &group.operations()[pair];
            let partner = &group.operations()[pair + group.len() / 2];
            assert!(unitary.kind.is_unitary() && partner.kind.is_antiunitary());
            assert_eq!(unitary.rotation, partner.rotation);
            assert_eq!(unitary.translation, partner.translation);
            assert!(unitary.action.residual(partner.action) < 1e-12);
        }
    }

    #[test]
    fn coplanar_validation_roundtrips_and_checks_group_structure() {
        let (crystal, moments) = coplanar_fixture();
        let tolerances = SpinTolerances::default();
        let group = detect_coplanar_spin_group(&crystal, &moments, tolerances).unwrap();
        let validated =
            validate_coplanar_spin_group(&crystal, &moments, group.operations(), tolerances)
                .unwrap();
        assert_eq!(validated.len(), group.len());
        assert_eq!(validated.kind(), group.kind());
        for (left, right) in validated.operations().iter().zip(group.operations()) {
            assert_eq!(left.rotation, right.rotation);
            assert_eq!(left.translation, right.translation);
            assert_eq!(left.kind, right.kind);
            assert!(left.action.residual(right.action) < 1e-12);
        }
        for i in 0..group.len() {
            for j in 0..group.len() {
                let product = group.product(i, j).unwrap();
                let expected_kind = group.operations()[i]
                    .kind
                    .compose(group.operations()[j].kind);
                let candidate = &group.operations()[product.operation_index];
                assert_eq!(candidate.kind, expected_kind);
                let residual = group.operations()[i]
                    .action
                    .compose(group.operations()[j].action)
                    .residual(candidate.action);
                assert!(residual <= tolerances.direction);
            }
        }
        for i in 0..group.len() {
            let inverse = group.inverse_index(i).unwrap();
            assert_eq!(
                group.product(i, inverse).unwrap().operation_index,
                group.identity_index()
            );
            assert_eq!(
                group.product(inverse, i).unwrap().operation_index,
                group.identity_index()
            );
        }
    }

    #[test]
    fn coplanar_detection_rejects_degenerate_and_non_coplanar_moments() {
        let (crystal, _) = coplanar_fixture();
        let tol = SpinTolerances::default();
        assert!(matches!(
            detect_coplanar_spin_group(&crystal, &[[0.0; 3]; 3], tol),
            Err(SpinGroupError::AllZeroMoments)
        ));
        assert!(matches!(
            detect_coplanar_spin_group(
                &crystal,
                &[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
                tol,
            ),
            Err(SpinGroupError::AmbiguousClassification { .. })
        ));
        assert!(matches!(
            detect_coplanar_spin_group(
                &crystal,
                &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                tol,
            ),
            Err(SpinGroupError::NonCoplanar { atom_index: 2, .. })
        ));
    }

    #[test]
    fn coplanar_validation_accepts_closed_subgroups_and_rejects_bad_actions() {
        let (crystal, moments) = coplanar_fixture();
        let tolerances = SpinTolerances::default();
        let group = detect_coplanar_spin_group(&crystal, &moments, tolerances).unwrap();
        let unitary_only = group
            .operations()
            .iter()
            .filter(|operation| operation.kind.is_unitary())
            .copied()
            .collect::<Vec<_>>();
        let validated_unitary =
            validate_coplanar_spin_group(&crystal, &moments, &unitary_only, tolerances).unwrap();
        assert_eq!(validated_unitary.len(), unitary_only.len());
        assert!(
            validated_unitary
                .operations()
                .iter()
                .all(|operation| operation.kind.is_unitary())
        );
        let mut nonorthogonal = group.operations().to_vec();
        let identity = nonorthogonal
            .iter_mut()
            .find(|operation| {
                operation.kind.is_unitary()
                    && operation.rotation == IDENTITY
                    && operation.translation.iter().all(|value| close(*value, 0.0))
            })
            .unwrap();
        identity.action = CoplanarAction::from_matrix([[2.0, 0.0], [0.0, 1.0]]);
        assert!(matches!(
            validate_coplanar_spin_group(&crystal, &moments, &nonorthogonal, tolerances),
            Err(SpinGroupError::NonOrthogonalSpinAction { .. })
        ));
        let mut wrong_action = group.operations().to_vec();
        let translation = wrong_action
            .iter_mut()
            .find(|operation| {
                operation.kind.is_unitary()
                    && operation.rotation == IDENTITY
                    && close(operation.translation[0], 1.0 / 3.0)
            })
            .unwrap();
        translation.action = CoplanarAction::IDENTITY;
        assert!(matches!(
            validate_coplanar_spin_group(&crystal, &moments, &wrong_action, tolerances),
            Err(SpinGroupError::MomentMismatch { .. })
        ));
        let mut bad_anti_action = group.operations().to_vec();
        let antiunitary = bad_anti_action
            .iter_mut()
            .find(|operation| operation.kind.is_antiunitary())
            .unwrap();
        antiunitary.action = CoplanarAction::from_matrix([[2.0, 0.0], [0.0, 1.0]]);
        assert!(matches!(
            validate_coplanar_spin_group(&crystal, &moments, &bad_anti_action, tolerances),
            Err(SpinGroupError::NonOrthogonalSpinAction { .. })
        ));
        let mut bad_translation = group.operations().to_vec();
        bad_translation[0].translation[0] = f64::NAN;
        assert!(matches!(
            validate_coplanar_spin_group(&crystal, &moments, &bad_translation, tolerances),
            Err(SpinGroupError::InvalidTranslation { .. })
        ));
    }

    fn rotate_vector(vector: Vec3, axis: Vec3, angle: f64) -> Vec3 {
        let length = norm(&axis);
        let axis = axis.map(|value| value / length);
        let cosine = angle.cos();
        let sine = angle.sin();
        let dot = vector[0] * axis[0] + vector[1] * axis[1] + vector[2] * axis[2];
        let cross = [
            axis[1] * vector[2] - axis[2] * vector[1],
            axis[2] * vector[0] - axis[0] * vector[2],
            axis[0] * vector[1] - axis[1] * vector[0],
        ];
        std::array::from_fn(|index| {
            vector[index] * cosine + cross[index] * sine + axis[index] * dot * (1.0 - cosine)
        })
    }

    #[test]
    fn coplanar_detection_works_in_a_tilted_plane() {
        let (crystal, base_moments) = coplanar_fixture();
        let axis = [1.0, 2.0, 3.0];
        let angle = 0.73;
        let moments = base_moments
            .into_iter()
            .map(|moment| rotate_vector(moment, axis, angle))
            .collect::<Vec<_>>();
        let expected_normal = rotate_vector([0.0, 0.0, 1.0], axis, angle);
        let tolerances = SpinTolerances::default();
        let group = detect_coplanar_spin_group(&crystal, &moments, tolerances).unwrap();
        assert_eq!(group.kind(), SpinGroupKind::Coplanar);
        let normal = group.order().plane_normal();
        assert!((0..3).all(|axis| close(normal[axis], expected_normal[axis])));
        assert!(
            validate_coplanar_spin_group(&crystal, &moments, group.operations(), tolerances)
                .is_ok()
        );
    }

    #[test]
    fn coplanar_detection_accepts_a_zero_moment_atom() {
        let (crystal, mut moments) = coplanar_fixture();
        moments[1] = [0.0; 3];
        let group =
            detect_coplanar_spin_group(&crystal, &moments, SpinTolerances::default()).unwrap();
        assert_eq!(group.kind(), SpinGroupKind::Coplanar);
        assert_eq!(group.order().out_of_plane_residuals()[1], 0.0);
    }

    #[test]
    fn principal_angle_actions_are_exact_signed_permutations() {
        let expected = [
            [[1.0, 0.0], [0.0, 1.0]],
            [[0.0, -1.0], [1.0, 0.0]],
            [[-1.0, 0.0], [0.0, -1.0]],
            [[0.0, 1.0], [-1.0, 0.0]],
            [[1.0, 0.0], [0.0, -1.0]],
            [[0.0, 1.0], [1.0, 0.0]],
            [[-1.0, 0.0], [0.0, 1.0]],
            [[0.0, -1.0], [-1.0, 0.0]],
        ];
        let actions = Prepared::<'_>::principal_actions();
        assert_eq!(actions.len(), expected.len());
        for (action, expected_matrix) in actions.into_iter().zip(expected) {
            assert_eq!(action.matrix(), expected_matrix);
            assert_eq!(action.orthogonality_residual(), 0.0);
            assert!(action.determinant() == 1.0 || action.determinant() == -1.0);
        }
    }
}
