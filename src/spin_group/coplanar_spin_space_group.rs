//! Coplanar spin-space group (SSG): spatial space-group part, finite spin point
//! group part, and their pairing/projection.
//!
//! The validated [`CoplanarSpinGroup`] already stores paired operations
//! `{A || {W|t}} T^theta`.  This module exposes and independently validates its
//! decomposition into
//!
//! * a **spatial space-group quotient**: distinct spatial operations `{W|t}`
//!   including fractional translations; together with the input lattice integer
//!   translations these generate the spatial space group;
//! * a **finite spin point group**: distinct `(CoplanarAction, OperationKind)`
//!   pairs obtained by dropping rotations and translations;
//! * explicit projection and pairing maps, with product tables proving that
//!   the spatial and spin projections are group homomorphisms.
//!
//! The per-spatial-operation pairing records all full operations lying over a
//! spatial operation; the subset lying over the spatial identity is the
//! spin-only kernel.  This is a representation/validation layer only: it does
//! not import the full 24,788-record coplanar SSG database or its numbering.

use super::coplanar::{CoplanarAction, CoplanarOrder, CoplanarSpinGroup};
use super::{
    SpinAction, SpinGroupError, SpinGroupKind, SpinOperation, SpinTolerances,
    detect_coplanar_spin_group, validate_coplanar_spin_group,
};
use crate::Crystal;
use crate::OperationKind;
use crate::mathfunc::{Mat3, Mat3I, Vec3};

const IDENTITY: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// One spatial operation `{W|t}` of the space-group quotient modulo lattice translations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoplanarSpatialOperation {
    /// Spatial rotation `W` in `GL(3,Z)`.
    pub rotation: Mat3I,
    /// Fractional translation in the input basis, normalized to `[0, 1)`.
    pub translation: Vec3,
}

impl CoplanarSpatialOperation {
    /// Whether this spatial operation is a pure translation `{I|t}`.
    pub fn is_translation(&self) -> bool {
        self.rotation == IDENTITY
    }
}

/// One finite spin point-group operation: planar `O(2)` action plus unitarity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoplanarSpinPointOperation {
    /// Net `O(2)` action on the planar magnetic order parameter.
    pub action: CoplanarAction,
    /// Unitary or anti-unitary character.
    pub kind: OperationKind,
}

impl CoplanarSpinPointOperation {
    /// Compose `self` after `right` (group product `self * right`).
    pub fn compose(self, right: Self) -> Self {
        Self {
            action: self.action.compose(right.action),
            kind: self.kind.compose(right.kind),
        }
    }
}

/// Validated spatial space-group quotient of a coplanar spin-space group.
#[derive(Debug, Clone)]
pub struct CoplanarSpatialSpaceGroup {
    operations: Vec<CoplanarSpatialOperation>,
    multiplication_table: Vec<Vec<usize>>,
    identity_index: usize,
}

impl CoplanarSpatialSpaceGroup {
    /// Spatial operations in canonical order (first occurrence in the input group).
    pub fn operations(&self) -> &[CoplanarSpatialOperation] {
        &self.operations
    }

    /// Number of spatial operations in the quotient.
    pub fn len(&self) -> usize {
        self.operations.len()
    }

    /// Whether the spatial projection is empty.
    pub fn is_empty(&self) -> bool {
        self.operations.is_empty()
    }

    /// Index of the spatial identity `{I|0}`.
    pub fn identity_index(&self) -> usize {
        self.identity_index
    }

    /// Spatial product table: entry `[left][right]` is the index of `left * right`.
    pub fn multiplication_table(&self) -> &[Vec<usize>] {
        &self.multiplication_table
    }

    /// Spatial product index of `left * right`.
    pub fn product(&self, left: usize, right: usize) -> Option<usize> {
        self.multiplication_table
            .get(left)
            .and_then(|row| row.get(right))
            .copied()
    }

    /// Pure spatial translations `{I|t}` present in the quotient, including identity.
    pub fn translations(&self) -> impl Iterator<Item = (usize, Vec3)> + '_ {
        self.operations
            .iter()
            .enumerate()
            .filter(|(_, operation)| operation.is_translation())
            .map(|(index, operation)| (index, operation.translation))
    }
}

/// Validated finite spin point group of a coplanar spin-space group.
#[derive(Debug, Clone)]
pub struct CoplanarSpinPointGroup {
    operations: Vec<CoplanarSpinPointOperation>,
    multiplication_table: Vec<Vec<usize>>,
    identity_index: usize,
}

impl CoplanarSpinPointGroup {
    /// Spin point operations in canonical order.
    pub fn operations(&self) -> &[CoplanarSpinPointOperation] {
        &self.operations
    }

    /// Number of finite spin point-group operations.
    pub fn len(&self) -> usize {
        self.operations.len()
    }

    /// Whether the spin point group is empty.
    pub fn is_empty(&self) -> bool {
        self.operations.is_empty()
    }

    /// Index of the spin identity `(I, Unitary)`.
    pub fn identity_index(&self) -> usize {
        self.identity_index
    }

    /// Spin point product table: entry `[left][right]` is the index of `left * right`.
    pub fn multiplication_table(&self) -> &[Vec<usize>] {
        &self.multiplication_table
    }

    /// Spin point product index of `left * right`.
    pub fn product(&self, left: usize, right: usize) -> Option<usize> {
        self.multiplication_table
            .get(left)
            .and_then(|row| row.get(right))
            .copied()
    }
}

/// Coplanar spin-space group decomposed into spatial space group, finite spin
/// point group, and validated pairing/projection maps.
#[derive(Debug, Clone)]
pub struct CoplanarSpinSpaceGroup {
    group: CoplanarSpinGroup,
    spatial_space_group: CoplanarSpatialSpaceGroup,
    spin_point_group: CoplanarSpinPointGroup,
    spatial_projection: Vec<usize>,
    spin_projection: Vec<usize>,
    pairing: Vec<Vec<usize>>,
    spin_only_kernel: Vec<usize>,
}

impl CoplanarSpinSpaceGroup {
    /// Full paired operations `{A || {W|t}} T^theta` in input order.
    pub fn operations(&self) -> &[SpinOperation<CoplanarAction>] {
        self.group.operations()
    }

    /// Underlying validated finite coplanar spin group certificate.
    pub fn finite_group(&self) -> &CoplanarSpinGroup {
        &self.group
    }

    /// Number of full paired operations.
    pub fn len(&self) -> usize {
        self.group.len()
    }

    /// Whether the group is empty (always false for a validated SSG).
    pub fn is_empty(&self) -> bool {
        self.group.is_empty()
    }

    /// The spatial space-group quotient.
    pub fn spatial_space_group(&self) -> &CoplanarSpatialSpaceGroup {
        &self.spatial_space_group
    }

    /// The finite spin point group.
    pub fn spin_point_group(&self) -> &CoplanarSpinPointGroup {
        &self.spin_point_group
    }

    /// Map from full operation index to spatial operation index.
    pub fn spatial_projection(&self) -> &[usize] {
        &self.spatial_projection
    }

    /// Map from full operation index to spin point operation index.
    pub fn spin_projection(&self) -> &[usize] {
        &self.spin_projection
    }

    /// Pairing relation: for each spatial operation index, the full operation
    /// indices lying over it.  Empty groups do not contain empty lifts.
    pub fn pairing(&self) -> &[Vec<usize>] {
        &self.pairing
    }

    /// Spin point operations lying over the spatial identity (the spin-only kernel).
    pub fn spin_only_kernel(&self) -> &[usize] {
        &self.spin_only_kernel
    }

    /// Validated canonical plane order-parameter metadata.
    pub fn order(&self) -> &CoplanarOrder {
        self.group.order()
    }

    /// Tolerances carried by the finite-group certificate.
    pub fn tolerances(&self) -> SpinTolerances {
        self.group.tolerances()
    }

    /// Input lattice matrix, layout `[cart][vec]`.
    pub fn lattice(&self) -> Mat3 {
        self.group.input_cell.lattice
    }
}

/// Errors raised while decomposing or validating the coplanar SSG layer.
#[derive(Debug, Clone, thiserror::Error)]
pub enum CoplanarSpinSpaceGroupError {
    #[error(transparent)]
    SpinGroup(#[from] SpinGroupError),
    /// The input finite spin group is not a coplanar group.
    #[error("the finite spin group is not coplanar")]
    NotCoplanar,
    /// No operations were supplied.
    #[error("coplanar spin-space group has no operations")]
    EmptyGroup,
    /// The spatial projection has no identity operation.
    #[error("spatial space-group projection has no identity operation")]
    MissingSpatialIdentity,
    /// The spin projection has no identity operation.
    #[error("spin point-group projection has no identity operation")]
    MissingSpinIdentity,
    /// The spatial projection is not closed.
    #[error("spatial projection is not closed at spatial operations {left} and {right}")]
    SpatialNotClosed { left: usize, right: usize },
    /// The spin point projection is not closed.
    #[error("spin point projection is not closed at spin operations {left} and {right}")]
    SpinPointNotClosed { left: usize, right: usize },
    /// The spatial projection does not preserve group products.
    #[error("spatial projection does not preserve products of operations {left} and {right}")]
    SpatialHomomorphism { left: usize, right: usize },
    /// The spin point projection does not preserve group products.
    #[error("spin point projection does not preserve products of operations {left} and {right}")]
    SpinHomomorphism { left: usize, right: usize },
    /// Translation operations of the spatial projection do not commute.
    #[error(
        "translation operations of the spatial space group do not commute at {left} and {right}"
    )]
    TranslationNotAbelian { left: usize, right: usize },
}

impl CoplanarSpinGroup {
    /// Decompose this group into its spatial and spin projections in the certified input cell.
    pub fn spin_space_group(&self) -> Result<CoplanarSpinSpaceGroup, CoplanarSpinSpaceGroupError> {
        build(self)
    }
}

/// Like `group.spin_space_group()`, checking that the 3D lattice,
/// ordered species and exact fractional position representatives match the input.
/// The group uses its explicit moments, not any moments attached to `crystal`.
pub fn coplanar_spin_space_group(
    crystal: &Crystal,
    group: &CoplanarSpinGroup,
) -> Result<CoplanarSpinSpaceGroup, CoplanarSpinSpaceGroupError> {
    if !group.input_cell.matches_crystal(crystal) {
        return Err(CoplanarSpinSpaceGroupError::SpinGroup(
            SpinGroupError::InvalidInput {
                reason: "the spin group certificate does not belong to the supplied crystal",
            },
        ));
    }
    group.spin_space_group()
}

/// Detect the full coplanar spin group and return its validated SSG decomposition.
pub fn detect_coplanar_spin_space_group(
    crystal: &Crystal,
    moments: &[Vec3],
    tolerances: SpinTolerances,
) -> Result<CoplanarSpinSpaceGroup, CoplanarSpinSpaceGroupError> {
    let group = detect_coplanar_spin_group(crystal, moments, tolerances)?;
    group.spin_space_group()
}

/// Validate an explicit coplanar operation set and return its SSG decomposition.
pub fn validate_coplanar_spin_space_group(
    crystal: &Crystal,
    moments: &[Vec3],
    operations: &[SpinOperation<CoplanarAction>],
    tolerances: SpinTolerances,
) -> Result<CoplanarSpinSpaceGroup, CoplanarSpinSpaceGroupError> {
    let group = validate_coplanar_spin_group(crystal, moments, operations, tolerances)?;
    group.spin_space_group()
}

fn build(group: &CoplanarSpinGroup) -> Result<CoplanarSpinSpaceGroup, CoplanarSpinSpaceGroupError> {
    let lattice = group.input_cell.lattice;
    if group.is_empty() {
        return Err(CoplanarSpinSpaceGroupError::EmptyGroup);
    }
    if group.kind() != SpinGroupKind::Coplanar {
        return Err(CoplanarSpinSpaceGroupError::NotCoplanar);
    }
    let tolerances = group.tolerances();
    let action_tolerance = tolerances.coplanar_action_tolerance();
    let position_tolerance = tolerances.position;

    let mut spatial_operations: Vec<CoplanarSpatialOperation> = Vec::new();
    let mut spatial_projection = Vec::with_capacity(group.len());
    let mut pairing: Vec<Vec<usize>> = Vec::new();
    for (operation_index, operation) in group.operations().iter().enumerate() {
        let spatial = CoplanarSpatialOperation {
            rotation: operation.rotation,
            translation: normalize_translation(operation.translation),
        };
        // Close to 1 there may be no f64 in [0, 1) as accurate as the
        // original signed translation. Do not certify a different operation.
        if !translation_equivalent(
            operation.translation,
            spatial.translation,
            &lattice,
            position_tolerance,
        ) {
            return Err(SpinGroupError::NumericalRange {
                context: "normalizing a spatial representative exceeds the position tolerance",
            }
            .into());
        }
        let index = spatial_operations
            .iter()
            .position(|existing| {
                spatial_equivalent(existing, &spatial, &lattice, position_tolerance)
            })
            .unwrap_or_else(|| {
                spatial_operations.push(spatial);
                spatial_operations.len() - 1
            });
        spatial_projection.push(index);
        if pairing.len() <= index {
            pairing.resize_with(index + 1, Vec::new);
        }
        pairing[index].push(operation_index);
    }

    let mut spin_point_operations: Vec<CoplanarSpinPointOperation> = Vec::new();
    let mut spin_projection = Vec::with_capacity(group.len());
    for operation in group.operations() {
        let spin_point = CoplanarSpinPointOperation {
            action: operation.action,
            kind: operation.kind,
        };
        let index = spin_point_operations
            .iter()
            .position(|existing| spin_point_equivalent(existing, &spin_point, action_tolerance))
            .unwrap_or_else(|| {
                spin_point_operations.push(spin_point);
                spin_point_operations.len() - 1
            });
        spin_projection.push(index);
    }

    let spatial_identity = spatial_operations
        .iter()
        .position(|operation| {
            operation.rotation == IDENTITY
                && translation_equivalent(
                    operation.translation,
                    [0.0; 3],
                    &lattice,
                    position_tolerance,
                )
        })
        .ok_or(CoplanarSpinSpaceGroupError::MissingSpatialIdentity)?;
    let spin_identity = spin_point_operations
        .iter()
        .position(|operation| {
            operation.kind == OperationKind::Unitary
                && operation.action.residual(CoplanarAction::IDENTITY) <= action_tolerance
        })
        .ok_or(CoplanarSpinSpaceGroupError::MissingSpinIdentity)?;

    let spatial_count = spatial_operations.len();
    let mut spatial_table = vec![vec![0usize; spatial_count]; spatial_count];
    for left_index in 0..spatial_count {
        for right_index in 0..spatial_count {
            let left_full = pairing[left_index][0];
            let right_full = pairing[right_index][0];
            let product = group.product(left_full, right_full).ok_or(
                CoplanarSpinSpaceGroupError::SpatialNotClosed {
                    left: left_index,
                    right: right_index,
                },
            )?;
            let result_index = spatial_projection[product.operation_index];
            let composed = compose_spatial(
                &spatial_operations[left_index],
                &spatial_operations[right_index],
            )
            .ok_or(CoplanarSpinSpaceGroupError::SpatialNotClosed {
                left: left_index,
                right: right_index,
            })?;
            if !spatial_equivalent(
                &composed,
                &spatial_operations[result_index],
                &lattice,
                position_tolerance,
            ) {
                return Err(CoplanarSpinSpaceGroupError::SpatialNotClosed {
                    left: left_index,
                    right: right_index,
                });
            }
            for &left in &pairing[left_index] {
                for &right in &pairing[right_index] {
                    let product = group.product(left, right).ok_or(
                        CoplanarSpinSpaceGroupError::SpatialNotClosed {
                            left: left_index,
                            right: right_index,
                        },
                    )?;
                    if spatial_projection[product.operation_index] != result_index {
                        return Err(CoplanarSpinSpaceGroupError::SpatialHomomorphism {
                            left,
                            right,
                        });
                    }
                }
            }
            spatial_table[left_index][right_index] = result_index;
        }
    }

    let mut spin_lifts = vec![Vec::new(); spin_point_operations.len()];
    for (operation_index, &spin_index) in spin_projection.iter().enumerate() {
        spin_lifts[spin_index].push(operation_index);
    }
    let spin_count = spin_point_operations.len();
    let mut spin_table = vec![vec![0usize; spin_count]; spin_count];
    for left_index in 0..spin_count {
        for right_index in 0..spin_count {
            let left_full = spin_lifts[left_index][0];
            let right_full = spin_lifts[right_index][0];
            let product = group.product(left_full, right_full).ok_or(
                CoplanarSpinSpaceGroupError::SpinPointNotClosed {
                    left: left_index,
                    right: right_index,
                },
            )?;
            let result_index = spin_projection[product.operation_index];
            let composed =
                spin_point_operations[left_index].compose(spin_point_operations[right_index]);
            if composed.kind != spin_point_operations[result_index].kind
                || composed
                    .action
                    .residual(spin_point_operations[result_index].action)
                    > action_tolerance
            {
                return Err(CoplanarSpinSpaceGroupError::SpinPointNotClosed {
                    left: left_index,
                    right: right_index,
                });
            }
            for &left in &spin_lifts[left_index] {
                for &right in &spin_lifts[right_index] {
                    let product = group.product(left, right).ok_or(
                        CoplanarSpinSpaceGroupError::SpinPointNotClosed {
                            left: left_index,
                            right: right_index,
                        },
                    )?;
                    if spin_projection[product.operation_index] != result_index {
                        return Err(CoplanarSpinSpaceGroupError::SpinHomomorphism { left, right });
                    }
                }
            }
            spin_table[left_index][right_index] = result_index;
        }
    }

    for index in 0..spatial_count {
        if spatial_table[spatial_identity][index] != index
            || spatial_table[index][spatial_identity] != index
        {
            return Err(CoplanarSpinSpaceGroupError::MissingSpatialIdentity);
        }
    }
    for index in 0..spin_count {
        if spin_table[spin_identity][index] != index || spin_table[index][spin_identity] != index {
            return Err(CoplanarSpinSpaceGroupError::MissingSpinIdentity);
        }
    }

    let translation_indices: Vec<usize> = spatial_operations
        .iter()
        .enumerate()
        .filter(|(_, operation)| operation.is_translation())
        .map(|(index, _)| index)
        .collect();
    for &left in &translation_indices {
        for &right in &translation_indices {
            if spatial_table[left][right] != spatial_table[right][left] {
                return Err(CoplanarSpinSpaceGroupError::TranslationNotAbelian { left, right });
            }
        }
    }

    let mut spin_only_kernel: Vec<usize> = pairing[spatial_identity]
        .iter()
        .map(|&operation_index| spin_projection[operation_index])
        .collect();
    spin_only_kernel.sort_unstable();
    spin_only_kernel.dedup();

    Ok(CoplanarSpinSpaceGroup {
        group: group.clone(),
        spatial_space_group: CoplanarSpatialSpaceGroup {
            operations: spatial_operations,
            multiplication_table: spatial_table,
            identity_index: spatial_identity,
        },
        spin_point_group: CoplanarSpinPointGroup {
            operations: spin_point_operations,
            multiplication_table: spin_table,
            identity_index: spin_identity,
        },
        spatial_projection,
        spin_projection,
        pairing,
        spin_only_kernel,
    })
}

fn normalize_component(value: f64) -> f64 {
    // A fixed fractional snap can exceed the caller’s Cartesian tolerance.
    // rem_euclid may round a tiny negative input up to the excluded endpoint.
    let value = value.rem_euclid(1.0);
    if value == 1.0 || value == 0.0 {
        0.0
    } else {
        value
    }
}

fn normalize_translation(value: Vec3) -> Vec3 {
    value.map(normalize_component)
}

fn translation_equivalent(left: Vec3, right: Vec3, lattice: &Mat3, tolerance: f64) -> bool {
    let mut difference = [0.0f64; 3];
    for axis in 0..3 {
        // Reduce before subtracting. rem_euclid(1) loses small negative
        // differences when 1 + delta rounds to 1, breaking symmetry.
        let l = left[axis] - left[axis].round();
        let r = right[axis] - right[axis].round();
        let delta = l - r;
        difference[axis] = delta - delta.round();
    }
    let cartesian =
        lattice.map(|row| row[0] * difference[0] + row[1] * difference[1] + row[2] * difference[2]);
    let length = cartesian[0].hypot(cartesian[1]).hypot(cartesian[2]);
    length <= tolerance
}

fn spatial_equivalent(
    left: &CoplanarSpatialOperation,
    right: &CoplanarSpatialOperation,
    lattice: &Mat3,
    tolerance: f64,
) -> bool {
    left.rotation == right.rotation
        && translation_equivalent(left.translation, right.translation, lattice, tolerance)
}

fn spin_point_equivalent(
    left: &CoplanarSpinPointOperation,
    right: &CoplanarSpinPointOperation,
    tolerance: f64,
) -> bool {
    left.kind == right.kind && left.action.residual(right.action) <= tolerance
}

fn compose_spatial(
    left: &CoplanarSpatialOperation,
    right: &CoplanarSpatialOperation,
) -> Option<CoplanarSpatialOperation> {
    let mut rotation = [[0i32; 3]; 3];
    for (row, out) in rotation.iter_mut().enumerate() {
        for (column, entry) in out.iter_mut().enumerate() {
            // In a skew basis individual products can exceed i32 even for W² = I.
            let sum = (0..3)
                .map(|k| i128::from(left.rotation[row][k]) * i128::from(right.rotation[k][column]))
                .sum::<i128>();
            *entry = i32::try_from(sum).ok()?;
        }
    }
    let translation = std::array::from_fn(|row| {
        let value = (0..3)
            .map(|inner| f64::from(left.rotation[row][inner]) * right.translation[inner])
            .sum::<f64>()
            + left.translation[row];
        normalize_component(value)
    });
    Some(CoplanarSpatialOperation {
        rotation,
        translation,
    })
}
